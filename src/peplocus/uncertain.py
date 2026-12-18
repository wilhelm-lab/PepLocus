"""Mapping guided by residue-level confidence (for example de novo sequencing scores).

Residues marked as uncertain split a query into confident runs and uncertain runs.
Every confident run must match the assembly translation exactly (I/L equivalent).
Each uncertain run may be replaced by any stretch of translated residues whose summed
monoisotopic residue mass equals that of the uncertain residues within a tolerance,
which covers reordered residues (VL/LV), isobaric combinations (N/GG, Q/AG) and any
number of errors inside the uncertain runs. The longest confident run is the search
anchor, so every placement contains it exactly. Stops and unresolved codons are
barriers. Placements identical to the query are exact matches and are not repeated.
"""

from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import json
import logging
import multiprocessing
from pathlib import Path
import time

import ahocorasick
import pysam

from .digestion import extend_path
from .io import normalize_peptide, peptide_index, read_lines, table_rows
from .regions import region_counts
from .search import chunk_tasks
from .sequence import canonical, join_blocks, project, reverse_complement, translate

LOG = logging.getLogger("peplocus")

# Monoisotopic residue masses (Da).
MASS = {
    "G": 57.02146,
    "A": 71.03711,
    "S": 87.03203,
    "P": 97.05276,
    "V": 99.06841,
    "T": 101.04768,
    "C": 103.00919,
    "L": 113.08406,
    "I": 113.08406,
    "N": 114.04293,
    "D": 115.02694,
    "Q": 128.05858,
    "K": 128.09496,
    "E": 129.04259,
    "M": 131.04049,
    "H": 137.05891,
    "F": 147.06841,
    "R": 156.10111,
    "Y": 163.06333,
    "W": 186.07931,
}
LIGHTEST = MASS["G"]
CASANOVO_SCORES = "opt_ms_run[1]_aa_scores"
FIELDS = [
    "peptide",
    "chrom",
    "start",
    "end",
    "strand",
    "blocks",
    "matched_sequence",
    "match_type",
    "mapping_type",
    "evidence",
    "junction_support_reads",
    "splice_motifs",
    "uncertain_positions",
    "query_uncertain",
    "genome_fill",
    "max_mass_difference_da",
    "mass_tolerance_da",
    "loci_for_peptide",
    "placements_for_peptide",
    "upstream_aa",
    "downstream_aa",
]
_WORKER = None


# ---------------------------------------------------------------- input


def parse_positions(text, length):
    """1-based positions such as '3', '3,4', '3-5;8' -> 0-based set."""
    text = (text or "").strip()
    if text.lower() in {"", "na", "nan", "null", "none", "-"}:
        return set()
    positions = set()
    for part in text.replace(";", ",").replace(" ", ",").split(","):
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            a, b = int(a), int(b)
            if a > b:
                raise ValueError(f"invalid position range {part!r}")
            positions.update(range(a, b + 1))
        else:
            positions.add(int(part))
    if not all(1 <= p <= length for p in positions):
        raise ValueError(
            f"positions {text!r} lie outside a peptide of {length} residues"
        )
    return {p - 1 for p in positions}


def parse_scores(text, length, threshold):
    """Comma-separated per-residue scores -> 0-based positions below threshold."""
    text = (text or "").strip()
    if text.lower() in {"", "na", "nan", "null", "none", "-"}:
        return set()
    scores = [float(x) for x in text.replace(";", ",").split(",") if x.strip()]
    if len(scores) != length:
        raise ValueError(
            f"{len(scores)} residue scores for a peptide of {length} residues"
        )
    return {i for i, score in enumerate(scores) if score < threshold}


def read_uncertainty(
    path, peptide_column=None, scores_column=None, positions_column=None, min_score=0.5
):
    """Uncertain residues per normalized peptide.

    A residue counts as uncertain only if it is uncertain in every record of that
    peptide, i.e. the most confident observation of each residue is used.
    """
    if bool(scores_column) == bool(positions_column):
        raise ValueError(
            "give either a residue-score column or an uncertain-position column"
        )
    lines = read_lines(path)
    if not lines or lines[0].startswith(">"):
        raise ValueError(
            "residue confidence requires a CSV, TSV or mzTab peptide table"
        )
    rows, delimiter = table_rows(lines)
    if not delimiter:
        raise ValueError(
            "residue confidence requires a CSV, TSV or mzTab peptide table"
        )
    header = [c.strip().lower() for c in rows[0]]
    wanted = (scores_column or positions_column).lower()
    if wanted not in header:
        raise ValueError(
            f"confidence column {scores_column or positions_column!r} is absent from the input header"
        )
    column = header.index(wanted)
    index, rows = peptide_index(rows, delimiter, peptide_column)
    masks = {}
    for number, row in enumerate(rows, 1):
        if len(row) <= max(index, column):
            raise ValueError(
                f"missing peptide or confidence field in input row {number}"
            )
        try:
            peptide = normalize_peptide(row[index])
            mask = (
                parse_scores(row[column], len(peptide), min_score)
                if scores_column
                else parse_positions(row[column], len(peptide))
            )
        except ValueError as error:
            raise ValueError(f"confidence record {number}: {error}") from error
        masks[peptide] = masks[peptide] & mask if peptide in masks else mask
    return {p: frozenset(m) for p, m in masks.items()}


# ---------------------------------------------------------------- matching


def plan(peptide, uncertain, tolerance, min_confident, min_anchor):
    """Return (plan, None) or (None, reason)."""
    if not uncertain:
        return None, "no_uncertain_residues"
    segments = []
    for i, residue in enumerate(peptide):
        kind = "U" if i in uncertain else "C"
        if segments and segments[-1][0] == kind:
            segments[-1][1].append(residue)
        else:
            segments.append([kind, [residue]])
    segments = [
        (kind, "".join(r), sum(MASS[x] for x in r) if kind == "U" else 0.0)
        for kind, r in segments
    ]
    confident = [i for i, s in enumerate(segments) if s[0] == "C"]
    if not confident or sum(len(segments[i][1]) for i in confident) < min_confident:
        return None, "too_uncertain"
    anchor = max(confident, key=lambda i: (len(segments[i][1]), -i))
    if len(segments[anchor][1]) < min_anchor:
        return None, "too_uncertain"
    span = sum(
        len(text) if kind == "C" else int((mass + tolerance) / LIGHTEST)
        for kind, text, mass in segments
    )
    return {"segments": segments, "anchor": anchor, "span": span}, None


def _extend(
    protein, searchable, position, segments, direction, tolerance, il_equivalent
):
    """All ways to consume segments from position; returns (new_position, fills, max_diff)."""
    results = []
    size = len(protein)

    def step(i, pos, fills, worst):
        if i == len(segments):
            results.append((pos, fills, worst))
            return
        kind, text, mass = segments[i]
        if kind == "C":
            key = canonical(text, il_equivalent)
            n = len(key)
            if direction > 0:
                if pos + n <= size and searchable[pos : pos + n] == key:
                    step(i + 1, pos + n, fills, worst)
            elif pos - n >= 0 and searchable[pos - n : pos] == key:
                step(i + 1, pos - n, fills, worst)
            return
        total, k = 0.0, 0
        while True:
            index = pos + k if direction > 0 else pos - k - 1
            if not 0 <= index < size or protein[index] not in MASS:
                return
            total += MASS[protein[index]]
            k += 1
            if total > mass + tolerance:
                return
            difference = abs(total - mass)
            if difference <= tolerance:
                fill = (
                    protein[pos : pos + k] if direction > 0 else protein[pos - k : pos]
                )
                step(
                    i + 1,
                    pos + k if direction > 0 else pos - k,
                    fills + (fill,),
                    max(worst, difference),
                )

    step(0, position, (), 0.0)
    return results


def placements(
    protein, searchable, anchor_start, query, plan_, tolerance, il_equivalent=True
):
    """Yield (start, end, fills, max_difference) for one anchor occurrence."""
    segments, anchor = plan_["segments"], plan_["anchor"]
    anchor_end = anchor_start + len(segments[anchor][1])
    rights = _extend(
        protein,
        searchable,
        anchor_end,
        segments[anchor + 1 :],
        1,
        tolerance,
        il_equivalent,
    )
    if not rights:
        return
    lefts = _extend(
        protein,
        searchable,
        anchor_start,
        segments[:anchor][::-1],
        -1,
        tolerance,
        il_equivalent,
    )
    target = canonical(query, il_equivalent)
    for start, left_fills, left_diff in lefts:
        for end, right_fills, right_diff in rights:
            if searchable[start:end] == target:
                continue  # an exact match, reported by the exact search
            yield start, end, left_fills[::-1] + right_fills, max(left_diff, right_diff)


def align(query, uncertain, observed, tolerance, il_equivalent=True):
    """Fills explaining observed for query, or None; used for verification."""
    plan_, _ = plan(query, uncertain, tolerance, 0, 0)
    if plan_ is None:
        return None
    searchable = canonical(observed, il_equivalent)
    for end, fills, difference in _extend(
        observed, searchable, 0, plan_["segments"], 1, tolerance, il_equivalent
    ):
        if end == len(observed) and searchable != canonical(query, il_equivalent):
            return fills, difference
    return None


def make_automaton(peptides, plans, il_equivalent=True):
    grouped = {}
    for pid, plan_ in plans.items():
        key = canonical(plan_["segments"][plan_["anchor"]][1], il_equivalent)
        grouped.setdefault(key, []).append(pid)
    automaton = ahocorasick.Automaton()
    for key, pids in grouped.items():
        automaton.add_word(key, (len(key), tuple(pids)))
    automaton.make_automaton()
    return automaton


def search_dna(
    dna,
    chrom,
    strand,
    segments,
    automaton,
    peptides,
    plans,
    table,
    il_equivalent,
    tolerance,
    required_junctions=0,
    support=0,
    motifs="",
    source="genome",
):
    boundaries, total = [], 0
    for a, b in segments[:-1]:
        total += b - a
        boundaries.append(total)
    for frame in range(3):
        protein = translate(dna[frame:], table)
        searchable = canonical(protein, il_equivalent)
        seen = set()
        for end, (size, pids) in automaton.iter(searchable):
            anchor_start = end - size + 1
            for pid in pids:
                for start, stop, fills, difference in placements(
                    protein,
                    searchable,
                    anchor_start,
                    peptides[pid],
                    plans[pid],
                    tolerance,
                    il_equivalent,
                ):
                    if (pid, start, stop) in seen:
                        continue
                    seen.add((pid, start, stop))
                    nt_start, nt_end = frame + 3 * start, frame + 3 * stop
                    if required_junctions and not all(
                        max(0, nt_start - 6) < b < nt_end + 3 for b in boundaries
                    ):
                        continue
                    yield (
                        pid,
                        chrom,
                        strand,
                        project(nt_start, nt_end, segments, strand),
                        protein[start:stop],
                        source,
                        support,
                        motifs,
                        fills,
                        difference,
                        protein[max(0, start - 2) : start],
                        protein[stop : stop + 1],
                    )


def init_worker(
    genome, index, automaton, peptides, plans, table, il_equivalent, tolerance
):
    global _WORKER
    _WORKER = (
        pysam.FastaFile(genome, filepath_index=index),
        automaton,
        peptides,
        plans,
        table,
        il_equivalent,
        tolerance,
    )


def search_chunk(task):
    fasta, automaton, peptides, plans, table, il_equivalent, tolerance = _WORKER
    chrom, start, core_end, fetch_end = task
    fetch_start = max(0, start - 6)
    forward = fasta.fetch(chrom, fetch_start, fetch_end).upper()
    hits = []
    for strand, dna in (("+", forward), ("-", reverse_complement(forward))):
        for hit in search_dna(
            dna,
            chrom,
            strand,
            ((fetch_start, fetch_end),),
            automaton,
            peptides,
            plans,
            table,
            il_equivalent,
            tolerance,
        ):
            if start <= hit[3][0][0] < core_end:
                hits.append(hit)
    return hits


def search_path(
    fasta, path, automaton, peptides, plans, table, il_equivalent, tolerance
):
    path = extend_path(path, {path[0]: fasta.get_reference_length(path[0])})
    chrom, strand, segments, support, motifs, source = path
    if any(a >= b for a, b in segments):
        return
    dna = "".join(
        (
            fasta.fetch(chrom, a, b)
            if strand == "+"
            else reverse_complement(fasta.fetch(chrom, a, b))
        )
        for a, b in segments
    ).upper()
    yield from search_dna(
        dna,
        chrom,
        strand,
        segments,
        automaton,
        peptides,
        plans,
        table,
        il_equivalent,
        tolerance,
        len(segments) - 1,
        support,
        motifs,
        source,
    )


# ---------------------------------------------------------------- orchestration


def describe_positions(uncertain):
    runs, out = sorted(uncertain), []
    for p in runs:
        if out and p == out[-1][1] + 1:
            out[-1][1] = p
        else:
            out.append([p, p])
    return ",".join(f"{a + 1}" if a == b else f"{a + 1}-{b + 1}" for a, b in out)


def _bounded(executor, tasks, workers):
    tasks, pending = iter(tasks), deque()
    for _ in range(workers * 2):
        task = next(tasks, None)
        if task is not None:
            pending.append(executor.submit(search_chunk, task))
    while pending:
        yield pending.popleft().result()
        task = next(tasks, None)
        if task is not None:
            pending.append(executor.submit(search_chunk, task))


def run_uncertain(
    genome,
    index,
    lengths,
    peptides,
    uncertainty,
    directory,
    exact_mapped_ids=(),
    junctions=(),
    threads=1,
    chunk_size=2000000,
    table=1,
    il_equivalent=True,
    tolerance=0.02,
    min_confident=8,
    min_anchor=5,
    max_junctions=3,
    max_paths=1000,
    sensitive=False,
    verify=True,
    longest_span=None,
):
    started = time.monotonic()
    directory = Path(directory) / "uncertain"
    directory.mkdir(parents=True, exist_ok=True)
    exact_mapped_ids = set(exact_mapped_ids)
    status, plans = {}, {}
    for pid, peptide in enumerate(peptides):
        uncertain = uncertainty.get(peptide, frozenset())
        if not uncertain:
            status[pid] = "no_uncertain_residues"
        elif pid in exact_mapped_ids and not sensitive:
            status[pid] = "not_searched_exact_match"
        else:
            plan_, reason = plan(
                peptide, uncertain, tolerance, min_confident, min_anchor
            )
            if plan_ is None:
                status[pid] = reason
            else:
                plans[pid] = plan_
    LOG.info("Uncertain-residue matching: %s target peptides", len(plans))
    hits = {}

    def add(batch):
        for (
            pid,
            chrom,
            strand,
            blocks,
            matched,
            source,
            support,
            motifs,
            fills,
            diff,
            up,
            down,
        ) in batch:
            key = (pid, chrom, strand, blocks)
            if key in hits:
                old = hits[key]
                if source not in old["evidence"].split(","):
                    old["evidence"] += "," + source
                old["support"] = max(old["support"], support)
            else:
                hits[key] = dict(
                    matched=matched,
                    evidence=source,
                    support=support,
                    motifs=motifs,
                    fills=fills,
                    difference=diff,
                    upstream=up,
                    downstream=down,
                )

    timings = {}
    if plans:
        automaton = make_automaton(peptides, plans, il_equivalent)
        max_span = max(p["span"] for p in plans.values())
        start = time.monotonic()
        tasks = chunk_tasks(lengths, chunk_size, max_span + 1)
        args = (
            genome,
            index,
            automaton,
            peptides,
            plans,
            table,
            il_equivalent,
            tolerance,
        )
        if threads == 1:
            init_worker(*args)
            try:
                for batch in map(search_chunk, tasks):
                    add(batch)
            finally:
                global _WORKER
                _WORKER[0].close()
                _WORKER = None
        else:
            with ProcessPoolExecutor(
                threads,
                initializer=init_worker,
                initargs=args,
                mp_context=multiprocessing.get_context(),
            ) as executor:
                for batch in _bounded(executor, tasks, threads):
                    add(batch)
        timings["contiguous_seconds"] = round(time.monotonic() - start, 3)
        if junctions:
            from .junctions import splice_paths

            start = time.monotonic()
            path_stats = Counter()
            with pysam.FastaFile(genome, filepath_index=index) as fasta:
                for path in splice_paths(
                    junctions,
                    lengths,
                    3 * ((longest_span or max_span) + 1) + 6,
                    max_junctions,
                    max_paths,
                    path_stats,
                ):
                    add(
                        search_path(
                            fasta,
                            path,
                            automaton,
                            peptides,
                            plans,
                            table,
                            il_equivalent,
                            tolerance,
                        )
                    )
            timings["supported_splice_seconds"] = round(time.monotonic() - start, 3)
    start = time.monotonic()
    results = _write(
        directory,
        genome,
        index,
        peptides,
        uncertainty,
        hits,
        status,
        plans,
        table,
        il_equivalent,
        tolerance,
        verify,
    )
    timings["output_verification_seconds"] = round(time.monotonic() - start, 3)
    summary = {
        "results": results,
        "timings": timings,
        "elapsed_seconds": round(time.monotonic() - started, 3),
        "sensitive": sensitive,
        "scope": ("all queries" if sensitive else "exact-unmapped queries only")
        + " with uncertain residues; all six frames plus bounded supplied splice paths",
        "rule": "confident runs match exactly (I/L equivalent); each uncertain run is replaced by translated "
        "residues of equal summed monoisotopic residue mass; the longest confident run is the anchor",
        "mass_tolerance_da": tolerance,
        "min_confident_residues": min_confident,
        "min_anchor_residues": min_anchor,
    }
    LOG.info(
        "Uncertain-residue matching finished: %s/%s target peptides placed, %.1f s",
        results["mapped_peptides"],
        len(plans),
        summary["elapsed_seconds"],
    )
    return summary


def _write(
    directory,
    genome,
    index,
    peptides,
    uncertainty,
    hits,
    status,
    plans,
    table,
    il_equivalent,
    tolerance,
    verify,
):
    ordered = sorted(
        hits.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2], kv[0][3])
    )
    counts, _ = region_counts(
        (pid, chrom, strand, json.dumps(blocks, separators=(",", ":")), True)
        for (pid, chrom, strand, blocks), _ in ordered
    )
    raw = Counter(key[0] for key in hits)
    stats = Counter(mapping_loci=0, contiguous_loci=0, spliced_loci=0)
    with ExitStack() as stack:
        fasta = stack.enter_context(pysam.FastaFile(genome, filepath_index=index))
        bed = stack.enter_context((directory / "all_mappings.bed").open("w"))
        writer = csv.DictWriter(
            stack.enter_context((directory / "mappings.tsv").open("w")),
            fieldnames=FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for (pid, chrom, strand, blocks), hit in sorted(
            hits.items(),
            key=lambda kv: (kv[0][1], kv[0][3][0][0], kv[0][2], kv[0][0], kv[0][3]),
        ):
            peptide = peptides[pid]
            uncertain = uncertainty[peptide]
            if verify:
                observed = translate(join_blocks(fasta, chrom, strand, blocks), table)
                check = align(peptide, uncertain, observed, tolerance, il_equivalent)
                if observed != hit["matched"] or check is None:
                    raise RuntimeError(
                        f"verification failed for {peptide} at {chrom}:{list(blocks)}:{strand}"
                    )
            left, right = blocks[0][0], blocks[-1][1]
            kind = "spliced" if len(blocks) > 1 else "contiguous"
            bed.write(
                "\t".join(
                    map(
                        str,
                        [
                            chrom,
                            left,
                            right,
                            peptide,
                            1000 if counts[pid] == 1 else 0,
                            strand,
                            left,
                            right,
                            "120,60,170",
                            len(blocks),
                            ",".join(str(b - a) for a, b in blocks),
                            ",".join(str(a - left) for a, b in blocks),
                        ],
                    )
                )
                + "\n"
            )
            writer.writerow(
                dict(
                    peptide=peptide,
                    chrom=chrom,
                    start=left,
                    end=right,
                    strand=strand,
                    blocks=json.dumps([list(b) for b in blocks], separators=(",", ":")),
                    matched_sequence=hit["matched"],
                    match_type="uncertain_residues",
                    mapping_type=kind,
                    evidence=hit["evidence"],
                    junction_support_reads=hit["support"],
                    splice_motifs=hit["motifs"],
                    uncertain_positions=describe_positions(uncertain),
                    query_uncertain=";".join(
                        t for k, t, _ in plans[pid]["segments"] if k == "U"
                    ),
                    genome_fill=";".join(hit["fills"]),
                    max_mass_difference_da=f"{hit['difference']:.5f}",
                    mass_tolerance_da=tolerance,
                    loci_for_peptide=counts[pid],
                    placements_for_peptide=raw[pid],
                    upstream_aa=hit["upstream"],
                    downstream_aa=hit["downstream"],
                )
            )
            stats.update(["mapping_loci", kind + "_loci"])
    with (directory / "peptides.tsv").open("w") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(
            [
                "peptide",
                "length",
                "uncertain_positions",
                "confident_residues",
                "status",
                "loci",
            ]
        )
        for pid, peptide in enumerate(peptides):
            uncertain = uncertainty.get(peptide, frozenset())
            if pid in plans:
                state = (
                    "unmapped"
                    if not counts.get(pid)
                    else "unique" if counts[pid] == 1 else "multiple"
                )
            else:
                state = status[pid]
            out.writerow(
                [
                    peptide,
                    len(peptide),
                    describe_positions(uncertain),
                    len(peptide) - len(uncertain),
                    state,
                    counts.get(pid, 0),
                ]
            )
    reasons = Counter(status.values())
    stats.update(
        target_peptides=len(plans),
        mapped_peptides=len(counts),
        uniquely_mapped_peptides=sum(n == 1 for n in counts.values()),
        multiply_mapped_peptides=sum(n > 1 for n in counts.values()),
        unmapped_target_peptides=len(plans) - len(counts),
        mapping_regions=sum(counts.values()),
        peptides_without_uncertain_residues=reasons["no_uncertain_residues"],
        too_uncertain_peptides=reasons["too_uncertain"],
        exact_mapped_peptides_not_searched=reasons["not_searched_exact_match"],
    )
    return dict(stats)
