"""Map a peptide list in chunks, and merge the chunks into one result.

Peptides are searched independently of each other, so a list can be split to limit
peak memory (--max-memory) or to use several machines (--chunk I/N, then
``peplocus merge``). Chunk I holds every Nth peptide, starting with the Ith, so all
chunks have a similar composition and the original order can be restored.
"""

from dataclasses import dataclass
import argparse
import csv
import hashlib
import heapq
from itertools import zip_longest
import json
import logging
import math
import multiprocessing
from pathlib import Path
import pickle
import tempfile
import time
from typing import Optional

import pysam

from .io import prepare_reference, read_peptides

LOG = logging.getLogger("peplocus")

# Parameters that may differ between chunks without changing any placement.
RUN_SPECIFIC = {
    "out",
    "chunk",
    "max_memory",
    "threads",
    "chunk_size",
    "novel_cache_mb",
    "help_advanced",
    # Paths: machines may hold copies in different places. The content is compared
    # through the peptide digest, assembly, protein and junction checks instead.
    "genome",
    "proteins",
    "peptides",
    "gtf",
    "bam",
    "junctions",
}


@dataclass
class Loaded:
    """Peptides to map; for a chunk also the limits of the complete list."""

    peptides: list
    stats: dict
    uncertainty: Optional[dict] = None
    longest: Optional[int] = None
    longest_span: Optional[int] = None
    chunk: Optional[dict] = None


# ---------------------------------------------------------------- splitting


def load_peptides(args):
    """Read the peptide input; with --chunk I/N keep only that part."""
    loaded = _read(args)
    chunk = getattr(args, "chunk", None)
    if chunk is None:
        return loaded
    index, total = chunk
    part = next(split(loaded, total, args, only=index))
    LOG.info("Chunk %s/%s: %s peptides", index, total, len(part.peptides))
    return part


def _read(args):
    peptides, stats = read_peptides(
        args.peptides, args.peptide_column, args.min_length
    )
    LOG.info(
        "Loaded %s unique peptides (%s records)", len(peptides), stats["input_records"]
    )
    uncertainty = None
    if getattr(args, "residue_scores", None) or getattr(
        args, "uncertain_positions", None
    ):
        from .uncertain import read_uncertainty

        uncertainty = read_uncertainty(
            args.peptides,
            args.peptide_column,
            args.residue_scores,
            args.uncertain_positions,
            args.min_residue_score,
        )
        stats["peptides_with_uncertain_residues"] = sum(
            bool(uncertainty.get(p)) for p in peptides
        )
        LOG.info(
            "Residue confidence: %s peptides have uncertain residues",
            stats["peptides_with_uncertain_residues"],
        )
    return Loaded(peptides, stats, uncertainty)


def split(loaded, total, args, only=None):
    """Yield the chunks 1..total of a complete list, or just chunk ``only``."""
    peptides, uncertainty = loaded.peptides, loaded.uncertainty
    if total > len(peptides):
        raise ValueError(
            f"cannot split {len(peptides)} peptides into {total} chunks; use at most {len(peptides)}"
        )
    digest = hashlib.sha256()
    for peptide in peptides:
        digest.update(peptide.encode() + b"\n")
    longest = max(map(len, peptides))
    span = None
    if uncertainty is not None:
        from .uncertain import plan

        plans = (
            plan(
                peptide,
                uncertainty.get(peptide, frozenset()),
                args.uncertain_mass_tolerance,
                args.min_confident_residues,
                args.min_anchor_residues,
            )[0]
            for peptide in peptides
        )
        span = max((p["span"] for p in plans if p), default=None)
    for index in range(1, total + 1) if only is None else (only,):
        part = peptides[index - 1 :: total]
        stats = dict(loaded.stats, unique_peptides=len(part))
        masks = None
        if uncertainty is not None:
            masks = {p: uncertainty[p] for p in part if p in uncertainty}
            stats["peptides_with_uncertain_residues"] = sum(map(bool, masks.values()))
        yield Loaded(
            part,
            stats,
            masks,
            longest,
            span,
            {
                "index": index,
                "of": total,
                "complete_unique_peptides": len(peptides),
                "complete_list_sha256": digest.hexdigest(),
            },
        )


# ---------------------------------------------------------------- memory


def memory_model(args, bases):
    """Cautious peak memory in GB: (fixed part, GB per million peptides).

    Upper bounds over PepLocus runs on nine crop genomes (0.3-4.2 Gb) and five
    bacterial genomes with FragPipe and Casanovo lists (Linux, 1-16 workers).
    Most memory belongs to the approximate search. How many peptides need it is
    unknown before the exact search, so the model assumes all of them.
    """
    workers = args.threads
    fixed = 0.5 + 0.03 * workers + 0.1 * bases / 1e9
    exact_only = not args.genome or getattr(args, "exact_only", False)
    shared, per_worker = (1.5, 0.25) if exact_only else (5.0, 2.0)
    if getattr(args, "uncertain_positions", None) or getattr(
        args, "residue_scores", None
    ):
        shared, per_worker = shared + 3.0, per_worker + 0.5
    if multiprocessing.get_start_method() != "fork" and workers > 1:
        # Workers then hold full copies of the search index instead of sharing it.
        per_worker += shared
    return fixed, shared + per_worker * workers


def chunks_needed(count, limit, fixed, per_million):
    """Smallest number of chunks whose estimate stays below ``limit`` GB."""
    smallest = min(count, 1000)
    if fixed + per_million * smallest / 1e6 > limit:
        raise ValueError(
            f"--max-memory is too low: this assembly and --threads need at least "
            f"{math.ceil(10 * (fixed + per_million * smallest / 1e6)) / 10:g} GB; "
            "fewer threads need less memory"
        )
    return math.ceil(count / ((limit - fixed) / per_million * 1e6))


# ---------------------------------------------------------------- running


def _child(connection, function, arguments, verbose):
    if verbose:  # no effect when the logging setup was inherited
        logging.basicConfig(
            level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
        )
    try:
        result = (True, function(*arguments))
    except Exception as error:
        result = (False, error)
    try:
        connection.send(result)
    except Exception:  # an exception that cannot be pickled
        connection.send((False, RuntimeError(repr(result[1]))))
    connection.close()


def in_child(function, *arguments):
    """Run in a fresh process, so that all its memory is returned afterwards."""
    receiver, sender = multiprocessing.Pipe(duplex=False)
    process = multiprocessing.Process(
        target=_child,
        args=(sender, function, arguments, bool(logging.getLogger().handlers)),
    )
    process.start()
    sender.close()
    try:
        success, result = receiver.recv()
    except EOFError:
        process.join()
        raise ChildProcessError(
            f"a chunk stopped unexpectedly (exit code {process.exitcode}); "
            "it may have run out of memory"
        ) from None
    finally:
        receiver.close()
        if process.is_alive():
            process.join(10)
        if process.is_alive():
            process.terminate()
        process.join()
    if not success:
        raise result
    return result


def _prepare(args, work, cache):
    """Choose the number of chunks; store them and the shared splice evidence."""
    from .annotation import read_annotation
    from .junctions import extract_bam

    loaded = _read(args)
    bases = 0
    if args.genome:
        genome, index, lengths = prepare_reference(args.genome, cache)
        bases = sum(lengths.values())
    fixed, per_million = memory_model(args, bases)
    count = len(loaded.peptides)
    total = chunks_needed(count, args.max_memory, fixed, per_million)
    LOG.info(
        "Estimated peak memory: at most %.1f GB for %s peptides in one run; limit %.1f GB",
        fixed + per_million * count / 1e6,
        count,
        args.max_memory,
    )
    if total == 1:
        return 1
    for part in split(loaded, total, args):
        with (work / f"{part.chunk['index']}.pickle").open("wb") as handle:
            pickle.dump(part, handle, pickle.HIGHEST_PROTOCOL)
    LOG.info(
        "Split into %s chunks of up to %s peptides (about %.1f GB each)",
        total,
        math.ceil(count / total),
        fixed + per_million * math.ceil(count / total) / 1e6,
    )
    evidence = {}
    if args.genome and (args.gtf or args.bam):
        with pysam.FastaFile(genome, filepath_index=index) as fasta:
            if args.gtf:
                evidence["annotation"] = read_annotation(args.gtf, fasta, lengths)
            if args.bam:
                LOG.info("Extracting splice junctions from BAM once for all chunks")
                evidence["bam"] = extract_bam(
                    args.bam,
                    fasta,
                    lengths,
                    args.min_mapq,
                    args.min_read_anchor,
                    args.min_junction_support,
                    args.min_intron,
                    args.max_intron,
                )
    with (work / "evidence.pickle").open("wb") as handle:
        pickle.dump(evidence, handle, pickle.HIGHEST_PROTOCOL)
    return total


def _map_chunk(args, work, index, cache):
    from .pipeline import _map_peptides

    with (work / f"{index}.pickle").open("rb") as handle:
        loaded = pickle.load(handle)
    with (work / "evidence.pickle").open("rb") as handle:
        evidence = pickle.load(handle)
    _map_peptides(args, loaded, evidence, cache)


def map_within_memory(args):
    """--max-memory: run as many chunks as needed one after another, then merge."""
    from .pipeline import _map_peptides, publish, require_empty_output

    started = time.monotonic()
    out = Path(args.out).resolve()
    require_empty_output(out)
    cache = out / ".cache"
    with tempfile.TemporaryDirectory(prefix=".work-", dir=out) as work:
        work = Path(work)
        total = in_child(_prepare, args, work, cache)
        if total > 1:
            parts = []
            for index in range(1, total + 1):
                LOG.info("Chunk %s/%s", index, total)
                parts.append(work / f"part_{index}")
                options = argparse.Namespace(
                    **dict(vars(args), out=str(parts[-1]), chunk=(index, total))
                )
                in_child(_map_chunk, options, work, index, cache)
                (work / f"{index}.pickle").unlink()
            merged = work / "merged"
            merged.mkdir()
            summary = _merge(parts, merged)
            summary["parameters"].update(out=args.out, chunk=None)
            summary["elapsed_seconds"] = round(time.monotonic() - started, 3)
            _finish(summary, merged)
            publish(merged, out)
            return summary
    return _map_peptides(args)


# ---------------------------------------------------------------- merging


def merge_results(parts, out):
    """Combine the output directories of all chunks of one list into ``out``."""
    from .pipeline import locked_output, publish, require_empty_output

    parts = [Path(part).resolve() for part in parts]
    with locked_output(out) as directory:
        require_empty_output(directory)
        with tempfile.TemporaryDirectory(prefix=".work-", dir=directory) as work:
            work = Path(work)
            summary = _merge(parts, work)
            summary["parameters"].update(out=str(out), chunk=None)
            _finish(summary, work)
            publish(work, directory)
    return summary


def _finish(summary, work):
    (work / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    results = summary["results"]
    LOG.info(
        "Merged %s chunks: %s/%s peptides have exact locations",
        len(summary["chunks"]),
        results["mapped_peptides"],
        summary["peptides"]["unique_peptides"],
    )


def _merge(parts, out):
    parts, summaries = _check(parts)
    _allow_open_files(8 * len(parts) + 64)
    summary = _merge_summaries(summaries)
    first = parts[0]
    if (first / "junctions.tsv").exists():
        (out / "junctions.tsv").write_bytes((first / "junctions.tsv").read_bytes())
    if (first / "peptides.tsv").exists():
        order = _merge_peptides(
            parts, out, "peptides.tsv", ("loci", "rescue_loci"), "unmapped.tsv"
        )
        _merge_mappings(parts, out, order)
        _merge_mappings(
            [part / "rescue" for part in parts if (part / "rescue").exists()],
            out / "rescue",
            order,
        )
    if (first / "uncertain").exists():
        folders = [part / "uncertain" for part in parts]
        (out / "uncertain").mkdir()
        order = _merge_peptides(folders, out / "uncertain", "peptides.tsv", ("loci",))
        _merge_mappings(folders, out / "uncertain", order)
    if (first / "proteins").exists():
        folders = [part / "proteins" for part in parts]
        (out / "proteins").mkdir()
        order = _merge_peptides(
            folders, out / "proteins", "peptides.tsv", ("placements",)
        )
        _merge_protein_mappings(folders, out / "proteins", order)
        with (out / "proteins/unmapped.tsv").open("w") as handle:
            handle.write("peptide\n")
            with (out / "proteins/peptides.tsv").open(newline="") as table:
                for row in csv.DictReader(table, delimiter="\t"):
                    if row["mapped"] == "no":
                        handle.write(row["peptide"] + "\n")
    return summary


def _check(parts):
    """Return parts and summaries in chunk order; refuse incomplete or mixed sets."""
    found = {}
    for part in parts:
        path = Path(part) / "summary.json"
        if not path.is_file():
            raise ValueError(f"not a finished PepLocus result (no summary.json): {part}")
        summary = json.loads(path.read_text())
        chunk = summary.get("chunk")
        if not chunk:
            raise ValueError(f"not a chunk of a split run (--chunk I/N): {part}")
        if chunk["index"] in found:
            raise ValueError(
                f"chunk {chunk['index']} is given twice: {found[chunk['index']][0]} and {part}"
            )
        found[chunk["index"]] = (Path(part), summary)
    parts, summaries = zip(*(found[index] for index in sorted(found)))
    first = summaries[0]
    total = first["chunk"]["of"]

    def settings(summary):
        return {
            k: v for k, v in summary["parameters"].items() if k not in RUN_SPECIFIC
        }

    def evidence(summary):
        stages = summary["stages"]
        proteins = stages.get("proteins", {})
        return (
            summary.get("assembly"),
            stages.get("annotation"),
            stages.get("bam"),
            proteins.get("protein_entries"),
            proteins.get("protein_residues"),
        )

    for part, summary in zip(parts, summaries):
        chunk = summary["chunk"]
        if any(
            chunk[key] != first["chunk"][key]
            for key in ("of", "complete_unique_peptides", "complete_list_sha256")
        ):
            raise ValueError(
                f"chunks come from different peptide lists or splits: {parts[0]} and {part}"
            )
        if summary["peplocus_version"] != first["peplocus_version"]:
            raise ValueError(
                f"chunks come from different PepLocus versions: {parts[0]} and {part}"
            )
        a, b = settings(first), settings(summary)
        different = sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k))
        if different:
            raise ValueError(
                f"chunks used different settings ({', '.join(different)}): {parts[0]} and {part}"
            )
        if evidence(summary) != evidence(first) or _digest(
            part / "junctions.tsv"
        ) != _digest(parts[0] / "junctions.tsv"):
            raise ValueError(
                f"chunks used different assemblies, proteins or splice evidence: {parts[0]} and {part}"
            )
    missing = sorted(set(range(1, total + 1)) - set(found))
    if missing:
        shown = ", ".join(map(str, missing[:10])) + (", ..." if missing[10:] else "")
        raise ValueError(f"missing {len(missing)} of {total} chunks: {shown}")
    return list(parts), list(summaries)


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else None


def _allow_open_files(count):
    try:
        import resource

        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        if soft != resource.RLIM_INFINITY and soft < count:
            if hard != resource.RLIM_INFINITY:
                count = min(count, hard)
            resource.setrlimit(resource.RLIMIT_NOFILE, (count, hard))
    except (ImportError, ValueError, OSError):
        pass  # opening the files reports a clear error if the limit is too low


def _add(values):
    """Sum counts over chunks, recursively; other values must not depend on the chunk."""
    values = [value for value in values if value is not None]
    if isinstance(values[0], dict):
        keys = dict.fromkeys(key for value in values for key in value)
        return {key: _combine(key, [v[key] for v in values if key in v]) for key in keys}
    if type(values[0]) in (int, float):
        total = sum(values)
        return round(total, 3) if isinstance(total, float) else total
    return values[0]


# Every chunk walks the same splice paths and reads the same databases.
SAME_IN_ALL = {
    "annotation",
    "bam",
    "splice_paths",
    "splice_paths_searched",
    "splice_path_roots_capped",
    "swap_automaton_bytes",
    "minimum_length",
    "genetic_code",
    "mass_tolerance_da",
    "min_confident_residues",
    "min_anchor_residues",
    "protein_entries",
    "protein_residues",
    "duplicate_protein_ids",
}


def _combine(key, values):
    if key in SAME_IN_ALL:
        return max(values) if type(values[0]) is int else values[0]
    return _add(values)


def _merge_summaries(summaries):
    first = summaries[0]
    merged = {key: value for key, value in first.items() if key != "chunk"}
    for key in ("stages", "results", "tryptic_results", "timings", "elapsed_seconds"):
        if key in first:
            merged[key] = _add([summary[key] for summary in summaries])
    merged["finished_utc"] = max(summary["finished_utc"] for summary in summaries)
    merged["peptides"] = dict(first["peptides"])
    for key in ("unique_peptides", "peptides_with_uncertain_residues"):
        if key in first["peptides"]:
            merged["peptides"][key] = sum(s["peptides"][key] for s in summaries)
    merged["chunks"] = [
        {
            "index": summary["chunk"]["index"],
            "peptides": summary["peptides"]["unique_peptides"],
            "elapsed_seconds": summary["elapsed_seconds"],
        }
        for summary in summaries
    ]
    return merged


def _fields(line):
    """Fields of one line of a PepLocus table."""
    if '"' in line:
        return next(csv.reader([line], delimiter="\t"))
    return line.rstrip("\n").split("\t")


def _merge_peptides(folders, out, name, counts, unmapped=None):
    """Interleave the per-peptide tables; return list positions of placed peptides."""
    order = {}
    handles = [(folder / name).open(newline="") for folder in folders]
    absent = (out / unmapped).open("w", newline="") if unmapped else None
    try:
        with (out / name).open("w", newline="") as target:
            headers = [handle.readline() for handle in handles]
            target.write(headers[0])
            if absent:
                absent.write(headers[0])
            columns = [_fields(headers[0]).index(column) for column in counts]
            position = 0
            ended = False
            for lines in zip_longest(*handles):
                for line in lines:
                    if line is None:
                        ended = True
                        continue
                    if ended:
                        raise ValueError(f"{name} tables do not fit together")
                    target.write(line)
                    fields = _fields(line)
                    if any(fields[column] != "0" for column in columns):
                        order[fields[0]] = position
                    if absent and fields[columns[0]] == "0":
                        absent.write(line)
                    position += 1
    finally:
        for handle in handles:
            handle.close()
        if absent:
            absent.close()
    return order


BEDS = ("all_mappings.bed", "tryptic_mappings.bed", "mappings.igv_display.bed")


def _placements(folder, order):
    """Yield (sort key, table line, BED lines) in the order a single run would use."""
    with (folder / "mappings.tsv").open(newline="") as table:
        beds = [
            (folder / name).open(newline="") if (folder / name).exists() else None
            for name in BEDS
        ]
        try:
            header = _fields(table.readline())
            peptide, chrom, start, strand, blocks = (
                header.index(name)
                for name in ("peptide", "chrom", "start", "strand", "blocks")
            )
            tryptic = header.index("query_tryptic") if "query_tryptic" in header else None
            numeric = "uncertain_positions" in header
            if beds[2]:
                beds[2].readline()  # track line
            for line in table:
                row = _fields(line)
                key = (
                    row[chrom],
                    int(row[start]),
                    row[strand],
                    order[row[peptide]],
                    json.loads(row[blocks]) if numeric else row[blocks],
                )
                wanted = (True, tryptic is not None and row[tryptic] == "True", True)
                lines = [
                    bed.readline() if bed and use else None
                    for bed, use in zip(beds, wanted)
                ]
                if "" in lines:
                    raise ValueError(f"BED and table disagree in {folder}")
                yield key, line, lines
            if any(bed and bed.readline() for bed in beds):
                raise ValueError(f"BED and table disagree in {folder}")
        finally:
            for bed in beds:
                if bed:
                    bed.close()


def _first_line(path):
    with path.open(newline="") as handle:
        return handle.readline()


def _merge_mappings(folders, out, order):
    if not folders:
        return
    out.mkdir(exist_ok=True)
    present = [name for name in BEDS if (folders[0] / name).exists()]
    targets = [
        (out / name).open("w", newline="") if name in present else None for name in BEDS
    ]
    try:
        with (out / "mappings.tsv").open("w", newline="") as table:
            table.write(_first_line(folders[0] / "mappings.tsv"))
            if targets[2]:
                targets[2].write(_first_line(folders[0] / BEDS[2]))
            for _, line, beds in heapq.merge(
                *(_placements(folder, order) for folder in folders),
                key=lambda item: item[0],
            ):
                table.write(line)
                for target, bed in zip(targets, beds):
                    if bed is not None:
                        target.write(bed)
    finally:
        for target in targets:
            if target:
                target.close()


def _protein_placements(folder, order):
    """Like _placements, for proteins/mappings.tsv (database order)."""
    with (folder / "mappings.tsv").open(newline="") as table, (
        folder / "entry_numbers.txt"
    ).open() as numbers:
        table.readline()
        for line, number in zip_longest(table, numbers):
            if line is None or number is None:
                raise ValueError(f"entry_numbers.txt and table disagree in {folder}")
            row = _fields(line)
            yield (int(number), int(row[3]), int(row[2]), order[row[0]]), line


def _merge_protein_mappings(folders, out, order):
    with (out / "mappings.tsv").open("w", newline="") as table:
        table.write(_first_line(folders[0] / "mappings.tsv"))
        for _, line in heapq.merge(
            *(_protein_placements(folder, order) for folder in folders),
            key=lambda item: item[0],
        ):
            table.write(line)
