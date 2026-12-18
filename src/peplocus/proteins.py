"""Exact peptide-to-protein mapping against a protein FASTA (--proteins).

Every peptide is searched against every protein with one Aho-Corasick pass,
using the same I/L policy as genome mapping. Results are exhaustive: all
proteins and all positions are reported, and each placement is checked again
against the protein sequence before it is written.
"""

from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import csv
import gzip
import logging
import multiprocessing
from pathlib import Path
import time

from .search import make_automaton
from .sequence import canonical

LOG = logging.getLogger("peplocus")

MAPPING_FIELDS = [
    "peptide",
    "protein",
    "start",
    "end",
    "matched_sequence",
    "upstream_aa",
    "downstream_aa",
    "n_terminal_context",
    "c_terminal_context",
    "enzyme_compatible",
]
PEPTIDE_FIELDS = [
    "peptide",
    "mapped",
    "proteins",
    "placements",
    "enzyme_compatible_placements",
    "protein_ids",
]
_WORKER = None


def read_proteins(path):
    """Return (identifier, sequence) pairs; the identifier is the first header word."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    proteins = []
    name = None
    sequence = []
    with opener(path, "rt") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    proteins.append((name, "".join(sequence).upper()))
                words = line[1:].split()
                if not words:
                    raise ValueError(f"protein FASTA line {number}: empty header")
                name, sequence = words[0], []
            elif name is None:
                raise ValueError("protein input is not FASTA (no header before sequence)")
            else:
                sequence.append(line)
    if name is not None:
        proteins.append((name, "".join(sequence).upper()))
    if not proteins:
        raise ValueError("protein FASTA contains no entries")
    return proteins


def cleavage(protein, start, end, enzyme="trypsin"):
    """Cleavage context of protein[start:end]; protein termini count as boundaries."""
    allowed_after_cut = (lambda aa: True) if enzyme == "trypsin/p" else (lambda aa: aa != "P")
    if start == 0:
        n = "protein_n_terminus"
    elif start == 1 and protein[0] == "M":
        n = "initiator_methionine_removed"
    elif protein[start - 1] in "KR" and allowed_after_cut(protein[start]):
        n = "tryptic"
    else:
        n = "nontryptic"
    if end == len(protein) or protein[end] == "*":
        c = "protein_c_terminus"
    elif protein[end - 1] in "KR" and allowed_after_cut(protein[end]):
        c = "tryptic"
    else:
        c = "nontryptic"
    compatible = enzyme == "none" or "nontryptic" not in (n, c)
    return n, c, compatible


def _init(automaton, peptides, enzyme):
    global _WORKER
    _WORKER = (automaton, peptides, enzyme)


def _search(batch):
    """Search one batch of (protein index, sequence); return placement tuples."""
    automaton, peptides, enzyme = _WORKER
    hits = []
    for index, protein in batch:
        searchable = canonical(protein)
        for end, (size, pids) in automaton.iter(searchable):
            start = end - size + 1
            stop = end + 1
            matched = protein[start:stop]
            n, c, compatible = cleavage(protein, start, stop, enzyme)
            upstream = protein[start - 1] if start else "-"
            downstream = protein[stop] if stop < len(protein) else "-"
            for pid in pids:
                if canonical(peptides[pid]) != searchable[start:stop]:
                    raise RuntimeError(
                        f"verification failed for {peptides[pid]} in protein {index}"
                    )
                hits.append(
                    (pid, index, start, stop, matched, upstream, downstream, n, c, compatible)
                )
    return hits


def _batches(proteins, residues=1_000_000):
    batch, size = [], 0
    for index, (_, sequence) in enumerate(proteins):
        batch.append((index, sequence))
        size += len(sequence)
        if size >= residues:
            yield batch
            batch, size = [], 0
    if batch:
        yield batch


def _ordered(executor, tasks, workers):
    """Keep a bounded number of batches in flight; yield results in input order."""
    iterator = iter(tasks)
    pending = deque()
    for _ in range(workers * 2):
        task = next(iterator, None)
        if task is not None:
            pending.append(executor.submit(_search, task))
    while pending:
        yield pending.popleft().result()
        task = next(iterator, None)
        if task is not None:
            pending.append(executor.submit(_search, task))


def map_to_proteins(
    peptides,
    protein_fasta,
    out,
    threads=8,
    enzyme="trypsin",
    automaton=None,
    record_order=False,
):
    """Write proteins/mappings.tsv, peptides.tsv and unmapped.tsv under ``out``.

    ``record_order`` also writes entry_numbers.txt, the database position of the protein
    in each mappings.tsv row (identifiers may repeat); merging chunks needs it.
    """
    started = time.monotonic()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    proteins = read_proteins(protein_fasta)
    names = [name for name, _ in proteins]
    duplicates = len(names) - len(set(names))
    residues = sum(len(sequence) for _, sequence in proteins)
    LOG.info("Protein database: %s entries, %s residues", len(proteins), residues)
    read_seconds = time.monotonic() - started
    stage = time.monotonic()
    if automaton is None:
        automaton = make_automaton(peptides, True)
    automaton_seconds = time.monotonic() - stage
    stage = time.monotonic()
    found = {}
    compatible_count = {}
    with ExitStack() as stack:
        handle = stack.enter_context((out / "mappings.tsv").open("w", newline=""))
        numbers = (
            stack.enter_context((out / "entry_numbers.txt").open("w"))
            if record_order
            else None
        )
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(MAPPING_FIELDS)

        def consume(hits):
            for pid, index, start, stop, matched, up, down, n, c, ok in hits:
                writer.writerow(
                    (peptides[pid], names[index], start + 1, stop, matched, up, down, n, c, ok)
                )
                if numbers:
                    numbers.write(f"{index}\n")
                found.setdefault(pid, []).append(index)
                if ok:
                    compatible_count[pid] = compatible_count.get(pid, 0) + 1

        tasks = _batches(proteins)
        if threads == 1:
            _init(automaton, peptides, enzyme)
            try:
                for hits in map(_search, tasks):
                    consume(hits)
            finally:
                globals()["_WORKER"] = None
        else:
            with ProcessPoolExecutor(
                threads,
                initializer=_init,
                initargs=(automaton, peptides, enzyme),
                mp_context=multiprocessing.get_context(),
            ) as executor:
                for hits in _ordered(executor, tasks, threads):
                    consume(hits)
    search_seconds = time.monotonic() - stage
    stage = time.monotonic()
    single = 0
    with (out / "peptides.tsv").open("w", newline="") as handle, (
        out / "unmapped.tsv"
    ).open("w", newline="") as missing:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(PEPTIDE_FIELDS)
        missing.write("peptide\n")
        for pid, peptide in enumerate(peptides):
            indexes = found.get(pid)
            if not indexes:
                writer.writerow((peptide, "no", 0, 0, 0, ""))
                missing.write(peptide + "\n")
                continue
            distinct = sorted(set(indexes))
            single += len(distinct) == 1
            writer.writerow(
                (
                    peptide,
                    "yes",
                    len(distinct),
                    len(indexes),
                    compatible_count.get(pid, 0),
                    ";".join(names[i] for i in distinct),
                )
            )
    write_seconds = time.monotonic() - stage
    mapped = len(found)
    summary = {
        "database": str(Path(protein_fasta).resolve()),
        "protein_entries": len(proteins),
        "protein_residues": residues,
        "duplicate_protein_ids": duplicates,
        "peptides": len(peptides),
        "mapped_peptides": mapped,
        "unmapped_peptides": len(peptides) - mapped,
        "single_protein_peptides": single,
        "multi_protein_peptides": mapped - single,
        "enzyme_compatible_peptides": len(compatible_count),
        "placements": sum(len(v) for v in found.values()),
        "placements_verified": True,
        "policy": "exact substring of the protein sequence; I and L equivalent; all proteins and positions reported",
        "timings": {
            "read_proteins_seconds": round(read_seconds, 3),
            "automaton_seconds": round(automaton_seconds, 3),
            "search_seconds": round(search_seconds, 3),
            "write_seconds": round(write_seconds, 3),
        },
        "elapsed_seconds": round(time.monotonic() - started, 3),
    }
    LOG.info(
        "Protein mapping: %s/%s peptides in %s placements (%.1f s)",
        mapped,
        len(peptides),
        summary["placements"],
        summary["elapsed_seconds"],
    )
    return summary
