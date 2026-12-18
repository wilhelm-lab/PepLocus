"""Reusable orchestration for post-exact approximate rescue and benchmarks."""

from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
import logging
import multiprocessing
from pathlib import Path
import time

import pysam

from .junctions import splice_paths
from .rescue import init_rescue_worker, make_rescue_automaton, rescue_chunk, rescue_path
from .rescue_output import RescueStore
from .search import chunk_tasks

LOG = logging.getLogger("peplocus")


def _bounded(executor, tasks, workers):
    tasks = iter(tasks)
    pending = deque()
    for _ in range(workers * 2):
        task = next(tasks, None)
        if task is not None:
            pending.append(executor.submit(rescue_chunk, task))
    while pending:
        yield pending.popleft().result()
        task = next(tasks, None)
        if task is not None:
            pending.append(executor.submit(rescue_chunk, task))


def run_rescue(
    genome,
    index,
    lengths,
    peptides,
    unmapped_ids,
    directory,
    junctions=(),
    min_length=9,
    threads=1,
    chunk_size=2000000,
    table=1,
    il_equivalent=True,
    max_junctions=3,
    max_paths=1000,
    verify=True,
    igv_display=False,
    one_edit=True,
    swap=False,
    enzyme="trypsin",
    exact_mapped_ids=(),
    sensitive=False,
    longest=None,
):
    if not one_edit and not swap:
        raise ValueError("enable one-edit rescue, swap rescue, or both")
    if min_length < (3 if swap else 2):
        raise ValueError(
            "rescue minimum length must be at least 3 for swaps, otherwise at least 2"
        )
    from .swap import RescueAutomata, make_swap_automaton, VARIANT_CUTOFF

    started = time.monotonic()
    directory = Path(directory)
    label = " + ".join(
        name for name, enabled in [("one-edit", one_edit), ("swap", swap)] if enabled
    )
    unmapped_ids = tuple(unmapped_ids)
    exact_mapped_ids = set(exact_mapped_ids)
    eligible = tuple(pid for pid in unmapped_ids if len(peptides[pid]) >= min_length)
    stats = Counter()
    timings = {}
    store = RescueStore(
        directory / "rescue.sqlite",
        peptides,
        unmapped_ids,
        eligible,
        il_equivalent,
        enzyme=enzyme,
        exact_mapped_ids=exact_mapped_ids,
    )
    try:
        if eligible:
            LOG.info(
                "%s rescue: %s eligible target peptides (minimum length %s)",
                label,
                len(eligible),
                min_length,
            )
            start = time.monotonic()
            edit_index = (
                make_rescue_automaton(peptides, eligible, il_equivalent)
                if one_edit
                else None
            )
            swap_index = (
                make_swap_automaton(peptides, eligible, il_equivalent) if swap else None
            )
            automaton = RescueAutomata(edit_index, swap_index) if swap else edit_index
            timings["automaton_build_seconds"] = round(time.monotonic() - start, 3)
            if swap:
                stats["swap_full_variant_queries"] = sum(
                    len(peptides[p]) < VARIANT_CUTOFF for p in eligible
                )
                stats["swap_gapped_anchor_queries"] = (
                    len(eligible) - stats["swap_full_variant_queries"]
                )
                stats["swap_automaton_bytes"] = (
                    swap_index.get_stats()["total_size"]
                    if swap_index is not None
                    else 0
                )
            max_length = max(len(peptides[pid]) for pid in eligible)
            start = time.monotonic()
            report = start
            done = 0
            tasks = (
                chunk_tasks(lengths, chunk_size, max_length + 1)
                if automaton
                else iter(())
            )
            args = (genome, index, automaton, peptides, table, il_equivalent)
            if threads == 1:
                init_rescue_worker(*args)
                try:
                    for hits, counters in map(rescue_chunk, tasks):
                        store.add(hits)
                        stats.update(counters)
                        done += 1
                        if time.monotonic() - report > 20:
                            LOG.info(
                                "%s rescue: %s chunks, %s candidate alignments",
                                label,
                                done,
                                stats["candidate_alignments"],
                            )
                            report = time.monotonic()
                finally:
                    from . import rescue

                    rescue._WORKER[0].close()
                    rescue._WORKER = None
            else:
                context = multiprocessing.get_context()
                with ProcessPoolExecutor(
                    threads,
                    initializer=init_rescue_worker,
                    initargs=args,
                    mp_context=context,
                ) as executor:
                    for hits, counters in _bounded(executor, tasks, threads):
                        store.add(hits)
                        stats.update(counters)
                        done += 1
                        if time.monotonic() - report > 20:
                            LOG.info(
                                "%s rescue: %s chunks, %s candidate alignments",
                                label,
                                done,
                                stats["candidate_alignments"],
                            )
                            report = time.monotonic()
            timings["contiguous_seconds"] = round(time.monotonic() - start, 3)
            with pysam.FastaFile(genome, filepath_index=index) as fasta:
                if junctions and automaton:
                    start = time.monotonic()
                    path_stats = Counter()
                    buffer = []
                    report = start
                    for path in splice_paths(
                        junctions,
                        lengths,
                        3 * ((longest or max_length) + 1) + 6,
                        max_junctions,
                        max_paths,
                        path_stats,
                    ):
                        buffer.extend(
                            rescue_path(
                                fasta,
                                path,
                                automaton,
                                peptides,
                                table,
                                il_equivalent,
                                stats,
                            )
                        )
                        if len(buffer) >= 5000:
                            store.add(buffer)
                            buffer.clear()
                        if time.monotonic() - report > 20:
                            LOG.info(
                                "%s splice rescue: %s paths",
                                label,
                                path_stats["splice_paths_searched"],
                            )
                            report = time.monotonic()
                    store.add(buffer)
                    stats.update(path_stats)
                    timings["supported_splice_seconds"] = round(
                        time.monotonic() - start, 3
                    )
                start = time.monotonic()
                results = store.finalize(directory, fasta, table, verify, igv_display)
                timings["output_verification_seconds"] = round(
                    time.monotonic() - start, 3
                )
        else:
            with pysam.FastaFile(genome, filepath_index=index) as fasta:
                results = store.finalize(directory, fasta, table, verify, igv_display)
    finally:
        store.close()
    tryptic_results = results.pop("tryptic_results")
    result = {
        "results": results,
        "tryptic_results": tryptic_results,
        "counters": dict(stats),
        "timings": timings,
        "elapsed_seconds": round(time.monotonic() - started, 3),
        "minimum_length": min_length,
        "scope": ("all queries" if sensitive else "exact-unmapped queries only")
        + "; all six frames plus bounded supplied splice paths; no novel approximate junction discovery",
        "sensitive": sensitive,
        "enabled_operations": (
            ["substitution", "insertion", "deletion"] if one_edit else []
        )
        + (["adjacent_transposition"] if swap else []),
        "swap_algorithm": (
            "full swap variants below 12 aa; two anchors separated by one unused residue at 12 aa and above"
            if swap
            else None
        ),
        "edit_distance_metric": "Levenshtein: 1 for substitution/indel; 2 for one adjacent transposition (one Damerau operation)",
        "edit_convention": "query relative to assembly translation: I consumes query only; D consumes translation only; X substitutes; I/L equivalence costs zero when enabled",
        "limits": "no seed/candidate/locus caps; supplied splice graph path limits still apply",
        "enzyme_policy": "dual_outputs_query_context_classification",
        "genetic_code": table,
        "il_equivalent": il_equivalent,
        "coordinate_verification": verify,
    }
    LOG.info(
        "%s rescue finished: %s/%s eligible peptides, %s loci, %.1f s",
        label,
        results["rescued_peptides"],
        len(eligible),
        results["mapping_loci"],
        result["elapsed_seconds"],
    )
    return result
