"""Bounded process-parallel discovery with query partitions and disk-backed results.

Each query belongs to exactly one task. Whole-contig seed caps therefore retain
serial semantics; chromosome windows would incorrectly reset those caps.
"""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import logging
import pickle
from pathlib import Path
import tempfile

import pysam

from .discovery import discover

LOG = logging.getLogger("peplocus")


def _run_partition(task):
    genome, index, lengths, peptides, ids, options, output = task
    counters, limited = Counter(), set()
    with (
        pysam.FastaFile(genome, filepath_index=index) as fasta,
        open(output, "wb") as handle,
    ):
        for hit in discover(
            fasta, lengths, peptides, ids, stats=counters, limited=limited, **options
        ):
            pickle.dump(hit, handle, protocol=4)
    return output, dict(counters), limited


def parallel_discover(
    genome, index, lengths, peptides, ids, threads, stats, limited, **options
):
    ids = tuple(ids)
    if not ids:
        stats["novel_eligible_peptides"] = 0
        return
    if threads == 1:
        with pysam.FastaFile(genome, filepath_index=index) as fasta:
            yield from discover(
                fasta, lengths, peptides, ids, stats=stats, limited=limited, **options
            )
        return
    workers = min(threads, len(ids))
    with tempfile.TemporaryDirectory(prefix="peplocus-discovery-") as scratch:
        tasks = [
            (
                genome,
                index,
                lengths,
                peptides,
                ids[i::workers],
                options,
                str(Path(scratch) / f"{i}.pickle"),
            )
            for i in range(workers)
        ]
        with ProcessPoolExecutor(max_workers=workers) as executor:
            pending = {executor.submit(_run_partition, task) for task in tasks}
            finished = 0
            while pending:
                done, pending = wait(pending, timeout=20, return_when=FIRST_COMPLETED)
                LOG.info(
                    "Discovery progress: %s/%s query partitions complete; %s active",
                    finished + len(done),
                    workers,
                    len(pending),
                )
                for future in done:
                    path, counters, capped = future.result()
                    stats.update(counters)
                    limited.update(capped)
                    with open(path, "rb") as handle:
                        while True:
                            try:
                                hit = pickle.load(handle)
                            except EOFError:
                                break
                            yield hit
                    Path(path).unlink()
                    finished += 1
