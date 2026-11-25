"""Region-level ambiguity without discarding alternative genomic structures."""

import json
from collections import defaultdict
from itertools import groupby


def _components(placements):
    parent = list(range(len(placements)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    intervals = sorted(
        (a, b, i) for i, blocks in enumerate(placements) for a, b in blocks
    )
    right = -1
    representative = None
    for a, b, i in intervals:
        if a < right:
            parent[root(i)] = root(representative)
            right = max(right, b)
        else:
            right, representative = b, i
    return len({root(i) for i in range(len(placements))})


def region_counts(rows):
    """Input grouped by query/contig/strand; count overlaps of covered bases."""
    all_counts = defaultdict(int)
    tryptic_counts = defaultdict(int)
    for (pid, chrom, strand), group in groupby(rows, key=lambda r: r[:3]):
        placements = [(json.loads(row[3]), row[4]) for row in group]
        all_counts[pid] += _components([blocks for blocks, _ in placements])
        compatible = [blocks for blocks, keep in placements if keep]
        if compatible:
            tryptic_counts[pid] += _components(compatible)
    return dict(all_counts), dict(tryptic_counts)
