"""Complete adjacent-transposition rescue with a mixed full-variant/gapped index."""

from collections import defaultdict
from dataclasses import dataclass

import ahocorasick

from .io import AMINO_ACIDS
from .sequence import canonical

# Fixed implementation choice, not a biological minimum or a user tuning flag.
VARIANT_CUTOFF = 12


def adjacent_transposition(query, target, il_equivalent=True):
    """One adjacent swap; Levenshtein distance 2, represented by two CIGAR Xs."""
    q, t = canonical(query, il_equivalent), canonical(target, il_equivalent)
    if len(q) != len(t) or not target or set(target) - AMINO_ACIDS:
        return None
    differences = [i for i, (a, b) in enumerate(zip(q, t)) if a != b]
    if len(differences) != 2 or differences[1] != differences[0] + 1:
        return None
    position = differences[0]
    if q[position] != t[position + 1] or q[position + 1] != t[position]:
        return None
    tail = len(q) - position - 2
    cigar = (f"{position}=" if position else "") + "2X" + (f"{tail}=" if tail else "")
    return dict(
        edit_distance=2,
        edit_type="adjacent_transposition",
        edit_query_position=position + 1,
        query_aa=query[position : position + 2],
        reference_aa=target[position : position + 2],
        alignment_cigar=cigar,
        edit_position_min=position + 1,
        edit_position_max=position + 1,
        edit_position_ambiguous=False,
    )


def make_swap_automaton(peptides, peptide_ids, il_equivalent=True):
    grouped = defaultdict(set)
    for pid in peptide_ids:
        query = canonical(peptides[pid], il_equivalent)
        if len(query) < 3:
            raise ValueError(
                "swap rescue requires peptides of at least three amino acids"
            )
        if len(set(query)) == 1:
            continue  # No nontrivial adjacent transposition exists.
        if len(query) < VARIANT_CUTOFF:
            for i in range(len(query) - 1):
                if query[i] != query[i + 1]:
                    variant = query[:i] + query[i + 1] + query[i] + query[i + 2 :]
                    grouped[variant].add((pid, 0, "full"))
        else:
            # One unused residue separates the anchors: an adjacent pair cannot
            # intersect both. Keep fixed offsets because swaps preserve length.
            middle = (len(query) - 1) // 2
            grouped[query[:middle]].add((pid, 0, "seed"))
            grouped[query[middle + 1 :]].add((pid, middle + 1, "seed"))
    if not grouped:
        return None
    automaton = ahocorasick.Automaton()
    for pattern, positions in grouped.items():
        automaton.add_word(pattern, (len(pattern), tuple(sorted(positions))))
    automaton.make_automaton()
    return automaton


def swap_candidates(protein, automaton, peptides, il_equivalent=True, stats=None):
    from collections import Counter

    if automaton is None:
        return
    stats = Counter() if stats is None else stats
    searchable = canonical(protein, il_equivalent)
    seen = set()
    for end, (length, positions) in automaton.iter(searchable):
        stats["swap_pattern_occurrences"] += 1
        for pid, offset, kind in positions:
            start = end - length + 1 - offset
            size = len(peptides[pid])
            if start < 0 or start + size > len(protein) or (pid, start) in seen:
                continue
            seen.add((pid, start))
            stats["swap_candidate_alignments"] += 1
            stats["candidate_alignments"] += 1
            target = protein[start : start + size]
            details = adjacent_transposition(peptides[pid], target, il_equivalent)
            if details is not None:
                stats["swap_verified_alignments"] += 1
                yield pid, start, target, details


@dataclass
class RescueAutomata:
    """Both operations share target translation, path traversal and output store."""

    one_edit: object = None
    swap: object = None

    def __bool__(self):
        return self.one_edit is not None or self.swap is not None
