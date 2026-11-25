"""Regression checks for user-reported annotation, digestion and ambiguity bugs."""

import csv
import json
from collections import Counter

import pysam
import pytest

from peplocus.annotation import read_annotation
from peplocus.cli import main, parser
from peplocus.digestion import compare_contexts
from peplocus.io import normalize_peptide
from peplocus.junctions import extract_bam
from peplocus.parallel_discovery import parallel_discover
from peplocus.regions import region_counts
from peplocus.rescue import make_rescue_automaton, protein_candidates
from test_mapping import encode, inputs


@pytest.mark.parametrize(
    "text,expected",
    [
        ("M+15.995PEPTIDEK", "MPEPTIDEK"),
        ("[Acetyl]-MPEPTIDEK", "MPEPTIDEK"),
        ("[Acetyl]-M[Oxidation]PEPTIDEK-[Amidated]", "MPEPTIDEK"),
        ("+42.011M+15.995PEPTIDEK", "MPEPTIDEK"),
        ("M-17.027PEPTIDEK", "MPEPTIDEK"),
        ("-17.027QPEPTIDEK", "QPEPTIDEK"),
    ],
)
def test_supported_mass_and_terminal_notation(text, expected):
    assert normalize_peptide(text) == expected


@pytest.mark.parametrize(
    "text", ["M+abcPEP", "[Acetyl-MPEP", "MPEP?", "[Acetyl]-MPEP/2"]
)
def test_unknown_or_malformed_notation_is_not_silently_accepted(text):
    with pytest.raises(ValueError):
        normalize_peptide(text)


def test_skip_entire_conflicting_transcript_not_each_half(tmp_path, caplog):
    fasta, peps = inputs(tmp_path, "A" * 200, ["MPEPTIDEK"])
    pysam.faidx(str(fasta))
    gtf = tmp_path / "a.gff"
    gtf.write_text(
        "".join(
            f"chr1\tx\texon\t{a}\t{b}\t.\t{s}\t.\tParent={t}\n"
            for a, b, s, t in [
                (1, 20, "+", "bad"),
                (40, 60, "-", "bad"),
                (80, 100, "+", "good"),
                (140, 160, "+", "good"),
            ]
        )
    )
    with pysam.FastaFile(str(fasta)) as f:
        js, stats = read_annotation(gtf, f, {"chr1": 200})
    assert len(js) == 1 and js[0].start == 100 and js[0].end == 139
    assert stats["transcripts_skipped_conflicting_identity"] == 1
    assert "bad" in caplog.text


def test_bad_annotation_rejected_before_contiguous_search(tmp_path, monkeypatch):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])
    bad = tmp_path / "bad.gtf"
    bad.write_text("invalid\n")

    def forbidden(*args, **kwargs):
        raise AssertionError("contiguous scan must not run")

    monkeypatch.setattr("peplocus.pipeline.search_chunk", forbidden)
    assert (
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(peps),
                "-g",
                str(bad),
                "--threads",
                "1",
                "--out",
                str(tmp_path / "out"),
            ]
        )
        != 0
    )


def test_enzyme_choices_change_only_compatible_subset(tmp_path):
    peptide = "PEPTIDEK"
    fasta, peps = inputs(tmp_path, encode("K" + peptide + "P"), [peptide])
    contents = {}
    for enzyme in ["trypsin", "trypsin/p", "none"]:
        out = tmp_path / enzyme.replace("/", "_")
        assert (
            main(
                [
                    "-a",
                    str(fasta),
                    "-p",
                    str(peps),
                    "--out",
                    str(out),
                    "--enzyme",
                    enzyme,
                ]
            )
            == 0
        )
        contents[enzyme] = (out / "all_mappings.bed").read_bytes()
        assert bool((out / "tryptic_mappings.bed").read_text()) == (enzyme != "trypsin")
    assert len(set(contents.values())) == 1


def test_regions_use_covered_bases_not_intronic_bounding_span():
    rows = [
        (0, "c", "+", json.dumps(b), keep)
        for b, keep in [
            ([(0, 10), (100, 110)], 1),
            ([(0, 11), (101, 110)], 0),
            ([(40, 50)], 1),
            ([(109, 120)], 1),
            ([(120, 130)], 1),
        ]
    ]
    assert region_counts(rows) == ({0: 3}, {0: 3})
    assert region_counts(
        [(0, "c", "+", "[[0,10]]", 1), (0, "c", "-", "[[0,10]]", 1)]
    ) == ({0: 2}, {0: 2})


@pytest.mark.parametrize(
    "query,protein", [("MPEPTIDEK", "MPEPTIDEE"), ("AMPEPTIDEK", "TMPEPTIDEK")]
)
def test_terminal_insertions_subsumed_by_valid_substitution(query, protein):
    auto = make_rescue_automaton([query], [0])
    hits = list(protein_candidates(protein, auto, [query]))
    assert any(x[3]["edit_type"] == "substitution" for x in hits)
    assert not any(x[3]["edit_type"] == "insertion" for x in hits)


@pytest.mark.parametrize(
    "reverse,tag,sign,expected",
    [
        (False, "ts", "+", "+"),
        (True, "ts", "+", "-"),
        (False, "ts", "-", "-"),
        (True, "ts", "-", "+"),
        (True, "XS", "+", "+"),
    ],
)
def test_rna_tag_to_genomic_strand(tmp_path, reverse, tag, sign, expected):
    fasta, peps = inputs(tmp_path, "A" * 100, ["MPEPTIDEK"])
    pysam.faidx(str(fasta))
    bam = tmp_path / "a.bam"
    with pysam.AlignmentFile(
        str(bam), "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    ) as handle:
        read = pysam.AlignedSegment()
        read.query_name = "r"
        read.query_sequence = "A" * 20
        read.flag = 16 if reverse else 0
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigartuples = [(0, 10), (3, 30), (0, 10)]
        read.set_tag(tag, sign)
        handle.write(read)
    with pysam.FastaFile(str(fasta)) as f:
        js, _ = extract_bam(bam, f, {"chr1": 100}, min_support=1)
    assert [j.strand for j in js] == [expected]


def test_discovery_defaults_separate_from_supplied_intron_bounds():
    args = parser().parse_args(["-a", "a", "-p", "p", "--out", "o"])
    assert args.discovery_min_length == 11 and args.discovery_max_intron == 10000
    assert args.max_intron == 500000


def test_parallel_discovery_equals_serial_with_split_codon(tmp_path):
    peptides = ["MPEPTIDEKAAK", "MPEPTIDEKAAKAA"]
    coding = encode(peptides[1])
    cut = 13
    dna = "N" * 18 + coding[:cut] + "GT" + "C" * 30 + "AG" + coding[cut:] + "N" * 18
    fasta, peps = inputs(tmp_path, dna, peptides)
    pysam.faidx(str(fasta))
    outputs = []
    for workers in [1, 2]:
        stats = Counter()
        limited = set()
        hits = list(
            parallel_discover(
                str(fasta),
                str(fasta) + ".fai",
                {"chr1": len(dna)},
                peptides,
                [0, 1],
                workers,
                stats,
                limited,
                anchor=4,
                min_intron=20,
                max_intron=10000,
            )
        )
        outputs.append({(h[0], h[1], h[2], h[3]) for h in hits})
    assert outputs[0] and outputs[0] == outputs[1]


def test_region_components_match_independent_overlap_graph():
    import random
    from peplocus.regions import _components

    rng = random.Random(7001)
    for _ in range(100):
        placements = []
        for i in range(rng.randrange(1, 20)):
            starts = sorted(rng.sample(range(100), rng.randrange(1, 4)))
            placements.append([(a, a + rng.randrange(1, 15)) for a in starts])
        neighbors = {i: set() for i in range(len(placements))}
        for i, a in enumerate(placements):
            for j, b in enumerate(placements):
                if any(max(x, u) < min(y, v) for x, y in a for u, v in b):
                    neighbors[i].add(j)
        seen = set()
        components = 0
        for i in neighbors:
            if i in seen:
                continue
            components += 1
            todo = [i]
            while todo:
                node = todo.pop()
                if node not in seen:
                    seen.add(node)
                    todo.extend(neighbors[node] - seen)
        assert _components(placements) == components


def test_parallel_discovery_preserves_cap_flags(tmp_path):
    peptides = ["MPEPTIDEKAAK", "MPEPTIDEKAAR"]
    dna = ("N" * 6 + encode("MPEPTIDEKAAK")) * 10
    fasta, _ = inputs(tmp_path, dna, peptides)
    pysam.faidx(str(fasta))
    flags = []
    for workers in [1, 2]:
        limited = set()
        list(
            parallel_discover(
                str(fasta),
                str(fasta) + ".fai",
                {"chr1": len(dna)},
                peptides,
                [0, 1],
                workers,
                Counter(),
                limited,
                max_seed_hits=1,
                max_pairs=1,
                max_intron=10000,
            )
        )
        flags.append(limited)
    assert flags[0] == flags[1] == {0, 1}


def test_xs_precedes_ts_when_both_are_present(tmp_path):
    fasta, _ = inputs(tmp_path, "A" * 100, ["MPEPTIDEK"])
    pysam.faidx(str(fasta))
    bam = tmp_path / "both.bam"
    with pysam.AlignmentFile(
        str(bam), "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    ) as handle:
        read = pysam.AlignedSegment()
        read.query_name = "r"
        read.query_sequence = "A" * 20
        read.flag = 16
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigartuples = [(0, 10), (3, 30), (0, 10)]
        read.set_tag("XS", "+")
        read.set_tag("ts", "+")
        handle.write(read)
    with pysam.FastaFile(str(fasta)) as f:
        junctions, _ = extract_bam(bam, f, {"chr1": 100}, min_support=1)
    assert [j.strand for j in junctions] == ["+"]
