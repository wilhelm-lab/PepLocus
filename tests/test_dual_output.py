import csv
import json
from pathlib import Path

import pytest
from peplocus import map_peptides
from peplocus.cli import parser
from peplocus.digestion import compare_contexts, protein_context
from peplocus.output import HitStore
from peplocus.rescue import one_edit
from peplocus.sequence import reverse_complement
from test_mapping import encode, inputs


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


@pytest.mark.parametrize(
    "query,reference,up,down,nchange,cchange,qok,rok",
    [
        ("ACDEFGK", "ACDEFGE", "RK", "A", "unchanged", "gained", True, False),
        ("ACDEFGE", "ACDEFGK", "RK", "A", "unchanged", "lost", False, True),
        ("ACDEFGK", "ACDEFGE", "RK", "P", "unchanged", "unchanged", False, False),
        ("ACDEFGK", "ACDEFGE", "RK", "", "unchanged", "unresolved", False, False),
        ("ACDEFGK", "ACDEFGE", "RK", "*", "unchanged", "no_peptide_bond", True, True),
        ("ACDEFGK", "PCDEFGK", "RK", "A", "gained", "unchanged", True, False),
        ("PCDEFGK", "ACDEFGK", "RK", "A", "lost", "unchanged", False, True),
        ("MACDEFGK", "ACDEFGK", "QA", "A", "unchanged", "unchanged", True, False),
        ("ACDEFGK", "QACDEFGK", "RK", "A", "unchanged", "unchanged", True, True),
        ("ACDEFGK", "ACDEFGEK", "RK", "A", "unchanged", "unchanged", True, True),
    ],
)
def test_query_reference_boundary_consequences(
    query, reference, up, down, nchange, cchange, qok, rok
):
    context = compare_contexts(query, reference, up, down)
    assert context["n_cleavage_change"] == nchange
    assert context["c_cleavage_change"] == cchange
    assert context["query_tryptic"] == qok
    assert context["reference_tryptic"] == rok


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("spliced", [False, True])
def test_default_nine_aa_rescue_keeps_cleavage_creating_substitution(
    tmp_path, strand, spliced
):
    target = "ACDEFGHIE"
    query = "ACDEFGHIK"
    coding = encode(target)
    intron = "GT" + "C" * 24 + "AG"
    cut = 13
    dna = (
        "N" * 15
        + encode("RK")
        + (coding[:cut] + intron + coding[cut:] if spliced else coding)
        + encode("A")
        + "N" * 15
    )
    a = 21 + cut
    b = a + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        a, b = len(dna) - b, len(dna) - a
    fasta, peptides = inputs(tmp_path, dna, [query, "ACDEFQHI"])
    options = {}
    if spliced:
        j = tmp_path / "j.tsv"
        j.write_text(
            f"chrom\tstart\tend\tstrand\tsupport\nchr1\t{a}\t{b}\t{strand}\t2\n"
        )
        options["junctions"] = j
    out = tmp_path / "out"
    summary = map_peptides(
        fasta, peptides, out, rescue_one_edit=True, threads=2, chunk_size=7, **options
    )
    assert summary["stages"]["approximate_rescue"]["minimum_length"] == 9
    hits = [
        r
        for r in table(out / "rescue/mappings.tsv")
        if r["peptide"] == query
        and r["matched_sequence"] == target
        and r["strand"] == strand
    ]
    assert hits
    assert all(
        r["query_tryptic"] == "True"
        and r["reference_tryptic"] == "False"
        and r["c_cleavage_change"] == "gained"
        for r in hits
    )
    assert (
        summary["stages"]["approximate_rescue"]["tryptic_results"]["rescued_peptides"]
        >= 1
    )
    per_peptide = {r["peptide"]: r for r in table(out / "peptides.tsv")}
    assert per_peptide["ACDEFQHI"]["rescue_status"] == "not_eligible_short"
    assert per_peptide[query]["rescue_loci"] != "0"
    assert {p.name for p in (out / "rescue").iterdir()} == {
        "all_mappings.bed",
        "tryptic_mappings.bed",
        "mappings.tsv",
    }
    assert not (out / "rescue_peptides.tsv").exists()
    assert not (out / "rescue_summary.json").exists()


def test_nontryptic_exact_match_prevents_rescue(tmp_path):
    exact = "ACDEFGHIK"
    other = "ACDEFGHIE"
    dna = (
        "N" * 15
        + encode("QA" + exact + "A")
        + "N" * 12
        + encode("RK" + other + "A")
        + "N" * 15
    )
    fasta, peptides = inputs(tmp_path, dna, [exact])
    out = tmp_path / "out"
    summary = map_peptides(fasta, peptides, out, rescue_one_edit=True)
    assert summary["results"]["mapped_peptides"] == 1
    assert summary["tryptic_results"]["mapped_peptides"] == 0
    assert summary["stages"]["approximate_rescue"]["results"]["eligible_peptides"] == 0
    assert not (out / "rescue").exists()
    assert table(out / "unmapped.tsv") == []
    assert table(out / "peptides.tsv")[0]["tryptic_status"] == "unmapped"


@pytest.mark.parametrize("order", [False, True])
def test_dedup_uses_any_real_compatible_context(tmp_path, order):
    peptide = "ACDEFGK"
    valid = compare_contexts(peptide, peptide, "RK", "A")
    invalid = compare_contexts(peptide, peptide, "QA", "P")
    invalid["context_evidence"] = "annotation"
    rows = [
        (0, "c", "+", ((0, 21),), peptide, "genome", 0, "", valid),
        (0, "c", "+", ((0, 21),), peptide, "annotation", 2, "GT-AG", invalid),
    ]
    store = HitStore(tmp_path / "s.sqlite", [peptide])
    try:
        store.add(reversed(rows) if order else rows)
        all_counts, tryptic = store.counts()
        assert all_counts == {0: 1}
        assert tryptic == {0: 1}
        context = json.loads(
            store.connection.execute("SELECT context FROM hits").fetchone()[0]
        )
        assert context["query_tryptic"] and context["context_evidence"] == "genome"
    finally:
        store.close()


@pytest.mark.parametrize(
    "query,target,low,high",
    [("AAAK", "AAK", 1, 3), ("AAK", "AAAK", 1, 3), ("AK", "AE", 2, 2)],
)
def test_equivalent_indel_positions_are_reported(query, target, low, high):
    edit = one_edit(query, target)
    assert edit["edit_position_min"] == low
    assert edit["edit_position_max"] == high
    assert edit["edit_position_ambiguous"] == (low != high)


def test_retired_option_and_compact_default_outputs(tmp_path):
    assert (
        parser()
        .parse_args(["--genome", "g", "--peptides", "p", "--out", "o"])
        .rescue_min_length
        == 9
    )
    with pytest.raises(SystemExit):
        parser().parse_args(
            ["--genome", "g", "--peptides", "p", "--out", "o", "--non-tryptic"]
        )
    fasta, peptides = inputs(tmp_path, encode("RKACDEFGHIKA"), ["ACDEFGHIK"])
    out = tmp_path / "out"
    map_peptides(fasta, peptides, out)
    assert {p.name for p in out.iterdir() if p.name != ".cache"} == {
        "all_mappings.bed",
        "tryptic_mappings.bed",
        "mappings.tsv",
        "peptides.tsv",
        "unmapped.tsv",
        "summary.json",
    }
    with pytest.raises(ValueError, match="unknown"):
        map_peptides(fasta, peptides, tmp_path / "bad", non_tryptic=True)
