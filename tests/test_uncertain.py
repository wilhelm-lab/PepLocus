"""Mapping guided by residue-level confidence (uncertain residues)."""

import csv
import json
import random

import pytest

from peplocus import map_peptides
from peplocus.cli import main
from peplocus.sequence import reverse_complement
from peplocus.uncertain import (
    align,
    parse_positions,
    parse_scores,
    plan,
    read_uncertainty,
)
from test_mapping import encode

# Genome proteins and the de novo reads of their peptides.
SWAP_PROTEIN = "MSTEHAGTWEDLVRSQPYKFGHM"
SWAP_QUERY = "AGTWEDVLRSQPYK"  # genome reads ...DLVR...; query has VL at positions 7-8
ISO_PROTEIN = "MPKSEFGGHTWRYDAKCM"
ISO_QUERY = "SEFNHTWRYDAK"  # N (114.043) replaces genomic GG (114.043) at position 4


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def flank(seed, n=120):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def genome(tmp_path, proteins, minus=()):
    fasta = tmp_path / "assembly.fa"
    records = []
    for i, protein in enumerate(proteins):
        dna = flank(i) + encode(protein) + "TAA" + flank(i + 100)
        if protein in minus:
            dna = reverse_complement(dna)
        records.append(f">c{i}\n{dna}\n")
    fasta.write_text("".join(records))
    return fasta


def table(
    tmp_path, records, header=("sequence", "uncertain"), sep="\t", name="peptides.tsv"
):
    path = tmp_path / name
    path.write_text(
        sep.join(header) + "\n" + "".join(sep.join(r) + "\n" for r in records)
    )
    return path


def test_parsers():
    assert parse_positions("3,4", 10) == {2, 3}
    assert parse_positions("3-5;9", 10) == {2, 3, 4, 8}
    assert parse_positions("", 10) == set()
    with pytest.raises(ValueError):
        parse_positions("11", 10)
    assert parse_scores("0.9,0.2,0.6", 3, 0.5) == {1}
    with pytest.raises(ValueError):
        parse_scores("0.9,0.2", 3, 0.5)


def test_plan_and_align():
    p, reason = plan(SWAP_QUERY, {6, 7}, 0.02, 8, 5)
    assert reason is None and p["segments"][p["anchor"]][1] == "AGTWED"
    assert plan(SWAP_QUERY, set(), 0.02, 8, 5) == (None, "no_uncertain_residues")
    assert plan(SWAP_QUERY, set(range(3, 12)), 0.02, 8, 5)[1] == "too_uncertain"
    fills, difference = align(SWAP_QUERY, {6, 7}, "AGTWEDLVRSQPYK", 0.02)
    assert fills == ("LV",) and difference < 1e-6
    assert align(ISO_QUERY, {3}, "SEFGGHTWRYDAK", 0.02)[0] == ("GG",)
    # A confident residue must match exactly.
    assert align(SWAP_QUERY, {6, 7}, "AGTWEDLVRSQPYR", 0.02) is None
    # K and Q differ by 0.036 Da: outside 0.02 Da, inside 0.05 Da.
    assert align("SEFKHTWRYDAK", {3}, "SEFQHTWRYDAK", 0.02) is None
    assert align("SEFKHTWRYDAK", {3}, "SEFQHTWRYDAK", 0.05) is not None


@pytest.mark.parametrize("threads", [1, 2])
def test_swap_and_isobaric_on_both_strands(tmp_path, threads):
    fasta = genome(tmp_path, [SWAP_PROTEIN, ISO_PROTEIN], minus={ISO_PROTEIN})
    peptides = table(
        tmp_path, [(SWAP_QUERY, "7-8"), (ISO_QUERY, "4"), ("ACDEFGHIKLMN", "")]
    )
    out = tmp_path / "out"
    summary = map_peptides(
        fasta,
        peptides,
        out,
        threads=threads,
        uncertain_positions="uncertain",
        exact_only=True,
        enzyme="none",
    )
    hits = {r["peptide"]: r for r in rows(out / "uncertain/mappings.tsv")}
    assert hits[SWAP_QUERY]["genome_fill"] == "LV" and hits[SWAP_QUERY]["strand"] == "+"
    assert hits[SWAP_QUERY]["matched_sequence"] == "AGTWEDLVRSQPYK"
    assert hits[SWAP_QUERY]["query_uncertain"] == "VL"
    assert hits[ISO_QUERY]["genome_fill"] == "GG" and hits[ISO_QUERY]["strand"] == "-"
    assert hits[ISO_QUERY]["uncertain_positions"] == "4"
    status = {r["peptide"]: r["status"] for r in rows(out / "uncertain/peptides.tsv")}
    assert status == {
        SWAP_QUERY: "unique",
        ISO_QUERY: "unique",
        "ACDEFGHIKLMN": "no_uncertain_residues",
    }
    stage = summary["stages"]["uncertain_residue_matching"]["results"]
    assert stage["target_peptides"] == 2 and stage["mapped_peptides"] == 2
    assert summary["peptides"]["peptides_with_uncertain_residues"] == 2
    # The independent verifier reproduces every placement.
    assert (
        main(
            [
                "verify",
                "-a",
                str(fasta),
                "--mappings",
                str(out / "uncertain/mappings.tsv"),
            ]
        )
        == 0
    )
    bed = (out / "uncertain/all_mappings.bed").read_text().splitlines()
    assert len(bed) == 2 and all(len(line.split("\t")) == 12 for line in bed)


def test_threads_give_identical_outputs(tmp_path):
    fasta = genome(
        tmp_path, [SWAP_PROTEIN, ISO_PROTEIN, SWAP_PROTEIN], minus={ISO_PROTEIN}
    )
    peptides = table(tmp_path, [(SWAP_QUERY, "7-8"), (ISO_QUERY, "4")])
    for threads in (1, 3):
        map_peptides(
            fasta,
            peptides,
            tmp_path / f"t{threads}",
            threads=threads,
            chunk_size=50,
            uncertain_positions="uncertain",
        )
    for name in ("mappings.tsv", "all_mappings.bed", "peptides.tsv"):
        assert (tmp_path / "t1/uncertain" / name).read_bytes() == (
            tmp_path / "t3/uncertain" / name
        ).read_bytes()
    hits = rows(tmp_path / "t1/uncertain/mappings.tsv")
    assert {r["loci_for_peptide"] for r in hits if r["peptide"] == SWAP_QUERY} == {"2"}


def test_exact_matches_default_and_sensitive(tmp_path):
    fasta = genome(tmp_path, [SWAP_PROTEIN, "MSTEHAGTWEDVLRSQPYKFGHM"])
    peptides = table(tmp_path, [(SWAP_QUERY, "7-8")])
    a = map_peptides(
        fasta,
        peptides,
        tmp_path / "default",
        threads=1,
        uncertain_positions="uncertain",
    )
    assert (
        rows(tmp_path / "default/uncertain/peptides.tsv")[0]["status"]
        == "not_searched_exact_match"
    )
    assert a["stages"]["uncertain_residue_matching"]["results"]["mapped_peptides"] == 0
    map_peptides(
        fasta,
        peptides,
        tmp_path / "sensitive",
        threads=1,
        uncertain_positions="uncertain",
        sensitive=True,
    )
    hits = rows(tmp_path / "sensitive/uncertain/mappings.tsv")
    # The exact copy (c1) is not repeated; the swapped copy (c0) is added.
    assert [(r["chrom"], r["genome_fill"]) for r in hits] == [("c0", "LV")]


def test_residue_scores_csv_and_merged_records(tmp_path):
    fasta = genome(tmp_path, [SWAP_PROTEIN])
    low = ",".join("0.9" if i not in (6, 7) else "0.2" for i in range(len(SWAP_QUERY)))
    high = ",".join("0.9" for _ in SWAP_QUERY)
    other = ",".join("0.9" if i != 6 else "0.1" for i in range(len(SWAP_QUERY)))
    peptides = table(
        tmp_path,
        [(SWAP_QUERY, f'"{low}"')],
        header=("peptide", "scores"),
        sep=",",
        name="p.csv",
    )
    map_peptides(fasta, peptides, tmp_path / "a", threads=1, residue_scores="scores")
    assert rows(tmp_path / "a/uncertain/mappings.tsv")[0]["genome_fill"] == "LV"
    # The most confident record of each residue is used: here only position 7 stays uncertain.
    merged = table(
        tmp_path,
        [(SWAP_QUERY, f'"{low}"'), (SWAP_QUERY, f'"{other}"')],
        header=("peptide", "scores"),
        sep=",",
        name="m.csv",
    )
    assert read_uncertainty(merged, scores_column="scores") == {
        SWAP_QUERY: frozenset({6})
    }
    both = table(
        tmp_path,
        [(SWAP_QUERY, f'"{low}"'), (SWAP_QUERY, f'"{high}"')],
        header=("peptide", "scores"),
        sep=",",
        name="b.csv",
    )
    assert read_uncertainty(both, scores_column="scores") == {SWAP_QUERY: frozenset()}


def test_casanovo_mztab(tmp_path):
    fasta = genome(tmp_path, [SWAP_PROTEIN, ISO_PROTEIN])
    scores = ",".join(
        "0.95" if i not in (6, 7) else "0.15" for i in range(len(SWAP_QUERY))
    )
    iso = ",".join("0.95" if i != 3 else "0.3" for i in range(len(ISO_QUERY)))
    mztab = tmp_path / "casanovo.mztab"
    mztab.write_text(
        "MTD\tmzTab-version\t1.0.0\n"
        "PSH\tsequence\tPSM_ID\tsearch_engine_score[1]\topt_ms_run[1]_aa_scores\n"
        f"PSM\t[Carbamyl]-AGTWEDVLRSQPYK\t1\t0.8\t{scores}\n"
        f"PSM\tSEFN+0.984HTWRYDAK\t2\t0.7\t{iso}\n"
    )
    summary = map_peptides(
        fasta,
        mztab,
        tmp_path / "out",
        threads=1,
        residue_scores="opt_ms_run[1]_aa_scores",
    )
    fills = {
        r["peptide"]: r["genome_fill"]
        for r in rows(tmp_path / "out/uncertain/mappings.tsv")
    }
    assert fills == {SWAP_QUERY: "LV", ISO_QUERY: "GG"}
    assert summary["peptides"]["unique_peptides"] == 2
    # The flag without a column selects the Casanovo per-residue scores.
    out = tmp_path / "cli"
    assert (
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(mztab),
                "--out",
                str(out),
                "--threads",
                "1",
                "--residue-scores",
            ]
        )
        == 0
    )
    assert len(rows(out / "uncertain/mappings.tsv")) == 2


def test_supported_splice_path(tmp_path):
    coding = encode(SWAP_PROTEIN)
    cut = 3 * 9 + 1  # inside the confident C-terminal run, off-phase
    intron = "GT" + "C" * 40 + "AG"
    dna = "A" * 30 + coding[:cut] + intron + coding[cut:] + "TAA" + "A" * 30
    fasta = tmp_path / "assembly.fa"
    fasta.write_text(">chr1\n" + dna + "\n")
    exons = [(30, 30 + cut), (30 + cut + len(intron), 30 + len(coding) + len(intron))]
    gtf = tmp_path / "models.gtf"
    gtf.write_text(
        "".join(
            f'chr1\tt\texon\t{a + 1}\t{b}\t.\t+\t0\tgene_id "g"; transcript_id "t";\n'
            for a, b in exons
        )
    )
    peptides = table(tmp_path, [(SWAP_QUERY, "7-8")])
    map_peptides(
        fasta,
        peptides,
        tmp_path / "out",
        threads=1,
        gtf=gtf,
        uncertain_positions="uncertain",
    )
    hits = rows(tmp_path / "out/uncertain/mappings.tsv")
    assert (
        len(hits) == 1
        and hits[0]["mapping_type"] == "spliced"
        and hits[0]["evidence"] == "annotation"
    )
    assert len(json.loads(hits[0]["blocks"])) == 2
    assert (
        main(
            [
                "verify",
                "-a",
                str(fasta),
                "--mappings",
                str(tmp_path / "out/uncertain/mappings.tsv"),
            ]
        )
        == 0
    )


def test_too_uncertain_and_invalid_inputs(tmp_path):
    fasta = genome(tmp_path, [SWAP_PROTEIN])
    peptides = table(tmp_path, [(SWAP_QUERY, "3-11")])
    summary = map_peptides(
        fasta, peptides, tmp_path / "out", threads=1, uncertain_positions="uncertain"
    )
    assert rows(tmp_path / "out/uncertain/peptides.tsv")[0]["status"] == "too_uncertain"
    assert (
        summary["stages"]["uncertain_residue_matching"]["results"][
            "too_uncertain_peptides"
        ]
        == 1
    )
    with pytest.raises(ValueError, match="not both"):
        map_peptides(
            fasta,
            peptides,
            tmp_path / "x",
            uncertain_positions="uncertain",
            residue_scores="s",
        )
    with pytest.raises(ValueError, match="absent"):
        map_peptides(
            fasta, peptides, tmp_path / "y", threads=1, uncertain_positions="missing"
        )
    plain = tmp_path / "plain.txt"
    plain.write_text(SWAP_QUERY + "\n")
    with pytest.raises(ValueError, match="table"):
        map_peptides(
            fasta, plain, tmp_path / "z", threads=1, uncertain_positions="uncertain"
        )
    # Runs without confidence columns produce no uncertain directory.
    map_peptides(fasta, peptides, tmp_path / "none", threads=1)
    assert not (tmp_path / "none/uncertain").exists()
