import csv
import json
import random
from pathlib import Path

import pysam
import pytest
from Bio.Seq import translate as bio_translate
from peplocus.cli import main
from peplocus.digestion import cleavage_context, genomic_context
from peplocus.sequence import reverse_complement
from test_mapping import encode, inputs, make_bam


def launch(tmp_path, dna, peptides, extra=(), name="out"):
    fasta, peps = inputs(tmp_path, dna, peptides)
    out = tmp_path / name
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--out",
                str(out),
                *map(str, extra),
            ]
        )
        == 0
    )
    return list(csv.DictReader((out / "mappings.tsv").open(), delimiter="\t")), out


@pytest.mark.parametrize(
    "peptide,up,down,n,c,accepted",
    [
        ("PEPTIDEK", "AK", "A", "nontryptic", "tryptic", False),
        ("AEPTIDEK", "AK", "A", "tryptic", "tryptic", True),
        ("AEPTIDEK", "AK", "P", "tryptic", "nontryptic", False),
        ("AEPTIDEK", "AK", "X", "tryptic", "unknown", False),
        ("AEPTIDEK", "AK", "", "tryptic", "unknown", False),
        ("MPEPTIDEK", "QA", "A", "possible_protein_start", "tryptic", True),
        ("AEPTIDEK", "QM", "A", "possible_methionine_removal", "tryptic", True),
        ("PEPTIDEK", "QM", "A", "possible_methionine_removal", "tryptic", True),
        ("QEPTIDEK", "QM", "A", "nontryptic", "tryptic", False),
        ("AEPTIDEQ", "AK", "*", "tryptic", "translated_stop", True),
        ("AEPTIDEQ", "AK", "A", "tryptic", "nontryptic", False),
        ("AEPTIDEK", "", "A", "unknown", "tryptic", False),
        ("AEPTIDEK", "*", "A", "nontryptic", "tryptic", False),
        ("AEPTIDEK", "X", "A", "unknown", "tryptic", False),
        ("MPEPTIDEK", "", "", "possible_protein_start", "unknown", False),
        ("AKRIDEK", "RK", "A", "tryptic", "tryptic", True),
    ],
)
def test_boundary_policy(peptide, up, down, n, c, accepted):
    result = cleavage_context(peptide, up, down)
    assert result["n_terminal_context"] == n
    assert result["c_terminal_context"] == c
    assert result["enzyme_compatible"] == accepted


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
@pytest.mark.parametrize("chunk", [1, 7, 23, 10000])
def test_flanks_and_two_upstream_residues_survive_chunk_edges(
    tmp_path, strand, phase, chunk
):
    peptide = "AEPTIDEK"
    protein = "QM" + peptide + "A"
    dna = "N" * (19 + phase) + encode(protein) + "N" * 17
    left = 19 + phase + 6
    right = left + 3 * len(peptide)
    if strand == "-":
        dna = reverse_complement(dna)
        left, right = len(dna) - right, len(dna) - left
    rows, out = launch(
        tmp_path, dna, [peptide], ["--chunk-size", chunk, "--threads", 2]
    )
    hits = [
        r
        for r in rows
        if r["strand"] == strand and json.loads(r["blocks"]) == [[left, right]]
    ]
    assert len(hits) == 1
    assert hits[0]["upstream_aa"] == "QM"
    assert hits[0]["downstream_aa"] == "A"
    assert hits[0]["query_n_terminal_context"] == "possible_methionine_removal"
    assert (
        main(
            [
                "verify",
                "--genome",
                str(tmp_path / "assembly.fa"),
                "--mappings",
                str(out / "mappings.tsv"),
            ]
        )
        == 0
    )


def test_one_search_reports_both_sets_with_separate_multiplicities(tmp_path):
    peptide = "AEPTIDEK"
    dna = (
        "N" * 9
        + encode("AK" + peptide + "A")
        + "N" * 12
        + encode("AA" + peptide + "A")
        + "N" * 12
        + encode("AK" + peptide + "P")
        + "N" * 9
    )
    rows, out = launch(tmp_path, dna, [peptide])
    assert len([r for r in rows if r["strand"] == "+"]) == 3
    assert (
        len([r for r in rows if r["strand"] == "+" and r["query_tryptic"] == "True"])
        == 1
    )
    assert len((out / "all_mappings.bed").read_text().splitlines()) == 3
    assert len((out / "tryptic_mappings.bed").read_text().splitlines()) == 1
    assert all(
        r["loci_for_peptide"] == "3" and r["tryptic_loci_for_peptide"] == "1"
        for r in rows
    )
    assert all(
        line.split("\t")[4] == "0"
        for line in (out / "all_mappings.bed").read_text().splitlines()
    )
    assert (out / "tryptic_mappings.bed").read_text().split("\t")[4] == "1000"
    assert (
        json.loads((out / "summary.json").read_text())["enzyme_policy"]["mode"]
        == "dual_outputs"
    )


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
@pytest.mark.parametrize("source", ["junctions", "bam", "gtf", "discovery"])
def test_splice_context_and_proline_rejection(tmp_path, strand, phase, source):
    peptide = "AEPTIDEK"
    coding = encode(peptide)
    cut = 10 + phase
    intron = "GT" + "C" * 24 + "AG"
    dna = (
        "N" * 12
        + encode("QM")
        + coding[:cut]
        + intron
        + coding[cut:]
        + encode("A")
        + "N" * 12
    )
    a = 18 + cut
    b = a + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        a, b = len(dna) - b, len(dna) - a
    extra = []
    if source == "junctions":
        path = tmp_path / "j.tsv"
        path.write_text(
            f"chrom\tstart\tend\tstrand\tsupport\nchr1\t{a}\t{b}\t{strand}\t2\n"
        )
        extra = ["--junctions", path]
    elif source == "bam":
        path = tmp_path / "r.bam"
        make_bam(path, dna, [(a, b)], strand)
        extra = ["--bam", path]
    elif source == "gtf":
        path = tmp_path / "g.gtf"
        path.write_text(
            f'chr1\tx\texon\t1\t{a}\t.\t{strand}\t.\ttranscript_id "t";\nchr1\tx\texon\t{b+1}\t{len(dna)}\t.\t{strand}\t.\ttranscript_id "t";\n'
        )
        extra = ["--gtf", path]
    else:
        extra = [
            "--discover-junctions",
            "--discovery-min-length",
            "8",
            "--novel-anchor",
            2,
            "--max-intron",
            100,
        ]
    rows, out = launch(tmp_path, dna, [peptide], extra)
    hits = [
        r
        for r in rows
        if r["strand"] == strand
        and r["mapping_type"] == "spliced"
        and r["query_tryptic"] == "True"
    ]
    assert hits
    assert all(r["upstream_aa"] == "QM" and r["downstream_aa"] == "A" for r in hits)
    assert all(r["query_tryptic"] == "True" for r in hits)
    # Change only the residue immediately after the peptide.
    oriented = reverse_complement(dna) if strand == "-" else dna
    position = 18 + len(coding) + len(intron)
    oriented = oriented[:position] + encode("P") + oriented[position + 3 :]
    dna2 = reverse_complement(oriented) if strand == "-" else oriented
    rows, _ = launch(tmp_path, dna2, [peptide], extra, name="blocked")
    assert not [
        r
        for r in rows
        if r["strand"] == strand
        and r["mapping_type"] == "spliced"
        and r["query_tryptic"] == "True"
    ]
    assert [r for r in rows if r["strand"] == strand and r["mapping_type"] == "spliced"]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("query", ["AEPAIDEK", "AEPWTIDEK", "AEPIDEK"])
def test_rescue_uses_observed_and_query_boundaries(tmp_path, strand, query):
    target = "AEPTIDEK"
    dna = "N" * 15 + encode("QM" + target + "A") + "N" * 15
    if strand == "-":
        dna = reverse_complement(dna)
    _, out = launch(
        tmp_path,
        dna,
        [query],
        ["--rescue-one-edit", "--min-rescue-length", 4, "--chunk-size", 7],
    )
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    hits = [
        r for r in rows if r["strand"] == strand and r["matched_sequence"] == target
    ]
    assert len(hits) == 1
    assert hits[0]["upstream_aa"] == "QM"
    assert hits[0]["query_tryptic"] == "True"
    # Query ends A whereas the genomic target ends K: retain it only in the all view.
    _, out2 = launch(
        tmp_path,
        dna,
        ["AEPTIDEA"],
        ["--rescue-one-edit", "--min-rescue-length", 4],
        name="nontryptic_query",
    )
    rows2 = list(csv.DictReader((out2 / "rescue/mappings.tsv").open(), delimiter="\t"))
    lost = [
        r for r in rows2 if r["strand"] == strand and r["matched_sequence"] == target
    ]
    assert lost
    assert all(
        r["query_tryptic"] == "False"
        and r["reference_tryptic"] == "True"
        and r["c_cleavage_change"] == "lost"
        for r in lost
    )


def test_independent_six_frame_trypsin_oracle(tmp_path):
    rng = random.Random(1856)
    dna = "".join(rng.choices("ACGT", k=9000))
    peptides = []
    for oriented in (dna, reverse_complement(dna)):
        for phase in range(3):
            sequence = str(
                bio_translate(
                    oriented[phase : len(oriented) - (len(oriented) - phase) % 3]
                )
            )
            peptides.extend(
                sequence[i : i + 6]
                for i in range(0, len(sequence) - 6, 17)
                if "*" not in sequence[i : i + 6]
            )
    peptides = list(dict.fromkeys(peptides))
    rows, _ = launch(tmp_path, dna, peptides, ["--threads", 2, "--chunk-size", 31])
    expected = set()
    for strand, oriented in [("+", dna), ("-", reverse_complement(dna))]:
        for phase in range(3):
            sequence = str(
                bio_translate(
                    oriented[phase : len(oriented) - (len(oriented) - phase) % 3]
                )
            )
            searchable = sequence.replace("L", "I")
            for peptide in peptides:
                offset = searchable.find(peptide.replace("L", "I"))
                while offset >= 0:
                    end = offset + len(peptide)
                    previous = sequence[offset - 1] if offset else ""
                    following = sequence[end : end + 1]
                    n = (
                        (previous in ["K", "R"] and peptide[0] != "P")
                        or peptide[0] == "M"
                        or (previous == "M" and peptide[0] in "ACGPSTV")
                    )
                    c = (
                        peptide[-1] in "KR" and following in set("ACDEFGHIKLMNQRSTVWY*")
                    ) or following == "*"
                    if n and c:
                        a, b = phase + 3 * offset, phase + 3 * end
                        blocks = (
                            ((a, b),)
                            if strand == "+"
                            else ((len(dna) - b, len(dna) - a),)
                        )
                        expected.add((peptide, strand, blocks))
                    offset = searchable.find(peptide.replace("L", "I"), offset + 1)
    observed = {
        (r["peptide"], r["strand"], tuple(map(tuple, json.loads(r["blocks"]))))
        for r in rows
        if r["query_tryptic"] == "True"
    }
    assert expected
    assert observed == expected


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("where", ["upstream", "downstream"])
def test_flanking_codon_can_cross_a_supported_junction(tmp_path, strand, where):
    peptide = "AEPTIDEK"
    coding = encode("QM" + peptide + "A")
    cut = 4 if where == "upstream" else len(coding) - 2
    intron = "GT" + "C" * 24 + "AG"
    dna = "N" * 18 + coding[:cut] + intron + coding[cut:] + "N" * 18
    a = 18 + cut
    b = a + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        a, b = len(dna) - b, len(dna) - a
    j = tmp_path / "j.tsv"
    j.write_text(f"chrom\tstart\tend\tstrand\tsupport\nchr1\t{a}\t{b}\t{strand}\t2\n")
    rows, _ = launch(tmp_path, dna, [peptide], ["--junctions", j])
    hits = [
        r
        for r in rows
        if r["strand"] == strand
        and r["upstream_aa"] == "QM"
        and r["downstream_aa"] == "A"
    ]
    assert hits
    assert any(
        r["query_n_terminal_context"] == "possible_methionine_removal" for r in hits
    )


def test_public_python_api_and_cli_have_identical_results(tmp_path):
    from peplocus import map_peptides

    dna = "N" * 12 + encode("QMAEPTIDEKA") + "N" * 12
    rows, out = launch(tmp_path, dna, ["AEPTIDEK"])
    other = tmp_path / "python"
    summary = map_peptides(
        tmp_path / "assembly.fa", tmp_path / "peptides.txt", other, threads=1
    )
    assert summary["results"]["mapped_peptides"] == 1
    assert (out / "mappings.tsv").read_bytes() == (other / "mappings.tsv").read_bytes()
    with pytest.raises(ValueError, match="unknown"):
        map_peptides("g.fa", "p.txt", tmp_path / "bad", mispelled_option=True)
    with pytest.raises(ValueError, match="requires"):
        map_peptides("g.fa", "p.txt", tmp_path / "bad", discover_all=True)
    with pytest.raises(ValueError, match="cannot exceed"):
        map_peptides("g.fa", "p.txt", tmp_path / "bad", min_intron=100, max_intron=20)
    with pytest.raises(ValueError, match="positive"):
        map_peptides("g.fa", "p.txt", tmp_path / "bad", threads=0)


@pytest.mark.parametrize("header", ["Peptide Sequence", "Peptide Sequence\tScore"])
def test_fragpipe_header_is_automatic(tmp_path, header):
    from peplocus.io import read_peptides

    path = tmp_path / "fragpipe.tsv"
    path.write_text(header + "\nAEPTIDEK" + ("\t1" if "\t" in header else "") + "\n")
    assert read_peptides(path)[0] == ["AEPTIDEK"]
