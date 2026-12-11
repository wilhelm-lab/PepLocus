"""Exact peptide-to-protein mapping (--proteins)."""

import csv
import gzip
import json
import random

import pytest

from peplocus import map_peptides
from peplocus.cli import main
from peplocus.proteins import cleavage, read_proteins
from test_mapping import encode

PROTEINS = {
    "P1": "MKTAYIAKQRSEDGHKLPEPTIDERWAK",
    "P2 second protein": "GGPEPTLDERAAKPEPTIDERPLLK",
    "P3": "MSSWEEKAAYIAKQR",
}


def fasta(tmp_path, proteins=PROTEINS, name="proteins.fa", width=10):
    text = "".join(
        f">{header}\n"
        + "".join(seq[i : i + width] + "\n" for i in range(0, len(seq), width))
        for header, seq in proteins.items()
    )
    path = tmp_path / name
    if name.endswith(".gz"):
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        path.write_text(text)
    return path


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(tmp_path, peptides, *extra, out="out"):
    pep = tmp_path / "peptides.txt"
    pep.write_text("\n".join(peptides) + "\n")
    target = tmp_path / out
    assert main(["--proteins", str(fasta(tmp_path)), "-p", str(pep), "--out", str(target), *extra]) in (None, 0)
    return target


def test_read_proteins_multiline_and_gzip(tmp_path):
    for name in ("p.fa", "p.fa.gz"):
        proteins = read_proteins(fasta(tmp_path, name=name))
        assert [p for p, _ in proteins] == ["P1", "P2", "P3"]
        assert proteins[1][1] == PROTEINS["P2 second protein"]
    bad = tmp_path / "bad.fa"
    bad.write_text("PEPTIDE\n")
    with pytest.raises(ValueError):
        read_proteins(bad)


def test_cleavage_context():
    protein = "MKTAYIAKQRSEDGHKLPEPTIDERWAK"
    assert cleavage(protein, 0, 2) == ("protein_n_terminus", "tryptic", True)
    assert cleavage(protein, 1, 8)[0] == "initiator_methionine_removed"
    assert cleavage(protein, 2, 8) == ("tryptic", "tryptic", True)
    # K before P is not a trypsin cut, but is with trypsin/p.
    assert cleavage("AKPEPK", 2, 6) == ("nontryptic", "protein_c_terminus", False)
    assert cleavage("AKPEPK", 2, 6, "trypsin/p")[0] == "tryptic"
    assert cleavage(protein, 17, 25)[0] == "nontryptic"
    assert cleavage(protein, 25, 28) == ("tryptic", "protein_c_terminus", True)
    assert cleavage(protein, 3, 6, "none")[2] is True


def test_protein_only_run_reports_every_protein_and_position(tmp_path):
    out = run(tmp_path, ["PEPTIDER", "TAYIAK", "AAYLAK", "WWHHWWHK"], "--threads", "1")
    summary = json.loads((out / "summary.json").read_text())
    assert summary["mode"] == "proteins_only"
    assert not (out / "all_mappings.bed").exists()
    mappings = rows(out / "proteins" / "mappings.tsv")
    found = {(r["peptide"], r["protein"], r["start"], r["end"], r["matched_sequence"]) for r in mappings}
    assert found == {
        ("PEPTIDER", "P1", "18", "25", "PEPTIDER"),
        ("PEPTIDER", "P2", "3", "10", "PEPTLDER"),  # I/L equivalent
        ("PEPTIDER", "P2", "14", "21", "PEPTIDER"),
        ("TAYIAK", "P1", "3", "8", "TAYIAK"),
        ("AAYLAK", "P3", "8", "13", "AAYIAK"),
    }
    peptides = {r["peptide"]: r for r in rows(out / "proteins" / "peptides.tsv")}
    assert peptides["PEPTIDER"]["proteins"] == "2"
    assert peptides["PEPTIDER"]["placements"] == "3"
    assert peptides["PEPTIDER"]["protein_ids"] == "P1;P2"
    assert peptides["WWHHWWHK"]["mapped"] == "no"
    assert [r["peptide"] for r in rows(out / "proteins" / "unmapped.tsv")] == ["WWHHWWHK"]
    stage = summary["stages"]["proteins"]
    assert stage["mapped_peptides"] == 3 and stage["placements"] == 5
    assert stage["single_protein_peptides"] == 2


def test_threads_give_identical_output(tmp_path):
    peptides = ["PEPTIDER", "TAYIAK", "AAYLAK", "GGPEPT", "KQR"]
    one = run(tmp_path, peptides, "--threads", "1", out="one")
    three = run(tmp_path, peptides, "--threads", "3", out="three")
    for name in ("mappings.tsv", "peptides.tsv", "unmapped.tsv"):
        assert (one / "proteins" / name).read_text() == (three / "proteins" / name).read_text()


def test_random_proteome_matches_brute_force(tmp_path):
    rng = random.Random(7)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    proteome = {f"R{i}": "".join(rng.choice(aa) for _ in range(rng.randint(30, 200))) for i in range(60)}
    seqs = list(proteome.values())
    peptides = set()
    for _ in range(300):
        s = rng.choice(seqs)
        a = rng.randrange(len(s) - 8)
        peptides.add(s[a : a + rng.randint(5, 8)].replace("I", "L") if rng.random() < 0.3 else s[a : a + rng.randint(5, 8)])
    peptides |= {"".join(rng.choice(aa) for _ in range(9)) for _ in range(50)}
    peptides = sorted(peptides)
    pep = tmp_path / "peptides.txt"
    pep.write_text("\n".join(peptides) + "\n")
    out = tmp_path / "out"
    map_peptides(peptides=pep, out=out, proteins=str(fasta(tmp_path, proteome)), threads=2)
    got = {(r["peptide"], r["protein"], int(r["start"])) for r in rows(out / "proteins" / "mappings.tsv")}
    expected = set()
    for peptide in peptides:
        key = peptide.replace("L", "I")
        for name, seq in proteome.items():
            text = seq.replace("L", "I")
            start = text.find(key)
            while start != -1:
                expected.add((peptide, name, start + 1))
                start = text.find(key, start + 1)
    assert got == expected


def test_genome_options_need_an_assembly(tmp_path, capsys):
    pep = tmp_path / "p.txt"
    pep.write_text("PEPTIDER\n")
    with pytest.raises(SystemExit):
        main(["--proteins", str(fasta(tmp_path)), "-p", str(pep), "--out", str(tmp_path / "o"), "--sensitive"])
    assert "--sensitive requires --assembly" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main(["-p", str(pep), "--out", str(tmp_path / "o2")])
    assert "--assembly, --proteins or both" in capsys.readouterr().err


def test_genome_and_proteins_in_one_run(tmp_path):
    protein = "MKTAYIAKQRSEDGHKLPEPTIDERWAK"
    assembly = tmp_path / "assembly.fa"
    assembly.write_text(">c1\nACGTACGTACGT" + encode(protein) + "TAAACGTACGTACGT\n")
    pep = tmp_path / "peptides.txt"
    pep.write_text("PEPTIDER\nTAYIAK\n")
    out = tmp_path / "both"
    summary = map_peptides(
        assembly, pep, out, proteins=str(fasta(tmp_path)), threads=1, exact_only=True
    )
    assert (out / "all_mappings.bed").exists()
    assert (out / "proteins" / "mappings.tsv").exists()
    assert summary["stages"]["proteins"]["mapped_peptides"] == 2
    assert summary["results"]["mapped_peptides"] == 2
    assert "protein_mapping_seconds" in summary["timings"]
