"""Independent-oracle and public-interface tests for adjacent-transposition rescue."""

import csv
from itertools import product
import json
import random

import pytest
from peplocus.cli import main, parser
from peplocus.swap import (
    adjacent_transposition,
    make_swap_automaton,
    swap_candidates,
    RescueAutomata,
)
from peplocus.rescue import make_rescue_automaton, protein_candidates
from peplocus.sequence import reverse_complement
from test_mapping import encode, inputs


def oracle(q, t):
    q = q.replace("I", "L")
    t = t.replace("I", "L")
    if len(q) != len(t) or set(t) - set("ACDEFGHIKLMNPQRSTVWY"):
        return False
    differences = [i for i in range(len(q)) if q[i] != t[i]]
    return (
        len(differences) == 2
        and differences[1] == differences[0] + 1
        and q[differences[0]] == t[differences[1]]
        and q[differences[1]] == t[differences[0]]
    )


def test_exhaustive_swap_verifier():
    for length in range(3, 6):
        strings = ["".join(x) for x in product("ACD", repeat=length)]
        for q in strings:
            expected = {
                q[:i] + q[i + 1] + q[i] + q[i + 2 :] for i in range(length - 1)
            } - {q}
            for t in strings:
                d = adjacent_transposition(q, t)
                assert bool(d) == (t in expected)
                if d:
                    assert d["edit_distance"] == 2 and "2X" in d["alignment_cigar"]


@pytest.mark.parametrize("length", [7, 9, 11, 12, 15, 24])
def test_mixed_index_against_brute_force(length):
    rng = random.Random(length)
    parents = ["".join(rng.choices("ACDEFGHIKLMPQ", k=length)) for _ in range(12)]
    queries = []
    for p in parents:
        middle = length // 2 - 1
        queries.append(p[:middle] + p[middle + 1] + p[middle] + p[middle + 2 :])
    reference = "*".join(parents + queries) + "X" + parents[0]
    a = make_swap_automaton(queries, range(len(queries)))
    got = {
        (pid, start) for pid, start, t, edit in swap_candidates(reference, a, queries)
    }
    expected = {
        (pid, start)
        for pid, q in enumerate(queries)
        for start in range(len(reference) - length + 1)
        if oracle(q, reference[start : start + length])
    }
    assert got == expected


def test_no_zero_edit_il_identity_or_multiple_edits():
    for q, t in [
        ("MLILK", "MILLK"),
        ("AAAA", "AAAA"),
        ("ACDE", "ACXE"),
        ("ACDE", "CAED"),
        ("ACDE", "ADCEK"),
    ]:
        assert adjacent_transposition(q, t) is None
    assert adjacent_transposition("ACDE", "ADCE")["edit_query_position"] == 2
    assert adjacent_transposition("AILK", "ALIK", False)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("frame", [0, 1, 2])
@pytest.mark.parametrize("target", ["MPEPTIDEK", "MPEPTIDEKAAK"])
def test_cli_swap_both_algorithms_strands_frames_chunks(
    tmp_path, strand, frame, target
):
    p = len(target) // 2 - 1
    q = target[:p] + target[p + 1] + target[p] + target[p + 2 :]
    coding = encode(target) + "TAA"
    if strand == "-":
        coding = reverse_complement(coding)
    fasta, peps = inputs(tmp_path, "N" * (23 + frame) + coding + "N" * 50, [q])
    out = tmp_path / "out"
    assert (
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(peps),
                "--out",
                str(out),
                "--swap",
                "--threads",
                "2",
                "--chunk-size",
                "11",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    assert any(r["strand"] == strand and r["matched_sequence"] == target for r in rows)
    assert all(
        r["edit_type"] == "adjacent_transposition" and r["edit_distance"] == "2"
        for r in rows
    )
    assert (
        main(
            ["verify", "-a", str(fasta), "--mappings", str(out / "rescue/mappings.tsv")]
        )
        == 0
    )
    summary = json.loads((out / "summary.json").read_text())
    assert summary["stages"]["approximate_rescue"]["minimum_length"] == 9
    assert summary["stages"]["approximate_rescue"]["enabled_operations"] == [
        "substitution",
        "insertion",
        "deletion",
        "adjacent_transposition",
    ]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_splice_split_codon_swap_and_exact_first(tmp_path, strand):
    target = "MPEPTIDEKAAK"
    p = 5
    q = target[:p] + target[p + 1] + target[p] + target[p + 2 :]
    dna = encode(target)
    cut = 16
    intron = "GT" + "C" * 24 + "AG"
    dna = "N" * 30 + dna[:cut] + intron + dna[cut:] + "TAA" + "N" * 30
    a, b = 30 + cut, 30 + cut + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        a, b = len(dna) - b, len(dna) - a
    fasta, peps = inputs(tmp_path, dna, [target, q, "ACDEFGHK"])
    junction = tmp_path / "junctions.tsv"
    junction.write_text(
        f"chrom\tstart\tend\tstrand\tsupport\nchr1\t{a}\t{b}\t{strand}\t2\n"
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(peps),
                "--out",
                str(out),
                "--junctions",
                str(junction),
                "--swap",
                "--threads",
                "1",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["peptide"] == q
        and len(json.loads(r["blocks"])) == 2
        and r["matched_sequence"] == target
        for r in rows
    )
    assert all(r["peptide"] != target for r in rows)
    peptides = {
        r["peptide"]: r
        for r in csv.DictReader((out / "peptides.tsv").open(), delimiter="\t")
    }
    assert peptides[target]["rescue_status"] == "not_applicable_exact_match"
    assert peptides["ACDEFGHK"]["rescue_status"] == "not_eligible_short"


def test_combined_modes_are_union_and_exact_outputs_unchanged(tmp_path):
    q = "MPEPTIDEK"
    fasta, peps = inputs(
        tmp_path,
        "N" * 24
        + encode("MPEPAIDEK")
        + "TAA"
        + "N" * 40
        + encode("MPETPIDEK")
        + "TAA"
        + "N" * 40,
        [q],
    )
    results = []
    exact = []
    for name, flags in [
        ("edit", ["--one-edit"]),
        ("swap", ["--swap"]),
        ("both", ["--one-edit", "--swap"]),
    ]:
        out = tmp_path / name
        assert (
            main(
                [
                    "-a",
                    str(fasta),
                    "-p",
                    str(peps),
                    "--out",
                    str(out),
                    "--threads",
                    "1",
                    *flags,
                ]
            )
            == 0
        )
        rows = list(
            csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t")
        )
        results.append(
            {(r["chrom"], r["strand"], r["blocks"], r["edit_type"]) for r in rows}
        )
        exact.append((out / "all_mappings.bed").read_bytes())
    assert results[0] and results[1] and results[2] == results[0] | results[1]
    assert exact[0] == exact[1] == exact[2]


def test_exact_nontryptic_location_disables_swaps(tmp_path):
    q = "ACDEFGHKA"
    target = "ACDFEGHKA"
    fasta, peps = inputs(
        tmp_path, "N" * 24 + encode(q) + "N" * 40 + encode(target) + "N" * 40, [q]
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(peps),
                "--out",
                str(out),
                "--swap",
                "--one-edit",
                "--threads",
                "1",
            ]
        )
        == 0
    )
    assert not (out / "rescue").exists()
    assert (
        json.loads((out / "summary.json").read_text())["stages"]["approximate_rescue"][
            "results"
        ]["eligible_peptides"]
        == 0
    )


def test_terminal_swap_uses_query_and_reference_contexts():
    from peplocus.digestion import protein_context

    q = "ACDEFGHEK"
    target = "ACDEFGHKE"
    seq = "R" + target + "A"
    d = adjacent_transposition(q, target)
    assert d is not None
    c = protein_context(seq, 1, 1 + len(target), q)
    assert (
        c["query_tryptic"]
        and not c["reference_tryptic"]
        and c["c_cleavage_change"] == "gained"
    )


def test_aliases_and_api_swap(tmp_path):
    opts = ["-a", "g", "-p", "p", "--out", "o"]
    assert parser().parse_args(opts + ["--one-edit"]).rescue_one_edit
    assert parser().parse_args(opts + ["--rescue-one-edit"]).rescue_one_edit
    from peplocus import map_peptides

    fasta, peps = inputs(
        tmp_path, "N" * 24 + encode("MPEPTIDEK") + "TAA" + "N" * 24, ["MPETPIDEK"]
    )
    result = map_peptides(
        fasta, peps, tmp_path / "api", swap=True, one_edit=True, threads=1
    )
    assert (
        result["stages"]["approximate_rescue"]["results"]["adjacent_transposition_loci"]
        > 0
    )


def test_private_sqlite_uses_local_scratch_and_cleans_up(tmp_path, monkeypatch):
    from peplocus.output import HitStore

    scratch = tmp_path / "node_scratch"
    scratch.mkdir()
    monkeypatch.setenv("SLURM_TMPDIR", str(scratch))
    requested = tmp_path / "shared_output" / "private.sqlite"
    store = HitStore(requested, ["ACDEFGHK"])
    actual = __import__("pathlib").Path(
        store.connection.execute("pragma database_list").fetchone()[2]
    )
    assert actual.is_relative_to(scratch) and actual.exists() and not requested.exists()
    assert store.connection.execute("pragma integrity_check").fetchone()[0] == "ok"
    store.close()
    assert not actual.exists()


def test_homopolymer_swap_index_is_empty():
    assert make_swap_automaton(["AAAAAAAAA", "LLLLLLLLLLLL"], [0, 1]) is None
    assert not RescueAutomata(None, None)
