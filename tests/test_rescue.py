"""Independent edit-distance and full-genome oracle tests for one-edit rescue."""

import csv
from itertools import product
import json
import random
import re

from Bio.Seq import translate as bio_translate
import pytest

from peplocus.cli import main
from peplocus.rescue import one_edit, make_rescue_automaton, protein_candidates
from peplocus.sequence import reverse_complement
from test_mapping import encode, inputs


def distance(a, b):
    previous = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        current = [i]
        for j, y in enumerate(b, 1):
            current.append(
                min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + (x != y))
            )
        previous = current
    return previous[-1]


def check_cigar(query, target, details, il=False):
    a = b = edits = 0
    for count, operation in re.findall(r"(\d+)([=XID])", details["alignment_cigar"]):
        count = int(count)
        if operation == "=":
            q, t = query[a : a + count], target[b : b + count]
            assert (q.replace("L", "I") if il else q) == (
                t.replace("L", "I") if il else t
            )
            a += count
            b += count
        elif operation == "X":
            a += count
            b += count
            edits += count
        elif operation == "I":
            a += count
            edits += count
        else:
            b += count
            edits += count
    assert (a, b, edits) == (len(query), len(target), 1)


def test_alignment_against_exhaustive_dynamic_programming():
    for length in range(2, 5):
        for letters in product("ACD", repeat=length):
            query = "".join(letters)
            for size in (length - 1, length, length + 1):
                for target_letters in product("ACD", repeat=size):
                    target = "".join(target_letters)
                    result = one_edit(query, target)
                    assert (result is not None) == (distance(query, target) == 1), (
                        query,
                        target,
                        result,
                    )
                    if result:
                        check_cigar(query, target, result)


@pytest.mark.parametrize("target", ["MPEPTIDE*", "MPEPTIDEX", "MPEPTIDEZ", "MPEPTIDEB"])
def test_stop_and_ambiguous_reference_not_rescued(target):
    assert one_edit("MPEPTIDEK", target) is None


def test_il_does_not_spend_edit_budget():
    assert one_edit("LILK", "IIIK", True) is None
    result = one_edit("LILR", "IIIK", True)
    assert result and result["edit_type"] == "substitution"
    check_cigar("LILR", "IIIK", result, True)
    assert one_edit("LILR", "IIIK", False) is None


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("frame", [0, 1, 2])
@pytest.mark.parametrize("kind", ["substitution", "insertion", "deletion"])
def test_rescue_end_to_end_all_frames_and_edit_types(tmp_path, strand, frame, kind):
    target = "MPEPTIDEK"
    query = {
        "substitution": "MPEPAIDEK",
        "insertion": "MPEPWTIDEK",
        "deletion": "MPEPIDEK",
    }[kind]
    coding = encode(target)
    if strand == "-":
        coding = reverse_complement(coding)
    dna = "N" * (23 + frame) + coding + "N" * 40
    fasta, peps = inputs(tmp_path, dna, [query])
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--out",
                str(out),
                "--threads",
                "2",
                "--chunk-size",
                "11",
                "--rescue-one-edit",
                "--min-rescue-length",
                "2",
                "--igv-display-bed",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    matches = [
        r
        for r in rows
        if r["strand"] == strand
        and r["matched_sequence"] == target
        and json.loads(r["blocks"]) == [[23 + frame, 23 + frame + 27]]
    ]
    assert len(matches) == 1
    assert matches[0]["edit_type"] == kind
    assert (out / "all_mappings.bed").read_text() == ""
    assert (
        main(
            [
                "verify",
                "--genome",
                str(fasta),
                "--mappings",
                str(out / "rescue/mappings.tsv"),
            ]
        )
        == 0
    )
    assert (out / "rescue/mappings.igv_display.bed").read_text().startswith("track ")


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("query", ["MPEPAIDEK", "MPEPWTIDEK", "MPEPIDEK"])
def test_spliced_split_codon_rescue_and_exact_first(tmp_path, strand, query):
    target = "MPEPTIDEK"
    coding = encode(target)
    cut = 13
    intron = "GT" + "C" * 24 + "AG"
    dna = "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30
    a, b = 30 + cut, 30 + cut + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        a, b = len(dna) - b, len(dna) - a
    fasta, peps = inputs(tmp_path, dna, [target, query, "ACD"])
    junction = tmp_path / "junctions.tsv"
    junction.write_text(
        f"chrom\tstart\tend\tstrand\tsupport\nchr1\t{a}\t{b}\t{strand}\t2\n"
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--out",
                str(out),
                "--junctions",
                str(junction),
                "--rescue-one-edit",
                "--min-rescue-length",
                "7",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["peptide"] == query
        and r["matched_sequence"] == target
        and len(json.loads(r["blocks"])) == 2
        for r in rows
    )
    assert not any(r["peptide"] == target for r in rows)
    summaries = {
        r["peptide"]: r
        for r in csv.DictReader((out / "peptides.tsv").open(), delimiter="\t")
    }
    assert summaries[target]["rescue_status"] == "not_applicable_exact_match"
    assert summaries["ACD"]["rescue_status"] == "not_eligible_short"
    assert (
        main(
            [
                "verify",
                "--genome",
                str(fasta),
                "--mappings",
                str(out / "rescue/mappings.tsv"),
            ]
        )
        == 0
    )


def terminal_insertion_redundant(query, protein, start, target):
    """Independent policy oracle using mismatch counts, not rescue alignments."""
    if len(target) != len(query) - 1:
        return False
    extensions = []
    if query[:-1] == target and start + len(query) <= len(protein):
        extensions.append(protein[start : start + len(query)])
    if query[1:] == target and start:
        extensions.append(protein[start - 1 : start - 1 + len(query)])
    return any(
        not set(x) - set("ACDEFGHIKLMNPQRSTVWY")
        and sum(a != b for a, b in zip(query, x)) == 1
        for x in extensions
    )


def test_small_genome_matches_independent_six_frame_levenshtein_oracle(tmp_path):
    rng = random.Random(881)
    dna = "".join(rng.choices("ACGT", k=250)) + "N" * 6 + encode("MPEPTIDEK") + "N" * 9
    peptides = ["MPEPAIDEK", "MPEPWTIDEK", "MPEPIDEK", "MPEPTIDEK", "ACD"]
    fasta, peps = inputs(tmp_path, dna, peptides)
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--out",
                str(out),
                "--chunk-size",
                "37",
                "--rescue-one-edit",
                "--min-rescue-length",
                "2",
            ]
        )
        == 0
    )
    exact = {
        r["peptide"]
        for r in csv.DictReader((out / "mappings.tsv").open(), delimiter="\t")
    }
    expected = set()
    for strand, oriented in (("+", dna), ("-", reverse_complement(dna))):
        for frame in range(3):
            end = len(oriented) - (len(oriented) - frame) % 3
            protein = str(bio_translate(oriented[frame:end]))
            for peptide in peptides:
                if peptide in exact:
                    continue
                for start in range(len(protein)):
                    for size in (len(peptide) - 1, len(peptide), len(peptide) + 1):
                        target = protein[start : start + size]
                        if len(target) != size or set(target) - set(
                            "ACDEFGHIKLMNPQRSTVWY"
                        ):
                            continue
                        if distance(peptide, target) != 1:
                            continue
                        if terminal_insertion_redundant(
                            peptide, protein, start, target
                        ):
                            continue
                        a, b = frame + 3 * start, frame + 3 * (start + size)
                        block = (
                            (a, b) if strand == "+" else (len(dna) - b, len(dna) - a)
                        )
                        expected.add((peptide, strand, (block,), target))
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    actual = {
        (
            r["peptide"],
            r["strand"],
            tuple(map(tuple, json.loads(r["blocks"]))),
            r["matched_sequence"],
        )
        for r in rows
    }
    assert actual == expected


def test_rescue_disabled_or_no_eligible_preserves_exact_results(tmp_path):
    fasta, peps = inputs(
        tmp_path, "N" * 15 + encode("MPEPTIDEK") + "N" * 20, ["MPEPTIDEK", "ACD"]
    )
    for name, options in [
        ("default", []),
        ("enabled", ["--rescue-one-edit", "--min-rescue-length", "12"]),
    ]:
        assert (
            main(
                [
                    "--genome",
                    str(fasta),
                    "--peptides",
                    str(peps),
                    "--out",
                    str(tmp_path / name),
                    *options,
                ]
            )
            == 0
        )
    for name in ["all_mappings.bed", "tryptic_mappings.bed", "mappings.tsv"]:
        assert (tmp_path / "default" / name).read_bytes() == (
            tmp_path / "enabled" / name
        ).read_bytes()
    assert not (tmp_path / "default/rescue/mappings.tsv").exists()
    result = json.loads((tmp_path / "enabled/summary.json").read_text())["stages"][
        "one_edit_rescue"
    ]
    assert result["results"]["eligible_peptides"] == 0
    assert result["results"]["rescued_peptides"] == 0


def test_anchor_proposals_against_exhaustive_protein_window_oracle():
    queries = [
        "".join(q) for length in range(2, 5) for q in product("ACD", repeat=length)
    ]
    protein = "ACDACCDADCAACDDDACACD*ACDDAXACDACADDDACAC"
    automaton = make_rescue_automaton(queries, range(len(queries)))
    observed = {
        (pid, start, target)
        for pid, start, target, edit in protein_candidates(protein, automaton, queries)
    }
    expected = set()
    for pid, query in enumerate(queries):
        for start in range(len(protein)):
            for length in (len(query) - 1, len(query), len(query) + 1):
                target = protein[start : start + length]
                if (
                    len(target) == length
                    and not set(target) - set("ACD")
                    and distance(query, target) == 1
                ):
                    if not terminal_insertion_redundant(query, protein, start, target):
                        expected.add((pid, start, target))
    assert observed == expected


def test_rescue_verify_detects_corrupted_alignment_metadata(tmp_path):
    fasta, peps = inputs(
        tmp_path, "N" * 12 + encode("MPEPTIDEK") + "N" * 12, ["MPEPAIDEK"]
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--out",
                str(out),
                "--rescue-one-edit",
                "--min-rescue-length",
                "7",
            ]
        )
        == 0
    )
    path = out / "rescue/mappings.tsv"
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert rows
    rows[0]["alignment_cigar"] = "9="
    bad = out / "bad.tsv"
    with bad.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    assert main(["verify", "--genome", str(fasta), "--mappings", str(bad)]) == 2
