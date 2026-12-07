"""Release audit: independent completeness and failure-path checks."""

import csv
from itertools import combinations, product
import json
from pathlib import Path
import random
import subprocess
import sys

from Bio.Seq import Seq
import pysam
import pytest
from peplocus import map_peptides
from peplocus.cli import main, parser, validate_arguments
from peplocus.io import prepare_reference
from peplocus.search import make_automaton, search_path
from peplocus.junctions import Junction, splice_paths
from peplocus.sequence import translate
from test_mapping import encode, inputs

AA = set("ACDEFGHIKLMNPQRSTVWY")


def canon(s):
    return s.replace("L", "I")


def rc(s):
    return str(Seq(s).reverse_complement())


def full_translation(s, code=1):
    return str(Seq(s[: len(s) // 3 * 3]).translate(table=code))


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def key(r):
    return r["peptide"], r["strand"], tuple(map(tuple, json.loads(r["blocks"])))


def compatible(q, up, down):
    n = (
        (up[-1:] in {"K", "R"} and q[0] != "P")
        or q[0] == "M"
        or (up[-1:] == "M" and q[0] in "ACGPSTV")
    )
    c = down == "*" or (q[-1] in "KR" and down in AA - {"P"})
    return n and c


@pytest.mark.parametrize("code", [1, 2, 11])
def test_all_iupac_codons_against_biopython(code):
    dna = "".join("".join(x) for x in product("ACGTRYSWKMBDHVN", repeat=3))
    assert translate(dna, code) == full_translation(dna, code)


@pytest.mark.parametrize("chunk", [1, 2, 7, 31])
def test_random_six_frames_coordinates_and_contexts(tmp_path, chunk):
    rng = random.Random(774)
    dna = "".join(rng.choices("ACGTN", weights=[24, 24, 24, 24, 4], k=401))
    queries = set()
    for sequence in [dna, rc(dna)]:
        for frame in range(3):
            protein = full_translation(sequence[frame:])
            for start in range(0, len(protein), 5):
                q = protein[start : start + rng.randrange(1, 12)]
                if q and set(q) <= AA:
                    queries.add(q.replace("I", "L"))
    peptides = sorted(queries)
    fasta, peps = inputs(tmp_path, dna, peptides)
    map_peptides(fasta, peps, tmp_path / "out", threads=2, chunk_size=chunk)
    expected = {}
    for strand, sequence in [("+", dna), ("-", rc(dna))]:
        for frame in range(3):
            protein = full_translation(sequence[frame:])
            for q in peptides:
                for i in range(len(protein) - len(q) + 1):
                    target = protein[i : i + len(q)]
                    if canon(target) != canon(q):
                        continue
                    a, b = frame + 3 * i, frame + 3 * (i + len(q))
                    blocks = (
                        ((a, b),) if strand == "+" else ((len(dna) - b, len(dna) - a),)
                    )
                    up, down = (
                        protein[max(0, i - 2) : i],
                        protein[i + len(q) : i + len(q) + 1],
                    )
                    expected[q, strand, blocks] = (
                        target,
                        up,
                        down,
                        compatible(q, up, down),
                    )
    observed = {
        key(r): (
            r["matched_sequence"],
            r["upstream_aa"],
            r["downstream_aa"],
            r["query_tryptic"] == "True",
        )
        for r in rows(tmp_path / "out/mappings.tsv")
    }
    assert observed == expected


@pytest.mark.parametrize("strand", ["+", "-"])
def test_splice_completeness_against_full_transcript_chain_oracle(tmp_path, strand):
    protein = "RKMPEPTIDEKACDEFGHIKLMNPQRSTVWYKRACDEFGHIKAMPEPTIDEKA"
    coding = encode(protein)
    cuts = [20, 45, 77]
    intron = "GT" + "C" * 20 + "AG"
    dna = "N" * 12
    edges = []
    previous = 0
    for cut in cuts:
        dna += coding[previous:cut]
        a = len(dna)
        dna += intron
        edges.append((a, len(dna)))
        previous = cut
    dna += coding[previous:] + "N" * 12
    if strand == "-":
        dna = rc(dna)
        edges = sorted((len(dna) - b, len(dna) - a) for a, b in edges)
    queries = [protein[i : i + 13] for i in range(0, len(protein) - 12, 3)]
    fasta, peps = inputs(tmp_path, dna, queries)
    jfile = tmp_path / "j.tsv"
    jfile.write_text(
        "chrom\tstart\tend\tstrand\tsupport\n"
        + "".join(f"chr1\t{a}\t{b}\t{strand}\t2\n" for a, b in edges)
    )
    map_peptides(
        fasta,
        peps,
        tmp_path / "out",
        threads=1,
        junctions=jfile,
        max_paths_per_junction=0,
        chunk_size=13,
    )
    expected = set()
    for size in range(4):
        for chain in combinations(edges, size):
            starts = [0] + [b for a, b in chain]
            ends = [a for a, b in chain] + [len(dna)]
            segments = list(zip(starts, ends))
            if strand == "-":
                segments.reverse()
            sequence = "".join(
                dna[a:b] if strand == "+" else rc(dna[a:b]) for a, b in segments
            )
            boundaries = []
            total = 0
            for a, b in segments[:-1]:
                total += b - a
                boundaries.append(total)
            for frame in range(3):
                translated = full_translation(sequence[frame:])
                for q in queries:
                    for i in range(len(translated) - len(q) + 1):
                        if canon(translated[i : i + len(q)]) != canon(q):
                            continue
                        x, y = frame + 3 * i, frame + 3 * (i + len(q))
                        if not all(max(0, x - 6) < z < y + 3 for z in boundaries):
                            continue
                        offset = 0
                        blocks = []
                        for a, b in segments:
                            lo, hi = max(x, offset), min(y, offset + b - a)
                            if lo < hi:
                                blocks.append(
                                    (a + lo - offset, a + hi - offset)
                                    if strand == "+"
                                    else (b - hi + offset, b - lo + offset)
                                )
                            offset += b - a
                        expected.add((q, strand, tuple(sorted(blocks))))
    observed = {
        key(r) for r in rows(tmp_path / "out/mappings.tsv") if r["strand"] == strand
    }
    assert observed == expected


def test_api_alias_and_mandatory_il(tmp_path):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPAIDEK"])
    s = map_peptides(
        fasta,
        peps,
        tmp_path / "out",
        threads=1,
        rescue_one_edit=True,
        min_rescue_length=10,
    )
    assert s["stages"]["approximate_rescue"]["results"]["eligible_peptides"] == 0
    for kwargs in [
        {"min_rescue_length": 9, "rescue_min_length": 9},
        {"il_equivalent": False},
    ]:
        with pytest.raises(ValueError):
            map_peptides(fasta, peps, tmp_path / "bad", **kwargs)


@pytest.mark.parametrize("code", [999, 27, 28, 31])
def test_translation_codes_fail_before_creating_output(tmp_path, code):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])
    with pytest.raises(SystemExit) as result:
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(peps),
                "--out",
                str(tmp_path / "out"),
                "--genetic-code",
                str(code),
            ]
        )
    assert result.value.code == 2
    assert not (tmp_path / "out").exists()


def test_missing_optional_input_fails_before_reference_index(tmp_path):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])
    assert (
        main(
            [
                "-a",
                str(fasta),
                "-p",
                str(peps),
                "-g",
                str(tmp_path / "absent"),
                "--out",
                str(tmp_path / "out"),
            ]
        )
        == 2
    )
    assert not (tmp_path / "out").exists()


def test_single_worker_failure_closes_reference_and_cleans_lock(tmp_path, monkeypatch):
    from peplocus import pipeline, search

    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])

    def fail(task):
        raise ValueError("injected search failure")

    monkeypatch.setattr(pipeline, "search_chunk", fail)
    with pytest.raises(ValueError, match="injected"):
        map_peptides(fasta, peps, tmp_path / "out", threads=1)
    assert search._WORKER is None
    assert not (tmp_path / "out/.peplocus.lock").exists()
    assert not (tmp_path / "out/summary.json").exists()


def test_verifier_rejects_partial_codons_and_false_indel_ranges(tmp_path):
    fasta, peps = inputs(
        tmp_path, "N" * 12 + encode("MPEPTIDEK") + "N" * 12, ["MPEPAIDEK"]
    )
    map_peptides(fasta, peps, tmp_path / "out", threads=1, rescue_one_edit=True)
    original = rows(tmp_path / "out/rescue/mappings.tsv")
    assert original
    for name in ["partial", "range"]:
        r = dict(original[0])
        if name == "partial":
            blocks = json.loads(r["blocks"])
            blocks[-1][1] += 1
            r["blocks"] = json.dumps(blocks)
            r["end"] = str(blocks[-1][1])
        else:
            r["edit_position_max"] = "999"
        bad = tmp_path / f"{name}.tsv"
        with bad.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=list(r), delimiter="\t")
            writer.writeheader()
            writer.writerow(r)
        assert main(["verify", "-a", str(fasta), "--mappings", str(bad)]) == 2


def test_spawn_multiprocessing_matches_single_worker(tmp_path):
    fasta, peps = inputs(
        tmp_path,
        "N" * 15 + encode("RKACDEFGHIEA") + "N" * 15,
        ["ACDEFGHIK", "ACDEFGHIE"],
    )
    script = tmp_path / "spawn_check.py"
    script.write_text(
        """import multiprocessing\nfrom peplocus import map_peptides\nif __name__ == '__main__':\n    multiprocessing.set_start_method('spawn',force=True)\n    import sys\n    map_peptides(sys.argv[1],sys.argv[2],sys.argv[3],threads=2,chunk_size=17,rescue_one_edit=True)\n"""
    )
    subprocess.run(
        [sys.executable, str(script), str(fasta), str(peps), str(tmp_path / "spawn")],
        check=True,
        timeout=60,
    )
    map_peptides(
        fasta, peps, tmp_path / "single", threads=1, chunk_size=17, rescue_one_edit=True
    )
    for name in [
        "all_mappings.bed",
        "tryptic_mappings.bed",
        "mappings.tsv",
        "peptides.tsv",
        "unmapped.tsv",
        "rescue/all_mappings.bed",
        "rescue/tryptic_mappings.bed",
        "rescue/mappings.tsv",
    ]:
        assert (tmp_path / "spawn" / name).read_bytes() == (
            tmp_path / "single" / name
        ).read_bytes()


def test_public_assembly_keyword_and_legacy_genome_alias(tmp_path):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])
    a = map_peptides(assembly=fasta, peptides=peps, out=tmp_path / "a", threads=1)
    b = map_peptides(genome=fasta, peptides=peps, out=tmp_path / "b", threads=1)
    assert a["results"] == b["results"]
    with pytest.raises(ValueError, match="legacy alias"):
        map_peptides(assembly=fasta, genome=fasta, peptides=peps, out=tmp_path / "bad")
    with pytest.raises(ValueError, match="required"):
        map_peptides(peptides=peps, out=tmp_path / "bad")


@pytest.mark.parametrize("bad_blocks", ["[3]", '[[0,"3"]]', "null"])
def test_verifier_rejects_malformed_block_types(tmp_path, bad_blocks):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])
    path = tmp_path / "bad.tsv"
    with path.open("w") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["peptide", "chrom", "strand", "blocks", "matched_sequence"])
        writer.writerow(["MPEPTIDEK", "chr1", "+", bad_blocks, "MPEPTIDEK"])
    assert main(["verify", "-a", str(fasta), "--mappings", str(path)]) == 2


def test_private_store_uncommitted_updates_are_visible(tmp_path):
    from peplocus.output import HitStore
    from peplocus.digestion import compare_contexts

    store = HitStore(tmp_path / "scratch.sqlite", ["ACDEFGK"])
    try:
        row = (
            0,
            "c",
            "+",
            ((0, 21),),
            "ACDEFGK",
            "genome",
            0,
            "",
            compare_contexts("ACDEFGK", "ACDEFGK", "RK", "A"),
        )
        store.add([row])
        store.add([row])
        assert store.connection.in_transaction
        assert store.mapped() == {0} and store.counts() == ({0: 1}, {0: 1})
    finally:
        store.close()


@pytest.mark.parametrize(
    "modified",
    [
        "K.M[Oxidation (M)]PEPTIDEK.R",
        "_(Acetyl (Protein N-term))M(Oxidation (M))PEPTIDEK_",
        "M[outer [inner]]PEPTIDEK",
    ],
)
def test_nested_modifications_preserve_peptide_identity(modified):
    from peplocus.io import normalize_peptide

    assert normalize_peptide(modified) == "MPEPTIDEK"


@pytest.mark.parametrize(
    "modified",
    ["M[wrong)PEPTIDEK", "M[openPEPTIDEK", "n[43]MPEPTIDEK", "MPEPTIDEKc[17]"],
)
def test_ambiguous_or_unbalanced_markup_is_not_silently_mapped(modified):
    from peplocus.io import normalize_peptide

    with pytest.raises(ValueError):
        normalize_peptide(modified)


def test_unmodified_column_preferred_over_terminal_markup(tmp_path):
    from peplocus.io import read_peptides

    path = tmp_path / "peptides.tsv"
    path.write_text("Modified sequence\tPeptide Sequence\nn[43]MPEPTIDEK\tMPEPTIDEK\n")
    assert read_peptides(path)[0] == ["MPEPTIDEK"]
