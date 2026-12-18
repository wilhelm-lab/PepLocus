"""A list mapped in chunks must give the files of a single run, byte for byte."""

import json
import random

import pytest

from peplocus import chunks, map_peptides, merge_results
from peplocus.cli import main, memory_option, parser
from peplocus.sequence import reverse_complement, translate

AA = "ACDEFGHIKLMNPQRSTVWY"
# Work done, not results: peptides in one index share seeds, separate chunks do not.
SEARCH_EFFORT = {
    "seed_occurrences",
    "swap_pattern_occurrences",
    "novel_seed_keys_capped",
    "novel_contigs_cached",
    "swap_automaton_bytes",
}
RESULTS = ("results", "tryptic_results", "assembly", "peptides")


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """Two contigs with repeats, dense junctions, and exact, edited, short and absent queries."""
    root = tmp_path_factory.mktemp("chunks")
    rng = random.Random(7)
    repeat = "".join(rng.choices("ACGT", k=600))
    contigs = {}
    for name in ("chr10", "chr2"):
        unique = ["".join(rng.choices("ACGT", k=3000)) for _ in range(3)]
        contigs[name] = unique[0] + repeat + unique[1] + reverse_complement(repeat) + unique[2]
    (root / "genome.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs.items()))
    queries, junctions = [], []
    for _ in range(1200):
        sequence = contigs[rng.choice(list(contigs))]
        if rng.random() < 0.5:
            sequence = reverse_complement(sequence)
        size = rng.choice([4, 7, 9, 12, 15, 24])
        start = rng.randrange(len(sequence) - 3 * size)
        peptide = translate(sequence[start : start + 3 * size], 1)
        if "*" in peptide:
            continue
        kind = rng.random()
        position = rng.randrange(1, size - 1)
        if kind < 0.25:
            peptide = peptide[:position] + rng.choice(AA) + peptide[position + 1 :]
        elif kind < 0.35:
            peptide = peptide[:position] + peptide[position + 1 :]
        elif kind < 0.45:
            peptide = peptide.replace("L", "I")
        elif kind < 0.5:
            peptide = "".join(rng.choices(AA, k=size))
        queries.append(peptide)
    for name, sequence in contigs.items():
        for donor in range(400, 8000, 45):
            for gap in (60, 75, 91):
                junctions.append((name, donor, donor + gap, rng.choice("+-")))
                left, right = sequence[donor - 18 : donor], sequence[donor + gap : donor + gap + 18]
                peptide = translate(left + right, 1)
                if "*" not in peptide and rng.random() < 0.5:
                    queries.append(peptide)
    queries += queries[:40]  # duplicate records
    with (root / "peptides.tsv").open("w") as handle:
        handle.write("sequence\tuncertain\n")
        for peptide in queries:
            spots = sorted(rng.sample(range(1, len(peptide) + 1), rng.choice([0, 1, 2])))
            handle.write(f"{peptide}\t{','.join(map(str, spots))}\n")
    with (root / "junctions.tsv").open("w") as handle:
        handle.write("chrom\tstart\tend\tstrand\tsupport\tsource\n")
        handle.writelines("\t".join(map(str, j)) + "\t5\tbam\n" for j in junctions)
    proteins = [
        translate(s[f : f + 3 * ((len(s) - f) // 3)], 1)
        for s in contigs.values()
        for f in range(3)
    ]
    pieces = [piece for p in proteins for piece in p.split("*") if len(piece) > 15]
    names = [f"p{rng.randrange(1000)}" for _ in pieces]
    names[3] = names[8]  # databases may repeat an identifier
    (root / "proteins.fa").write_text(
        "".join(f">{n} text\n{p}\n" for n, p in zip(names, pieces))
    )
    return root


def files(folder):
    return {
        str(path.relative_to(folder)): path.read_bytes()
        for path in sorted(folder.rglob("*"))
        if path.is_file() and path.suffix in {".bed", ".tsv"}
    }


def without_times(value):
    if isinstance(value, dict):
        return {
            k: without_times(v)
            for k, v in value.items()
            if k not in {"timings", "elapsed_seconds"} | SEARCH_EFFORT
        }
    return value


def assert_same(single, merged):
    a, b = files(single), files(merged)
    assert a.keys() == b.keys()
    for name in a:
        assert a[name] == b[name], name
    assert not list(merged.rglob("entry_numbers.txt"))
    a, b = (json.loads((x / "summary.json").read_text()) for x in (single, merged))
    for key in RESULTS:
        assert a.get(key) == b.get(key), key
    assert without_times(a["stages"]) == without_times(b["stages"])


CONFIGURATIONS = {
    "default": {},
    "sensitive": dict(sensitive=True, enzyme="none", igv_display_bed=True),
    "exact": dict(exact_only=True, min_length=6, enzyme="trypsin/p"),
    "splice": dict(junctions="junctions.tsv", igv_display_bed=True),
    "capped": dict(junctions="junctions.tsv", max_paths_per_junction=5, sensitive=True),
    "discovery": dict(discover_junctions=True, max_seed_hits=5),
    "uncertain": dict(uncertain_positions="uncertain", junctions="junctions.tsv"),
    "proteins": dict(proteins="proteins.fa"),
    "proteins_only": dict(proteins="proteins.fa", enzyme="none", assembly=None),
}


def prepare(data, options):
    options = dict(options, threads=1)
    for key in ("junctions", "proteins"):
        if key in options:
            options[key] = data / options[key]
    assembly = options.pop("assembly", data / "genome.fa")
    return assembly, data / "peptides.tsv", options


@pytest.mark.parametrize("name", CONFIGURATIONS)
@pytest.mark.parametrize("total", [2, 7])
def test_chunks_merge_to_the_single_run(data, tmp_path, name, total):
    assembly, peptides, options = prepare(data, CONFIGURATIONS[name])
    map_peptides(assembly, peptides, tmp_path / "single", **options)
    parts = []
    for index in range(1, total + 1):
        parts.append(tmp_path / f"part{index}")
        map_peptides(assembly, peptides, parts[-1], chunk=f"{index}/{total}", **options)
    merge_results(parts[::-1], tmp_path / "merged")  # any order of the parts
    assert_same(tmp_path / "single", tmp_path / "merged")
    if name == "capped":
        stages = json.loads((tmp_path / "merged/summary.json").read_text())["stages"]
        assert stages["splice_paths"]["splice_path_roots_capped"]


@pytest.mark.parametrize("name", ["default", "splice", "uncertain", "proteins"])
def test_memory_limit_splits_and_merges(data, tmp_path, monkeypatch, name):
    assembly, peptides, options = prepare(data, CONFIGURATIONS[name])
    map_peptides(assembly, peptides, tmp_path / "single", **options)
    monkeypatch.setattr(chunks, "memory_model", lambda args, bases: (0.5, 1000.0))
    summary = map_peptides(assembly, peptides, tmp_path / "split", max_memory="1.5G", **options)
    assert len(summary["chunks"]) > 1
    assert_same(tmp_path / "single", tmp_path / "split")
    assert not list((tmp_path / "split").glob(".work-*"))
    saved = json.loads((tmp_path / "split/summary.json").read_text())
    assert saved["parameters"]["out"] == str(tmp_path / "split")
    assert saved["parameters"]["chunk"] is None


def test_memory_limit_shares_annotation_and_respects_workers(data, tmp_path, monkeypatch):
    gtf = tmp_path / "models.gtf"
    with gtf.open("w") as handle:
        for i, start in enumerate(range(500, 7000, 400)):
            for a, b in ((start, start + 90), (start + 200, start + 290)):
                handle.write(
                    f'chr2\tx\tCDS\t{a}\t{b}\t.\t+\t0\tgene_id "g{i}"; transcript_id "t{i}";\n'
                )
    options = dict(gtf=gtf, threads=2)
    inputs = data / "genome.fa", data / "peptides.tsv"
    map_peptides(*inputs, tmp_path / "single", **options)
    monkeypatch.setattr(chunks, "memory_model", lambda args, bases: (0.5, 1000.0))
    map_peptides(*inputs, tmp_path / "split", max_memory="1.5G", **options)
    assert_same(tmp_path / "single", tmp_path / "split")


def test_large_limit_runs_once(data, tmp_path):
    inputs = data / "genome.fa", data / "peptides.tsv"
    map_peptides(*inputs, tmp_path / "single", threads=1)
    summary = map_peptides(*inputs, tmp_path / "limited", threads=1, max_memory="50G")
    assert "chunks" not in summary
    assert_same(tmp_path / "single", tmp_path / "limited")


def test_failure_in_a_chunk_publishes_nothing(data, tmp_path, monkeypatch):
    monkeypatch.setattr(chunks, "memory_model", lambda args, bases: (0.5, 1000.0))

    def fail(*_):
        raise ValueError("broken chunk")

    monkeypatch.setattr(chunks, "_map_chunk", fail)
    if chunks.multiprocessing.get_start_method() != "fork":
        pytest.skip("patch is not inherited")
    with pytest.raises(ValueError, match="broken chunk"):
        map_peptides(
            data / "genome.fa", data / "peptides.tsv", tmp_path / "o", threads=1, max_memory=1.5
        )
    assert {p.name for p in (tmp_path / "o").iterdir()} <= {".cache"}


def test_merge_refuses_incomplete_or_mixed_chunks(data, tmp_path):
    inputs = data / "genome.fa", data / "peptides.tsv"

    def part(name, chunk, **options):
        map_peptides(*inputs, tmp_path / name, chunk=chunk, threads=1, exact_only=True, **options)
        return tmp_path / name

    one, two, three = (part(f"p{i}", f"{i}/3") for i in (1, 2, 3))
    other_split = part("other", "2/4")
    other_enzyme = part("enzyme", "2/3", enzyme="none")
    other_evidence = part("evidence", "2/3", junctions=data / "junctions.tsv")
    whole = tmp_path / "whole"
    map_peptides(*inputs, whole, threads=1, exact_only=True)
    for parts, message in [
        ([one, three], "missing 1 of 3 chunks: 2"),
        ([one, two, two], "given twice"),
        ([one, other_split, three], "different peptide lists or splits"),
        ([one, other_enzyme, three], r"different settings \(enzyme\)"),
        ([one, other_evidence, three], "splice evidence"),
        ([one, whole], "not a chunk"),
        ([one, tmp_path / "absent"], "no summary.json"),
    ]:
        with pytest.raises(ValueError, match=message):
            merge_results(parts, tmp_path / "merged")
    assert main(["merge", "--out", str(tmp_path / "merged"), *map(str, (one, two, three))]) == 0
    assert files(whole) == files(tmp_path / "merged")
    with pytest.raises(ValueError, match="already contains"):
        merge_results([one, two, three], tmp_path / "merged")


def test_options(data, tmp_path, capsys):
    base = ["-a", "a", "-p", "p", "--out", "o"]
    assert parser().parse_args(base + ["--chunk", "3/10"]).chunk == (3, 10)
    assert parser().parse_args(base + ["--chunk-size", "5000"]).chunk is None
    for text, gigabytes in [("8G", 8), ("8", 8), ("512M", 0.5), ("1.5gb", 1.5), ("1T", 1024)]:
        assert memory_option(text) == gigabytes
    for bad in (["--chunk", "0/3"], ["--chunk", "4/3"], ["--chunk", "3"], ["--max-memory", "0"],
                ["--max-memory", "big"], ["--max-memory", "8G", "--chunk", "1/2"]):
        with pytest.raises(SystemExit):
            main(base + bad)
    capsys.readouterr()
    inputs = data / "genome.fa", data / "peptides.tsv"
    with pytest.raises(ValueError, match="too low"):
        map_peptides(*inputs, tmp_path / "low", max_memory="100M")
    with pytest.raises(ValueError, match="cannot split"):
        map_peptides(*inputs, tmp_path / "many", chunk="1/999999")


def test_memory_model_covers_measured_runs():
    """Measured peaks (GB): genome bases, peptides, workers, options, peak."""
    for bases, count, workers, extra, peak in [
        (0.441e9, 2918901, 8, [], 34.45),
        (0.441e9, 2918901, 16, [], 58.34),
        (0.441e9, 2918901, 4, [], 22.10),
        (0.441e9, 236631, 1, ["--sensitive"], 1.07),
        (0.441e9, 236631, 16, ["--sensitive"], 6.31),
        (0.441e9, 10000, 8, [], 0.33),
        (0.895e9, 2655862, 8, ["--sensitive"], 50.85),
        (4.226e9, 187369, 8, ["--sensitive"], 4.74),
        (2.183e9, 223529, 8, ["--sensitive"], 4.02),
        (0.438e9, 3976459, 8, ["--exact-only"], 7.68),
        (0.441e9, 236631, 8, ["--exact-only"], 1.07),
        (0.0040e9, 69838, 8, ["--sensitive"], 1.11),
    ]:
        args = parser().parse_args(
            ["-a", "a", "-p", "p", "--out", "o", "--threads", str(workers)] + extra
        )
        fixed, per_million = chunks.memory_model(args, bases)
        assert fixed + per_million * count / 1e6 >= peak
