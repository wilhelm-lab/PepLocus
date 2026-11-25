import csv
import gzip
import json
from pathlib import Path
import random
import subprocess
import sys

import pysam
import pytest
from Bio.Seq import translate as bio_translate

from peplocus.cli import main
from peplocus.io import read_peptides
from peplocus.junctions import Junction, splice_paths
from peplocus.sequence import reverse_complement, translate

CODONS = dict(
    zip(
        "ACDEFGHIKLMNPQRSTVWY",
        "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split(),
    )
)


def encode(peptide):
    return "".join(CODONS[a] for a in peptide)


def inputs(tmp_path, dna, peptides):
    fasta = tmp_path / "assembly.fa"
    fasta.write_text(
        ">chr1\n" + "\n".join(dna[i : i + 71] for i in range(0, len(dna), 71)) + "\n"
    )
    peps = tmp_path / "peptides.txt"
    peps.write_text("sequence\n" + "\n".join(peptides) + "\n")
    return fasta, peps


def run(tmp_path, dna, peptides, extra=(), name="out"):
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
    with (out / "mappings.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return rows, json.loads((out / "summary.json").read_text())


def make_bam(path, dna, introns, strand="+", reads=2, tagged=True):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(dna)}],
    }
    # introns = start,end; fixed 12-nt outer anchors and exact intervening exons
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for number in range(reads):
            record = pysam.AlignedSegment()
            record.query_name = f"read{number}"
            record.flag = 0 if strand == "+" else 16
            record.reference_id = 0
            record.reference_start = introns[0][0] - 12
            record.mapping_quality = 60
            cigar = [(0, 12)]
            for i, (a, b) in enumerate(introns):
                cigar.append((3, b - a))
                cigar.append(
                    (0, (introns[i + 1][0] - b) if i + 1 < len(introns) else 12)
                )
            record.cigartuples = cigar
            record.query_sequence = "A" * sum(size for op, size in cigar if op == 0)
            record.query_qualities = pysam.qualitystring_to_array(
                "I" * len(record.query_sequence)
            )
            if tagged:
                record.set_tag("XS", strand)
            bam.write(record)


def test_vector_translation_matches_biopython():
    rng = random.Random(5)
    dna = "".join(rng.choices("ACGTRYSWKMBDHVN", k=3000))
    for table in (1, 2, 11):
        assert translate(dna, table) == bio_translate(dna, table=table)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
def test_chunk_boundaries_and_strands(tmp_path, strand, phase):
    pep = "MPEPTIDEK"
    encoded = encode(pep)
    if strand == "-":
        encoded = reverse_complement(encoded)
    dna = "N" * (31 + phase) + encoded + "N" * 50
    rows, stats = run(tmp_path, dna, [pep], ["--chunk-size", "17", "--threads", "2"])
    hits = [r for r in rows if r["strand"] == strand]
    assert len(hits) == 1
    assert json.loads(hits[0]["blocks"]) == [[31 + phase, 31 + phase + 3 * len(pep)]]
    assert stats["results"]["mapped_peptides"] == 1
    assert not (tmp_path / "assembly.fa.fai").exists()


def test_overlapping_hits_and_il_policy(tmp_path):
    rows, stats = run(
        tmp_path,
        encode("AAAAAA") + "N" * 9 + encode("LILK"),
        ["AAAA", "LILK", "IIIK"],
        ["--il-equivalent"],
    )
    assert sum(r["peptide"] == "AAAA" and r["strand"] == "+" for r in rows) == 3
    assert any(
        r["peptide"] == "IIIK" and r["match_type"] == "il_equivalent" for r in rows
    )
    assert any(r["peptide"] == "LILK" and r["match_type"] == "exact" for r in rows)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
def test_bam_split_codons(tmp_path, strand, phase):
    pep = "MPEPTIDEK"
    coding = encode(pep)
    cut = 12 + phase
    intron = "GT" + "C" * 24 + "AG"
    dna = "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30
    a, b = 30 + cut, 30 + cut + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        a, b = len(dna) - b, len(dna) - a
    bam = tmp_path / "reads.bam"
    make_bam(bam, dna, [(a, b)], strand, tagged=False)
    rows, stats = run(tmp_path, dna, [pep], ["--bam", bam])
    matches = [
        r for r in rows if r["strand"] == strand and r["mapping_type"] == "spliced"
    ]
    assert len(matches) == 1
    assert matches[0]["junction_support_reads"] == "2"
    assert matches[0]["splice_motifs"] == "GT-AG"
    assert stats["stages"]["bam"]["junctions_retained"] == 1


@pytest.mark.parametrize("strand", ["+", "-"])
def test_microexon_two_junctions(tmp_path, strand):
    pep = "MPEPTIDEK"
    coding = encode(pep)
    intron = "GT" + "C" * 24 + "AG"
    # 4-nt microexon, with codons split across each of its boundaries.
    dna = (
        "N" * 30
        + coding[:10]
        + intron
        + coding[10:14]
        + intron
        + coding[14:]
        + "N" * 30
    )
    introns = [(40, 68), (72, 100)]
    if strand == "-":
        dna = reverse_complement(dna)
        introns = sorted((len(dna) - b, len(dna) - a) for a, b in introns)
    jfile = tmp_path / "junctions.tsv"
    jfile.write_text(
        "chrom\tstart\tend\tstrand\tsupport\n"
        + "".join(f"chr1\t{a}\t{b}\t{strand}\t2\n" for a, b in introns)
    )
    rows, _ = run(tmp_path, dna, [pep], ["--junctions", jfile])
    matches = [
        r for r in rows if r["strand"] == strand and len(json.loads(r["blocks"])) == 3
    ]
    assert len(matches) == 1


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
def test_novel_single_intron(tmp_path, strand, phase):
    pep = "MPEPTIDEKQ"
    coding = encode(pep)
    cut = 12 + phase
    intron = "GT" + "C" * 24 + "AG"
    dna = "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30
    if strand == "-":
        dna = reverse_complement(dna)
    rows, stats = run(
        tmp_path,
        dna,
        [pep],
        ["--discover-junctions", "--discovery-min-length", "8", "--max-intron", "100"],
    )
    matches = [r for r in rows if r["strand"] == strand and r["evidence"] == "novel"]
    assert len(matches) == 1
    assert sum(b - a for a, b in json.loads(matches[0]["blocks"])) == 3 * len(pep)


def test_input_formats(tmp_path):
    files = {
        "a.txt": "sequence\nMPEPTIDEK\nMPEPTIDEK\n",
        "a.tsv": "id\tsequence\n1\tMPEPTIDEK\n",
        "a.csv": "sequence,score\nMPEPTIDEK,1\n",
        "a.fa": ">a\nMPEP\nTIDEK\n",
        "mods.txt": "K.M[+15.99]PEPTIDEK.R\n",
    }
    for name, data in files.items():
        path = tmp_path / name
        path.write_text(data)
        assert read_peptides(path)[0] == ["MPEPTIDEK"]
    bad = tmp_path / "bad.txt"
    bad.write_text("PEPTXDE\n")
    with pytest.raises(ValueError, match="invalid peptide"):
        read_peptides(bad)


def test_empty_hits_and_existing_output(tmp_path):
    rows, stats = run(tmp_path, "N" * 60, ["MPEPTIDEK"])
    assert rows == []
    assert stats["results"]["unmapped_peptides"] == 1
    assert (
        main(
            [
                "--genome",
                str(tmp_path / "assembly.fa"),
                "--peptides",
                str(tmp_path / "peptides.txt"),
                "--out",
                str(tmp_path / "out"),
            ]
        )
        == 2
    )


def test_gzip_reference_and_verify(tmp_path):
    fasta, peps = inputs(tmp_path, "N" * 10 + encode("MPEPTIDEK"), ["MPEPTIDEK"])
    compressed = tmp_path / "assembly.fa.gz"
    with gzip.open(compressed, "wt") as handle:
        handle.write(fasta.read_text())
    out = tmp_path / "out"
    assert (
        main(["--genome", str(compressed), "--peptides", str(peps), "--out", str(out)])
        == 0
    )
    assert (
        main(
            [
                "verify",
                "--genome",
                str(compressed),
                "--mappings",
                str(out / "mappings.tsv"),
            ]
        )
        == 0
    )
    content = (out / "mappings.tsv").read_text().replace("[[10,37]]", "[[9,36]]")
    (out / "corrupted.tsv").write_text(content)
    assert (
        main(
            [
                "verify",
                "--genome",
                str(compressed),
                "--mappings",
                str(out / "corrupted.tsv"),
            ]
        )
        == 2
    )


def test_independent_random_six_frame_oracle(tmp_path):
    # Independent reference uses Biopython plus str.find, not the mapping engine.
    rng = random.Random(711)
    dna = "".join(rng.choices("ACGT", k=8000))
    peptides = []
    for oriented in (dna, reverse_complement(dna)):
        for frame in range(3):
            protein = str(
                bio_translate(
                    oriented[frame : len(oriented) - (len(oriented) - frame) % 3]
                )
            )
            candidates = [
                protein[i : i + 7]
                for i in range(0, len(protein) - 7, 11)
                if "*" not in protein[i : i + 7]
            ]
            peptides.extend(rng.sample(candidates, 15))
    peptides = list(dict.fromkeys(peptides))
    rows, _ = run(tmp_path, dna, peptides, ["--chunk-size", "137", "--threads", "2"])
    observed = {
        (r["peptide"], r["strand"], tuple(map(tuple, json.loads(r["blocks"]))))
        for r in rows
    }
    expected = set()
    for strand, oriented in (("+", dna), ("-", reverse_complement(dna))):
        for frame in range(3):
            protein = str(
                bio_translate(
                    oriented[frame : len(oriented) - (len(oriented) - frame) % 3]
                )
            )
            for peptide in peptides:
                offset = protein.find(peptide)
                while offset >= 0:
                    a, b = frame + 3 * offset, frame + 3 * (offset + len(peptide))
                    block = (a, b) if strand == "+" else (len(dna) - b, len(dna) - a)
                    expected.add((peptide, strand, (block,)))
                    offset = protein.find(peptide, offset + 1)
    assert observed == expected


def test_duplicate_fasta_ids_fail(tmp_path):
    fasta = tmp_path / "duplicate.fa"
    fasta.write_text(">same\nACGT\n>same\nACGT\n")
    peps = tmp_path / "p.txt"
    peps.write_text("MPEPTIDEK\n")
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--out",
                str(tmp_path / "out"),
            ]
        )
        == 2
    )
    assert not (tmp_path / "out/summary.json").exists()


def test_discovery_repeat_limit_reported(tmp_path):
    # Each terminal seed occurs more often than allowed, so completeness is flagged.
    dna = (
        "N" * 30 + encode("MPEPMPEPMPEP") + "N" * 30 + encode("IDEKIDEKIDEK") + "N" * 30
    )
    _, stats = run(
        tmp_path,
        dna,
        ["MPEPIDEK"],
        ["--discover-junctions", "--discovery-min-length", "8", "--max-seed-hits", "1"],
    )
    assert stats["results"]["novel_search_limited_peptides"] == 1
    assert stats["stages"]["novel_discovery"]["novel_seed_keys_capped"] >= 1
    lines = (tmp_path / "out/unmapped.tsv").read_text().splitlines()
    assert lines[1].endswith("\t1")


def test_bam_filters_and_mixed_strand_tags(tmp_path):
    from peplocus.io import prepare_reference
    from peplocus.junctions import extract_bam

    dna = "A" * 30 + "GT" + "C" * 24 + "AG" + "A" * 30
    fasta, _ = inputs(tmp_path, dna, ["MPEPTIDEK"])
    bam = tmp_path / "mixed.bam"
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(dna)}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as handle:
        for i in range(6):
            r = pysam.AlignedSegment()
            r.query_name = f"r{i}"
            r.reference_id = 0
            r.reference_start = 18
            r.mapping_quality = 0 if i == 2 else 60
            r.flag = {3: 256, 4: 1024, 5: 2048}.get(i, 0)
            r.cigartuples = [(0, 12), (3, 28), (0, 12)]
            r.query_sequence = "A" * 24
            if i == 0:
                r.set_tag("XS", "+")
            handle.write(r)
    genome, index, lengths = prepare_reference(fasta, tmp_path / "cache")
    with pysam.FastaFile(genome, filepath_index=index) as ref:
        js, stats = extract_bam(bam, ref, lengths)
    assert len(js) == 1
    assert js[0].support == 2
    assert js[0].strand == "+"


def test_splice_path_cap_is_visible():
    from collections import Counter

    stats = Counter()
    junctions = [
        Junction("chr1", 30, 60, "+", 2),
        Junction("chr1", 63, 90, "+", 2),
        Junction("chr1", 65, 95, "+", 2),
    ]
    paths = list(splice_paths(junctions, {"chr1": 200}, 90, max_paths=1, stats=stats))
    assert paths
    assert stats["splice_path_roots_capped"] >= 1


def test_output_writer_lock(tmp_path):
    fasta, peps = inputs(tmp_path, encode("MPEPTIDEK"), ["MPEPTIDEK"])
    out = tmp_path / "out"
    out.mkdir()
    lock = out / ".peplocus.lock"
    lock.write_text("pid=1\n")
    assert (
        main(["--genome", str(fasta), "--peptides", str(peps), "--out", str(out)]) == 2
    )
    assert lock.read_text() == "pid=1\n"


def test_independent_oracle_il_equivalence(tmp_path):
    dna = encode("LILK") + "N" * 15 + reverse_complement(encode("IIIK"))
    rows, _ = run(
        tmp_path, dna, ["IIIK", "LILK"], ["--il-equivalent", "--chunk-size", "11"]
    )
    expected = set()
    for strand, oriented in (("+", dna), ("-", reverse_complement(dna))):
        for frame in range(3):
            protein = str(
                bio_translate(
                    oriented[frame : len(oriented) - (len(oriented) - frame) % 3]
                )
            )
            canonical = protein.replace("L", "I")
            offset = canonical.find("IIIK")
            while offset >= 0:
                a, b = frame + 3 * offset, frame + 3 * (offset + 4)
                blocks = ((a, b),) if strand == "+" else ((len(dna) - b, len(dna) - a),)
                for peptide in ("IIIK", "LILK"):
                    expected.add((peptide, strand, blocks))
                offset = canonical.find("IIIK", offset + 1)
    observed = {
        (r["peptide"], r["strand"], tuple(map(tuple, json.loads(r["blocks"]))))
        for r in rows
    }
    assert observed == expected


def test_plain_peptide_named_peptide_is_not_a_header(tmp_path):
    path = tmp_path / "peptides.txt"
    path.write_text("PEPTIDE\nPEPTIDES\n")
    assert read_peptides(path)[0] == ["PEPTIDE", "PEPTIDES"]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
@pytest.mark.parametrize("cache_mb", [0, 256])
def test_novel_against_exhaustive_independent_small_genome(
    tmp_path, strand, phase, cache_mb
):
    pep = "MPEAKR"
    coding = encode(pep)
    cut = 6 + phase
    rng = random.Random(101 + phase)
    intron = "GC" + "".join(rng.choices("ACGT", k=20)) + "AG"
    dna = "ACGACCGTACGA" + coding[:cut] + intron + coding[cut:] + "TGCATGACCTAG"
    if strand == "-":
        dna = reverse_complement(dna)
    rows, _ = run(
        tmp_path,
        dna,
        [pep],
        [
            "--discover-junctions",
            "--discovery-min-length",
            "6",
            "--discover-all",
            "--novel-anchor",
            "2",
            "--max-intron",
            "26",
            "--discovery-max-intron",
            "26",
            "--max-seed-hits",
            "0",
            "--max-novel-pairs",
            "0",
            "--novel-cache-mb",
            str(cache_mb),
        ],
    )
    observed = {
        (r["strand"], tuple(map(tuple, json.loads(r["blocks"]))))
        for r in rows
        if r["mapping_type"] == "spliced"
    }
    expected = set()
    ntlen = 3 * len(pep)
    for s, oriented in (("+", dna), ("-", reverse_complement(dna))):
        for start in range(len(dna) - ntlen - 20 + 1):
            for split in range(6, ntlen - 6 + 1):
                donor = start + split
                for intron_len in range(20, 27):
                    acceptor = donor + intron_len
                    end = start + ntlen + intron_len
                    if end > len(dna):
                        continue
                    motif = (
                        oriented[donor : donor + 2]
                        + "-"
                        + oriented[acceptor - 2 : acceptor]
                    )
                    if motif not in {"GT-AG", "GC-AG", "AT-AC"}:
                        continue
                    sequence = oriented[start:donor] + oriented[acceptor:end]
                    if str(bio_translate(sequence)) != pep:
                        continue
                    blocks = (
                        ((start, donor), (acceptor, end))
                        if s == "+"
                        else (
                            (len(dna) - end, len(dna) - acceptor),
                            (len(dna) - donor, len(dna) - start),
                        )
                    )
                    expected.add((s, blocks))
    assert observed == expected
    assert expected


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("spliced", [False, True])
def test_igv_display_preserves_geometry_and_biological_outputs(
    tmp_path, strand, spliced
):
    peptide = "MPEPTIDEK"
    coding = encode(peptide)
    intron = "GT" + "C" * 24 + "AG"
    cut = 13  # phase-1 split codon
    inserted = coding[:cut] + intron + coding[cut:] if spliced else coding
    dna = "N" * 30 + inserted + "N" * 30
    junction_start, junction_end = 30 + cut, 30 + cut + len(intron)
    if strand == "-":
        dna = reverse_complement(dna)
        junction_start, junction_end = (
            len(dna) - junction_end,
            len(dna) - junction_start,
        )
    options = []
    if spliced:
        junction_file = tmp_path / "display_junctions.tsv"
        junction_file.write_text(
            "chrom\tstart\tend\tstrand\tsupport\n"
            f"chr1\t{junction_start}\t{junction_end}\t{strand}\t2\n"
        )
        options = ["--junctions", junction_file]
    default_rows, _ = run(tmp_path, dna, [peptide], options, name="standard")
    display_rows, summary = run(
        tmp_path, dna, [peptide], [*options, "--igv-display-bed"], name="display"
    )
    assert default_rows == display_rows
    for name in ("all_mappings.bed", "mappings.tsv", "peptides.tsv", "unmapped.tsv"):
        assert (tmp_path / "standard" / name).read_bytes() == (
            tmp_path / "display" / name
        ).read_bytes()
    assert not (tmp_path / "standard/mappings.igv_display.bed").exists()
    standard = [
        line.split("\t")
        for line in (tmp_path / "display/all_mappings.bed").read_text().splitlines()
    ]
    display_lines = (
        (tmp_path / "display/mappings.igv_display.bed").read_text().splitlines()
    )
    assert display_lines[0].startswith("track ")
    assert "Display only" in display_lines[0]
    display = [line.split("\t") for line in display_lines[1:]]
    assert standard and len(standard) == len(display)
    for biological, visual in zip(standard, display):
        assert len(biological) == len(visual) == 12
        assert all(
            a == b
            for i, (a, b) in enumerate(zip(biological, visual))
            if i not in {3, 8}
        )
        assert biological[3] == peptide
        assert visual[3] == (peptide[::-1] if biological[5] == "-" else peptide)
        assert visual[8] == ("255,0,0" if int(visual[9]) > 1 else "153,153,153")
    assert display_rows[0]["peptide"] == peptide
    assert "mappings.igv_display.bed" in summary["bed_label_conventions"]


def test_igv_display_empty_results_and_existing_display_file(tmp_path):
    rows, _ = run(tmp_path, "N" * 60, ["MPEPTIDEK"], ["--igv-display-bed"])
    assert rows == []
    assert (
        len((tmp_path / "out/mappings.igv_display.bed").read_text().splitlines()) == 1
    )
    other = tmp_path / "existing_display"
    other.mkdir()
    (other / "mappings.igv_display.bed").write_text("existing display\n")
    assert (
        main(
            [
                "--genome",
                str(tmp_path / "assembly.fa"),
                "--peptides",
                str(tmp_path / "peptides.txt"),
                "--out",
                str(other),
            ]
        )
        == 2
    )
    assert (other / "mappings.igv_display.bed").read_text() == "existing display\n"
