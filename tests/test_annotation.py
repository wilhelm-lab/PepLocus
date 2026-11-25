import csv
import gzip
import json

import pytest

from peplocus.cli import main
from peplocus.sequence import reverse_complement
from test_mapping import encode, inputs


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("phase", [0, 1, 2])
@pytest.mark.parametrize("style", ["gtf", "helixer", "cds"])
def test_annotation_splice_all_phases(tmp_path, strand, phase, style):
    peptide = "MPEPTIDEK"
    coding = encode(peptide)
    cut = 12 + phase
    intron = "GT" + "C" * 24 + "AG"
    dna = "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30
    exons = [(30, 30 + cut), (30 + cut + len(intron), 30 + len(coding) + len(intron))]
    if strand == "-":
        dna = reverse_complement(dna)
        exons = sorted((len(dna) - b, len(dna) - a) for a, b in exons)
    fasta, peps = inputs(tmp_path, dna, [peptide])
    annotation = tmp_path / "models.gtf"
    feature = "CDS" if style == "cds" else "exon"
    attrs = 'gene_id "g"; transcript_id "t";' if style == "gtf" else "ID=x;Parent=t"
    annotation.write_text(
        "".join(
            f"chr1\ttest\t{feature}\t{a+1}\t{b}\t.\t{strand}\t0\t{attrs}\n"
            for a, b in exons
        )
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--gtf",
                str(annotation),
                "--out",
                str(out),
                "--min-junction-support",
                "100",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "mappings.tsv").open(), delimiter="\t"))
    hits = [
        r
        for r in rows
        if r["strand"] == strand and json.loads(r["blocks"]) == [list(e) for e in exons]
    ]
    assert len(hits) == 1
    assert hits[0]["evidence"] == "annotation"
    assert hits[0]["junction_support_reads"] == "0"
    assert (
        main(
            ["verify", "--genome", str(fasta), "--mappings", str(out / "mappings.tsv")]
        )
        == 0
    )
    # Annotation-only evidence survives the BAM read-support threshold on reuse.
    reused = tmp_path / "reused"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--junctions",
                str(out / "junctions.tsv"),
                "--out",
                str(reused),
                "--min-junction-support",
                "100",
            ]
        )
        == 0
    )
    assert (out / "mappings.tsv").read_bytes() == (reused / "mappings.tsv").read_bytes()


def test_default_il_mapping_and_rescue(tmp_path):
    fasta, peps = inputs(
        tmp_path, "N" * 12 + encode("LILK") + "N" * 12, ["IIIK", "IIIR"]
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
                "4",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["peptide"] == "IIIK"
        and r["matched_sequence"] == "LILK"
        and r["match_type"] == "il_equivalent"
        for r in rows
    )
    rescue = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["peptide"] == "IIIR"
        and r["matched_sequence"] == "LILK"
        and r["edit_type"] == "substitution"
        for r in rescue
    )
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
    assert (
        json.loads((out / "summary.json").read_text())["parameters"]["il_equivalent"]
        is True
    )


@pytest.mark.parametrize("strand", ["+", "-"])
def test_gtf_microexon_gzip(tmp_path, strand):
    coding = encode("MPEPTIDEK")
    intron = "GT" + "C" * 24 + "AG"
    dna = (
        "N" * 30
        + coding[:10]
        + intron
        + coding[10:14]
        + intron
        + coding[14:]
        + "N" * 30
    )
    exons = [(30, 40), (68, 72), (100, 113)]
    if strand == "-":
        dna = reverse_complement(dna)
        exons = sorted((len(dna) - b, len(dna) - a) for a, b in exons)
    fasta, peps = inputs(tmp_path, dna, ["MPEPTIDEK"])
    annotation = tmp_path / "models.gtf.gz"
    with gzip.open(annotation, "wt") as h:
        for a, b in exons:
            h.write(
                f'chr1\ttest\texon\t{a+1}\t{b}\t.\t{strand}\t.\ttranscript_id "t";\n'
            )
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--gtf",
                str(annotation),
                "--out",
                str(out),
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "mappings.tsv").open(), delimiter="\t"))
    assert any(json.loads(r["blocks"]) == [list(e) for e in exons] for r in rows)


def test_annotation_validation_and_provenance_merge(tmp_path):
    import pysam
    from peplocus.annotation import read_annotation
    from peplocus.io import prepare_reference
    from peplocus.junctions import Junction, splice_paths

    fasta, _ = inputs(tmp_path, "A" * 100, ["MPEPTIDEK"])
    genome, index, lengths = prepare_reference(fasta, tmp_path / "cache")
    annotation = tmp_path / "bad.gtf"
    annotation.write_text('chr1\tx\texon\t1\t20\t.\t+\t.\tgene_id "g";\n')
    with pysam.FastaFile(genome, filepath_index=index) as ref:
        with pytest.raises(ValueError, match="lacks transcript_id"):
            read_annotation(annotation, ref, lengths)
    paths = list(
        splice_paths(
            [
                Junction("chr1", 20, 40, "+", 0, "annotation", "AA-AA"),
                Junction("chr1", 20, 40, "+", 5, "bam", "AA-AA"),
            ],
            lengths,
            27,
        )
    )
    assert paths[0][3] == 5 and paths[0][5] == "annotation,bam"


def test_extract_annotation_junctions_cli_and_combined_bam(tmp_path):
    from test_mapping import make_bam

    coding = encode("MPEPTIDEK")
    intron = "GT" + "C" * 24 + "AG"
    cut = 13
    dna = "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30
    fasta, peps = inputs(tmp_path, dna, ["MPEPTIDEK"])
    annotation = tmp_path / "models.gtf"
    annotation.write_text(
        'chr1\tx\texon\t31\t43\t.\t+\t.\ttranscript_id "t";\nchr1\tx\texon\t72\t85\t.\t+\t.\ttranscript_id "t";\n'
    )
    bam = tmp_path / "reads.bam"
    make_bam(bam, dna, [(43, 71)], reads=3)
    junctions = tmp_path / "j.tsv"
    assert (
        main(
            [
                "junctions",
                "--genome",
                str(fasta),
                "--gtf",
                str(annotation),
                "--out",
                str(junctions),
            ]
        )
        == 0
    )
    result = list(csv.DictReader(junctions.open(), delimiter="\t"))
    assert len(result) == 1 and result[0]["support"] == "0"
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--bam",
                str(bam),
                "--gtf",
                str(annotation),
                "--out",
                str(out),
            ]
        )
        == 0
    )
    hits = list(csv.DictReader((out / "mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["evidence"] == "annotation,bam" and r["junction_support_reads"] == "3"
        for r in hits
    )


def test_annotation_spliced_one_edit_rescue(tmp_path):
    coding = encode("MPEPTIDEK")
    cut = 13
    intron = "GT" + "C" * 24 + "AG"
    fasta, peps = inputs(
        tmp_path,
        "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30,
        ["MPEPTIDEK", "MPEPTIDER"],
    )
    annotation = tmp_path / "models.gtf"
    annotation.write_text(
        'chr1\tx\texon\t31\t43\t.\t+\t.\ttranscript_id "t";\nchr1\tx\texon\t72\t85\t.\t+\t.\ttranscript_id "t";\n'
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--gtf",
                str(annotation),
                "--out",
                str(out),
                "--rescue-one-edit",
                "--min-rescue-length",
                "9",
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "rescue/mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["peptide"] == "MPEPTIDER"
        and r["matched_sequence"] == "MPEPTIDEK"
        and r["evidence"] == "annotation"
        and len(json.loads(r["blocks"])) == 2
        for r in rows
    )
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


@pytest.mark.parametrize(
    "attributes",
    [
        'transcript_id "t";',
        "transcript_id=t;",
        "transcript_id t;",
        "transcript_id 't';",
        "Parent=t;",
        'Parent="t";',
        'protein_id "t";',
        "protein_id=t;",
        "t",
        "t;",
        'gene_id "g"; transcript_id = "t";',
    ],
)
@pytest.mark.parametrize("feature", ["exon", "EXON", "cds", "CDS"])
def test_annotation_dialects(tmp_path, attributes, feature):
    coding = encode("MPEPTIDEK")
    intron = "GT" + "C" * 24 + "AG"
    cut = 13
    fasta, peps = inputs(
        tmp_path,
        "N" * 30 + coding[:cut] + intron + coding[cut:] + "N" * 30,
        ["MPEPTIDEK"],
    )
    annotation = tmp_path / "models.gff"
    annotation.write_text(
        "".join(
            f"chr1\tx\t{feature}\t{a}\t{b}\t.\t+\t.\t{attributes}\n"
            for a, b in [(31, 43), (72, 85)]
        )
    )
    out = tmp_path / "out"
    assert (
        main(
            [
                "--genome",
                str(fasta),
                "--peptides",
                str(peps),
                "--gff",
                str(annotation),
                "--out",
                str(out),
            ]
        )
        == 0
    )
    rows = list(csv.DictReader((out / "mappings.tsv").open(), delimiter="\t"))
    assert any(
        r["peptide"] == "MPEPTIDEK" and r["evidence"] == "annotation" for r in rows
    )


def test_attribute_boundaries_and_encoded_parent_lists():
    from peplocus.annotation import annotation_parents

    assert annotation_parents("ID=e;Parent=tx%2C1,tx%3B2") == ["tx,1", "tx;2"]
    assert annotation_parents('transcript_id "tx;1"; gene_id "g";') == ["tx;1"]
    assert annotation_parents('other_transcript_id "wrong"; protein_id "p";') == ["p"]
    assert annotation_parents('gene_id "g";') == []
    assert annotation_parents("ID=exon1;gene=g") == []
