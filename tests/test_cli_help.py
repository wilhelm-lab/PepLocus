import argparse
import pytest
from peplocus.cli import parser


def mapping_parser():
    return parser()


def test_default_help_and_error_usage_hide_tuning_without_removing_it(capsys):
    p = mapping_parser()
    ordinary = p.format_help()
    assert "--assembly" in ordinary and "--rescue-one-edit" in ordinary
    assert "--chunk-size" not in ordinary and "--max-intron" not in ordinary
    assert "--help-advanced" in ordinary
    assert (
        p.format_help() == ordinary
    )  # temporary formatting does not mutate parser actions
    args = parser().parse_args(
        [
            "--genome",
            "g",
            "--peptides",
            "p",
            "--out",
            "o",
            "--chunk-size",
            "13",
            "--max-intron",
            "100000",
        ]
    )
    assert (
        args.chunk_size == 13
        and args.max_intron == 100000
        and args.rescue_min_length == 9
    )
    with pytest.raises(SystemExit):
        parser().parse_args(["--genome", "g"])
    error = capsys.readouterr().err
    assert "--chunk-size" not in error and "--non-tryptic" not in error


def test_advanced_help_exposes_defaults_and_preserves_removed_option(capsys):
    with pytest.raises(SystemExit) as result:
        parser().parse_args(["--help-advanced"])
    assert result.value.code == 0
    text = capsys.readouterr().out
    assert "Advanced controls" in text
    for option in ["--chunk-size", "--max-intron", "--min-rescue-length", "--min-mapq"]:
        assert option in text
    assert "500000" in text and "default: 9" in text
    assert "--non-tryptic" not in text and "--il-equivalent" not in text


def test_direct_cli_and_legacy_alias_have_identical_defaults():
    options = ["--genome", "g", "--peptides", "p", "--out", "o"]
    assert vars(parser().parse_args(options)) == vars(
        parser().parse_args(["map", *options])
    )
    help_text = parser().format_help()
    assert "usage: peplocus [" in help_text
    assert "peplocus map" not in help_text and "{map," not in help_text


def test_requested_help_wording_and_rescue_length(capsys):
    text = parser().format_help()
    for removed in [
        "Most runs need only",
        "Find peptide locations.",
        "One-edit rescue is optional",
        "--min-length MIN_LENGTH",
    ]:
        assert removed not in text
    assert "[--min-rescue-length MIN_LENGTH]" in text
    args = parser().parse_args(
        ["--genome", "g", "--peptides", "p", "--out", "o", "--min-rescue-length", "11"]
    )
    assert args.rescue_min_length == 11 and args.min_length == 1


def test_input_aliases_preserve_defaults():
    short = parser().parse_args(
        ["-a", "a.fa", "-p", "p.tsv", "-b", "r.bam", "-g", "m.gtf", "--out", "o"]
    )
    long = parser().parse_args(
        [
            "--assembly",
            "a.fa",
            "--peptides",
            "p.tsv",
            "--bam",
            "r.bam",
            "--gtf",
            "m.gtf",
            "--out",
            "o",
        ]
    )
    assert vars(short) == vars(long)
    assert short.genome == "a.fa" and short.threads == 8
    legacy = parser().parse_args(
        [
            "--genome",
            "a.fa",
            "--peptides",
            "p.tsv",
            "--bam",
            "r.bam",
            "--gtf",
            "m.gtf",
            "--out",
            "o",
        ]
    )
    assert vars(legacy) == vars(long)
