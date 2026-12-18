"""PepLocus command-line interface."""

import argparse
import csv
import json
import logging
import re
from pathlib import Path
import sys
import tempfile

import pysam

from . import __version__
from .io import prepare_reference
from .junctions import extract_bam, write_junctions
from .annotation import read_annotation
from .output import EDIT_FIELDS
from .pipeline import map_peptides
from .rescue import one_edit
from .swap import adjacent_transposition
from .sequence import canonical, join_blocks, translate


class _HelpParser(argparse.ArgumentParser):
    """Keep tuning flags parseable while presenting a small everyday interface."""

    def _view(self, render):
        hidden = (
            []
            if getattr(self, "_show_advanced", False)
            else getattr(self, "_advanced_actions", [])
        )
        saved = [(action, action.help) for action in hidden]
        try:
            for action, _ in saved:
                action.help = argparse.SUPPRESS
            return render()
        finally:
            for action, help_text in saved:
                action.help = help_text

    def parse_args(self, args=None, namespace=None):
        args = list(sys.argv[1:] if args is None else args)
        if args[:1] == ["map"]:
            args = args[1:]  # compatibility with older scripts
        return super().parse_args(args, namespace)

    def format_help(self):
        return self._view(super().format_help)

    def format_usage(self):
        return self._view(super().format_usage)


class _AdvancedHelp(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        parser._show_advanced = True
        parser.print_help()
        parser.exit()


def positive(text):
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return value


def nonnegative(text):
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError("must be zero or a positive integer")
    return value


def positive_float(text):
    value = float(text)
    if not value > 0:
        raise argparse.ArgumentTypeError("must be a positive number")
    return value


def chunk_option(text):
    """'3/10' -> (3, 10)."""
    try:
        index, total = map(int, text.split("/"))
    except ValueError:
        raise argparse.ArgumentTypeError("expected INDEX/TOTAL, e.g. 3/10") from None
    if not 1 <= index <= total:
        raise argparse.ArgumentTypeError("INDEX must lie between 1 and TOTAL")
    return index, total


def memory_option(text):
    """'8G', '500M' or '8' (GB) -> GB."""
    match = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([MGT]?)B?\s*", text, re.IGNORECASE)
    value = (
        float(match[1]) * {"M": 1 / 1024, "": 1, "G": 1, "T": 1024}[match[2].upper()]
        if match
        else 0
    )
    if not value:
        raise argparse.ArgumentTypeError("expected a memory size such as 8G or 500M")
    return value


def junction_options(parser):
    parser.add_argument(
        "--min-mapq",
        type=nonnegative,
        default=10,
        help="minimum BAM mapping quality (default: 10)",
    )
    parser.add_argument(
        "--min-read-anchor",
        type=positive,
        default=8,
        help="aligned bases on each side of a BAM intron (default: 8)",
    )
    parser.add_argument(
        "--min-junction-support",
        type=positive,
        default=2,
        help="minimum primary, nonduplicate alignment observations per junction (default: 2)",
    )
    parser.add_argument(
        "--min-intron",
        type=positive,
        default=20,
        help="minimum BAM/discovery intron length in bp (default: 20)",
    )
    parser.add_argument(
        "--max-intron",
        type=positive,
        default=500000,
        help="maximum BAM intron length in bp (default: 500000)",
    )


def run_junctions(args):
    out = Path(args.out)
    if out.exists():
        raise ValueError(f"output already exists: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="peplocus-junctions-") as cache:
        genome, index, lengths = prepare_reference(args.genome, cache)
        with pysam.FastaFile(genome, filepath_index=index) as fasta:
            junctions, stats = [], {}
            if args.bam:
                junctions, bam_stats = extract_bam(
                    args.bam,
                    fasta,
                    lengths,
                    args.min_mapq,
                    args.min_read_anchor,
                    args.min_junction_support,
                    args.min_intron,
                    args.max_intron,
                )
                stats["bam"] = bam_stats
            if args.gtf:
                annotation_junctions, annotation_stats = read_annotation(
                    args.gtf, fasta, lengths
                )
                junctions.extend(annotation_junctions)
                stats["annotation"] = annotation_stats
        write_junctions(out, junctions)
    print(json.dumps(stats, indent=2))


def run_verify(args):
    count = 0
    with tempfile.TemporaryDirectory(prefix="peplocus-verify-") as cache:
        genome, index, lengths = prepare_reference(args.genome, cache)
        with (
            pysam.FastaFile(genome, filepath_index=index) as fasta,
            open(args.mappings) as handle,
        ):
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"peptide", "chrom", "strand", "blocks", "matched_sequence"} <= set(
                reader.fieldnames or []
            ):
                raise ValueError("expected a PepLocus mappings.tsv file")
            for row in reader:
                if not all(
                    isinstance(row.get(name), str) and row[name]
                    for name in (
                        "peptide",
                        "chrom",
                        "strand",
                        "blocks",
                        "matched_sequence",
                    )
                ):
                    raise ValueError("mapping row has empty required fields")
                blocks = json.loads(row["blocks"])
                if not isinstance(blocks, list) or not all(
                    isinstance(block, list)
                    and len(block) == 2
                    and all(type(value) is int for value in block)
                    for block in blocks
                ):
                    raise ValueError(
                        "mapping blocks must be a list of integer coordinate pairs"
                    )
                if (
                    row["strand"] not in {"+", "-"}
                    or row["chrom"] not in lengths
                    or not blocks
                ):
                    raise ValueError(f"invalid mapping: {row}")
                previous = -1
                for a, b in blocks:
                    if not 0 <= a < b <= lengths[row["chrom"]] or a < previous:
                        raise ValueError(f"invalid genomic blocks: {blocks}")
                    previous = b
                if sum(b - a for a, b in blocks) != 3 * len(row["matched_sequence"]):
                    raise ValueError(
                        "mapping blocks do not span complete matched codons"
                    )
                if "start" in row and (
                    int(row["start"]) != blocks[0][0]
                    or int(row["end"]) != blocks[-1][1]
                ):
                    raise ValueError("mapping start/end disagree with blocks")
                observed = translate(
                    join_blocks(fasta, row["chrom"], row["strand"], blocks),
                    args.genetic_code,
                )
                if row.get("match_type") == "uncertain_residues":
                    from .uncertain import align as align_uncertain, parse_positions

                    fit = align_uncertain(
                        row["peptide"],
                        frozenset(
                            parse_positions(
                                row.get("uncertain_positions", ""), len(row["peptide"])
                            )
                        ),
                        observed,
                        float(row.get("mass_tolerance_da") or 0.02),
                        args.il_equivalent,
                    )
                    valid = observed == row["matched_sequence"] and fit is not None
                elif row.get("match_type") in {"one_edit", "adjacent_transposition"}:
                    align = (
                        adjacent_transposition
                        if row["match_type"] == "adjacent_transposition"
                        else one_edit
                    )
                    edit = align(row["peptide"], observed, args.il_equivalent)
                    valid = (
                        observed == row["matched_sequence"]
                        and edit is not None
                        and row.get("edit_distance")
                        == str(
                            2 if row["match_type"] == "adjacent_transposition" else 1
                        )
                        and all(str(edit[key]) == row.get(key) for key in EDIT_FIELDS)
                    )
                else:
                    valid = observed == row["matched_sequence"] and canonical(
                        observed, args.il_equivalent
                    ) == canonical(row["peptide"], args.il_equivalent)
                if not valid:
                    raise ValueError(
                        f"mapping does not reproduce peptide/alignment: {row['peptide']} at {row['chrom']}:{blocks}"
                    )
                count += 1
    print(json.dumps({"verified_loci": count, "valid": True}))


def parser(command=None):
    if command in {"junctions", "verify", "merge"}:
        return utility_parser(command)
    mapping = _HelpParser(
        prog="peplocus",
        description=None,
        epilog="For tuning controls: peplocus --help-advanced",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    mapping.add_argument(
        "--version", action="version", version=f"PepLocus {__version__}"
    )
    mapping.add_argument(
        "--help-advanced",
        action=_AdvancedHelp,
        nargs=0,
        help="show advanced controls and exit",
    )
    mapping.add_argument(
        "-a",
        "--assembly",
        "--genome",
        dest="genome",
        metavar="ASSEMBLY",
        help="assembly FASTA (plain or gzip); required unless --proteins is given",
    )
    mapping.add_argument(
        "--proteins",
        metavar="FASTA",
        help="protein FASTA (plain or gzip): also map peptides exactly to proteins; "
        "without --assembly, map to proteins only",
    )
    mapping.add_argument(
        "-p", "--peptides", required=True, help="peptide list, FASTA, CSV, TSV or mzTab"
    )
    mapping.add_argument("--peptide-column", help="column name in CSV/TSV input")
    mapping.add_argument(
        "--out",
        required=True,
        help="output directory without existing PepLocus results",
    )
    mapping.add_argument(
        "-g",
        "--gtf",
        "--gff",
        dest="gtf",
        help="annotation supplying splice junctions (GTF/GFF)",
    )
    mapping.add_argument("-b", "--bam", help="optional RNA-seq BAM; no index required")
    mapping.add_argument("--junctions", help="optional reusable PepLocus junction TSV")
    mapping.add_argument(
        "--threads", type=positive, default=8, help="worker processes (default: 8)"
    )
    mapping.add_argument(
        "--max-memory",
        type=memory_option,
        metavar="SIZE",
        help="split the peptide list so that estimated peak memory stays below SIZE, e.g. 8G; "
        "the parts run one after another and are merged",
    )
    mapping.add_argument(
        "--chunk",
        type=chunk_option,
        metavar="I/N",
        help="map only part I of N of the peptide list, e.g. 3/10, for parallel jobs; "
        "combine the parts with: peplocus merge --out OUT PART [PART ...]",
    )
    mapping.add_argument(
        "--chunk-size",
        type=positive,
        default=2000000,
        help="genomic bases per worker task (default: 2000000)",
    )
    mapping.add_argument(
        "--min-length",
        type=positive,
        default=1,
        help="minimum peptide length; short matches can be highly ambiguous",
    )
    mapping.add_argument(
        "--il-equivalent", action="store_true", default=True, help=argparse.SUPPRESS
    )
    mapping.add_argument(
        "--genetic-code",
        type=positive,
        default=1,
        help="NCBI translation table; applies to every contig (default: 1)",
    )
    mapping.add_argument(
        "--one-edit",
        "--rescue-one-edit",
        dest="rescue_one_edit",
        action="store_true",
        default=True,
        help=argparse.SUPPRESS,
    )
    mapping.add_argument(
        "--sensitive",
        action="store_true",
        help="also search one-edit and adjacent-swap placements for exact-mapped peptides",
    )
    mapping.add_argument(
        "--exact-only",
        action="store_true",
        help="disable both approximate searches (advanced)",
    )
    mapping.add_argument(
        "--enzyme",
        choices=["trypsin", "trypsin/p", "none"],
        default="trypsin",
        help="cleavage rule: trypsin excludes cuts before P; trypsin/p allows them; none applies no enzyme constraint",
    )
    mapping.add_argument(
        "--swap",
        action="store_true",
        default=True,
        help=argparse.SUPPRESS,
    )
    mapping.add_argument(
        "--min-rescue-length",
        dest="rescue_min_length",
        metavar="MIN_LENGTH",
        type=positive,
        default=9,
        help="minimum query length for either rescue method (default: 9)",
    )
    mapping.add_argument(
        "--residue-scores",
        nargs="?",
        const="opt_ms_run[1]_aa_scores",
        metavar="COLUMN",
        help="column of comma-separated per-residue scores; residues below --min-residue-score are "
        "uncertain (Casanovo mzTab: give the flag without a column)",
    )
    mapping.add_argument(
        "--uncertain-positions",
        metavar="COLUMN",
        help="column of 1-based low-confidence positions, e.g. 3,4 or 3-5;9",
    )
    mapping.add_argument(
        "--min-residue-score",
        type=float,
        default=0.5,
        help="residues scored below this are uncertain (default: 0.5)",
    )
    mapping.add_argument(
        "--uncertain-mass-tolerance",
        type=positive_float,
        default=0.02,
        metavar="DA",
        help="mass tolerance for residues replacing an uncertain run (default: 0.02 Da)",
    )
    mapping.add_argument(
        "--min-confident-residues",
        type=positive,
        default=8,
        help="confident residues required for uncertain-residue matching (default: 8)",
    )
    mapping.add_argument(
        "--min-anchor-residues",
        type=positive,
        default=5,
        help="length of the longest confident run required as anchor (default: 5)",
    )
    mapping.add_argument(
        "--igv-display-bed",
        action="store_true",
        help="also write a display-only BED with reversed negative-strand labels and GAPMS-style colors",
    )
    mapping.add_argument(
        "--no-verify",
        action="store_true",
        help="skip final extraction/translation verification (enabled by default)",
    )
    junction_options(mapping)
    mapping.add_argument(
        "--max-junctions",
        type=positive,
        default=3,
        help="maximum introns crossed by a supported peptide path (default: 3)",
    )
    mapping.add_argument(
        "--max-paths-per-junction",
        type=nonnegative,
        default=1000,
        help="splice graph path cap per first intron; 0 means unlimited",
    )
    mapping.add_argument(
        "--discover-junctions",
        action="store_true",
        help="discover bounded single-intron alignments without annotation",
    )
    mapping.add_argument(
        "--discover-all",
        action="store_true",
        help="run discovery for mapped peptides too (requires --discover-junctions)",
    )
    mapping.add_argument(
        "--discovery-min-length",
        type=positive,
        default=11,
        help="minimum query length for de novo splice discovery (default: 11)",
    )
    mapping.add_argument(
        "--discovery-max-intron",
        type=positive,
        default=10000,
        help="maximum de novo intron length (default: 10000 bp); does not restrict supplied annotation/BAM paths",
    )
    mapping.add_argument(
        "--novel-anchor",
        type=positive,
        default=4,
        help="amino acids required at each terminal discovery anchor (default: 4)",
    )
    mapping.add_argument(
        "--novel-cache-mb",
        type=nonnegative,
        default=256,
        help="memory budget for caching small contigs during discovery; 0 disables it (default: 256 MiB)",
    )
    mapping.add_argument(
        "--max-seed-hits",
        type=nonnegative,
        default=2000,
        help="discovery seed-hit cap per contig/strand; 0 means unlimited",
    )
    mapping.add_argument(
        "--max-novel-pairs",
        type=nonnegative,
        default=10000,
        help="discovery candidate-junction cap per peptide/contig/strand; 0 means unlimited",
    )
    common = {
        "help",
        "version",
        "help_advanced",
        "genome",
        "proteins",
        "peptides",
        "out",
        "gtf",
        "bam",
        "threads",
        "rescue_min_length",
        "sensitive",
        "enzyme",
        "discover_junctions",
        "residue_scores",
        "uncertain_positions",
        "max_memory",
        "chunk",
    }
    mapping._advanced_actions = [
        action for action in mapping._actions if action.dest not in common
    ]
    advanced = mapping.add_argument_group("Advanced controls")
    for action in mapping._advanced_actions:
        for group in mapping._action_groups:
            if group is not advanced and action in group._group_actions:
                group._group_actions.remove(action)
        advanced._group_actions.append(action)
    mapping.set_defaults(func=map_peptides, command="map")
    return mapping


def run_merge(args):
    from .chunks import merge_results

    merge_results(args.parts, args.out)


def utility_parser(command):
    """Utilities beside mapping, which needs no subcommand."""
    if command == "merge":
        merge = argparse.ArgumentParser(
            prog="peplocus merge",
            description="Combine the results of all --chunk I/N runs of one peptide list.",
        )
        merge.add_argument(
            "--out",
            required=True,
            help="output directory without existing PepLocus results",
        )
        merge.add_argument(
            "parts", nargs="+", metavar="PART", help="output directories of the chunks"
        )
        merge.set_defaults(func=run_merge, command="merge")
        return merge
    junction = argparse.ArgumentParser(prog="peplocus junctions")
    junction.add_argument(
        "-a", "--assembly", "--genome", dest="genome", metavar="ASSEMBLY", required=True
    )
    junction.add_argument("-b", "--bam", help="RNA-seq BAM")
    junction.add_argument(
        "-g", "--gtf", "--gff", dest="gtf", help="GTF or Helixer GFF3-style annotation"
    )
    junction.add_argument("--out", required=True, help="new junction TSV path")
    junction_options(junction)
    junction.set_defaults(func=run_junctions, command="junctions")
    verify = argparse.ArgumentParser(prog="peplocus verify")
    verify.add_argument(
        "-a", "--assembly", "--genome", dest="genome", metavar="ASSEMBLY", required=True
    )
    verify.add_argument("--mappings", required=True)
    verify.add_argument(
        "--il-equivalent", action="store_true", default=True, help=argparse.SUPPRESS
    )
    verify.add_argument("--genetic-code", type=positive, default=1)
    verify.set_defaults(func=run_verify, command="verify")
    return junction if command == "junctions" else verify


GENOME_ONLY_OPTIONS = {
    "gtf": "--gtf",
    "bam": "--bam",
    "junctions": "--junctions",
    "discover_junctions": "--discover-junctions",
    "sensitive": "--sensitive",
    "residue_scores": "--residue-scores",
    "uncertain_positions": "--uncertain-positions",
}


def validate_arguments(args):
    if getattr(args, "command", None) == "map":
        if not args.genome and not getattr(args, "proteins", None):
            raise ValueError("give --assembly, --proteins or both")
        if not args.genome:
            used = [flag for dest, flag in GENOME_ONLY_OPTIONS.items() if getattr(args, dest, None)]
            if used:
                raise ValueError(", ".join(used) + " requires --assembly")
    if getattr(args, "max_memory", None) and getattr(args, "chunk", None):
        raise ValueError("use --max-memory or --chunk, not both")
    if getattr(args, "sensitive", False) and getattr(args, "exact_only", False):
        raise ValueError("--sensitive cannot be combined with --exact-only")
    if args.command == "junctions" and not (args.bam or args.gtf):
        raise ValueError("junctions requires --bam and/or --gtf")
    if hasattr(args, "min_intron") and args.min_intron > args.max_intron:
        raise ValueError("--min-intron cannot exceed --max-intron")
    if (
        getattr(args, "discover_junctions", False)
        and args.min_intron > args.discovery_max_intron
    ):
        raise ValueError("--min-intron cannot exceed --discovery-max-intron")
    if getattr(args, "discover_all", False) and not args.discover_junctions:
        raise ValueError("--discover-all requires --discover-junctions")
    from Bio.Data import CodonTable

    if getattr(args, "genetic_code", 1) not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(
            "--genetic-code must be a valid NCBI DNA translation-table number"
        )
    code = CodonTable.unambiguous_dna_by_id[getattr(args, "genetic_code", 1)]
    if set(code.stop_codons) & set(code.forward_table):
        raise ValueError(
            "context-dependent stop codons are unsupported for --genetic-code; choose a table with unambiguous stop semantics"
        )
    if getattr(args, "residue_scores", None) and getattr(
        args, "uncertain_positions", None
    ):
        raise ValueError("use --residue-scores or --uncertain-positions, not both")
    if getattr(args, "min_anchor_residues", 1) > getattr(
        args, "min_confident_residues", 1
    ):
        raise ValueError("--min-anchor-residues cannot exceed --min-confident-residues")
    if getattr(args, "swap", False) and args.rescue_min_length < 3:
        raise ValueError("--swap requires --min-rescue-length of at least 3")
    if getattr(args, "rescue_min_length", 2) < 2:
        raise ValueError("--min-rescue-length must be at least 2")


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    command = argv.pop(0) if argv[:1] and argv[0] in {"junctions", "verify", "merge"} else None
    root = parser(command)
    args = root.parse_args(argv)
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s"
    )
    try:
        validate_arguments(args)
    except ValueError as error:
        root.error(str(error))
    try:
        args.func(args)
    except (ValueError, OSError, KeyError) as error:
        logging.getLogger("peplocus").error("%s", error)
        return 2
    except KeyboardInterrupt:
        logging.getLogger("peplocus").error(
            "Interrupted; no completed result summary was published"
        )
        return 130
    return 0
