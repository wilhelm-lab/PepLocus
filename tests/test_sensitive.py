"""Public regression tests for default fallback and all-query sensitive searches."""

import csv
import json
from pathlib import Path
import pytest
from peplocus import map_peptides
from peplocus.cli import parser
from test_mapping import encode


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.parametrize("workers", [1, 2])
def test_sensitive_retains_exact_and_adds_both_operations(tmp_path, workers):
    query = "MPEPTIDEK"
    targets = [query, "MPEPTVDEK", "MPEPTDIEK"]
    fasta = tmp_path / "assembly.fa"
    fasta.write_text("".join(f">c{i}\n{encode(t)}TAA\n" for i, t in enumerate(targets)))
    peptides = tmp_path / "peptides.txt"
    peptides.write_text(query + "\nMPEPTIDEA\nACDEFGHK\n")
    default, sensitive = tmp_path / "default", tmp_path / "sensitive"
    a = map_peptides(fasta, peptides, default, threads=workers, enzyme="none")
    b = map_peptides(
        fasta, peptides, sensitive, threads=workers, enzyme="none", sensitive=True
    )
    for name in ["all_mappings.bed", "tryptic_mappings.bed", "mappings.tsv"]:
        assert (default / name).read_bytes() == (sensitive / name).read_bytes()
    ar = rows(default / "rescue/mappings.tsv")
    br = rows(sensitive / "rescue/mappings.tsv")
    assert not any(x["peptide"] == query for x in ar)
    q = [x for x in br if x["peptide"] == query]
    assert {"substitution", "adjacent_transposition"} <= {x["edit_type"] for x in q}
    # Fallback candidates are not suppressed when exact-mapped queries are added.
    fields = ["peptide", "chrom", "strand", "blocks", "edit_type", "matched_sequence"]
    assert {tuple(x[k] for k in fields) for x in ar} <= {
        tuple(x[k] for k in fields) for x in br
    }
    p = {x["peptide"]: x for x in rows(sensitive / "peptides.tsv")}
    assert int(p[query]["loci"]) and int(p[query]["rescue_loci"])
    assert p[query]["rescue_status"] != "not_applicable_exact_match"
    assert p["ACDEFGHK"]["rescue_status"] == "not_eligible_short"
    summary = b["stages"]["approximate_rescue"]
    assert summary["sensitive"]
    assert summary["results"]["exact_mapped_peptides_with_approximate_candidates"] >= 1
    assert (
        summary["results"]["additional_mapped_peptides"]
        == a["stages"]["approximate_rescue"]["results"]["additional_mapped_peptides"]
    )


def test_defaults_and_exact_only(tmp_path):
    args = parser().parse_args(["-a", "a", "-p", "p", "--out", "o"])
    assert args.rescue_one_edit and args.swap and not args.sensitive
    fasta = tmp_path / "a.fa"
    fasta.write_text(">a\n" + encode("MPEPTIDEK") + "TAA\n")
    peptides = tmp_path / "p.txt"
    peptides.write_text("MPEPTIDEA\n")
    a = map_peptides(fasta, peptides, tmp_path / "exact", threads=1, exact_only=True)
    assert "approximate_rescue" not in a["stages"]
    b = map_peptides(
        fasta,
        peptides,
        tmp_path / "api_false",
        threads=1,
        swap=False,
        rescue_one_edit=False,
    )
    assert "approximate_rescue" not in b["stages"]
    with pytest.raises(ValueError, match="cannot be combined"):
        map_peptides(fasta, peptides, tmp_path / "bad", sensitive=True, exact_only=True)
