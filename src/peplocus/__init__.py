"""PepLocus: peptide coordinates directly from genome assemblies."""

__version__ = "1.0.1"


def map_peptides(assembly=None, peptides=None, out=None, **options):
    """Map peptide-file paths with CLI-equivalent options; return summary dict."""
    from .api import map_peptides as run

    return run(assembly, peptides, out, **options)


def merge_results(parts, out):
    """Combine the output directories of all ``chunk="I/N"`` runs; return summary dict."""
    from .chunks import merge_results as run

    return run(parts, out)


__all__ = ["__version__", "map_peptides", "merge_results"]
