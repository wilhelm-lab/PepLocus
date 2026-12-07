# PepLocus

Map mass-spectrometry peptides directly to genome assemblies, including splice-junction peptides. I/L are always treated as equivalent.

![PepLocus overview](https://raw.githubusercontent.com/qussai96/PepLocus/main/PepLocus.png)

## Install

Requires Python 3.9 or newer.

```bash
pip install peplocus
```

## Run

```bash
peplocus -a assembly.fa -p peptides.tsv --out results
```

Add a GTF/GFF annotation, an RNA-seq BAM, or both for splice-aware mapping:

```bash
peplocus -a assembly.fa -p peptides.tsv -g models.gtf -b rnaseq.bam --out results
```

Peptides can be a plain list, FASTA, CSV or TSV, including FragPipe output. The default is **8 workers**; change it with `--threads`.

Exact mapping runs first. By default, peptides without an exact placement are searched for one amino-acid substitution, insertion, deletion or adjacent-residue swap. Approximate searches require **9 aa** by default (`--min-rescue-length`).

Add `--sensitive` to search approximate placements for **all peptides**, including those with exact matches. This can increase runtime and ambiguity; exact and approximate tracks remain separate.

Optional `--discover-junctions` searches canonical splice junctions (minimum **11 aa**, maximum intron **10 kb**). Discovery can be very slow for millions of unfiltered peptides in large genomes.

Use `--enzyme trypsin/p` to allow K/R cleavage before proline (for matching FragPipe digestion settings), or `--enzyme none` for unrestricted peptides such as Casanovo predictions. The default `trypsin` excludes cleavage before proline. Enzyme choice changes the compatible subset, not the all-mappings track.

## Outputs

- `all_mappings.bed` and `tryptic_mappings.bed`: all exact placements and their tryptic-compatible subset, in BED12 format.
- `mappings.tsv`: placement details; `peptides.tsv`: per-peptide counts and status.
- `unmapped.tsv`: peptides without an exact match; `summary.json`: counts and timings.
- `rescue/`: separate approximate candidates when approximate candidates are found.

Rescue candidates are sequence-compatible possibilities, not confirmed variants. Splice mapping depends on the available evidence and search limits.

Ambiguity counts refer to overlapping genomic regions; all distinct block-chain placements remain available. Unsupported trans-spliced annotation transcripts are skipped with a warning. See [mapping conventions](docs/mapping_conventions.md).

For more options, run `peplocus -h`.

Tests: `pip install ".[test]"`, then `python -m pytest -q tests` from a repository checkout.

[Report an issue](https://github.com/qussai96/PepLocus/issues) · [MIT license](LICENSE)
