# PepLocus

Map mass-spectrometry peptides directly to genome assemblies, including splice-junction peptides. I/L are always treated as equivalent.

<img src="https://raw.githubusercontent.com/wilhelm-lab/PepLocus/main/PepLocus.png" alt="PepLocus overview" width="450">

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

Peptides can be a plain list, FASTA, CSV, TSV or mzTab, including FragPipe and Casanovo output. The default is **8 workers**; change it with `--threads`.

Exact mapping runs first. By default, peptides without an exact placement are searched for one amino-acid substitution, insertion, deletion or adjacent-residue swap. Approximate searches require **9 aa** by default (`--min-rescue-length`).

Add `--sensitive` to search approximate placements for **all peptides**, including those with exact matches. This can increase runtime and ambiguity; exact and approximate tracks remain separate.

Optional `--discover-junctions` searches canonical splice junctions (minimum **11 aa**, maximum intron **10 kb**). Discovery can be very slow for millions of unfiltered peptides in large genomes.

### Uncertain residues (de novo sequencing)

If the table says which residues are uncertain, PepLocus can place peptides by their confident part. Give a column of per-residue scores, or a column of low-confidence positions:

```bash
peplocus -a assembly.fa -p casanovo.mztab --residue-scores --out results            # Casanovo scores
peplocus -a assembly.fa -p peptides.tsv --residue-scores aa_scores --out results     # any score column
peplocus -a assembly.fa -p peptides.tsv --uncertain-positions uncertain --out results  # e.g. 3,4 or 3-5;9
```

Residues scored below `--min-residue-score` (default **0.5**) are uncertain. Confident stretches must match the genome exactly; each uncertain stretch may be replaced by genome residues of the same total mass (`--uncertain-mass-tolerance`, default **0.02 Da**). This covers reordered residues (VL/LV), same-mass combinations (N/GG, Q/AG) and several errors inside uncertain stretches. A peptide needs at least **8** confident residues, with a confident stretch of at least **5** (`--min-confident-residues`, `--min-anchor-residues`). As for approximate matching, only peptides without an exact match are searched unless `--sensitive` is given. Results, including the genome residues that replaced each uncertain stretch, are written to `uncertain/`.

### Mapping to proteins

Give a protein FASTA with `--proteins` to map peptides to proteins instead of, or as well as, the genome:

```bash
peplocus --proteins proteins.fa -p peptides.tsv --out results                 # proteins only
peplocus -a assembly.fa --proteins proteins.fa -p peptides.tsv --out results  # genome and proteins
```

Protein mapping is exact and exhaustive: every protein and every position is reported, with I and L treated as equal. Each placement records the flanking residues and whether it is compatible with the `--enzyme` rule (protein termini and removal of the initiator methionine count as boundaries). Results are written to `proteins/`. Genome options (`--gtf`, `--bam`, `--sensitive`, uncertain residues) need `--assembly`.

Use `--enzyme trypsin/p` to allow K/R cleavage before proline (for matching FragPipe digestion settings), or `--enzyme none` for unrestricted peptides such as Casanovo predictions. The default `trypsin` excludes cleavage before proline. Enzyme choice changes the compatible subset, not the all-mappings track.

### Large peptide lists

Peptides are searched independently, so a list can be split and merged into the same output files as a single run. (Only approximate or uncertain placements across junctions that reach `--max-paths-per-junction` could differ.) To limit memory on one machine, give a limit; the parts run one after another and are merged:

```bash
peplocus -a assembly.fa -p peptides.tsv --max-memory 8G --out results
```

PepLocus chooses the number of parts from a cautious estimate based on list size, genome size and `--threads`. The limit is a target, not a guarantee. Fewer threads need less memory.

To use several machines, map one part per job and merge them, for example as a SLURM array:

```bash
peplocus -a assembly.fa -p peptides.tsv --chunk $SLURM_ARRAY_TASK_ID/10 --out part_$SLURM_ARRAY_TASK_ID  # jobs 1-10
peplocus merge --out results part_*                                                                      # afterwards
```

All parts need the same peptide file, inputs and settings; `merge` refuses incomplete or mixed sets. With a BAM, extract the junctions once and give them to every part with `--junctions`: `peplocus junctions -a assembly.fa -b rnaseq.bam -g models.gtf --out junctions.tsv`.

## Outputs

- `all_mappings.bed` and `tryptic_mappings.bed`: all exact placements and their tryptic-compatible subset, in BED12 format.
- `mappings.tsv`: placement details; `peptides.tsv`: per-peptide counts and status.
- `unmapped.tsv`: peptides without an exact match; `summary.json`: counts and timings.
- `rescue/`: separate approximate candidates when approximate candidates are found.
- `uncertain/`: placements guided by residue confidence, with `peptides.tsv` giving each peptide's status.
- `proteins/` (with `--proteins`): `mappings.tsv` (protein, 1-based start and end, flanking residues, cleavage context), `peptides.tsv` (protein count and IDs per peptide) and `unmapped.tsv`.

Rescue candidates are sequence-compatible possibilities, not confirmed variants. Splice mapping depends on the available evidence and search limits.

Ambiguity counts refer to overlapping genomic regions; all distinct block-chain placements remain available. Unsupported trans-spliced annotation transcripts are skipped with a warning. See [mapping conventions](docs/mapping_conventions.md).

For more options, run `peplocus -h`.

Tests: `pip install ".[test]"`, then `python -m pytest -q tests` from a repository checkout.

[Report an issue](https://github.com/wilhelm-lab/PepLocus/issues) · [MIT license](LICENSE)
