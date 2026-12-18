# Mapping conventions (PepLocus 1.0.1)

## Exact and approximate searches

The default search first completes all enabled exact stages, then applies both exactly-one-amino-acid edit and one adjacent-residue swap searches to exact-unmapped peptides. `--sensitive` applies both approximate searches to all peptides, including exact-mapped queries. The nine-residue approximate-search minimum applies in both modes; shorter queries can still have exact placements. I/L equivalence costs zero edits. A swap exchanges two distinct residues after I/L normalization. It is not a two-substitution search and is not combined with an additional edit.

`all_mappings.bed`, `tryptic_mappings.bed` and root `mappings.tsv` always contain exact placements only. Approximate candidates remain under `rescue/`. Root `peptides.tsv` reports exact region counts and approximate region counts separately; their sum is not a count of distinct combined loci because regions may overlap. `unmapped.tsv` means no exact placement, even if approximate candidates exist. In sensitive mode exact-mapped queries can have a meaningful `rescue_status`. Rescue summary `additional_mapped_peptides` counts queries without an exact match; `rescued_peptides` counts all queries with approximate candidates and must not be interpreted as additional recovery.

Sensitive mode expands sequence-compatible alternatives; it does not rank them or establish a variant or peptide identity. Enzyme-compatible rescue classification uses query sequence with reference flanks, annotating reference cleavage differences. Both unrestricted and enzyme-compatible outputs remain available. No approximate novel-junction discovery is performed. Supplied splice-path bounds still apply.

`--exact-only` is an advanced control for isolated exact mapping. Legacy `--one-edit`/`--swap` aliases remain accepted but are redundant because both operations are now enabled by default. Direct Python `run_rescue` retains explicit operation arguments for developers.

## Uncertain-residue matching (0.9.0)

Enabled only when the peptide table carries residue confidence: `--residue-scores [COLUMN]` (comma-separated per-residue scores, one per residue of the normalized sequence; without a column, Casanovo's `opt_ms_run[1]_aa_scores`) or `--uncertain-positions COLUMN` (1-based positions or ranges, e.g. `3,4` or `3-5;9`). Residues scored below `--min-residue-score` (default 0.5) are uncertain. When a sequence occurs in several records, a residue is uncertain only if it is uncertain in every record. Empty or `null` fields mark no residue as uncertain. Plain lists and FASTA cannot carry confidence and are rejected for this mode; mzTab PSM sections are read as tables (`sequence` column).

Uncertain residues split a query into confident and uncertain runs. Confident runs must match the translated assembly exactly (I/L equivalent). Each uncertain run is replaced by one or more translated residues whose summed monoisotopic residue mass equals that of the uncertain residues within `--uncertain-mass-tolerance` (default 0.02 Da). Modification masses are ignored in this comparison. Stops and unresolved codons are barriers. The longest confident run (the first one on ties) is the search anchor, so every placement contains it exactly. Queries need at least `--min-confident-residues` (default 8) confident residues and an anchor of at least `--min-anchor-residues` (default 5); others are reported as `too_uncertain`. Placements identical to the query are exact matches and are not repeated. Like approximate matching, only exact-unmapped queries are searched unless `--sensitive` is given. The search covers all six frames and bounded supplied splice paths, never novel junctions.

Results are written to `uncertain/` (`mappings.tsv`, `all_mappings.bed`, `peptides.tsv`). `genome_fill` lists the translated residues replacing each uncertain run, in query order; `query_uncertain` lists the replaced query residues. Every placement is retranslated and realigned before writing, and `peplocus verify` accepts these rows. Placements are sequence-compatible and mass-compatible candidates, not confirmed corrections.

## Protein mapping (1.0.0)

- `--proteins FASTA` searches every peptide against every protein in one Aho-Corasick pass. Matching is exact, with I and L equivalent, and exhaustive: all proteins and all positions are reported. The protein identifier is the first word of the FASTA header; duplicate identifiers are kept and counted in `summary.json`.
- Coordinates are 1-based and inclusive (`start`, `end`). `upstream_aa` and `downstream_aa` give the neighbouring residues (`-` at a protein end).
- Cleavage context: `protein_n_terminus`, `initiator_methionine_removed` (start at position 2 after M), `tryptic` or `nontryptic` at the N-terminus; `protein_c_terminus` (protein end or stop), `tryptic` or `nontryptic` at the C-terminus. `--enzyme` decides whether a cut before proline counts; `none` makes every placement compatible.
- Every placement is checked against the protein sequence before it is written. Without `--assembly`, only protein mapping runs and genome options are rejected.

## Further conventions in PepLocus 0.7.0

## Annotation validation

GTF/GFF exon and CDS relationships are read and checked before the contiguous scan. A transcript spanning multiple contigs or strands is unsupported: the whole transcript is skipped, with its ID in a warning and a count in `summary.json`. This includes trans-spliced organellar models; the assembly itself is still searched in all six frames. Other malformed annotation records still produce an early error. A skipped transcript does not provide ordinary splice paths.

## Regions and placements

A placement is a distinct genomic block chain for a query, contig and strand. A region is a connected component of placements sharing covered bases on the same contig and strand. Connection is transitive; it does not assert that the placements are the same transcript or gene. Merely touching bases and overlap with an intron's bounding span do not connect placements.

`loci`, `tryptic_loci`, `loci_for_peptide`, their rescue counterparts, uniqueness/status and BED scores now use regions. All block chains remain in BED/TSV outputs. `placements` and `tryptic_placements` in the peptide table, and `placements_for_peptide` and `tryptic_placements_for_peptide` in the mapping table, preserve raw placement multiplicities. Summary `mapping_loci` remains the number of exported block-chain records for compatibility; `mapping_regions` reports region counts. The all-placement and enzyme-compatible graphs are constructed separately, so an excluded placement cannot bridge compatible regions. This is a reporting change: old and new ambiguity percentages are not directly interchangeable.

Terminal query insertions are omitted when extending that same translated target by one residue yields a valid one-substitution explanation. This does not remove internal insertions, invent sequence beyond contig/path boundaries, or suppress a terminal insertion without such a substitution. The retained substitution reports its own full genomic coordinates and cleavage context. One-edit alignment verification itself remains ordinary Levenshtein distance one.

## Digestion

- `--enzyme trypsin` (default): K/R cleavage, excluding a following proline.
- `--enzyme trypsin/p`: K/R cleavage including before proline. Choose this when it matches the search engine's configured digestion; inspect the actual configuration rather than inferring it solely from the software name.
- `--enzyme none`: no enzyme restriction, appropriate when no digestion constraint is assumed for de novo peptides. The compatible track then contains every placement.

The all-mappings track is unaffected. Query and reference flanks remain explicit, missed cleavages are not capped, and possible methionine-based start/processing and translated-stop contexts are retained. With `none`, terminal context labels still describe the underlying sequence; compatibility is unrestricted. The historical `tryptic_*` filenames and columns remain stable for downstream consumers and refer to the selected rule's subset.

## Discovery

Discovery defaults to queries of at least 11 aa and introns of at most 10,000 bp. These bounds can be changed with advanced `--discovery-min-length` and `--discovery-max-intron`. They do not restrict exact contiguous matching, rescue length (default 9 aa), or annotation/BAM-supported splice paths. `--max-intron` continues to control BAM junction extraction, default 500,000 bp.

Discovery uses up to `--threads` worker processes (default 8), with progress messages at roughly 20-second intervals while tasks run. Query partitions preserve whole-contig seed-hit and pair-cap semantics, avoiding the false completeness of resetting caps in chromosome windows. Each worker searches a separate query subset; it rereads/translates target sequence, so speedup is not guaranteed to be linear and memory/cache budgets are per worker. Worker results spool to temporary disk rather than accumulating all hits in parent memory. Any cap-limited query remains labelled. Eleven residues and canonical motifs do not establish a false-discovery rate; candidate sequence compatibility requires independent evidence.

## RNA-seq strand tags

`XS` is treated as genomic transcript strand. Minimap2 `ts` is relative to query orientation and is flipped when SAM flag 0x10 is set; valid `XS` takes priority if both are present. Untagged junctions retain motif-based resolution. Minimap2's own [junction writer](https://github.com/lh3/minimap2/blob/master/format.c) converts transcript strand with the alignment reverse flag (`trans_strand == 2` XOR `rev`); its tag writer emits `ts` directly from `trans_strand`. Regression tests cover both signs, both alignment orientations and XS precedence.

## Peptide notation

The parser accepts the 20 standard amino acids, removes balanced `[]`/`()` modification annotations, signed numeric mass shifts such as `M+15.995`, and ProForma-style terminal brackets/separators such as `[Acetyl]-PEPTIDE`. Supported forms normalize before duplicate collapse. This is not a complete ProForma parser: unsupported ambiguity, cross-link, charge and localization syntax is rejected rather than guessed. Ambiguous lowercase `n[...]`/`c[...]` exporter markup still requires an unmodified sequence column. Original modification strings and FASTA labels are not retained as query identifiers.
