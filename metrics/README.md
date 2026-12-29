# GeneStructor metrics (Rust)

This dependency-free Rust CLI replaces the R structure-metrics and metrics-table
steps, includes the GFF helpers formerly provided by R/awk, and renders ranked
gene models as SVG. It does not replace the R model scoring/ranking scripts.

Build from this directory with `cargo build --release`; the executable will be
at `target/release/genestructor-metrics`.

## Structure pLDDT

```sh
genestructor-metrics structure --input-dir structures --out structure_metrics.csv
```

Reads non-recursive `.pdb` and `.cif` files, takes the mean B-factor per residue
(chain, residue number, and insertion code), then reports mean residue pLDDT,
residue count, and counts strictly above 50, 60, 70, 80, and 90. Unreadable
structures are retained with `NA` metrics.

For recursive ColabFold-style input, including JSON pTM/pLDDT sidecars:

```sh
genestructor-metrics scan-structures \
  --input-dir predictions \
  --out structure_metrics.csv \
  --max-workers 4
```

This emits `idx`, file metadata, source, pTM, per-residue pLDDT statistics, and
an error column. It processes `.json`, `.pdb`, and `.cif` files recursively;
`--limit N` can restrict a run for inspection. Its output can be supplied to
the `table` command as `--structures`.

## Combined evidence table

```sh
genestructor-metrics table \
  --ids example/transcript_gene.tab \
  --structure-map example/structure_map.tsv \
  --structures structure_metrics.csv \
  --foldseek-pdb example/foldseek_pdb.m8 \
  --foldseek-afsp example/foldseek_afsp.m8 \
  --interpro example/interproscan.tsv \
  --psauron example/psauron_scores.csv \
  --out metrics.tsv
```

The table step supports the same input forms as `scripts/build_metrics_table.R`:
`--foldseek-csv` can be used instead of the two m8 files. It chooses the
lowest-E-value Foldseek hit below `1e-5` per query, optionally excludes an exact
taxon name from the AlphaFold/Swiss-Prot file, calculates the greater of merged
InterPro and Pfam coverage, and takes the maximum PSAURON score per protein.
Missing metrics are written as `NA`. Structure and sequence evidence can be
matched through `--structure-map`.

The per-structure Foldseek directory post-processor is available as:

```sh
genestructor-metrics foldseek-batch \
  --pdb-dir pdb \
  --afsp-dir afsp \
  --out all_foldseek_results.csv \
  --exclude-taxon "Oryza sativa Japonica Group"
```

It selects the eligible hit with the lowest E-value from each `.m8` file and
combines the PDB and AFSP hit columns by query filename, matching the original
Python helper.

The implementation uses only Rust's standard library. Run its focused tests
with `cargo test`.

The trained ensemble scoring/ranking step remains outside this Rust CLI: this
checkout does not contain the `model_*.rds` files, and their serialized
tidymodels preprocessing cannot be reproduced from the available files alone.
External prediction/search tools (ColabFold, Foldseek, InterProScan, and
PSAURON) also remain separate; this CLI processes their output files.

## GFF utilities

Simplify the ninth GFF column to retain `ID`, `Parent`, `protein_id`, `Name`,
and `transcript_id` attributes, preserving comments and attribute order:

```sh
genestructor-metrics simplify-gff --input merged.gff3 --out simplified.gff3
```

Extract distinct `ID`/`Parent` pairs from `mRNA` features into a TSV:

```sh
genestructor-metrics transcript-ids --input simplified.gff3 --out transcript_gene.tab
```

Rename numeric sequence IDs 1 through 12 to `chr01` through `chr12` in the
first GFF column, leaving comments and all other sequence IDs unchanged:

```sh
genestructor-metrics rename-chr --input annotation.gff3 --out renamed.gff3
```

## Ranked gene model plot

Render the CDS/UTR tracks for one gene from the ranked table and GFF3:

```sh
genestructor-metrics plot-gene \
  --ranked ranked.tsv \
  --gff example/Os06g0113150.gff3 \
  --gene Os06g0113150 \
  --out Os06g0113150.svg
```

The SVG shows transcript tracks, strand direction, database-colored CDS/UTR
features, transcript IDs, ranks, scores, and genomic coordinates. Collapsed
transcript IDs in `transcript_id_collapsed` are expanded into separate tracks.
`--width` sets the output width in inches (default 10); height scales with the
number of tracks. SVG is the supported output format.
