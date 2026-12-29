# GeneStructor metrics (Rust)

This dependency-free Rust CLI replaces the R structure-metrics and metrics-table
steps, and includes the GFF helpers formerly provided by R/awk. It does not
replace the R model scoring/ranking or plotting scripts.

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

The implementation uses only Rust's standard library. Run its focused tests
with `cargo test`.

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
