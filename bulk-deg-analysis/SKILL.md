---
name: bulk-deg-analysis
version: 1.1.0
description: Run differential expression analysis (DESeq2/edgeR/limma, chosen automatically based on data type) on a contract-formatted bulk RNA-seq or microarray expression matrix and sample metadata table, producing a standardized results table plus volcano/MA plots. Use this whenever the user asks to "find differentially expressed genes", "run DEG analysis", "compare treatment vs control expression", "run DESeq2/edgeR/limma on this data", or references an expression_matrix.tsv/sample_metadata.tsv pair (typically produced by bulk-geo-data-prep, but a user's own matrix in the same shape also works). Do NOT use this for raw FASTQ/BAM alignment, for GEO data acquisition (use bulk-geo-data-prep first), or for pathway-level interpretation of results (use bulk-enrichment-analysis / bulk-ppi-network after this).
compatibility: |
  Requires R with Bioconductor packages: DESeq2, edgeR, limma, and jsonlite (CRAN) for
  project_manifest.json.
  Requires testthat (CRAN) only to run tests/test_bulk_deg_analysis.R -- not needed to
  use the skill itself.
  No network access required -- operates entirely on local contract files.
  No credentials or API keys required.
---

# Bulk RNA-seq Differential Expression Analysis

## Overview

This skill takes the expression matrix + sample metadata produced by `bulk-geo-data-prep` (or an
equivalent user-supplied pair in the same contract format) and runs differential expression between
two groups the user specifies, producing a contract-formatted results table
(`deg_results.tsv`) plus a volcano plot and an MA plot. It does not do the biological interpretation
of *why* a gene is significant — it reports the statistics and lets the user (or
`bulk-enrichment-analysis` downstream) draw the biological conclusions.

The core judgment call this skill makes is **which statistical method fits the data** — DESeq2/edgeR
for raw counts, limma for already-normalized intensity values. Getting this wrong doesn't crash, it
produces a plausible-looking results table built on an invalid statistical assumption. See
`references/method-selection.md` before running anything.

## When to use this skill

Use whenever the user:
- Has an `expression_matrix.tsv` + `sample_metadata.tsv` pair (from `bulk-geo-data-prep` or their own
  data in the same shape) and wants differential expression between groups
- Asks to "run DESeq2/edgeR/limma" on a specific dataset
- Wants a volcano plot or MA plot of DEG results

Do not use for FASTQ/BAM processing, GEO data acquisition (that's `bulk-geo-data-prep`), batch
correction across datasets (that's `bulk-combat-correction`, which should run *before* this skill if
needed), or pathway/network interpretation of results (`bulk-enrichment-analysis` /
`bulk-ppi-network`, which read this skill's output).

## Workflow

1. **Locate input files**. Prefer `project_root/02_batch_corrected/` if it exists (this means
   `bulk-combat-correction` already ran), otherwise `project_root/01_expression_matrix/`. Both must
   contain `expression_matrix.tsv` and `sample_metadata.tsv` — refuse to proceed with only one.
2. **Validate the input against the contract** before analyzing anything: `gene_id` must be unique,
   `sample_metadata.tsv` must have `sample_id`/`group`/`batch` columns, and the expression matrix's
   sample columns must exactly match `sample_metadata$sample_id` (clean column name suffixes like
   `.bam`/`.sorted` first if the matrix didn't come through `bulk-geo-data-prep`). Report a specific
   mismatch and stop rather than proceeding with misaligned data.
3. **Determine data type and method**. Pass `project_root` to `run_deg_analysis()` whenever it's
   available — `resolve_data_type()` will read `bulk-geo-data-prep`'s already-recorded `data_source`
   from `project_manifest.json` instead of re-guessing from the matrix alone, and will stop if that
   disagrees with the numeric heuristic rather than silently picking one. Method defaults then follow
   both data type *and* sample size (raw counts with few replicates per group → DESeq2; raw counts with
   many replicates per group → limma-voom; processed/intensity → limma) — see the full comparison table
   and default-selection logic in `references/method-selection.md`. Do not let the user's stated method
   preference override what the data type actually is (raw vs. processed), but sample-size-driven
   defaults can be overridden if the user has a specific reason (e.g. wants DESeq2's outlier handling
   regardless of cohort size).
4. **Confirm which comparison to run** with the user. `group` can have more than two levels; there is
   no safe default for "which levels to compare" — inspect `unique(sample_metadata$group)` and ask,
   unless already specified. Check whether `batch` has real (non-NA) values and should enter the
   design as a covariate.
5. **Filter low-expression genes** for this comparison's group assignment using `edgeR::filterByExpr()`
   before testing — never test on unfiltered data and filter results afterward.
6. **Compute size factors** via `DESeq2::estimateSizeFactorsForMatrix()` and use them regardless of
   which method actually runs, so results stay comparable across methods (raw-counts data types only —
   doesn't apply to already-processed intensity data).
7. **Run the analysis** with `scripts/run_deg_analysis.R`'s `run_deg_analysis()`, which dispatches to
   `run_deseq2()` / `run_edger()` / `run_limma()` based on step 3's decision.
8. **Write outputs**: `scripts/run_deg_analysis.R`'s `write_deg_contract()` appends this comparison's
   rows to `deg_results.tsv` (creating it if this is the first comparison run), and
   `scripts/plot_deg_results.R`'s `volcano_plot()` / `ma_plot()` write PNGs. Append a
   `project_manifest.json` entry recording method, comparison, design formula, and filtering/size
   factor parameters used.

## Output contract

Write into `project_root/03_deg_results/`:

- `deg_results.tsv` — fixed columns `gene_id, gene_symbol, log2FC, pvalue, padj, comparison, method`
  (`method` is one of `DESeq2`/`edgeR`/`limma`). Multiple comparisons accumulate as additional rows in
  the same file (distinguished by the `comparison` column), not separate files — `bulk-enrichment-
  analysis` and `bulk-ppi-network` both read this exact format and filter by `comparison` themselves.
- `volcano_{comparison}.png`, `ma_{comparison}.png` — one pair per comparison run, filenames suffixed
  with the comparison label to avoid collisions when multiple comparisons accumulate in the same
  project.

## Common pitfalls

- **Don't assume the input matrix is already deduplicated.** `bulk-geo-data-prep`'s contract guarantees
  unique `gene_id`, but if the user hands you their own matrix in the same shape, check for duplicate
  `gene_id` values and stop with a clear error rather than silently picking one arbitrarily or running
  the test on both.
- **Sample column names vs. metadata sample_id**: if the matrix wasn't produced by `bulk-geo-data-prep`,
  column names may carry alignment-pipeline suffixes (`.bam`, `.sorted`) that don't match
  `sample_metadata$sample_id` verbatim. Clean and validate before proceeding — a silent mismatch here
  means every downstream statistic is computed on the wrong sample-to-group assignment.
- **Normalize once, consistently.** Compute DESeq2 size factors up front and reuse them across
  whichever method runs — don't let each method's own default normalization diverge silently, which
  makes results non-comparable if the method choice changes later.
- **Filter before testing, not after.** Running the statistical test on unfiltered data lets low-count
  noise genes distort dispersion/variance estimation even for genes that do matter, and produces a
  volcano plot dominated by non-significant noise.
- **Never treat DESeq2/edgeR/limma output as biological interpretation.** Report `log2FC`, `pvalue`,
  `padj` and let the user (or `bulk-enrichment-analysis`) draw conclusions about what the genes mean —
  don't editorialize about why a gene is significant.
- **DESeq2 and edgeR can agree on log2FC but disagree sharply on significant-gene counts** — this is
  real, documented QL F-test behavior with small sample sizes, not a bug in either implementation. If
  a user runs both and asks why the numbers differ, explain it (see
  `references/method-selection.md`'s caveat) instead of treating one result as wrong.

## Scripts

- `scripts/run_deg_analysis.R` — `detect_data_type()` (raw counts vs. processed numeric heuristic, same
  idea as `bulk-geo-data-prep`'s but reimplemented locally since skills don't share code, only data
  contracts), `read_manifest_data_type()` (reads `bulk-geo-data-prep`'s recorded `data_source` from
  `project_manifest.json`), `resolve_data_type()` (cross-checks the two, stops on disagreement),
  `filter_low_expression()`, `compute_size_factors()`, `run_deseq2()` / `run_edger()` / `run_limma()`
  (each takes the matrix, metadata, group column, comparison, optional batch column, returns a
  contract-shaped data.frame), `run_deg_analysis()` (main dispatcher — resolves data type, then picks a
  default method from both data type and sample size via `LARGE_COHORT_MIN_GROUP_N` unless overridden),
  `write_deg_contract()` (appends to `deg_results.tsv`, validating no `comparison`+`gene_id` duplicate
  rows), `append_deg_manifest()`.
- `scripts/plot_deg_results.R` — `volcano_plot()` (log2FC vs -log10(padj), significance threshold
  configurable), `ma_plot()` (mean expression vs log2FC). Both write PNG files, not just render
  in-memory plots.

These are starting points, not black boxes — read them before running, especially
`references/method-selection.md` for why the method-selection logic is structured this way.

## Tests

`tests/test_bulk_deg_analysis.R` is a synthetic-data regression suite (no network, no real GEO
accessions) covering `detect_data_type()`, the low-expression filter, the size-factor computation, and
the contract-writing validation (duplicate gene_id, duplicate comparison+gene_id, sample_id mismatch).
Run with `Rscript -e 'testthat::test_file("tests/test_bulk_deg_analysis.R")'` from this skill's root
directory after modifying any script here.

## Examples

- "I have expression_matrix.tsv and sample_metadata.tsv from GSE52778, run DEG between Dexamethasone
  and Untreated" — straightforward raw-counts case, DESeq2 selected automatically
- "This is microarray intensity data, compare tumor vs normal" — processed-data case, limma selected
  automatically, DESeq2/edgeR correctly refused
- "Run DEG on GSE3524+GSE13601 after batch correction, adjusting for batch" — multi-factor design,
  reads from `02_batch_corrected/`, includes `batch` as a covariate
