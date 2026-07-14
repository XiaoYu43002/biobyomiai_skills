---
name: bulk-combat-correction
version: 1.0.0
description: Correct batch effects across multiple combined GEO datasets (or any multi-batch bulk RNA-seq/microarray project) using ComBat/ComBat-seq, with mandatory before/after PCA visualization and an explicit checklist for whether correction is even appropriate given how batch relates to the experimental groups. Use this whenever the user has combined multiple GEO series (via bulk-geo-data-prep) or otherwise has a sample_metadata.tsv with a real (non-empty) batch column, and wants to correct for batch effects before differential expression analysis. Do NOT use this for single-dataset projects (batch column empty/all-NA — there's nothing to correct), and do NOT use this to silently decide correction is warranted — always work through references/correction-decision-checklist.md with the user first.
compatibility: |
  Requires R with Bioconductor packages: sva (ComBat/ComBat_seq), limma (PCA plotting
  helpers), jsonlite (CRAN).
  Requires testthat (CRAN) only to run tests/test_bulk_combat_correction.R -- not needed
  to use the skill itself.
  No network access required -- operates entirely on local contract files.
  No credentials or API keys required.
---

# Bulk RNA-seq Batch Correction (ComBat / ComBat-seq)

## Overview

This skill corrects batch effects across a multi-dataset bulk RNA-seq/microarray project — typically
one produced by `bulk-geo-data-prep` combining multiple GEO series — using `sva::ComBat_seq()` (raw
counts) or `sva::ComBat()` (already-normalized values), and writes the corrected matrix into
`project_root/02_batch_corrected/` in the same contract shape as `bulk-geo-data-prep`'s output, so
`bulk-deg-analysis` picks it up automatically (its workflow already prefers `02_batch_corrected/` over
`01_expression_matrix/` when present).

The most consequential thing this skill does is **not deciding on its own whether correction is
appropriate**. Batch correction can rescue a multi-dataset analysis or silently destroy the real
biological signal, depending entirely on whether `batch` and `group` are confounded in this specific
project. See `references/correction-decision-checklist.md` before running anything — it is not
optional reading.

## When to use this skill

Use whenever the user:
- Has a multi-dataset project (`sample_metadata.tsv`'s `batch` column has more than one real value) and
  wants to correct for batch effects before DEG analysis
- Explicitly asks for "ComBat", "batch correction", or "remove batch effects"

Do not use when `batch` is empty/all-NA (single-dataset project — there's nothing to correct; per the
family's contract, `bulk-geo-data-prep` always writes the `batch` column but leaves it NA for
single-dataset projects). Do not silently run correction without working through the decision checklist
with the user first.

## Workflow

1. **Locate input**: `project_root/01_expression_matrix/expression_matrix.tsv` +
   `sample_metadata.tsv` (this skill always reads from `01_expression_matrix/`, since it sits between
   `bulk-geo-data-prep` and `bulk-deg-analysis` in the pipeline — never from `02_batch_corrected/`,
   which is this skill's own output).
2. **Confirm `batch` actually needs correcting**: if all values are NA or there's only one distinct
   batch, stop and tell the user this skill doesn't apply — there's nothing to correct.
3. **Run compatibility pre-checks** (`references/correction-decision-checklist.md` Step 1): organism
   consistency, data type uniformity (`detect_data_type()`), gene overlap. Stop and report specifics if
   any fail rather than proceeding with an invalid combination.
4. **Check batch/group confounding** with `check_batch_group_confounding()` (Step 2 of the checklist).
   Show the cross-tabulation to the user. If fully confounded, say so plainly and let the user decide
   whether to proceed anyway — don't decide for them.
5. **Pick ComBat vs ComBat-seq** based on data type, never on user preference (Step 3) — `run_combat()`
   dispatches automatically but will refuse a method/data-type mismatch (e.g. `ComBat()` on raw counts)
   the same way `bulk-deg-analysis` refuses DESeq2 on processed data.
6. **Generate before/after PCA** with `plot_batch_pca()` — mandatory, not optional (Step 4). If the
   after-plot doesn't show improved group-driven clustering, report that as a real finding.
7. **Write outputs** with `write_corrected_contract()` into `project_root/02_batch_corrected/`, same
   shape as `bulk-geo-data-prep`'s contract. Append a `project_manifest.json` entry recording method,
   confounding assessment, and pre-check results.

## Output contract

Write into `project_root/02_batch_corrected/`:

- `expression_matrix.tsv` — same shape as `bulk-geo-data-prep`'s contract (`gene_id`, `gene_symbol`,
  sample columns), now batch-corrected
- `sample_metadata.tsv` — copied through unchanged (correction doesn't change sample metadata)
- `pca_before.png`, `pca_after.png` — mandatory visual verification (see
  `references/correction-decision-checklist.md` Step 4)

`bulk-deg-analysis` automatically prefers this directory over `01_expression_matrix/` when it exists —
no manual handoff needed once this skill has run.

## Common pitfalls

- **Never decide "should I correct" automatically.** Confounding between `batch` and `group` determines
  whether correction helps or actively destroys signal — always show the cross-tab and let the user
  make the informed call, especially in the fully-confounded case.
- **Never mix ComBat and ComBat-seq based on convenience.** Data type (raw counts vs. processed)
  determines which one is valid — running the wrong one produces meaningless output that doesn't error.
- **Never skip the before/after PCA.** A corrected matrix without visual verification is not a
  deliverable this skill should produce — the point is to make the correction's effect (or lack of one)
  visible, not just claim it happened.
- **Don't silently combine mismatched platforms/organisms.** Run the Step 1 pre-checks before touching
  ComBat at all.

## Scripts

- `scripts/run_combat_correction.R` — `check_compatibility()` (Step 1 pre-checks), `detect_data_type()`
  (same heuristic as other skills in the family, reimplemented locally),
  `check_batch_group_confounding()` (Step 2 cross-tab), `run_combat()` (dispatches to
  `ComBat_seq()`/`ComBat()` based on data type, refuses a mismatch), `write_corrected_contract()`,
  `append_combat_manifest()`.
- `scripts/plot_batch_pca.R` — `plot_batch_pca()` (PCA colored by batch and by group, before/after),
  writes PNG files.

These are starting points, not black boxes — read them before running, especially
`references/correction-decision-checklist.md`.

## Tests

`tests/test_bulk_combat_correction.R` is a synthetic-data regression suite (no network) covering
`detect_data_type()`, `check_batch_group_confounding()`'s confounded/not-confounded/partial
classification, and the method-mismatch refusal logic. Real `ComBat`/`ComBat_seq()` execution is
validated separately against a real multi-GSE project. Run with
`Rscript -e 'testthat::test_file("tests/test_bulk_combat_correction.R")'` from this skill's root
directory.

## Examples

- "I combined GSE3524 and GSE13601, correct for batch before DEG analysis" — standard case: check
  confounding first, `ComBat_seq()` for raw counts, PCA before/after
- "Does this data even need batch correction?" — this skill's decision-checklist workflow itself is the
  answer, not a yes/no guess
- "My batches are exactly treatment vs control, is that a problem?" — fully-confounded case; explain
  why statistical correction can't safely resolve this
