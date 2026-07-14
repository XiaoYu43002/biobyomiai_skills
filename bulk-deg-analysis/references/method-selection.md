# DEG method selection

This is the decision this skill exists to get right — picking the wrong method for the data type
produces plausible-looking but statistically invalid results (e.g. running DESeq2 on already-
normalized intensity values, or limma's linear model on raw counts without variance-stabilizing them
first). Work through this in order for every dataset.

## Step 1: Determine data type

**If this expression matrix came from `bulk-geo-data-prep`, don't re-guess from scratch** —
`project_manifest.json` already recorded a `data_source` for every accession that fed into it
(`ncbi_generated` / `series_matrix_raw` / `supplementary_raw` → raw counts; `series_matrix_processed` →
processed). `run_deg_analysis()`'s `resolve_data_type()` reads this via `read_manifest_data_type()`
when `project_root` is supplied, and treats it as authoritative — but still cross-checks it against the
numeric heuristic (`detect_data_type()`) and **stops rather than silently picking one** if they
disagree (e.g. the matrix was hand-edited after `bulk-geo-data-prep` ran, or the heuristic is fooled by
already-rounded TPM/CPM values that happen to look integer-like). If `project_root` isn't supplied (a
user's own matrix with no manifest), only the numeric heuristic is available and is used directly.

The numeric heuristic itself:
- **Raw counts**: integer-valued (or extremely close to it), wide dynamic range (values commonly in
  the hundreds to tens of thousands).
- **Processed/intensity**: decimals, narrow range, or already log2-transformed (microarray RMA/MAS5
  output, or RNA-seq that only ever had FPKM/TPM available — see `bulk-geo-data-prep`'s
  `series_matrix_processed` case).

This is the same idea as `bulk-geo-data-prep`'s `looks_like_raw_counts()`, reimplemented locally rather
than imported, since skills in this family are independent and only communicate through the data
contract files (including `project_manifest.json` — reading it here is exactly that kind of contract-
file communication, not a code dependency on the other skill).

## Step 2: Pick the method

The three tools differ in more than just "raw counts vs. processed" — statistical model, assumed input,
sample-size behavior, speed, outlier handling, and fold-change estimation all matter:

| | limma (classic) | limma-voom | edgeR | DESeq2 |
|---|---|---|---|---|
| Core model | Linear model + empirical Bayes variance shrinkage | Same, on voom-transformed counts | Negative binomial | Negative binomial |
| Designed for | Continuous intensity (microarray) | Raw RNA-seq counts, "disguised" as continuous via `voom()`'s precision weights | Raw RNA-seq counts | Raw RNA-seq counts |
| Test | moderated t-test / F-test | moderated t-test / F-test | exact test or GLM QLF (this skill uses QLF) | Wald test or LRT (this skill uses Wald via `results()`) |
| Best for small n (2-3 reps/group) | N/A (not for counts) | Weaker — voom's precision weights are less reliable with very few replicates | Good — QLF's moderation designed for this | Good — cross-gene dispersion shrinkage designed for this |
| Best for large n (tens-hundreds/group) | N/A | Good — fast, and counts approach normality at scale | Works, but slow (iterative GLM fitting) | Works, but can be noticeably slow at high sample counts |
| Speed | Fastest | Fast | Slower | Slowest |
| Automatic outlier handling | None | None | None | Yes — Cook's-distance-based, `results()` sets `padj` to `NA` for flagged genes by default |
| Fold-change shrinkage | N/A | N/A | Not built in | `lfcShrink()` (apeglm/ashr) available but **not currently invoked by `run_deseq2()`** — this skill returns the raw MLE log2FC; shrinking low-count/noisy genes' fold changes is a known possible future enhancement, not silently assumed to already be handled |
| Complex designs / covariates | Most flexible (arbitrary contrasts, `duplicateCorrelation` for repeated measures) | Same flexibility as limma, on transformed counts | Supported via `model.matrix`, less intuitive for complex interactions | Supported via `model.matrix`, less intuitive for complex interactions |

**Default selection logic** (`run_deg_analysis()`, when `method` isn't specified):

| Data type | Sample size (min of the two compared groups) | Default method |
|---|---|---|
| Processed/intensity (any) | any | **limma** (classic, no voom) |
| Raw counts | < `LARGE_COHORT_MIN_GROUP_N` (10) | **DESeq2** — cross-gene dispersion shrinkage matters most when replicates are scarce |
| Raw counts | ≥ `LARGE_COHORT_MIN_GROUP_N` (10) | **limma-voom** — faster, and counts approach normality closely enough at this scale that the linear-model approach performs comparably (this mirrors how large cohort studies like GTEx typically operate) |

edgeR is never the silent default — it's statistically comparable to DESeq2 for the small-n case, but
this skill defaults to DESeq2 there specifically for the automatic outlier handling and because
`lfcShrink()` is at least available for future use. Offer edgeR as an explicit alternative rather than
pushing it as better or worse. If the user wants DESeq2's outlier robustness on a dataset that already
falls in the large-n bucket, or wants edgeR/limma-voom's speed on a small dataset, honor that override
— just don't let a stated preference override what the *data type* actually is (raw counts vs.
processed is the one axis this skill won't override on, per Step 1).

**Caveat observed in testing (real data, GSE52778, n=4/group)**: DESeq2 and edgeR's QL F-test can
agree closely on effect direction and magnitude (log2FC correlation > 0.999) while disagreeing sharply
on how many genes clear a given FDR threshold — in one real comparison DESeq2 found ~2100 genes at
padj<0.05 while edgeR found none, even though their raw (pre-FDR) p-value distributions were nearly
identical in the bulk. This traces to the extreme tail: edgeR's QL F-test uses a finite-denominator-df
F-distribution (denominator df ≈ residual df + a small prior df from empirical Bayes shrinkage, e.g.
~12-15 with 4 samples/group), which structurally cannot produce as extreme a p-value as DESeq2's Wald
test for very strong, low-dispersion genes — this is expected, documented QLF behavior (verified: does
not change materially with `glmQLFit(..., robust = TRUE)`), not a bug to "fix" by favoring whichever
method gives more hits. If the user runs both methods on the same comparison and asks why the
significant-gene counts differ so much, explain this rather than treating either result as wrong — and
note that this effect gets worse with fewer replicates per group.

**Caveat observed in testing (real data, GSE52778, n=4/group)**: DESeq2 and edgeR's QL F-test can
agree closely on effect direction and magnitude (log2FC correlation > 0.999) while disagreeing sharply
on how many genes clear a given FDR threshold — in one real comparison DESeq2 found ~2100 genes at
padj<0.05 while edgeR found none, even though their raw (pre-FDR) p-value distributions were nearly
identical in the bulk. This traces to the extreme tail: edgeR's QL F-test uses a finite-denominator-df
F-distribution (denominator df ≈ residual df + a small prior df from empirical Bayes shrinkage, e.g.
~12-15 with 4 samples/group), which structurally cannot produce as extreme a p-value as DESeq2's Wald
test for very strong, low-dispersion genes — this is expected, documented QLF behavior (verified: does
not change materially with `glmQLFit(..., robust = TRUE)`), not a bug to "fix" by favoring whichever
method gives more hits. If the user runs both methods on the same comparison and asks why the
significant-gene counts differ so much, explain this rather than treating either result as wrong — and
note that this effect gets worse with fewer replicates per group.

## Step 3: Normalize consistently regardless of final test

Compute size factors via `DESeq2::estimateSizeFactorsForMatrix()` on the raw counts **before**
branching into DESeq2/edgeR/limma-voom. Use these same size factors in whichever method actually
runs (DESeq2 via `sizeFactors<-`, edgeR by converting to effective library sizes, voom via `lib.size`).
This is not about which method's own normalization is "more correct" — it's about making sure that if
someone re-runs the same comparison through a different method later, the two results are on the same
normalization scale and actually comparable, rather than silently differing because of normalization
choice alone. This step doesn't apply to already-processed/intensity data — that's normalized upstream
already, by definition of being "processed."

## Step 4: Filter low-expression genes before testing

Use `edgeR::filterByExpr()` (keyed on the comparison's group assignment) rather than an ad hoc average-
expression cutoff — it accounts for library size and group sizes automatically and is the field-
standard approach. Filtering happens once per comparison (group assignment differs per comparison, so
which genes count as "expressed enough" can too), before the test, not after — running the test on
unfiltered data and then filtering the results table still lets noise genes affect dispersion/variance
estimation for the genes that do matter.

## Multi-factor designs

When `sample_metadata.tsv`'s `batch` column has more than one non-NA value (i.e. this came out of a
multi-dataset `bulk-combat-correction` run, or the user has a genuine experimental batch), include it
in the design as a covariate (`~ batch + group` for DESeq2/edgeR, or as a covariate in `voom`+`lmFit`
for limma) rather than ignoring it — that reintroduces the very confound `bulk-combat-correction` (or
the batch variable itself) exists to control for. If `batch` is all-NA (`bulk-geo-data-prep`'s
contract for single-dataset projects), don't add it to the design at all — an all-NA/constant column
in a design formula errors out rather than being silently ignored, so check for this explicitly first.

## Choosing which comparison to run

`sample_metadata.tsv`'s `group` column can have more than two levels (e.g. a 4-arm treatment design).
There is no reliable default for "which levels to compare" — running every pairwise combination
automatically produces a combinatorial number of results the user probably didn't ask for and dilutes
attention from the comparison they actually care about. Inspect `unique(sample_metadata$group)` and
ask the user which comparison(s) they want (e.g. "Treatment vs Control") before running anything,
unless they already specified it.
