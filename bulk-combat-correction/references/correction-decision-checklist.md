# Should this data even be batch-corrected? A checklist, not a rule

This skill's most important behavior is refusing to decide this automatically. Batch correction can
either rescue a multi-dataset analysis or quietly destroy the real biological signal it was supposed
to protect — which one happens depends entirely on how `batch` and `group` relate to each other in
this specific dataset. Work through this checklist with the user before running ComBat/ComBat-seq on
anything.

## Step 1: Compatibility pre-checks (before even considering correction)

These aren't about whether correction is a good idea — they're about whether combining these datasets
into one matrix is valid at all. If any of these fail, stop here; don't proceed to the confounding
check.

- **Organism must match across every dataset being combined.** If `bulk-geo-data-prep` produced this
  multi-GSE project, this should already hold, but verify — don't assume upstream got it right.
- **Platform type should match** (RNA-seq with RNA-seq, microarray with microarray) — and within
  microarray, the same array platform ideally (different Affymetrix generations, e.g. HG-U133A vs.
  HG-U95Av2, have different probe sets and gene coverage). ComBat wasn't designed for cross-platform
  correction; if the user wants to combine mismatched platforms anyway, tell them explicitly this is
  statistically unusual and the result should be interpreted cautiously, not silently attempt it as if
  it were routine. `check_compatibility()` can only check this if a platform identifier column is
  present in `sample_metadata.tsv` — it isn't one of the contract's mandatory columns, so if it's
  missing, tell the user platform consistency couldn't be verified rather than silently assuming it's
  fine.
- **Data type must be uniform across all samples being corrected**: all raw counts, or all
  already-normalized/intensity values — never a mix. `detect_data_type()` (same integer/range heuristic
  used elsewhere in this family, reimplemented locally) checks this; a mixed matrix means something
  upstream went wrong and should be fixed there, not patched here.
- **Gene overlap** across datasets shouldn't have dropped to a tiny fraction of either dataset's genes
  — `bulk-geo-data-prep` should have already reported this when combining multiple GSEs, but re-verify
  here and surface the number to the user if it looks low.

## Step 2: Is `batch` confounded with `group`?

This is the single most consequential check. Build a cross-tabulation of `batch` × `group`
(`check_batch_group_confounding()` does this) and look at it with the user before running anything:

- **Not confounded (healthy case)**: every batch contains samples from multiple groups, ideally in
  similar proportions. ComBat can distinguish "this is a batch effect" from "this is a group effect"
  because both vary independently within each batch. Safe to proceed.
- **Fully confounded (dangerous case)**: each batch contains only one group (e.g. all of GSE-A is
  "treatment", all of GSE-B is "control"). ComBat has no way to tell the difference between "GSE-A vs
  GSE-B technical differences" and "treatment vs control biological differences" — it will remove both
  indiscriminately, potentially destroying the exact signal the analysis is trying to find. **Do not run
  correction silently in this case.** Tell the user plainly: statistical batch correction cannot rescue
  this design, and the real fix (if any) is at the experimental design level, not the analysis level. If
  they still want to proceed, that's their informed call to make, not something this skill should
  quietly do for them.
- **Partially confounded**: some batches skew heavily toward one group but aren't fully single-group.
  Report the cross-tab and the skew, and let the user decide whether it's severe enough to worry about
  — don't classify this into a hard "safe"/"unsafe" bucket, since how much skew is tolerable is itself a
  judgment call that depends on sample sizes and how much the user trusts the result either way.

## Step 3: Pick ComBat vs ComBat-seq based on data type (not user preference)

| Data type | Function | Why |
|---|---|---|
| Raw counts (RNA-seq) | `sva::ComBat_seq()` | Designed specifically for integer count data — models counts with a negative-binomial framework and returns adjusted counts, so the output can still feed DESeq2/edgeR downstream without violating their raw-count assumption |
| Already-normalized/intensity values (microarray, or RNA-seq with only processed values available) | `sva::ComBat()` | Classic empirical Bayes correction for continuous, roughly-normal data — assumes count-specific structure isn't present |

Never run classic `ComBat()` on raw counts (it assumes continuous, not count, data — will produce
non-integer "corrected counts" that are meaningless as input to DESeq2/edgeR) or `ComBat_seq()` on
already-normalized values (it expects integers).

## Step 4: PCA before and after, always

Every correction run must produce a before/after PCA comparison — this is not optional, and it's not
about proving the correction "worked" in a biased way. Before correction, samples should visibly cluster
by `batch` more than by `group` (that's the problem being fixed); after correction, that batch-driven
clustering should be reduced and `group`-driven clustering more visible. If the after-plot doesn't show
this improvement, that's a real finding to report to the user, not something to omit or gloss over —
it may mean the confounding from Step 2 was severe enough that correction couldn't help, or that
something about the correction call was wrong.

**Watch for over-shrinkage with unequal batch sizes.** Observed on a real test case (20 microarray
samples on one platform vs. 58 on another, cleanly separated on PC1 before correction): after
`ComBat()`, batch separation was gone, but the smaller batch's within-batch spread had collapsed almost
to a single point rather than just losing its batch offset. This is expected behavior, not a bug —
ComBat's empirical Bayes shrinkage borrows strength across batches, and a much smaller batch gets pulled
harder toward the larger batch's variance structure. "Batch clustering disappeared" in the after-plot is
not by itself proof the correction is trustworthy — also check whether the smaller batch retained
plausible within-group spread, and mention this caveat to the user when batch sizes are very unequal
(roughly 2x or more difference in sample count is worth a second look).
