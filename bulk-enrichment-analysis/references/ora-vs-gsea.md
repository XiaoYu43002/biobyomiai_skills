# ORA vs. GSEA: why these need structurally different inputs

This is the mistake this skill exists to prevent — ORA and GSEA answer different questions and need
data shaped differently, and mixing them up doesn't error, it produces a plausible-looking but
meaningless enrichment table.

## ORA (over-representation analysis): "are my significant genes enriched for pathway X?"

Needs two gene ID lists:
- **The significant gene set** — genes passing the comparison's significance thresholds (`padj` and
  `log2FC` cutoffs). This is a small subset of `deg_results.tsv`'s rows for one `comparison`.
- **The background/universe** — every gene that was actually *tested* in this comparison (i.e. every
  `gene_id` in `deg_results.tsv` for this `comparison`, before any significance filtering — this
  already excludes genes `bulk-deg-analysis` dropped in its low-expression filter). **Do not use the
  whole genome or a generic annotation database's full gene list as the universe** — that inflates
  enrichment significance by comparing against genes that were never even eligible to be found
  significant, e.g. genes filtered out for low expression. The correct universe is exactly "what this
  specific comparison tested," which is why `build_ora_input()` derives it directly from the same
  `deg_results.tsv` subset the significant genes came from, never from an external source.

## GSEA (gene set enrichment analysis): "is pathway X's gene set skewed toward one end of my full ranked list?"

Needs one thing:
- **Every tested gene, ranked by a continuous statistic** (this skill uses `log2FC` by default, sorted
  descending) — not filtered to significant genes at all. GSEA's power comes from looking at the
  *whole* distribution of a ranking statistic across all genes, including the ones that individually
  aren't significant; handing it a pre-filtered significant-only list defeats the method and typically
  produces degenerate or meaningless results (clusterProfiler's `gseGO()`/`gseKEGG()` may even refuse
  to run meaningfully on too short a list).

## Why this skill enforces the separation structurally, not just by convention

`build_ora_input()` and `build_gsea_ranked_list()` are the *only* two functions that shape
`deg_results.tsv` data for `enrichGO`/`enrichKEGG` vs. `gseGO`/`gseKEGG` respectively — every
`run_ora_*()` function calls the former, every `run_gsea_*()` function calls the latter, and neither
family of functions accepts a raw gene vector from anywhere else. This means there's no code path where
a GSEA function accidentally receives a pre-filtered significant-only gene set, or an ORA function
receives an unranked full list without significance filtering — the mistake is prevented by the call
graph, not just by a warning in this document.

## Ranking statistic choice for GSEA

`log2FC` is the default (`rank_by = "log2FC"` in `run_gsea_go()`/`run_gsea_kegg()`) — simple and
directly interpretable (positive = higher in the comparison's numerator group). An alternative some
users prefer is a signed significance-weighted statistic (e.g. `sign(log2FC) * -log10(pvalue)`), which
down-weights genes with large but noisy fold changes — this skill doesn't compute this automatically,
but `rank_by` accepts any column name present in `deg_results.tsv`, so callers can add a derived column
before calling if they want a different ranking metric. Don't switch ranking metrics silently between
runs of the same comparison without noting it in the manifest — different rankings can produce
meaningfully different GSEA results.
