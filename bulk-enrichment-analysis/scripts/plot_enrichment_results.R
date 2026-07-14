#!/usr/bin/env Rscript
# plot_enrichment_results.R
#
# Standard enrichment visualizations, all writing PNG files (not just rendering in-memory
# plots, per the family's "results must land on disk" convention).
#
# Requires: enrichplot, clusterProfiler

suppressMessages({
  library(enrichplot)
  library(clusterProfiler)
})

#' Dotplot for an ORA (enrichResult) object -- top categories by significance.
ora_dotplot <- function(result, out_path, show_n = 15) {
  if (nrow(as.data.frame(result)) == 0) stop("enrichment result is empty -- nothing to plot")
  p <- enrichplot::dotplot(result, showCategory = show_n)
  png(out_path, width = 1100, height = 900, res = 130)
  print(p)
  dev.off()
  out_path
}

#' Barplot for an ORA (enrichResult) object -- top categories by gene count.
ora_barplot <- function(result, out_path, show_n = 15) {
  if (nrow(as.data.frame(result)) == 0) stop("enrichment result is empty -- nothing to plot")
  p <- graphics::barplot(result, showCategory = show_n)
  png(out_path, width = 1100, height = 900, res = 130)
  print(p)
  dev.off()
  out_path
}

#' Running-score plot for a GSEA (gseaResult) object -- top N gene sets by significance.
gsea_running_score_plot <- function(result, out_path, top_n = 5) {
  n_sets <- nrow(as.data.frame(result))
  if (n_sets == 0) stop("GSEA result is empty -- nothing to plot")
  p <- enrichplot::gseaplot2(result, geneSetID = seq_len(min(top_n, n_sets)))
  png(out_path, width = 1200, height = 900, res = 130)
  print(p)
  dev.off()
  out_path
}
