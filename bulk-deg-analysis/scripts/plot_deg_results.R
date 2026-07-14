#!/usr/bin/env Rscript
# plot_deg_results.R
#
# Volcano and MA plots for one comparison's deg_results.tsv rows. Both write PNG files --
# per SKILL.md, results must land on disk, not just render in a conversation.

#' Volcano plot: log2FC vs -log10(padj), with a configurable significance threshold.
#' result: a data.frame subset to one comparison (gene_id, gene_symbol, log2FC, pvalue, padj, ...)
#' padj_threshold / log2fc_threshold: used only to color points, not to filter rows out of the plot
volcano_plot <- function(result, out_path, padj_threshold = 0.05, log2fc_threshold = 1) {
  result <- result[!is.na(result$padj) & !is.na(result$log2FC), ]
  sig <- result$padj < padj_threshold & abs(result$log2FC) >= log2fc_threshold
  colors <- ifelse(sig, ifelse(result$log2FC > 0, "#d62728", "#1f77b4"), "grey70")

  png(out_path, width = 900, height = 800, res = 120)
  on.exit(dev.off())
  plot(
    result$log2FC, -log10(result$padj),
    col = colors, pch = 16, cex = 0.6,
    xlab = "log2 fold change", ylab = "-log10(padj)",
    main = paste("Volcano:", unique(result$comparison)[1])
  )
  abline(h = -log10(padj_threshold), lty = 2, col = "grey40")
  abline(v = c(-log2fc_threshold, log2fc_threshold), lty = 2, col = "grey40")
  out_path
}

#' MA plot: mean expression vs log2FC.
#' result: a data.frame subset to one comparison (the contract shape -- gene_id, gene_symbol,
#'   log2FC, pvalue, padj, comparison, method). mean_expr is NOT part of the deg_results.tsv
#'   contract schema, so it is never expected as a column on `result` -- pass it separately.
#' mean_expr: named numeric vector, gene_id -> mean expression across samples (e.g.
#'   rowMeans(filtered_mat) computed by the caller from the same matrix run_deg_analysis()
#'   analyzed), matched to result$gene_id by name.
ma_plot <- function(result, mean_expr, out_path, padj_threshold = 0.05) {
  result <- result[!is.na(result$log2FC), ]
  expr_vals <- mean_expr[result$gene_id]
  if (all(is.na(expr_vals))) {
    stop("none of result$gene_id were found in mean_expr -- check that mean_expr is named by gene_id and covers this comparison's genes.")
  }
  sig <- !is.na(result$padj) & result$padj < padj_threshold
  colors <- ifelse(sig, "#d62728", "grey70")

  png(out_path, width = 900, height = 800, res = 120)
  on.exit(dev.off())
  plot(
    log10(expr_vals + 1), result$log2FC,
    col = colors, pch = 16, cex = 0.6,
    xlab = "log10(mean expression + 1)", ylab = "log2 fold change",
    main = paste("MA plot:", unique(result$comparison)[1])
  )
  abline(h = 0, lty = 2, col = "grey40")
  out_path
}
