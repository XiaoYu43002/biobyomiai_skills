#!/usr/bin/env Rscript
# plot_batch_pca.R
#
# Mandatory before/after PCA visualization (see references/correction-decision-checklist.md
# Step 4 -- a corrected matrix without this is not a complete deliverable). Colors points by
# batch AND labels by group so both sources of clustering are visible in one plot.

#' PCA plot colored by batch, with group shown as point shape. Log-transforms raw counts
#' (log2(x+1)) before PCA if the matrix looks like counts -- PCA on raw count scale is
#' dominated by a handful of very highly expressed genes and hides real structure.
plot_batch_pca <- function(mat, meta, out_path, title = "PCA") {
  meta <- meta[match(colnames(mat), meta$sample_id), ]

  vals <- as.numeric(mat[sample(seq_len(nrow(mat)), min(500, nrow(mat))), ])
  looks_like_counts <- all(abs(vals - round(vals)) < 1e-6, na.rm = TRUE) && max(vals, na.rm = TRUE) > 50
  mat_for_pca <- if (looks_like_counts) log2(mat + 1) else mat

  pca <- prcomp(t(mat_for_pca), scale. = FALSE)
  pct_var <- round(100 * summary(pca)$importance[2, 1:2], 1)

  batch_factor <- factor(meta$batch)
  group_factor <- factor(meta$group)
  batch_colors <- rainbow(nlevels(batch_factor))[as.integer(batch_factor)]
  group_shapes <- (as.integer(group_factor) - 1) %% 25 + 1

  png(out_path, width = 900, height = 800, res = 120)
  on.exit(dev.off())
  plot(
    pca$x[, 1], pca$x[, 2],
    col = batch_colors, pch = group_shapes, cex = 1.4,
    xlab = sprintf("PC1 (%.1f%%)", pct_var[1]),
    ylab = sprintf("PC2 (%.1f%%)", pct_var[2]),
    main = title
  )
  legend("topright", legend = levels(batch_factor), col = rainbow(nlevels(batch_factor)),
        pch = 16, title = "batch", cex = 0.7, bty = "n")
  legend("bottomright", legend = levels(group_factor), pch = (seq_len(nlevels(group_factor)) - 1) %% 25 + 1,
        title = "group", cex = 0.7, bty = "n")
  out_path
}
