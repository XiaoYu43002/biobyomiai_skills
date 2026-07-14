#!/usr/bin/env Rscript
# Canonical bulk-deg-analysis driver for GSE52778, reading the contract files produced by
# bulk-geo-data-prep's run_full_pipeline.R in this same project directory. Runs two
# comparisons (Dexamethasone vs Untreated, Albuterol_Dexamethasone vs Untreated) with
# DESeq2 (auto-selected -- raw counts, single-dataset so batch is all-NA and excluded from
# the design), writes deg_results.tsv, and produces volcano/MA plots for each.

skill_root <- "D:/bulkrnaproject/bulk-deg-analysis"
project_root <- "D:/bulkrnaproject/test-projects/GSE52778"

source(file.path(skill_root, "scripts/run_deg_analysis.R"))
source(file.path(skill_root, "scripts/plot_deg_results.R"))

expr_df <- read.delim(file.path(project_root, "01_expression_matrix", "expression_matrix.tsv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
meta <- read.delim(file.path(project_root, "01_expression_matrix", "sample_metadata.tsv"),
                    stringsAsFactors = FALSE)

comparisons <- list(
  c("Dexamethasone", "Untreated"),
  c("Albuterol_Dexamethasone", "Untreated")
)

mat <- as.matrix(expr_df[, setdiff(colnames(expr_df), c("gene_id", "gene_symbol")), drop = FALSE])
rownames(mat) <- expr_df$gene_id
mean_expr <- rowMeans(mat)
out_dir <- file.path(project_root, "03_deg_results")

for (comparison in comparisons) {
  result <- run_deg_analysis(expr_df, meta, group_col = "group", comparison = comparison,
                             batch_col = "batch", project_root = project_root)
  label <- paste0(comparison[1], "_vs_", comparison[2])
  cat(sprintf("%s: method=%s n_sig(padj<0.05)=%d of %d\n",
              label, attr(result, "method_used"), sum(result$padj < 0.05, na.rm = TRUE), nrow(result)))

  write_deg_contract(result, project_root)
  append_deg_manifest(
    list(skill = "bulk-deg-analysis", comparison = label, method = attr(result, "method_used"),
         data_type = attr(result, "data_type"),
         n_genes_before_filter = attr(result, "n_genes_before_filter"),
         n_genes_after_filter = attr(result, "n_genes_after_filter")),
    project_root
  )

  volcano_plot(result, file.path(out_dir, paste0("volcano_", label, ".png")))
  ma_plot(result, mean_expr, file.path(out_dir, paste0("ma_", label, ".png")))
}

cat("\nFinal deg_results.tsv row count:", nrow(read.delim(file.path(out_dir, "deg_results.tsv"))), "\n")
