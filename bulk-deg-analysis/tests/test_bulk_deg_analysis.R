# Regression tests for the deterministic/statistical logic of bulk-deg-analysis.
# Run with: testthat::test_file("tests/test_bulk_deg_analysis.R")
# Uses synthetic data (a small simulated negative-binomial count matrix with known DE and
# non-DE genes) so these run fast, need no network/GEO access, and can assert on whether
# the pipeline actually recovers a known signal -- not just that it runs without erroring.

suppressMessages(library(testthat))

skill_root <- Sys.getenv("BULK_DEG_SKILL_ROOT", unset = "..")
source(file.path(skill_root, "scripts/run_deg_analysis.R"))
source(file.path(skill_root, "scripts/plot_deg_results.R"))

set.seed(42)

make_synthetic_expr <- function(n_genes = 200, n_de = 20, n_per_group = 4, fc = 4, base_mean = 500) {
  n_samples <- n_per_group * 2
  group <- rep(c("Treated", "Control"), each = n_per_group)
  sample_id <- paste0("S", seq_len(n_samples))

  means <- matrix(base_mean, nrow = n_genes, ncol = n_samples,
                   dimnames = list(paste0("ENSG_G", seq_len(n_genes)), sample_id))
  means[seq_len(n_de), group == "Treated"] <- base_mean * fc

  counts <- matrix(rnbinom(n_genes * n_samples, mu = as.vector(means), size = 20),
                   nrow = n_genes, dimnames = dimnames(means))

  expr_df <- data.frame(
    gene_id = rownames(counts),
    gene_symbol = paste0("SYM", seq_len(n_genes)),
    counts,
    check.names = FALSE,
    row.names = NULL
  )
  meta <- data.frame(sample_id = sample_id, group = group, batch = NA, stringsAsFactors = FALSE)

  list(expr_df = expr_df, meta = meta, n_de = n_de)
}

test_that("read_manifest_data_type classifies bulk-geo-data-prep's recorded data_source, and detects conflicting multi-accession runs", {
  tmp <- tempfile(); dir.create(tmp)
  expect_null(read_manifest_data_type(tmp))  # no manifest at all
  expect_null(read_manifest_data_type(NULL))

  write(jsonlite::toJSON(list(steps = list(
    list(skill = "bulk-geo-data-prep", accession = "GSE1", data_source = "ncbi_generated")
  )), auto_unbox = TRUE), file.path(tmp, "project_manifest.json"))
  expect_equal(read_manifest_data_type(tmp), "raw_counts")

  write(jsonlite::toJSON(list(steps = list(
    list(skill = "bulk-geo-data-prep", accession = "GSE1", data_source = "series_matrix_processed")
  )), auto_unbox = TRUE), file.path(tmp, "project_manifest.json"))
  expect_equal(read_manifest_data_type(tmp), "processed")

  write(jsonlite::toJSON(list(steps = list(
    list(skill = "bulk-geo-data-prep", accession = "GSE1", data_source = "ncbi_generated"),
    list(skill = "bulk-geo-data-prep", accession = "GSE2", data_source = "series_matrix_processed")
  )), auto_unbox = TRUE), file.path(tmp, "project_manifest.json"))
  expect_error(read_manifest_data_type(tmp), "conflicting")
})

test_that("resolve_data_type trusts the manifest when present and agrees, and stops on disagreement rather than picking one", {
  tmp <- tempfile(); dir.create(tmp)
  raw_mat <- matrix(rnbinom(100, mu = 500, size = 10), nrow = 10)
  processed_mat <- matrix(rnorm(100, mean = 6, sd = 2), nrow = 10)

  expect_equal(resolve_data_type(raw_mat, NULL), "raw_counts")  # no manifest -> heuristic only

  write(jsonlite::toJSON(list(steps = list(
    list(skill = "bulk-geo-data-prep", accession = "GSE1", data_source = "ncbi_generated")
  )), auto_unbox = TRUE), file.path(tmp, "project_manifest.json"))
  expect_equal(resolve_data_type(raw_mat, tmp), "raw_counts")  # agree

  expect_error(resolve_data_type(processed_mat, tmp), "Data type mismatch")  # manifest says raw, matrix looks processed
})

test_that("run_deg_analysis picks DESeq2 for small cohorts and limma-voom for large cohorts on raw counts, unless overridden", {
  syn_small <- make_synthetic_expr(n_genes = 60, n_de = 10, n_per_group = 4)
  res_small <- run_deg_analysis(syn_small$expr_df, syn_small$meta, comparison = c("Treated", "Control"), batch_col = "batch")
  expect_equal(attr(res_small, "method_used"), "deseq2")

  syn_large <- make_synthetic_expr(n_genes = 60, n_de = 10, n_per_group = 12)
  res_large <- run_deg_analysis(syn_large$expr_df, syn_large$meta, comparison = c("Treated", "Control"), batch_col = "batch")
  expect_equal(attr(res_large, "method_used"), "limma_voom")

  # explicit override should still be honored even for a large cohort
  res_override <- run_deg_analysis(syn_large$expr_df, syn_large$meta, comparison = c("Treated", "Control"),
                                   batch_col = "batch", method = "deseq2")
  expect_equal(attr(res_override, "method_used"), "deseq2")
})

test_that("detect_data_type distinguishes raw counts from processed values", {
  raw_mat <- matrix(rnbinom(100, mu = 500, size = 10), nrow = 10)
  processed_mat <- matrix(rnorm(100, mean = 6, sd = 2), nrow = 10)

  expect_equal(detect_data_type(raw_mat), "raw_counts")
  expect_equal(detect_data_type(processed_mat), "processed")
})

test_that("validate_contract_input catches duplicate gene_id, missing metadata columns, and sample_id mismatch", {
  syn <- make_synthetic_expr()

  bad_expr <- rbind(syn$expr_df, syn$expr_df[1, ])
  expect_error(validate_contract_input(bad_expr, syn$meta), "duplicate gene_id")

  bad_meta <- syn$meta[, c("sample_id", "group")]  # missing batch
  expect_error(validate_contract_input(syn$expr_df, bad_meta), "missing required column")

  bad_meta2 <- syn$meta[1:3, ]
  expect_error(validate_contract_input(syn$expr_df, bad_meta2), "sample_id mismatch")

  expect_true(validate_contract_input(syn$expr_df, syn$meta))
})

test_that("filter_low_expression removes near-zero genes and keeps expressed ones", {
  counts <- matrix(c(rep(0, 8), rep(500, 8)), nrow = 2, byrow = TRUE,
                   dimnames = list(c("low", "high"), paste0("S", 1:8)))
  group <- factor(rep(c("A", "B"), each = 4))
  filtered <- filter_low_expression(counts, group)
  expect_true("high" %in% rownames(filtered))
  expect_false("low" %in% rownames(filtered))
})

test_that("compute_size_factors returns one positive factor per sample", {
  counts <- matrix(rnbinom(40, mu = 500, size = 10), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("S", 1:4)))
  sf <- compute_size_factors(counts)
  expect_length(sf, 4)
  expect_true(all(sf > 0))
})

test_that("build_design releveles so the comparison's coefficient is directly interpretable, and excludes an all-NA batch", {
  meta <- data.frame(sample_id = paste0("S", 1:8),
                     group = rep(c("Treated", "Control"), each = 4),
                     batch = NA, stringsAsFactors = FALSE)
  built <- build_design(meta, "group", c("Treated", "Control"), "batch")
  expect_false(built$has_batch)
  expect_equal(levels(built$group_factor)[1], "Control")
  expect_equal(built$coef_name, "groupTreated")

  meta$batch <- rep(c("b1", "b2"), 4)
  built2 <- build_design(meta, "group", c("Treated", "Control"), "batch")
  expect_true(built2$has_batch)
})

test_that("run_deg_analysis recovers a known DE signal on synthetic raw counts via DESeq2 (auto-selected)", {
  syn <- make_synthetic_expr(n_genes = 200, n_de = 20, fc = 4)
  result <- run_deg_analysis(syn$expr_df, syn$meta, group_col = "group",
                             comparison = c("Treated", "Control"), batch_col = "batch")

  expect_equal(attr(result, "data_type"), "raw_counts")
  expect_equal(attr(result, "method_used"), "deseq2")
  expect_setequal(colnames(result), c("gene_id", "gene_symbol", "log2FC", "pvalue", "padj", "comparison", "method"))

  de_genes <- paste0("ENSG_G", seq_len(syn$n_de))
  non_de_genes <- setdiff(result$gene_id, de_genes)
  de_padj <- result$padj[result$gene_id %in% de_genes]
  non_de_padj <- result$padj[result$gene_id %in% non_de_genes]

  # the known-DE genes should overwhelmingly come back significant, non-DE mostly not
  expect_gt(mean(de_padj < 0.05, na.rm = TRUE), 0.8)
  expect_lt(mean(non_de_padj < 0.05, na.rm = TRUE), 0.2)
  # direction should be correct: Treated has higher mean, so log2FC should be positive for DE genes
  expect_true(all(result$log2FC[result$gene_id %in% de_genes] > 0))
})

test_that("run_deg_analysis refuses DESeq2/edgeR on processed (non-count) data", {
  syn <- make_synthetic_expr()
  processed_expr <- syn$expr_df
  sample_cols <- setdiff(colnames(processed_expr), c("gene_id", "gene_symbol"))
  processed_expr[sample_cols] <- log2(syn$expr_df[sample_cols] + 1) / 3.7  # break integer-valued-ness

  expect_error(
    run_deg_analysis(processed_expr, syn$meta, comparison = c("Treated", "Control"), method = "deseq2"),
    "already-processed"
  )
  expect_error(
    run_deg_analysis(processed_expr, syn$meta, comparison = c("Treated", "Control"), method = "edger"),
    "already-processed"
  )
  # limma should be allowed and run without erroring
  res_limma <- run_deg_analysis(processed_expr, syn$meta, comparison = c("Treated", "Control"))
  expect_equal(attr(res_limma, "method_used"), "limma")
})

test_that("write_deg_contract appends new comparisons and replaces (not duplicates) a re-run comparison", {
  syn <- make_synthetic_expr(n_genes = 30, n_de = 5)
  tmp <- tempfile()
  dir.create(tmp)

  result1 <- run_deg_analysis(syn$expr_df, syn$meta, comparison = c("Treated", "Control"), batch_col = "batch")
  write_deg_contract(result1, tmp)

  syn$meta$group2 <- ifelse(syn$meta$group == "Treated", "GroupX", "GroupY")
  result2 <- run_deg_analysis(syn$expr_df, syn$meta, group_col = "group2",
                              comparison = c("GroupX", "GroupY"), batch_col = "batch")
  write_deg_contract(result2, tmp)

  combined <- read.delim(file.path(tmp, "03_deg_results", "deg_results.tsv"))
  expect_equal(nrow(combined), nrow(result1) + nrow(result2))
  expect_setequal(unique(combined$comparison), c("Treated_vs_Control", "GroupX_vs_GroupY"))

  # re-running comparison 1 should replace its rows, not duplicate them
  write_deg_contract(result1, tmp)
  combined2 <- read.delim(file.path(tmp, "03_deg_results", "deg_results.tsv"))
  expect_equal(nrow(combined2), nrow(result1) + nrow(result2))
  expect_false(any(duplicated(combined2[, c("comparison", "gene_id")])))
})

test_that("volcano_plot and ma_plot write PNG files without erroring", {
  syn <- make_synthetic_expr(n_genes = 30, n_de = 5)
  result <- run_deg_analysis(syn$expr_df, syn$meta, comparison = c("Treated", "Control"), batch_col = "batch")

  mat <- as.matrix(syn$expr_df[, setdiff(colnames(syn$expr_df), c("gene_id", "gene_symbol"))])
  rownames(mat) <- syn$expr_df$gene_id
  mean_expr <- rowMeans(mat)

  tmp_volcano <- tempfile(fileext = ".png")
  tmp_ma <- tempfile(fileext = ".png")
  volcano_plot(result, tmp_volcano)
  ma_plot(result, mean_expr, tmp_ma)

  expect_true(file.exists(tmp_volcano))
  expect_true(file.exists(tmp_ma))
  expect_gt(file.size(tmp_volcano), 0)
  expect_gt(file.size(tmp_ma), 0)
})
