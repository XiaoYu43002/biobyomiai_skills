#!/usr/bin/env Rscript
# Full real-data test: merge GSE3524 (GPL96) + GSE13601 (GPL8300) and run bulk-combat-correction.
# Group extraction is dataset-specific ad hoc wrangling for this test only (not shipped skill
# code) -- GSE13601 has a clean source_name_ch1 (now captured generally by parse_characteristics),
# GSE3524 only encodes tumor/normal in the free-text `title` suffix, which per this family's
# design principle is NOT something to parse generically in the shipped skill.

geo_skill <- "D:/bulkrnaproject/bulk-geo-data-prep"
combat_skill <- "D:/bulkrnaproject/bulk-combat-correction"
project_root <- "D:/bulkrnaproject/test-projects/GSE3524_GSE13601"

source(file.path(geo_skill, "scripts/fetch_geo_expression.R"))
source(file.path(geo_skill, "scripts/parse_sample_metadata.R"))
source(file.path(geo_skill, "scripts/write_outputs.R"))
source(file.path(combat_skill, "scripts/run_combat_correction.R"))
source(file.path(combat_skill, "scripts/plot_batch_pca.R"))

d <- readRDS(file.path(project_root, "00_raw", "mapped.rds"))

# GSE13601: group already captured generally via source_name_ch1 -> source_name
d$meta_b$group <- d$meta_b$source_name

# GSE3524: ad hoc test-only extraction from title suffix (T/N) -- NOT shipped skill logic
fetched <- readRDS(file.path(project_root, "00_raw", "fetched_raw.rds"))
titles <- fetched$GSE3524$pdata[match(d$meta_a$sample_id, rownames(fetched$GSE3524$pdata)), "title"]
d$meta_a$group <- ifelse(grepl("T$", titles), "Tumor", ifelse(grepl("N$", titles), "Normal", NA))

cat("GSE3524 group counts:", paste(names(table(d$meta_a$group)), table(d$meta_a$group), sep = "=", collapse = ", "), "\n")
cat("GSE13601 group counts:", paste(names(table(d$meta_b$group)), table(d$meta_b$group), sep = "=", collapse = ", "), "\n")

merged <- merge_geo_datasets(
  matrices = list(GSE3524 = d$built_a$matrix, GSE13601 = d$built_b$matrix),
  gene_symbols = list(GSE3524 = d$built_a$gene_symbol, GSE13601 = d$built_b$gene_symbol),
  metas = list(GSE3524 = d$meta_a[, c("sample_id", "group", "platform_id")],
               GSE13601 = d$meta_b[, c("sample_id", "group", "platform_id")])
)
cat("\nmerged genes (common):", merged$n_genes_common, "\n")
cat("dropped per dataset:", paste(names(merged$n_dropped_per_dataset), merged$n_dropped_per_dataset, sep = "=", collapse = ", "), "\n")
cat("merged samples:", nrow(merged$metadata), "\n")

dir.create(file.path(project_root, "01_expression_matrix"), recursive = TRUE, showWarnings = FALSE)
write.table(
  data.frame(gene_id = rownames(merged$matrix), gene_symbol = merged$gene_symbol[rownames(merged$matrix)],
             merged$matrix, check.names = FALSE),
  file.path(project_root, "01_expression_matrix", "expression_matrix.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(merged$metadata, file.path(project_root, "01_expression_matrix", "sample_metadata.tsv"),
           sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== Step 1: compatibility pre-checks ===\n")
compat <- check_compatibility(merged$matrix, merged$metadata, platform_col = "platform_id")
cat("pass:", compat$pass, " data_type:", compat$data_type, "\n")
cat("issues:", if (length(compat$issues)) paste(compat$issues, collapse = " | ") else "(none)", "\n")
cat("warnings:", if (length(compat$warnings)) paste(compat$warnings, collapse = " | ") else "(none)", "\n")

cat("\n=== Step 2: batch/group confounding ===\n")
conf <- check_batch_group_confounding(merged$metadata)
print(conf$cross_tab)
cat("classification:", conf$classification, "\n")

cat("\n=== PCA before correction ===\n")
dir.create(file.path(project_root, "02_batch_corrected"), recursive = TRUE, showWarnings = FALSE)
plot_batch_pca(merged$matrix, merged$metadata,
               file.path(project_root, "02_batch_corrected", "pca_before.png"), "Before ComBat")

cat("\n=== Step 3: run ComBat ===\n")
corrected <- run_combat(merged$matrix, merged$metadata)
cat("method used:", attr(corrected, "method_used"), " data_type:", attr(corrected, "data_type"), "\n")
cat("corrected dim:", paste(dim(corrected), collapse = " x "), "\n")

cat("\n=== PCA after correction ===\n")
plot_batch_pca(corrected, merged$metadata,
               file.path(project_root, "02_batch_corrected", "pca_after.png"), "After ComBat")

paths <- write_corrected_contract(corrected, merged$gene_symbol, merged$metadata, project_root)
cat("\nwrote:", paths$expr_path, "\n")
cat("wrote:", paths$meta_path, "\n")

append_combat_manifest(
  list(skill = "bulk-combat-correction", method = attr(corrected, "method_used"),
       data_type = attr(corrected, "data_type"), confounding = conf$classification,
       compatibility_warnings = compat$warnings, n_genes = nrow(corrected)),
  project_root
)
cat("\ndone\n")
