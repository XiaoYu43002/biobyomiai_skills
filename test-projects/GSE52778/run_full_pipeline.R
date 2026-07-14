#!/usr/bin/env Rscript
# Full bulk-geo-data-prep pipeline for GSE52778, using only the skill's actual scripts
# (fetch_geo_expression.R, parse_sample_metadata.R, write_outputs.R) -- this is what
# running the finished skill against this accession should look like end-to-end.

skill_root <- "D:/bulkrnaproject/bulk-geo-data-prep"
project_root <- "D:/bulkrnaproject/test-projects/GSE52778"

source(file.path(skill_root, "scripts/fetch_geo_expression.R"))
source(file.path(skill_root, "scripts/parse_sample_metadata.R"))
source(file.path(skill_root, "scripts/write_outputs.R"))

dir.create(file.path(project_root, "00_raw"), recursive = TRUE, showWarnings = FALSE)

res <- fetch_geo_expression("GSE52778", organism = "human",
                             download_dir = file.path(project_root, "00_raw"))

id_map <- map_gene_ids(rownames(res$counts), organism = "human", from_type = "ENTREZID")
built <- build_expression_matrix(res$counts, id_map, from_type = "ENTREZID")

expr_path <- write_expression_contract(built, project_root)

meta <- parse_characteristics(res$pdata)
# REVIEW BEFORE RUNNING equivalent: 'treatment' is the natural group variable for this
# series (4-arm dexamethasone/albuterol design) -- confirmed by inspecting the parsed
# characteristics, not guessed blindly.
meta_path <- write_sample_metadata_contract(meta, project_root, group_col = "treatment",
                                             expr_sample_ids = colnames(built$matrix))

manifest_path <- append_project_manifest(
  list(
    skill = "bulk-geo-data-prep",
    accession = "GSE52778",
    organism = "human",
    data_source = res$source,
    gene_id_mapping = list(
      from_type = "ENTREZID",
      to = "ENSEMBL",
      n_input_genes = nrow(res$counts),
      n_final_genes = nrow(built$matrix),
      n_dropped_no_ensembl = built$n_dropped_no_ensembl
    ),
    clinical_metadata_source = "characteristics_ch1",
    group_column_used = "treatment",
    batch_column_used = NULL,
    packages = package_versions(c("GEOquery", "AnnotationDbi", "org.Hs.eg.db"))
  ),
  project_root
)

cat("expression_matrix.tsv:", expr_path, "\n")
cat("sample_metadata.tsv:", meta_path, "\n")
cat("project_manifest.json:", manifest_path, "\n")
cat("\n--- manifest contents ---\n")
cat(readLines(manifest_path), sep = "\n")
