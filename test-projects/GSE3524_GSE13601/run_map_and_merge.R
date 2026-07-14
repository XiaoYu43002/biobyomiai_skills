#!/usr/bin/env Rscript
# Map GSE3524 (GPL96/hgu133a probes) and GSE13601 (GPL8300/hgu95av2 probes) to Ensembl,
# collapse multi-mapped probes the same way bulk-geo-data-prep collapses Entrez->Ensembl,
# then merge with merge_geo_datasets(). This is test-setup data wrangling (ad hoc probe
# mapping), not part of the shipped skill -- bulk-geo-data-prep's map_gene_ids() doesn't
# support manufacturer probe IDs yet (documented gap in its own docstring).

skill_root <- "D:/bulkrnaproject/bulk-geo-data-prep"
project_root <- "D:/bulkrnaproject/test-projects/GSE3524_GSE13601"

source(file.path(skill_root, "scripts/fetch_geo_expression.R"))
source(file.path(skill_root, "scripts/parse_sample_metadata.R"))
source(file.path(skill_root, "scripts/write_outputs.R"))

suppressMessages({
  library(hgu133a.db)
  library(hgu95av2.db)
})

fetched <- readRDS(file.path(project_root, "00_raw", "fetched_raw.rds"))

map_probes_to_ensembl <- function(counts, annotation_db) {
  probe_ids <- rownames(counts)
  id_map <- AnnotationDbi::select(annotation_db, keys = probe_ids, keytype = "PROBEID",
                                  columns = c("ENSEMBL", "SYMBOL"))
  colnames(id_map)[colnames(id_map) == "PROBEID"] <- "ENTREZID"  # reuse build_expression_matrix()'s from_type param name
  build_expression_matrix(counts, id_map, from_type = "ENTREZID")
}

built_a <- map_probes_to_ensembl(fetched$GSE3524$counts, hgu133a.db)
built_b <- map_probes_to_ensembl(fetched$GSE13601$counts, hgu95av2.db)
cat("GSE3524 mapped:", nrow(built_a$matrix), "genes\n")
cat("GSE13601 mapped:", nrow(built_b$matrix), "genes\n")

meta_a <- parse_characteristics(fetched$GSE3524$pdata)
meta_b <- parse_characteristics(fetched$GSE13601$pdata)
meta_a$platform_id <- "GPL96"
meta_b$platform_id <- "GPL8300"
cat("\nGSE3524 metadata columns:", paste(colnames(meta_a), collapse = ", "), "\n")
cat("GSE13601 metadata columns:", paste(colnames(meta_b), collapse = ", "), "\n")

saveRDS(list(built_a = built_a, built_b = built_b, meta_a = meta_a, meta_b = meta_b),
        file.path(project_root, "00_raw", "mapped.rds"))
cat("\nsaved mapped.rds\n")
