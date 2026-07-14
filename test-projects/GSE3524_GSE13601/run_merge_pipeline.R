#!/usr/bin/env Rscript
# Real multi-dataset test case for bulk-geo-data-prep's merge_geo_datasets() and (next)
# bulk-combat-correction. GSE3524 + GSE13601 are both human oral squamous cell carcinoma
# datasets, per the original test plan (HANDOFF doc / plan doc section 8).

skill_root <- "D:/bulkrnaproject/bulk-geo-data-prep"
project_root <- "D:/bulkrnaproject/test-projects/GSE3524_GSE13601"

source(file.path(skill_root, "scripts/fetch_geo_expression.R"))
source(file.path(skill_root, "scripts/parse_sample_metadata.R"))
source(file.path(skill_root, "scripts/write_outputs.R"))

dir.create(file.path(project_root, "00_raw"), recursive = TRUE, showWarnings = FALSE)

accessions <- c("GSE3524", "GSE13601")
fetched <- list()
for (acc in accessions) {
  cat("=== fetching", acc, "===\n")
  res <- tryCatch(
    fetch_geo_expression(acc, organism = "human", download_dir = file.path(project_root, "00_raw")),
    error = function(e) { cat("FAILED:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(res)) {
    cat("source:", res$source, " dim:", paste(dim(res$counts), collapse = " x "), "\n")
    fetched[[acc]] <- res
  }
}
saveRDS(fetched, file.path(project_root, "00_raw", "fetched_raw.rds"))
cat("\ndone fetching, saved", length(fetched), "of", length(accessions), "accessions\n")
