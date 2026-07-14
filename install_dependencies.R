#!/usr/bin/env Rscript
# install_dependencies.R
#
# Installs every R/Bioconductor/CRAN package declared across the 5 finalized skills'
# SKILL.md `compatibility` fields (deduplicated), so you don't have to read all 5 and
# install packages one at a time. Only installs the human annotation package
# (org.Hs.eg.db) by default -- pass other organism codes on the command line if you need
# mouse/rat/fly support too (see USAGE below).
#
# Network downloads in this project have been observed to fail transiently (SSL errors
# to bioconductor.org / cran mirrors) even when the connection is generally fine -- this
# script retries each package a few times before giving up, rather than failing on the
# first flaky attempt.
#
# Usage:
#   Rscript install_dependencies.R                  # human only (default)
#   Rscript install_dependencies.R mouse rat fly     # also install other organism packages

args <- commandArgs(trailingOnly = TRUE)

ORGANISM_PACKAGES <- list(
  human = "org.Hs.eg.db",
  mouse = "org.Mm.eg.db",
  rat   = "org.Rn.eg.db",
  fly   = "org.Dm.eg.db"
)

organisms <- c("human", intersect(args, names(ORGANISM_PACKAGES)))
organisms <- unique(organisms)
unknown_args <- setdiff(args, names(ORGANISM_PACKAGES))
if (length(unknown_args) > 0) {
  cat("Ignoring unrecognized argument(s):", paste(unknown_args, collapse = ", "),
      "-- valid organism names are:", paste(names(ORGANISM_PACKAGES), collapse = ", "), "\n")
}

bioc_packages <- unique(c(
  "GEOquery", "Biobase", "AnnotationDbi",           # bulk-geo-data-prep
  "sva",                                             # bulk-combat-correction
  "DESeq2", "edgeR", "limma",                        # bulk-deg-analysis (limma shared with combat-correction)
  "clusterProfiler", "enrichplot", "DOSE",           # bulk-enrichment-analysis
  "STRINGdb",                                        # bulk-ppi-network
  unlist(ORGANISM_PACKAGES[organisms])
))

cran_packages <- c("jsonlite", "testthat", "igraph")

install_with_retry <- function(install_fn, pkgs, max_attempts = 3) {
  remaining <- pkgs
  for (attempt in seq_len(max_attempts)) {
    if (length(remaining) == 0) break
    cat(sprintf("\n--- install attempt %d/%d for: %s ---\n", attempt, max_attempts, paste(remaining, collapse = ", ")))
    tryCatch(install_fn(remaining), error = function(e) cat("attempt errored:", conditionMessage(e), "\n"))
    remaining <- remaining[!vapply(remaining, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
  }
  remaining
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  cat("Installing BiocManager...\n")
  install_with_retry(function(pkgs) install.packages(pkgs, repos = "https://cloud.r-project.org"), "BiocManager")
}

to_install_bioc <- bioc_packages[!vapply(bioc_packages, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
to_install_cran <- cran_packages[!vapply(cran_packages, function(p) requireNamespace(p, quietly = TRUE), logical(1))]

cat("Bioconductor packages already installed:", paste(setdiff(bioc_packages, to_install_bioc), collapse = ", "), "\n")
cat("CRAN packages already installed:", paste(setdiff(cran_packages, to_install_cran), collapse = ", "), "\n")

failed_bioc <- if (length(to_install_bioc) > 0) {
  install_with_retry(function(pkgs) BiocManager::install(pkgs, update = FALSE, ask = FALSE), to_install_bioc)
} else character(0)

failed_cran <- if (length(to_install_cran) > 0) {
  install_with_retry(function(pkgs) install.packages(pkgs, repos = "https://cloud.r-project.org"), to_install_cran)
} else character(0)

cat("\n=== Summary ===\n")
if (length(failed_bioc) == 0 && length(failed_cran) == 0) {
  cat("All packages installed successfully.\n")
} else {
  cat("Failed to install after retries:", paste(c(failed_bioc, failed_cran), collapse = ", "), "\n")
  cat("Try running this script again -- most failures in this project have been transient network issues.\n")
  quit(status = 1)
}

cat("\nNote: bulk-ppi-network's STRINGdb depends on 'sqldf', which depends on 'gsubfn' --\n")
cat("gsubfn sometimes isn't available as a CRAN binary and needs a source build (requires\n")
cat("Rtools on Windows). If STRINGdb fails to load after this script, try:\n")
cat('  install.packages("gsubfn", repos = "https://cloud.r-project.org", type = "source")\n')
