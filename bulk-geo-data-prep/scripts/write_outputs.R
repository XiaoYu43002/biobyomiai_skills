#!/usr/bin/env Rscript
# write_outputs.R
#
# Step 7 of the workflow (see SKILL.md): write the standardized expression matrix and
# sample metadata into the contract format (plan doc section 2.2/2.3), and append a
# record to project_manifest.json (plan doc section 2.4). This is the piece that turns
# fetch_geo_expression.R + parse_sample_metadata.R's in-memory results into the files
# every downstream skill (bulk-combat-correction, bulk-deg-analysis, ...) actually reads.
#
# Requires: jsonlite

suppressMessages(library(jsonlite))

#' Write expression_matrix.tsv per contract: gene_id (Ensembl, unique), gene_symbol,
#' one column per sample. `built` is the return value of build_expression_matrix().
#'
#' project_root: the project's root directory (contains 00_raw/, 01_expression_matrix/, ...)
write_expression_contract <- function(built, project_root) {
  out_dir <- file.path(project_root, "01_expression_matrix")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (any(duplicated(rownames(built$matrix)))) {
    stop("build_expression_matrix() output has duplicate gene_id (Ensembl) rows -- ",
         "this violates the contract's unique-primary-key requirement and must not be written. ",
         "This should not happen if build_expression_matrix() collapsed correctly -- investigate before proceeding.")
  }

  expr_df <- data.frame(
    gene_id = rownames(built$matrix),
    gene_symbol = built$gene_symbol[rownames(built$matrix)],
    built$matrix,
    check.names = FALSE,
    row.names = NULL
  )
  out_path <- file.path(out_dir, "expression_matrix.tsv")
  write.table(expr_df, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  out_path
}

#' Write sample_metadata.tsv per contract: sample_id, group, batch are mandatory and
#' must never be renamed -- downstream skills key off these exact column names.
#'
#' meta: data.frame from parse_characteristics() (or a merge with reconcile_clinical_ids()
#'   output), plus caller-assigned group_col / batch_col.
#' group_col: name of the column in `meta` to rename to "group". This is a judgment call
#'   (which characteristic actually represents the experimental grouping) that the skill
#'   invoker must make explicitly -- there is no reliable heuristic for "which column is
#'   the group" across arbitrary GEO series, so this function refuses to guess.
#' batch_col: name of the column to rename to "batch", or NULL if this is a single-dataset
#'   project (writes batch = NA for every sample, per plan doc 2.2 -- the column must still
#'   exist even when empty).
#' expr_sample_ids: colnames(built$matrix) from the expression matrix this metadata table
#'   is meant to accompany. Required (not optional) -- checking here, at the point both
#'   contract files are produced, is far cheaper than letting a silent mismatch surface
#'   two skills downstream in bulk-deg-analysis. Errors out (does not warn-and-continue)
#'   if the sample_id sets don't match exactly.
write_sample_metadata_contract <- function(meta, project_root, group_col, batch_col = NULL,
                                            expr_sample_ids) {
  if (!group_col %in% colnames(meta)) {
    stop(sprintf("group_col '%s' not found in metadata columns: %s",
                 group_col, paste(colnames(meta), collapse = ", ")))
  }

  missing_from_meta <- setdiff(expr_sample_ids, meta$sample_id)
  missing_from_expr <- setdiff(meta$sample_id, expr_sample_ids)
  if (length(missing_from_meta) > 0 || length(missing_from_expr) > 0) {
    stop(sprintf(
      paste("sample_id mismatch between expression matrix and metadata -- refusing to write.\n",
            "In expression matrix but not metadata: %s\n",
            "In metadata but not expression matrix: %s"),
      if (length(missing_from_meta)) paste(missing_from_meta, collapse = ", ") else "(none)",
      if (length(missing_from_expr)) paste(missing_from_expr, collapse = ", ") else "(none)"
    ))
  }
  out_dir <- file.path(project_root, "01_expression_matrix")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  meta$group <- meta[[group_col]]
  meta$batch <- if (!is.null(batch_col)) meta[[batch_col]] else NA

  other_cols <- setdiff(colnames(meta), c("sample_id", "group", "batch", group_col, batch_col))
  meta <- meta[, c("sample_id", "group", "batch", other_cols)]

  out_path <- file.path(out_dir, "sample_metadata.tsv")
  write.table(meta, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  out_path
}

#' Append one run's record to project_manifest.json (plan doc section 2.4). Creates the
#' file with an empty steps list if it doesn't exist yet. Never overwrites prior entries --
#' this file is a running audit log across every skill in the family, not just this one.
#'
#' entry: a named list describing this run -- see fetch_geo_expression.R /
#'   build_expression_matrix() / reconcile_clinical_ids() outputs for what should go in
#'   here (accession, organism, data source used, package versions, gene ID mapping
#'   stats, how clinical metadata was reconciled, any warnings surfaced to the user).
append_project_manifest <- function(entry, project_root) {
  manifest_path <- file.path(project_root, "project_manifest.json")

  manifest <- if (file.exists(manifest_path)) {
    fromJSON(manifest_path, simplifyVector = FALSE)
  } else {
    list(steps = list())
  }

  entry$timestamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  manifest$steps <- c(manifest$steps, list(entry))

  write(toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, null = "null"), manifest_path)
  manifest_path
}

#' Convenience wrapper: package version info to embed in a manifest entry.
package_versions <- function(pkgs) {
  vers <- lapply(pkgs, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_))
  setNames(vers, pkgs)
}
