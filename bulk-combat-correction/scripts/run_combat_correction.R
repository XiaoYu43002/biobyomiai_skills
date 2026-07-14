#!/usr/bin/env Rscript
# run_combat_correction.R
#
# Batch correction for bulk-combat-correction. See SKILL.md for the workflow and
# references/correction-decision-checklist.md for why check_batch_group_confounding() and
# the Step 1 compatibility checks exist -- this is a starting point, not a black box, read
# the checklist before running anything.
#
# Requires: sva, jsonlite

suppressMessages({
  library(sva)
  library(jsonlite)
})

#' Same integer/range heuristic used elsewhere in this family (bulk-geo-data-prep,
#' bulk-deg-analysis), reimplemented locally since skills only share data contracts, not code.
detect_data_type <- function(mat, sample_frac = 0.1) {
  if (nrow(mat) == 0 || ncol(mat) == 0) stop("expression matrix has no rows/columns")
  vals <- as.numeric(mat[sample(seq_len(nrow(mat)), max(1, floor(nrow(mat) * sample_frac))), ])
  vals <- vals[!is.na(vals)]
  is_integer_valued <- all(abs(vals - round(vals)) < 1e-6)
  has_raw_like_range <- max(vals, na.rm = TRUE) > 50
  if (is_integer_valued && has_raw_like_range) "raw_counts" else "processed"
}

#' Step 1 of references/correction-decision-checklist.md: pre-checks that must pass before
#' even considering whether to correct. Returns a list of check results with a $pass summary
#' -- stops with specifics on the first failure ($issues) rather than silently proceeding.
#' $warnings are proceed-with-caution flags (e.g. cross-platform mixing) that don't block by
#' themselves -- surface them to the user and let them decide, per SKILL.md's "don't decide
#' silently" principle; a hard stop here would take that judgment call away from the user
#' just as much as silently proceeding would.
#'
#' platform_col: name of an optional column in meta identifying the array/sequencing
#' platform per sample (e.g. GEO's platform_id/GPL accession), if the caller has one. This
#' isn't one of the contract's mandatory sample_metadata.tsv columns (bulk-geo-data-prep
#' doesn't always carry it through) -- if absent, platform consistency simply can't be
#' checked, which is itself worth telling the user rather than silently skipping.
check_compatibility <- function(mat, meta, platform_col = NULL) {
  issues <- character(0)
  warnings <- character(0)

  if (length(unique(na.omit(meta$batch))) < 2) {
    issues <- c(issues, "sample_metadata.tsv's batch column has fewer than 2 distinct real values -- nothing to correct, this skill doesn't apply to single-dataset projects")
  }

  data_type <- tryCatch(detect_data_type(mat), error = function(e) NA)
  if (is.na(data_type)) {
    issues <- c(issues, "could not determine data type (empty matrix)")
  }

  sample_cols <- colnames(mat)
  missing_from_meta <- setdiff(sample_cols, meta$sample_id)
  missing_from_mat <- setdiff(meta$sample_id, sample_cols)
  if (length(missing_from_meta) > 0 || length(missing_from_mat) > 0) {
    issues <- c(issues, sprintf(
      "sample_id mismatch between expression matrix and metadata -- in matrix but not metadata: %s; in metadata but not matrix: %s",
      paste(missing_from_meta, collapse = ", "), paste(missing_from_mat, collapse = ", ")
    ))
  }

  if (is.null(platform_col) || !platform_col %in% colnames(meta)) {
    warnings <- c(warnings, "no platform/array identifier column available -- cross-platform mixing cannot be checked automatically; ask the user to confirm all batches used comparable technology")
  } else {
    platforms_per_batch <- tapply(meta[[platform_col]], meta$batch, function(x) unique(x))
    if (length(unique(unlist(platforms_per_batch))) > 1) {
      warnings <- c(warnings, sprintf(
        "batches use different platforms (%s) -- ComBat wasn't designed for cross-platform correction; tell the user explicitly before proceeding, don't treat this as routine",
        paste(sprintf("%s=%s", names(platforms_per_batch), sapply(platforms_per_batch, paste, collapse = "/")), collapse = "; ")
      ))
    }
  }

  list(pass = length(issues) == 0, issues = issues, warnings = warnings, data_type = data_type)
}

#' Step 2 of the checklist: cross-tabulate batch x group and classify the confounding
#' severity. Returns the cross-tab plus a classification -- this function reports, it does
#' not decide whether to proceed; that's always the user's call (see SKILL.md).
check_batch_group_confounding <- function(meta) {
  tab <- table(meta$batch, meta$group)
  groups_per_batch <- apply(tab > 0, 1, sum)

  classification <- if (all(groups_per_batch == 1)) {
    "fully_confounded"
  } else if (any(groups_per_batch == 1)) {
    "partially_confounded"
  } else {
    "not_confounded"
  }

  list(cross_tab = tab, groups_per_batch = groups_per_batch, classification = classification)
}

#' Step 3: dispatch to ComBat_seq() (raw counts) or ComBat() (processed values) based on
#' detected data type -- never on user preference or convenience. Refuses a mismatch (e.g.
#' method = "combat" explicitly requested on raw counts) the same way bulk-deg-analysis
#' refuses DESeq2 on processed data.
#'
#' mat: expression matrix, genes x samples (rownames = gene_id)
#' meta: sample_metadata.tsv data.frame, rows aligned to colnames(mat)
#' preserve_col: column in meta to preserve as biological signal while removing batch
#'   effect (typically "group") -- passed to ComBat_seq()'s `group` / ComBat()'s `mod`
run_combat <- function(mat, meta, batch_col = "batch", preserve_col = "group", method = NULL) {
  meta <- meta[match(colnames(mat), meta$sample_id), ]
  data_type <- detect_data_type(mat)

  if (is.null(method)) {
    method <- if (data_type == "raw_counts") "combat_seq" else "combat"
  }
  if (data_type == "raw_counts" && method == "combat") {
    stop("Data looks like raw counts, but method = 'combat' was requested. Classic ComBat() assumes ",
        "continuous/normalized data and will produce meaningless non-integer 'corrected counts' -- ",
        "use method = 'combat_seq' instead. See references/correction-decision-checklist.md.")
  }
  if (data_type == "processed" && method == "combat_seq") {
    stop("Data looks like already-processed/normalized values, not raw counts, but method = 'combat_seq' ",
        "was requested. ComBat_seq() expects integer counts -- use method = 'combat' instead. ",
        "See references/correction-decision-checklist.md.")
  }

  batch <- meta[[batch_col]]
  corrected <- if (method == "combat_seq") {
    group <- meta[[preserve_col]]
    ComBat_seq(as.matrix(mat), batch = batch, group = group)
  } else {
    mod <- model.matrix(as.formula(paste("~", preserve_col)), data = meta)
    ComBat(as.matrix(mat), batch = batch, mod = mod)
  }

  attr(corrected, "method_used") <- method
  attr(corrected, "data_type") <- data_type
  corrected
}

#' Write the corrected matrix + metadata into project_root/02_batch_corrected/, same
#' contract shape as bulk-geo-data-prep's output. gene_symbol_map: named vector gene_id ->
#' gene_symbol (from the original expression_matrix.tsv's columns).
write_corrected_contract <- function(corrected, gene_symbol_map, meta, project_root) {
  out_dir <- file.path(project_root, "02_batch_corrected")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  expr_df <- data.frame(
    gene_id = rownames(corrected),
    gene_symbol = gene_symbol_map[rownames(corrected)],
    corrected,
    check.names = FALSE,
    row.names = NULL
  )
  expr_path <- file.path(out_dir, "expression_matrix.tsv")
  write.table(expr_df, expr_path, sep = "\t", quote = FALSE, row.names = FALSE)

  meta_path <- file.path(out_dir, "sample_metadata.tsv")
  write.table(meta, meta_path, sep = "\t", quote = FALSE, row.names = FALSE)

  list(expr_path = expr_path, meta_path = meta_path)
}

#' Append a run record to project_manifest.json (same audit-log format the rest of the
#' family uses).
append_combat_manifest <- function(entry, project_root) {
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
