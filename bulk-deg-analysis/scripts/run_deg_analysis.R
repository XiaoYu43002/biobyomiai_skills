#!/usr/bin/env Rscript
# run_deg_analysis.R
#
# Core differential expression logic for bulk-deg-analysis. See SKILL.md for the workflow
# this is meant to fit into and references/method-selection.md for why the method-picking
# logic is structured the way it is. This is a starting point, not a black box -- read it
# before running.
#
# Requires: DESeq2, edgeR, limma, jsonlite

suppressMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

#' Validate that an expression matrix + sample metadata pair actually satisfies the
#' data contract before analyzing anything. Stops with a specific, actionable message
#' rather than letting misaligned data flow silently into a statistical test.
#'
#' expr_df: data.frame as read from expression_matrix.tsv (columns gene_id, gene_symbol,
#'   then one column per sample)
#' meta: data.frame as read from sample_metadata.tsv (must have sample_id, group, batch)
validate_contract_input <- function(expr_df, meta) {
  if (any(duplicated(expr_df$gene_id))) {
    stop(sprintf("expression matrix has %d duplicate gene_id values -- refusing to analyze. ",
                 sum(duplicated(expr_df$gene_id))),
         "If this matrix wasn't produced by bulk-geo-data-prep, deduplicate to one row per ",
         "gene_id (keeping the highest cross-sample-expression row) before running this skill.")
  }
  required_meta_cols <- c("sample_id", "group", "batch")
  missing_cols <- setdiff(required_meta_cols, colnames(meta))
  if (length(missing_cols) > 0) {
    stop(sprintf("sample_metadata.tsv is missing required column(s): %s",
                 paste(missing_cols, collapse = ", ")))
  }
  sample_cols <- setdiff(colnames(expr_df), c("gene_id", "gene_symbol"))
  missing_from_meta <- setdiff(sample_cols, meta$sample_id)
  missing_from_expr <- setdiff(meta$sample_id, sample_cols)
  if (length(missing_from_meta) > 0 || length(missing_from_expr) > 0) {
    stop(sprintf(
      paste("sample_id mismatch between expression matrix and metadata -- refusing to analyze.\n",
            "In expression matrix but not metadata: %s\n",
            "In metadata but not expression matrix: %s"),
      if (length(missing_from_meta)) paste(missing_from_meta, collapse = ", ") else "(none)",
      if (length(missing_from_expr)) paste(missing_from_expr, collapse = ", ") else "(none)"
    ))
  }
  invisible(TRUE)
}

#' Heuristic: is this expression matrix raw counts, or already-processed intensity values?
#' Same idea as bulk-geo-data-prep's looks_like_raw_counts(), reimplemented locally --
#' skills in this family only communicate through data contract files, not shared R code.
detect_data_type <- function(mat, sample_frac = 0.1) {
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    stop("expression matrix has no rows/columns -- cannot determine data type")
  }
  vals <- as.numeric(mat[sample(seq_len(nrow(mat)), max(1, floor(nrow(mat) * sample_frac))), ])
  vals <- vals[!is.na(vals)]
  is_integer_valued <- all(abs(vals - round(vals)) < 1e-6)
  has_raw_like_range <- max(vals, na.rm = TRUE) > 50
  if (is_integer_valued && has_raw_like_range) "raw_counts" else "processed"
}

#' Filter low-expression genes for this comparison's group assignment using edgeR's
#' field-standard filterByExpr() rather than an ad hoc average-expression cutoff --
#' accounts for library size and group sizes automatically. Must run before testing,
#' not after (see SKILL.md common pitfalls).
filter_low_expression <- function(counts, group) {
  keep <- filterByExpr(counts, group = group)
  counts[keep, , drop = FALSE]
}

#' Compute DESeq2 size factors on raw counts, for use regardless of which method ends up
#' running (see references/method-selection.md Step 3 -- this is about cross-method
#' comparability, not about DESeq2 being the "correct" normalization).
compute_size_factors <- function(counts) {
  DESeq2::estimateSizeFactorsForMatrix(counts)
}

#' Build a design formula/matrix with the comparison's reference level set correctly, so
#' the model.matrix coefficient for comparison[1] directly gives log2FC(comparison[1] vs
#' comparison[2]) without needing to hand-build contrast vectors for every method.
#' Returns list(design = model.matrix, group_factor = releveled factor, has_batch = logical,
#' coef_name = the design matrix column name for the comparison's effect of interest).
build_design <- function(meta, group_col, comparison, batch_col = NULL) {
  group_factor <- factor(meta[[group_col]])
  if (!all(comparison %in% levels(group_factor))) {
    stop(sprintf("comparison levels %s not both found in %s column values: %s",
                 paste(comparison, collapse = ", "), group_col,
                 paste(levels(group_factor), collapse = ", ")))
  }
  group_factor <- relevel(group_factor, ref = comparison[2])
  meta[[group_col]] <- group_factor

  has_batch <- !is.null(batch_col) && length(unique(na.omit(meta[[batch_col]]))) > 1
  if (has_batch) {
    meta[[batch_col]] <- factor(meta[[batch_col]])
    design <- model.matrix(as.formula(paste("~", batch_col, "+", group_col)), data = meta)
  } else {
    design <- model.matrix(as.formula(paste("~", group_col)), data = meta)
  }

  coef_name <- colnames(design)[colnames(design) == paste0(group_col, comparison[1])]
  if (length(coef_name) == 0) {
    stop(sprintf("could not find design matrix column for comparison level '%s' -- ",
                 comparison[1]), "this usually means the level name contains characters ",
         "R's model.matrix() renamed; check colnames(design) manually.")
  }

  list(design = design, group_factor = group_factor, has_batch = has_batch, coef_name = coef_name)
}

#' Shape a method's raw results into the deg_results.tsv contract row format.
to_contract_rows <- function(gene_id, gene_symbol, log2FC, pvalue, padj, comparison_label, method) {
  data.frame(
    gene_id = gene_id,
    gene_symbol = gene_symbol,
    log2FC = log2FC,
    pvalue = pvalue,
    padj = padj,
    comparison = comparison_label,
    method = method,
    stringsAsFactors = FALSE
  )
}

#' Run DESeq2 for one comparison. counts must be raw counts (integer-valued).
run_deseq2 <- function(counts, gene_symbol_map, meta, group_col, comparison, batch_col = NULL,
                       size_factors = NULL) {
  built <- build_design(meta, group_col, comparison, batch_col)
  design_formula <- if (built$has_batch) as.formula(paste("~", batch_col, "+", group_col)) else as.formula(paste("~", group_col))

  meta_for_dds <- meta
  meta_for_dds[[group_col]] <- built$group_factor
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta_for_dds, design = design_formula)
  if (!is.null(size_factors)) {
    sizeFactors(dds) <- size_factors[colnames(counts)]
  }
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = c(group_col, comparison[1], comparison[2]))
  res_df <- as.data.frame(res)

  comparison_label <- paste0(comparison[1], "_vs_", comparison[2])
  to_contract_rows(
    gene_id = rownames(res_df),
    gene_symbol = gene_symbol_map[rownames(res_df)],
    log2FC = res_df$log2FoldChange,
    pvalue = res_df$pvalue,
    padj = res_df$padj,
    comparison_label = comparison_label,
    method = "DESeq2"
  )
}

#' Run edgeR (QL F-test) for one comparison. counts must be raw counts.
run_edger <- function(counts, gene_symbol_map, meta, group_col, comparison, batch_col = NULL,
                      size_factors = NULL) {
  built <- build_design(meta, group_col, comparison, batch_col)

  y <- DGEList(counts = counts, group = built$group_factor)
  if (!is.null(size_factors)) {
    # DESeq2 size factors already encode BOTH raw library depth and composition bias in
    # one number. edgeR's norm.factors are meant to be a composition-only correction that
    # sits ON TOP of y$samples$lib.size (= raw colSums by default) -- assigning the size
    # factor directly to norm.factors here would double-apply the library-size effect
    # (norm.factor * lib.size would be roughly size_factor^2-proportional), which silently
    # over-corrects and was observed to erase almost all significance in testing. Divide
    # out the raw-library-size-proportional component first so only the composition-bias
    # portion of the size factor ends up in norm.factors.
    sf <- size_factors[colnames(counts)]
    raw_lib_size <- colSums(counts)
    raw_lib_prop <- raw_lib_size / exp(mean(log(raw_lib_size)))
    y$samples$norm.factors <- sf / raw_lib_prop
  } else {
    y <- calcNormFactors(y)
  }
  y <- estimateDisp(y, built$design)
  fit <- glmQLFit(y, built$design)
  qlf <- glmQLFTest(fit, coef = built$coef_name)
  tt <- topTags(qlf, n = Inf, sort.by = "none")$table

  comparison_label <- paste0(comparison[1], "_vs_", comparison[2])
  to_contract_rows(
    gene_id = rownames(tt),
    gene_symbol = gene_symbol_map[rownames(tt)],
    log2FC = tt$logFC,
    pvalue = tt$PValue,
    padj = tt$FDR,
    comparison_label = comparison_label,
    method = "edgeR"
  )
}

#' Run limma for one comparison. If voom = TRUE, `mat` is treated as raw counts and
#' variance-stabilized via voom() first (multi-factor raw-counts design, limma path).
#' If voom = FALSE, `mat` is treated as already-normalized/log intensity values.
run_limma <- function(mat, gene_symbol_map, meta, group_col, comparison, batch_col = NULL,
                      size_factors = NULL, voom = FALSE) {
  built <- build_design(meta, group_col, comparison, batch_col)

  if (voom) {
    # Same double-counting risk as run_edger()'s norm.factors -- voom's lib.size is meant
    # to be the EFFECTIVE library size directly (not raw lib.size further scaled by
    # something already proportional to raw lib.size). Rescale the size factors to share
    # the raw library sizes' geometric mean, so the result is proportional to the size
    # factor alone rather than size_factor * raw_lib_size.
    lib_size <- if (!is.null(size_factors)) {
      sf <- size_factors[colnames(mat)]
      (sf / exp(mean(log(sf)))) * exp(mean(log(colSums(mat))))
    } else NULL
    v <- limma::voom(mat, built$design, lib.size = lib_size)
    fit <- lmFit(v, built$design)
  } else {
    fit <- lmFit(mat, built$design)
  }
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = built$coef_name, number = Inf, sort.by = "none")

  comparison_label <- paste0(comparison[1], "_vs_", comparison[2])
  to_contract_rows(
    gene_id = rownames(tt),
    gene_symbol = gene_symbol_map[rownames(tt)],
    log2FC = tt$logFC,
    pvalue = tt$P.Value,
    padj = tt$adj.P.Val,
    comparison_label = comparison_label,
    method = "limma"
  )
}

#' Look for bulk-geo-data-prep entries in project_manifest.json and derive the raw-vs-
#' processed classification they recorded, so it can be cross-checked against the local
#' numeric heuristic (detect_data_type()) rather than re-guessing from scratch on data
#' whose origin is already known. Returns "raw_counts", "processed", or NULL if
#' project_root is NULL, the manifest doesn't exist, or it has no bulk-geo-data-prep entry
#' (e.g. the user supplied their own matrix, not one produced by that skill).
#'
#' Stops with an error if multiple bulk-geo-data-prep runs recorded in the manifest
#' disagree on raw vs. processed -- that means this expression matrix may already mix
#' raw counts and processed values across accessions, which no single method here can
#' validly analyze, and picking one classification silently would hide that problem.
read_manifest_data_type <- function(project_root) {
  if (is.null(project_root)) return(NULL)
  manifest_path <- file.path(project_root, "project_manifest.json")
  if (!file.exists(manifest_path)) return(NULL)

  manifest <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
  geo_steps <- Filter(function(s) identical(s$skill, "bulk-geo-data-prep"), manifest$steps)
  if (length(geo_steps) == 0) return(NULL)

  raw_sources <- c("ncbi_generated", "series_matrix_raw", "supplementary_raw")
  processed_sources <- c("series_matrix_processed")
  classify <- function(ds) {
    if (is.null(ds)) return(NA_character_)
    if (ds %in% raw_sources) "raw_counts"
    else if (ds %in% processed_sources) "processed"
    else NA_character_
  }
  classes <- unique(na.omit(vapply(geo_steps, function(s) classify(s$data_source), character(1))))

  if (length(classes) == 0) return(NULL)
  if (length(classes) > 1) {
    stop(sprintf(
      paste("project_manifest.json records multiple bulk-geo-data-prep runs with conflicting",
            "data types (%s) -- this expression matrix may mix raw counts and processed values",
            "across accessions, which is not valid input for any single method here.",
            "Investigate before running DEG analysis."),
      paste(classes, collapse = ", ")
    ))
  }
  classes[[1]]
}

#' Determine the data type to actually use: cross-check the manifest's recorded data
#' source (if available) against the local numeric heuristic, and stop rather than
#' silently picking one if they disagree -- a disagreement usually means either the
#' matrix was edited after bulk-geo-data-prep ran, or the heuristic is being fooled
#' (e.g. already-rounded TPM/CPM values that look integer-like).
resolve_data_type <- function(mat, project_root = NULL) {
  heuristic <- detect_data_type(mat)
  manifest_type <- read_manifest_data_type(project_root)
  if (is.null(manifest_type)) return(heuristic)

  if (manifest_type != heuristic) {
    stop(sprintf(
      paste("Data type mismatch: project_manifest.json (from bulk-geo-data-prep) says this data is",
            "'%s', but inspecting the matrix values looks like '%s'. Resolve this before proceeding",
            "-- do not silently pick one (see references/method-selection.md)."),
      manifest_type, heuristic
    ))
  }
  manifest_type
}

#' Below this sample size (per group, in the two groups being compared), raw-counts data
#' defaults to DESeq2/edgeR rather than limma-voom -- with few replicates, DESeq2/edgeR's
#' cross-gene dispersion shrinkage stabilizes variance estimates much better than a linear
#' model on voom-transformed counts. At or above it, limma-voom becomes the default: it is
#' substantially faster, and with enough replicates per group counts approach normality
#' closely enough that the linear-model approach performs comparably. See
#' references/method-selection.md for the full comparison this threshold is based on.
LARGE_COHORT_MIN_GROUP_N <- 10

#' Main dispatcher: given the loaded contract data.frame + metadata, pick a method (unless
#' the caller overrides it) and run one comparison end to end (filter -> size factors ->
#' test). Returns a contract-shaped data.frame ready for write_deg_contract().
#'
#' expr_df: data.frame as read from expression_matrix.tsv (gene_id, gene_symbol, sample columns)
#' meta: data.frame as read from sample_metadata.tsv
#' comparison: character(2), c(level_of_interest, reference_level) -- e.g. c("Dexamethasone", "Untreated")
#' method: NULL (auto-detect per references/method-selection.md), or one of "deseq2","edger","limma","limma_voom"
#' project_root: if supplied and project_manifest.json exists there with a bulk-geo-data-prep
#'   entry, its recorded data_source is used (and cross-checked against the numeric
#'   heuristic) instead of guessing from the matrix alone. NULL is fine for a user-supplied
#'   matrix with no manifest -- falls back to the numeric heuristic only.
run_deg_analysis <- function(expr_df, meta, group_col = "group", comparison, batch_col = "batch",
                             method = NULL, project_root = NULL) {
  validate_contract_input(expr_df, meta)

  sample_cols <- setdiff(colnames(expr_df), c("gene_id", "gene_symbol"))
  mat <- as.matrix(expr_df[, sample_cols, drop = FALSE])
  rownames(mat) <- expr_df$gene_id
  gene_symbol_map <- setNames(expr_df$gene_symbol, expr_df$gene_id)
  meta <- meta[match(colnames(mat), meta$sample_id), ]

  data_type <- resolve_data_type(mat, project_root)
  if (is.null(method)) {
    if (data_type == "raw_counts") {
      group_sizes <- table(meta[[group_col]][meta[[group_col]] %in% comparison])
      min_group_n <- min(group_sizes[comparison])
      method <- if (min_group_n >= LARGE_COHORT_MIN_GROUP_N) "limma_voom" else "deseq2"
    } else {
      method <- "limma"
    }
  }
  if (data_type == "processed" && method %in% c("deseq2", "edger")) {
    stop(sprintf(
      "Data looks like already-processed/normalized values, not raw counts, but method '%s' was requested. ",
      method), "DESeq2/edgeR assume count data and will produce invalid results on intensity values -- ",
      "use method = 'limma' instead. See references/method-selection.md.")
  }

  group_all <- factor(meta[[group_col]])
  filtered_mat <- if (data_type == "raw_counts") filter_low_expression(mat, group_all) else mat
  filtered_symbols <- gene_symbol_map[rownames(filtered_mat)]

  size_factors <- if (data_type == "raw_counts") compute_size_factors(filtered_mat) else NULL

  result <- switch(method,
    deseq2 = run_deseq2(filtered_mat, filtered_symbols, meta, group_col, comparison, batch_col, size_factors),
    edger = run_edger(filtered_mat, filtered_symbols, meta, group_col, comparison, batch_col, size_factors),
    limma = run_limma(filtered_mat, filtered_symbols, meta, group_col, comparison, batch_col, size_factors, voom = FALSE),
    limma_voom = run_limma(filtered_mat, filtered_symbols, meta, group_col, comparison, batch_col, size_factors, voom = TRUE),
    stop(sprintf("unknown method '%s' -- must be one of deseq2, edger, limma, limma_voom", method))
  )

  attr(result, "data_type") <- data_type
  attr(result, "method_used") <- method
  attr(result, "n_genes_after_filter") <- nrow(filtered_mat)
  attr(result, "n_genes_before_filter") <- nrow(mat)
  result
}

#' Write this comparison's rows to deg_results.tsv per contract, appending to any existing
#' comparisons already in the file. Refuses to write if this would create a duplicate
#' (comparison, gene_id) pair -- re-running the same comparison should replace, not
#' silently duplicate, its prior rows.
write_deg_contract <- function(result, project_root) {
  out_dir <- file.path(project_root, "03_deg_results")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_path <- file.path(out_dir, "deg_results.tsv")

  if (file.exists(out_path)) {
    existing <- read.delim(out_path, stringsAsFactors = FALSE)
    this_comparison <- unique(result$comparison)
    existing <- existing[!(existing$comparison %in% this_comparison), ]
    combined <- rbind(existing, result)
  } else {
    combined <- result
  }

  if (any(duplicated(combined[, c("comparison", "gene_id")]))) {
    stop("write_deg_contract() would produce duplicate (comparison, gene_id) rows -- investigate before writing.")
  }

  write.table(combined, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  out_path
}

#' Append a run record to project_manifest.json (same audit-log format bulk-geo-data-prep
#' uses -- see its write_outputs.R for the append_project_manifest() this mirrors).
append_deg_manifest <- function(entry, project_root) {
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
