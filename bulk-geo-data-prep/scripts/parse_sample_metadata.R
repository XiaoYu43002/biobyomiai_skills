#!/usr/bin/env Rscript
# parse_sample_metadata.R
#
# Cleans sample identifiers and builds the sample_metadata.tsv contract file from
# GEOquery's pData() output, plus (optionally) a supplementary clinical file that
# needs ID reconciliation. See references/clinical-metadata.md for the reasoning
# behind why the two paths are handled so differently.

#' Clean sample column names so they can be matched against sample_id / metadata titles.
#' Strips common alignment-pipeline suffixes and whitespace -- extend this list as new
#' patterns are observed in testing rather than guessing every possible suffix up front.
clean_sample_names <- function(x) {
  x <- trimws(x)
  x <- sub("\\.(bam|sorted|sam|fastq|fq)(\\.gz)?$", "", x, ignore.case = TRUE)
  x
}

#' Parse GEOquery's characteristics_ch1.* columns (plus the standard source_name_ch1 field)
#' into a wide sample_metadata table.
#' pdata: the pData(eset) data.frame from GEOquery.
#' Returns a data.frame with sample_id plus one column per unique characteristic key.
#'
#' source_name_ch1 is included alongside characteristics_ch1.* because some older or
#' minimally-annotated GEO series put the actual sample grouping there instead of in
#' structured characteristics (e.g. GSE13601's source_name_ch1 is "Tumor"/"Normal"/"LN"
#' while its characteristics_ch1 only records tissue) -- it's a standard GEOquery pdata
#' column, not a one-off pattern, so parsing it here is a general fix, not per-dataset
#' guessing. This does NOT extend to free-text fields like `title` -- title formats vary
#' too wildly across series to parse generically (e.g. "OSCE-2T" vs "OSCE-2N" suffix
#' conventions are dataset-specific); if source_name_ch1 and characteristics_ch1 are both
#' insufficient to identify groups, that's a case to stop and ask the user, not guess from
#' title text.
parse_characteristics <- function(pdata) {
  char_cols <- grep("^characteristics_ch", colnames(pdata), value = TRUE)
  has_source_name <- "source_name_ch1" %in% colnames(pdata)
  if (length(char_cols) == 0 && !has_source_name) {
    warning("No characteristics_ch* or source_name_ch1 columns found -- this series may not have structured sample annotation in the series matrix. Check references/clinical-metadata.md Path 2 (supplementary files).")
    return(data.frame(sample_id = rownames(pdata), stringsAsFactors = FALSE))
  }

  sample_id <- rownames(pdata)
  # each characteristics_ch1.* cell is typically "key: value" -- split and pivot
  parsed_rows <- lapply(seq_len(nrow(pdata)), function(i) {
    row_pairs <- list()
    for (col in char_cols) {
      val <- as.character(pdata[i, col])
      if (is.na(val) || val == "") next
      split_pos <- regexpr(":", val)
      if (split_pos == -1) next  # not a key:value pair -- skip rather than guess
      key <- trimws(substr(val, 1, split_pos - 1))
      value <- trimws(substr(val, split_pos + 1, nchar(val)))
      key <- tolower(gsub("[^a-zA-Z0-9]+", "_", key))
      row_pairs[[key]] <- value
    }
    if (has_source_name) {
      sn <- as.character(pdata[i, "source_name_ch1"])
      if (!is.na(sn) && sn != "") row_pairs[["source_name"]] <- sn
    }
    row_pairs
  })

  all_keys <- unique(unlist(lapply(parsed_rows, names)))
  out <- data.frame(sample_id = sample_id, stringsAsFactors = FALSE)
  for (k in all_keys) {
    out[[k]] <- vapply(parsed_rows, function(r) if (!is.null(r[[k]])) r[[k]] else NA_character_,
                        character(1))
  }
  out
}

#' Attempt to join a supplementary clinical table to the GEO sample list.
#' geo_samples: data.frame with columns sample_id, title (from pData)
#' clinical_df: the parsed supplementary clinical table
#' candidate_keys: column names in clinical_df to try matching against geo_samples$title
#'
#' Returns list(matched = data.frame or NULL, ambiguous = logical, report = character)
#' If matched is NULL, DO NOT proceed to merge -- surface `report` to the user and ask
#' them to confirm or supply the mapping. This function deliberately does not fall back
#' to a positional/row-order join under any circumstance.
reconcile_clinical_ids <- function(geo_samples, clinical_df, candidate_keys = NULL) {
  if (is.null(candidate_keys)) {
    candidate_keys <- colnames(clinical_df)
  }

  for (key_col in candidate_keys) {
    clinical_vals <- as.character(clinical_df[[key_col]])
    overlap <- intersect(tolower(trimws(clinical_vals)), tolower(trimws(geo_samples$title)))

    if (length(overlap) == nrow(geo_samples) && length(overlap) == length(unique(clinical_vals))) {
      # every GEO sample has exactly one match and every clinical row is used exactly once
      merged <- merge(
        geo_samples,
        clinical_df,
        by.x = "title",
        by.y = key_col,
        all.x = TRUE
      )
      return(list(
        matched = merged,
        ambiguous = FALSE,
        report = sprintf("Matched all %d samples using clinical column '%s' against GEO 'title' field.",
                          nrow(geo_samples), key_col)
      ))
    }
  }

  # No clean 1:1 match found on any candidate column -- do not guess further
  list(
    matched = NULL,
    ambiguous = TRUE,
    report = paste(
      "Could not find a clinical file column that uniquely matches every GEO sample title.",
      "Show the user the GEO sample list (sample_id, title) and the clinical file's columns",
      "and a few example rows, and ask them to confirm the correct join key before proceeding.",
      "Do not fall back to matching by row order."
    )
  )
}
