#!/usr/bin/env Rscript
# fetch_geo_expression.R
#
# Fetches and standardizes expression data for one or more GEO Series accessions.
# This is a starting point, not a black box -- read it before running, especially
# the sections marked "# REVIEW BEFORE RUNNING", which involve judgment calls that
# real data will sometimes contradict. This is v1, expected to be refined once run
# against real test accessions.
#
# Requires: GEOquery, Biobase, AnnotationDbi, and one of org.Hs.eg.db / org.Mm.eg.db /
#           org.Rn.eg.db / org.Dm.eg.db depending on organism.

suppressMessages({
  library(GEOquery)
  library(Biobase)
  library(AnnotationDbi)
})

ORG_PACKAGES <- list(
  human = "org.Hs.eg.db",
  mouse = "org.Mm.eg.db",
  rat   = "org.Rn.eg.db",
  fly   = "org.Dm.eg.db"
)

NCBI_ASSEMBLY <- list(
  human = "GRCh38.p13"
  # mouse assembly string for the NCBI-generated pipeline should be verified against
  # https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html at run time -- this service
  # was still rolling out mouse coverage as of this skill's last review, do not assume
  # the same assembly naming convention holds without checking a live example first.
)

#' Step 1: try NCBI-generated RNA-seq counts (human/mouse only)
#' Returns NULL if unavailable, otherwise a list(counts=, annotation=, source="ncbi_generated")
try_ncbi_generated_counts <- function(gse_id, organism, download_dir) {
  if (!organism %in% names(NCBI_ASSEMBLY)) {
    return(NULL)  # not human -- NCBI pipeline doesn't cover this organism (yet)
  }
  assembly <- NCBI_ASSEMBLY[[organism]]
  base_url <- "https://www.ncbi.nlm.nih.gov/geo/download/"
  counts_file <- sprintf("%s_raw_counts_%s_NCBI.tsv.gz", gse_id, assembly)
  counts_url <- sprintf("%s?type=rnaseq_counts&acc=%s&format=file&file=%s",
                         base_url, gse_id, counts_file)

  dest <- file.path(download_dir, counts_file)
  ok <- tryCatch({
    download.file(counts_url, destfile = dest, quiet = TRUE, mode = "wb")
    file.exists(dest) && file.size(dest) > 100  # trivially small file = not a real match
  }, error = function(e) FALSE, warning = function(w) FALSE)

  if (!ok) return(NULL)

  counts <- tryCatch(
    read.delim(gzfile(dest), row.names = 1, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(counts)) return(NULL)

  list(counts = as.matrix(counts), source = "ncbi_generated", raw_path = dest)
}

#' Step 2/3 heuristic: does this matrix look like raw counts, or already normalized?
#' Returns FALSE (not NA) for a 0-row/0-col matrix -- this is the common case for pure
#' RNA-seq series where the submitter uploaded no assay matrix into the series matrix
#' at all (only phenoData), which is a different situation from "processed values are
#' present but not raw counts" and must not crash here.
looks_like_raw_counts <- function(mat, sample_frac = 0.1) {
  if (nrow(mat) == 0 || ncol(mat) == 0) return(FALSE)
  # sample a subset of cells for speed on large matrices
  vals <- as.numeric(mat[sample(seq_len(nrow(mat)), max(1, floor(nrow(mat) * sample_frac))), ])
  vals <- vals[!is.na(vals)]
  if (length(vals) == 0) return(FALSE)
  is_integer_valued <- all(abs(vals - round(vals)) < 1e-6)
  has_raw_like_range <- max(vals, na.rm = TRUE) > 50  # crude: log2/normalized data rarely exceeds this
  is_integer_valued && has_raw_like_range
}

#' Step 2: pull the series matrix via GEOquery and check what kind of values it has
#'
#' platform_id: when a GSE maps to more than one platform/matrix (common for series that
#'   ran samples on two array types, or an array + RNA-seq combo), GEOquery returns a list
#'   with one ExpressionSet per platform. There is no reliable heuristic for which one the
#'   user wants -- picking the first one silently is exactly the kind of guess this skill
#'   family exists to avoid. If NULL and length(gset) > 1, this stops with an error listing
#'   the available platform names so the caller can ask the user and re-invoke with the
#'   chosen platform_id (must match one of names(gset), typically a GPL accession).
fetch_series_matrix <- function(gse_id, platform_id = NULL) {
  gset <- getGEO(gse_id, GSEMatrix = TRUE)
  if (length(gset) > 1) {
    if (is.null(platform_id)) {
      stop(sprintf(
        "%s has %d platforms/matrices (%s) -- cannot pick one automatically. Show the user this list and re-call fetch_series_matrix(gse_id, platform_id = <one of these>) with their choice.",
        gse_id, length(gset), paste(names(gset), collapse = ", ")
      ))
    }
    if (!platform_id %in% names(gset)) {
      stop(sprintf("platform_id '%s' not among %s's platforms: %s",
                   platform_id, gse_id, paste(names(gset), collapse = ", ")))
    }
    gset <- gset[platform_id]
  }
  eset <- gset[[1]]
  mat <- exprs(eset)
  pdata <- pData(eset)
  is_raw <- looks_like_raw_counts(mat)
  # Many pure RNA-seq submissions carry no assay matrix in the series matrix at all
  # (0 rows) -- the submitter relied on supplementary files / the NCBI pipeline instead.
  # Distinguish this from "processed values are present but not raw counts" so downstream
  # messaging isn't misleading about what was actually found.
  has_any_expression <- nrow(mat) > 0

  list(
    matrix = mat,
    pdata = pdata,
    is_raw = is_raw,
    has_any_expression = has_any_expression,
    source = if (is_raw) "series_matrix_raw" else if (has_any_expression) "series_matrix_processed" else "series_matrix_empty"
  )
}

#' Step 3: look in supplementary files for raw counts if series matrix wasn't raw
try_supplementary_counts <- function(gse_id, download_dir) {
  supp_dir <- file.path(download_dir, gse_id, "supp")
  dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

  supp_files <- tryCatch(
    getGEOSuppFiles(gse_id, baseDir = download_dir, makeDirectory = TRUE),
    error = function(e) NULL
  )
  if (is.null(supp_files)) return(NULL)

  candidates <- rownames(supp_files)
  keyword_hit <- grepl("count|raw|featurecounts|htseq", candidates, ignore.case = TRUE)
  candidates <- candidates[keyword_hit]

  if (length(candidates) == 0) return(NULL)

  # REVIEW BEFORE RUNNING: this just tries the first keyword-matching file. Real
  # supplementary file sets are inconsistent enough that this should be surfaced to
  # whoever is running the skill for confirmation, not fully automated.
  for (f in candidates) {
    parsed <- tryCatch(
      read.delim(f, row.names = 1, check.names = FALSE),
      error = function(e) NULL
    )
    if (!is.null(parsed) && looks_like_raw_counts(as.matrix(parsed))) {
      return(list(counts = as.matrix(parsed), source = "supplementary_raw", raw_path = f))
    }
  }
  NULL
}

#' Map arbitrary gene identifiers to Ensembl ID + symbol for the output contract.
#' from_type should be one of the AnnotationDbi keytypes (e.g. "ENTREZID", "SYMBOL",
#' "REFSEQ", platform-specific probe ID type for microarray data -- check the platform
#' annotation (GPL record) for probe-based data rather than assuming).
map_gene_ids <- function(ids, organism, from_type) {
  pkg <- ORG_PACKAGES[[organism]]
  if (is.null(pkg)) stop(sprintf("No annotation package configured for organism '%s'", organism))
  suppressMessages(library(pkg, character.only = TRUE))
  db <- get(pkg)

  mapped <- tryCatch(
    AnnotationDbi::select(db, keys = ids, keytype = from_type,
                          columns = c("ENSEMBL", "SYMBOL")),
    error = function(e) NULL
  )
  mapped
}

#' Collapse a counts matrix (indexed by whatever ID system it came in, e.g. Entrez Gene
#' ID) down to the output contract shape: one row per Ensembl ID (the contract's primary
#' key), with a gene_symbol column for display.
#'
#' AnnotationDbi::select() commonly returns a 1:many mapping in both directions -- one
#' input id can map to several Ensembl ids (gene model splits/historic records), and
#' several input ids can map to the same Ensembl id. Left unresolved, this breaks the
#' contract's "gene_id is a unique primary key" requirement. The rule applied here: for
#' each final Ensembl id, keep whichever candidate row has the highest total expression
#' (summed across all samples) -- never average or add rows together, which would
#' fabricate expression values that don't correspond to any single measured transcript.
#'
#' Rows with no Ensembl mapping at all (id_map$ENSEMBL is NA) are dropped, since the
#' contract requires Ensembl ID as primary key -- the caller should record
#' n_dropped_no_ensembl in project_manifest.json rather than silently losing this count.
#'
#' counts: matrix as returned by fetch_geo_expression()$counts, rownames = from_type ids
#' id_map: data.frame from map_gene_ids(), columns from_type-name, ENSEMBL, SYMBOL
#' from_type: the keytype column name in id_map that matches rownames(counts)
#'
#' Returns list(matrix = <collapsed counts, rownames = ENSEMBL>, gene_symbol = named
#' character vector ENSEMBL -> SYMBOL, n_dropped_no_ensembl = integer)
build_expression_matrix <- function(counts, id_map, from_type = "ENTREZID") {
  n_total <- nrow(id_map)
  id_map <- id_map[!is.na(id_map$ENSEMBL), ]
  n_dropped_no_ensembl <- n_total - nrow(id_map)

  total_expr <- rowSums(counts, na.rm = TRUE)
  names(total_expr) <- rownames(counts)
  id_map$total_expr <- total_expr[as.character(id_map[[from_type]])]

  # keep the highest-expression candidate row per final Ensembl id
  id_map <- id_map[order(id_map$ENSEMBL, -id_map$total_expr), ]
  id_map <- id_map[!duplicated(id_map$ENSEMBL), ]

  mat <- counts[as.character(id_map[[from_type]]), , drop = FALSE]
  rownames(mat) <- id_map$ENSEMBL

  list(
    matrix = mat,
    gene_symbol = setNames(id_map$SYMBOL, id_map$ENSEMBL),
    n_dropped_no_ensembl = n_dropped_no_ensembl
  )
}

#' Merge multiple accessions' already-built contract-shaped expression matrices into one
#' combined matrix + sample_metadata for a multi-dataset project. This is the missing
#' "merge strategy" SKILL.md's common pitfalls section warns needs to be decided up front --
#' previously that was prose guidance only, with no actual code backing it.
#'
#' Genes are intersected across all inputs (gene_id/Ensembl is the contract's primary key,
#' so intersection -- not union -- is the only sound way to combine matrices with different
#' gene coverage). The number of genes dropped per dataset by this intersection is always
#' reported, never silently absorbed -- a large drop is a signal worth surfacing to the
#' user, not hiding.
#'
#' matrices: named list of matrices (rownames = gene_id, colnames = sample_id), one per
#'   accession, as produced by build_expression_matrix()$matrix -- names become batch labels
#'   unless batch_labels is given explicitly.
#' gene_symbols: named list (same names as matrices) of gene_id -> gene_symbol vectors, one
#'   per accession (build_expression_matrix()$gene_symbol). Where sources disagree on the
#'   symbol for the same gene_id (rare, but happens with stale annotation), the first
#'   listed source's label wins -- gene_id (Ensembl) is the authoritative contract key, the
#'   symbol is display-only, so this disagreement doesn't affect correctness.
#' metas: named list (same names) of sample_metadata-shaped data.frames, one per accession,
#'   each already containing sample_id/group columns (batch is set by this function, not the
#'   caller -- any existing batch column in the input is overwritten).
#'
#' Returns list(matrix, gene_symbol, metadata, n_genes_common, n_dropped_per_dataset)
merge_geo_datasets <- function(matrices, gene_symbols, metas, batch_labels = names(matrices)) {
  if (length(matrices) < 2) {
    stop("merge_geo_datasets() needs at least 2 accessions -- for a single dataset, use its matrix/metadata directly, no merge needed")
  }
  common_genes <- Reduce(intersect, lapply(matrices, rownames))
  if (length(common_genes) == 0) {
    stop("no genes are shared across all accessions being merged -- these datasets cannot be combined into one matrix")
  }
  n_dropped_per_dataset <- setNames(
    vapply(matrices, function(m) nrow(m) - length(common_genes), integer(1)),
    names(matrices)
  )

  combined_mat <- do.call(cbind, lapply(matrices, function(m) m[common_genes, , drop = FALSE]))
  combined_symbol <- gene_symbols[[1]][common_genes]

  combined_meta <- do.call(rbind, Map(function(m, label) {
    m$batch <- label
    m
  }, metas, batch_labels))

  list(
    matrix = combined_mat,
    gene_symbol = combined_symbol,
    metadata = combined_meta,
    n_genes_common = length(common_genes),
    n_dropped_per_dataset = n_dropped_per_dataset
  )
}

#' Main orchestration: fetch and standardize one accession.
#' Returns a list ready to be written to the output contract format.
#' platform_id: forwarded to fetch_series_matrix() -- required if the accession maps to
#'   multiple platforms (the first call will stop with an error listing the options; pass
#'   the user's choice back in on retry).
fetch_geo_expression <- function(gse_id, organism, download_dir = tempdir(), platform_id = NULL) {
  dir.create(download_dir, recursive = TRUE, showWarnings = FALSE)

  # Sample metadata (characteristics_ch1, title, etc.) only ever comes from the series
  # matrix's phenoData -- NCBI-generated counts and supplementary count files carry no
  # sample metadata of their own. Fetch it unconditionally regardless of which counts
  # source ends up being used, otherwise the most common (NCBI-generated) path silently
  # returns a result with pdata = NULL.
  sm <- fetch_series_matrix(gse_id, platform_id = platform_id)

  result <- try_ncbi_generated_counts(gse_id, organism, download_dir)
  if (!is.null(result)) {
    result$pdata <- sm$pdata
    return(result)
  }

  if (sm$is_raw) {
    return(list(counts = sm$matrix, pdata = sm$pdata, source = sm$source))
  }

  supp <- try_supplementary_counts(gse_id, download_dir)
  if (!is.null(supp)) {
    supp$pdata <- sm$pdata  # still need sample metadata from the series matrix
    return(supp)
  }

  # No raw counts found anywhere -- return whatever the series matrix had (possibly
  # nothing at all) but be explicit about which situation this is.
  if (sm$has_any_expression) {
    message(sprintf(
      "%s: no raw counts found (NCBI service unavailable, series matrix is processed-only, no usable supplementary file). Returning processed values -- DESeq2/edgeR are not appropriate for this data as-is.",
      gse_id
    ))
  } else {
    message(sprintf(
      "%s: no expression data found anywhere (NCBI service unavailable, series matrix carries no assay matrix, no usable supplementary counts file). Cannot proceed without expression data -- check the GEO record manually.",
      gse_id
    ))
  }
  list(counts = sm$matrix, pdata = sm$pdata, source = sm$source)
}

# Example (not run automatically -- call explicitly with real accessions):
# res <- fetch_geo_expression("GSE52778", organism = "human")
# str(res$source)
