# Regression tests for the deterministic parts of bulk-geo-data-prep.
# Run with: testthat::test_file("tests/test_bulk_geo_data_prep.R")
# Uses only synthetic data -- no network access, no real GEO accessions -- so these run
# fast and catch regressions in the collapse/parsing/validation logic without needing a
# live GEO connection. Real-accession testing (data source decision tree, actual GEO
# quirks) is separate and documented in the project's test-projects/ runs, not here.

suppressMessages(library(testthat))

# testthat::test_file() runs with the working directory set to this file's own directory
# (tests/), so the skill root is one level up by default. Override with
# BULK_GEO_SKILL_ROOT if invoking some other way.
skill_root <- Sys.getenv("BULK_GEO_SKILL_ROOT", unset = "..")

source(file.path(skill_root, "scripts/fetch_geo_expression.R"))
source(file.path(skill_root, "scripts/parse_sample_metadata.R"))
source(file.path(skill_root, "scripts/write_outputs.R"))

test_that("looks_like_raw_counts distinguishes raw counts, normalized values, and empty matrices", {
  raw_mat <- matrix(sample(0:5000, 100, replace = TRUE), nrow = 10)
  norm_mat <- matrix(runif(100, 0, 15), nrow = 10)  # log2-like continuous range
  empty_mat <- matrix(nrow = 0, ncol = 5)
  empty_cols <- matrix(nrow = 5, ncol = 0)

  expect_true(looks_like_raw_counts(raw_mat))
  expect_false(looks_like_raw_counts(norm_mat))
  expect_false(looks_like_raw_counts(empty_mat))   # regression: used to crash on sample()
  expect_false(looks_like_raw_counts(empty_cols))
})

test_that("build_expression_matrix collapses 1:many and many:1 mappings by highest total expression, drops unmapped rows", {
  counts <- matrix(
    c(10, 20,    # gene A -> maps to ENSG1 and ENSG2 (1:many)
      100, 200,  # gene B -> also maps to ENSG1 (many:1 with gene C)
      5, 5,      # gene C -> maps to ENSG1 too, lower expression than gene B
      1, 1),     # gene D -> no ENSEMBL mapping at all
    nrow = 4, byrow = TRUE,
    dimnames = list(c("geneA", "geneB", "geneC", "geneD"), c("s1", "s2"))
  )
  id_map <- data.frame(
    ENTREZID = c("geneA", "geneA", "geneB", "geneC", "geneD"),
    ENSEMBL  = c("ENSG1", "ENSG2", "ENSG1", "ENSG1", NA),
    SYMBOL   = c("SYM1", "SYM2", "SYM1", "SYM1", "SYM4"),
    stringsAsFactors = FALSE
  )

  built <- build_expression_matrix(counts, id_map, from_type = "ENTREZID")

  expect_equal(built$n_dropped_no_ensembl, 1)
  expect_false(any(duplicated(rownames(built$matrix))))
  expect_setequal(rownames(built$matrix), c("ENSG1", "ENSG2"))
  # ENSG1 has three candidates (geneA, geneB, geneC) -- geneB has the highest total expr (300)
  expect_equal(unname(built$matrix["ENSG1", ]), c(100, 200))
  expect_equal(unname(built$matrix["ENSG2", ]), c(10, 20))
})

test_that("merge_geo_datasets intersects genes across accessions, sets batch labels, and reports drop counts", {
  mat_a <- matrix(1:6, nrow = 3, dimnames = list(c("ENSG1", "ENSG2", "ENSG3"), c("s1", "s2")))
  mat_b <- matrix(7:12, nrow = 3, dimnames = list(c("ENSG2", "ENSG3", "ENSG4"), c("s3", "s4")))
  meta_a <- data.frame(sample_id = c("s1", "s2"), group = c("ctrl", "treat"), stringsAsFactors = FALSE)
  meta_b <- data.frame(sample_id = c("s3", "s4"), group = c("ctrl", "treat"), stringsAsFactors = FALSE)
  symbols_a <- c(ENSG1 = "SYM1", ENSG2 = "SYM2", ENSG3 = "SYM3")
  symbols_b <- c(ENSG2 = "SYM2", ENSG3 = "SYM3", ENSG4 = "SYM4")

  merged <- merge_geo_datasets(
    matrices = list(GSE_A = mat_a, GSE_B = mat_b),
    gene_symbols = list(GSE_A = symbols_a, GSE_B = symbols_b),
    metas = list(GSE_A = meta_a, GSE_B = meta_b)
  )

  expect_setequal(rownames(merged$matrix), c("ENSG2", "ENSG3"))  # only genes common to both
  expect_equal(merged$n_genes_common, 2)
  expect_equal(unname(merged$n_dropped_per_dataset["GSE_A"]), 1)  # ENSG1 dropped
  expect_equal(unname(merged$n_dropped_per_dataset["GSE_B"]), 1)  # ENSG4 dropped
  expect_setequal(colnames(merged$matrix), c("s1", "s2", "s3", "s4"))
  expect_equal(merged$metadata$batch[merged$metadata$sample_id == "s1"], "GSE_A")
  expect_equal(merged$metadata$batch[merged$metadata$sample_id == "s3"], "GSE_B")
})

test_that("merge_geo_datasets refuses fewer than 2 accessions and a no-common-genes case", {
  mat_a <- matrix(1:4, nrow = 2, dimnames = list(c("ENSG1", "ENSG2"), c("s1", "s2")))
  expect_error(
    merge_geo_datasets(list(GSE_A = mat_a), list(GSE_A = c(ENSG1 = "SYM1", ENSG2 = "SYM2")),
                       list(GSE_A = data.frame(sample_id = c("s1", "s2"), group = c("a", "b")))),
    "at least 2 accessions"
  )

  mat_b <- matrix(1:4, nrow = 2, dimnames = list(c("ENSG9", "ENSG10"), c("s3", "s4")))
  expect_error(
    merge_geo_datasets(
      list(GSE_A = mat_a, GSE_B = mat_b),
      list(GSE_A = c(ENSG1 = "SYM1", ENSG2 = "SYM2"), GSE_B = c(ENSG9 = "SYM9", ENSG10 = "SYM10")),
      list(GSE_A = data.frame(sample_id = c("s1", "s2"), group = c("a", "b")),
           GSE_B = data.frame(sample_id = c("s3", "s4"), group = c("a", "b")))
    ),
    "no genes are shared"
  )
})

test_that("clean_sample_names strips known alignment-pipeline suffixes", {
  expect_equal(clean_sample_names("sample1.bam"), "sample1")
  expect_equal(clean_sample_names("sample2.sorted.bam"), "sample2.sorted")
  expect_equal(clean_sample_names(" sample3 "), "sample3")
  expect_equal(clean_sample_names("GSM1234567"), "GSM1234567")
})

test_that("parse_characteristics pivots characteristics_ch1.* into wide columns and tolerates missing keys", {
  pdata <- data.frame(
    characteristics_ch1 = c("tissue: liver", "tissue: kidney"),
    characteristics_ch1.1 = c("age: 45 years", NA),
    row.names = c("GSM1", "GSM2"),
    stringsAsFactors = FALSE
  )
  out <- parse_characteristics(pdata)

  expect_setequal(out$sample_id, c("GSM1", "GSM2"))
  expect_true("tissue" %in% colnames(out))
  expect_true("age" %in% colnames(out))
  expect_equal(out$tissue[out$sample_id == "GSM1"], "liver")
  expect_true(is.na(out$age[out$sample_id == "GSM2"]))
})

test_that("parse_characteristics also captures source_name_ch1 as source_name, for series that put grouping there instead of characteristics_ch1", {
  pdata <- data.frame(
    characteristics_ch1 = c("tissue: tongue", "tissue: tongue"),
    source_name_ch1 = c("Tumor", "Normal"),
    row.names = c("GSM1", "GSM2"),
    stringsAsFactors = FALSE
  )
  out <- parse_characteristics(pdata)
  expect_true("source_name" %in% colnames(out))
  expect_equal(out$source_name[out$sample_id == "GSM1"], "Tumor")
  expect_equal(out$source_name[out$sample_id == "GSM2"], "Normal")
})

test_that("parse_characteristics works when only source_name_ch1 is present (no characteristics_ch1 at all)", {
  pdata <- data.frame(
    source_name_ch1 = c("Tumor", "Normal"),
    row.names = c("GSM1", "GSM2"),
    stringsAsFactors = FALSE
  )
  out <- parse_characteristics(pdata)
  expect_true("source_name" %in% colnames(out))
  expect_equal(nrow(out), 2)
})

test_that("reconcile_clinical_ids matches uniquely when a clean shared key exists, refuses to guess otherwise", {
  geo_samples <- data.frame(sample_id = c("GSM1", "GSM2", "GSM3"),
                            title = c("Patient_A", "Patient_B", "Patient_C"),
                            stringsAsFactors = FALSE)
  clinical_clean <- data.frame(patient_name = c("Patient_A", "Patient_B", "Patient_C"),
                               stage = c("I", "II", "III"),
                               stringsAsFactors = FALSE)
  res_clean <- reconcile_clinical_ids(geo_samples, clinical_clean, candidate_keys = "patient_name")
  expect_false(res_clean$ambiguous)
  expect_equal(nrow(res_clean$matched), 3)

  clinical_ambiguous <- data.frame(patient_name = c("Patient_A", "Patient_A", "Patient_C"),
                                   stage = c("I", "II", "III"),
                                   stringsAsFactors = FALSE)
  res_ambig <- reconcile_clinical_ids(geo_samples, clinical_ambiguous, candidate_keys = "patient_name")
  expect_true(res_ambig$ambiguous)
  expect_null(res_ambig$matched)  # must never fall back to positional join
})

test_that("write_sample_metadata_contract refuses to write on sample_id mismatch, and requires an explicit group_col", {
  meta <- data.frame(sample_id = c("A", "B", "C"), treatment = c("x", "y", "z"),
                     stringsAsFactors = FALSE)
  tmp <- tempfile()
  dir.create(tmp)

  expect_error(
    write_sample_metadata_contract(meta, tmp, group_col = "treatment",
                                    expr_sample_ids = c("A", "B", "D")),
    "sample_id mismatch"
  )
  expect_error(
    write_sample_metadata_contract(meta, tmp, group_col = "nonexistent_col",
                                    expr_sample_ids = c("A", "B", "C")),
    "not found in metadata columns"
  )
  # matching ids should succeed and write the contract columns
  out_path <- write_sample_metadata_contract(meta, tmp, group_col = "treatment",
                                             expr_sample_ids = c("A", "B", "C"))
  written <- read.delim(out_path)
  expect_setequal(colnames(written), c("sample_id", "group", "batch"))
})

test_that("write_expression_contract refuses to write duplicate gene_id rows", {
  bad_built <- list(
    matrix = matrix(1:4, nrow = 2, dimnames = list(c("ENSG1", "ENSG1"), c("s1", "s2"))),
    gene_symbol = c(ENSG1 = "SYM1")
  )
  tmp <- tempfile()
  dir.create(tmp)
  expect_error(write_expression_contract(bad_built, tmp), "duplicate gene_id")
})
