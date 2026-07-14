# Regression tests for the deterministic parts of bulk-combat-correction.
# Run with: testthat::test_file("tests/test_bulk_combat_correction.R")
# Uses only synthetic data -- no network access. Real ComBat/ComBat_seq() execution is
# validated separately against a real multi-GSE project (see test-projects/GSE3524_GSE13601),
# not here -- this suite is about the deterministic pre-check/classification/dispatch logic.

suppressMessages(library(testthat))

skill_root <- Sys.getenv("BULK_COMBAT_SKILL_ROOT", unset = "..")
source(file.path(skill_root, "scripts/run_combat_correction.R"))

test_that("detect_data_type distinguishes raw counts from processed values", {
  raw_mat <- matrix(sample(0:5000, 100, replace = TRUE), nrow = 10)
  norm_mat <- matrix(rnorm(100, mean = 8, sd = 2), nrow = 10)
  expect_equal(detect_data_type(raw_mat), "raw_counts")
  expect_equal(detect_data_type(norm_mat), "processed")
})

test_that("check_compatibility flags a single-batch project as an issue (nothing to correct)", {
  mat <- matrix(rnorm(20), nrow = 5, dimnames = list(paste0("g", 1:5), paste0("s", 1:4)))
  meta <- data.frame(sample_id = paste0("s", 1:4), batch = "GSE_A", group = c("a", "a", "b", "b"),
                     stringsAsFactors = FALSE)
  res <- check_compatibility(mat, meta)
  expect_false(res$pass)
  expect_true(any(grepl("fewer than 2 distinct", res$issues)))
})

test_that("check_compatibility catches sample_id mismatch as an issue", {
  mat <- matrix(rnorm(20), nrow = 5, dimnames = list(paste0("g", 1:5), paste0("s", 1:4)))
  meta <- data.frame(sample_id = c("s1", "s2", "s3", "sX"), batch = c("A", "A", "B", "B"),
                     group = c("a", "b", "a", "b"), stringsAsFactors = FALSE)
  res <- check_compatibility(mat, meta)
  expect_false(res$pass)
  expect_true(any(grepl("sample_id mismatch", res$issues)))
})

test_that("check_compatibility warns (not errors) on cross-platform mixing when platform_col is given", {
  mat <- matrix(rnorm(20), nrow = 5, dimnames = list(paste0("g", 1:5), paste0("s", 1:4)))
  meta <- data.frame(sample_id = paste0("s", 1:4), batch = c("A", "A", "B", "B"),
                     group = c("a", "b", "a", "b"), platform = c("GPL1", "GPL1", "GPL2", "GPL2"),
                     stringsAsFactors = FALSE)
  res <- check_compatibility(mat, meta, platform_col = "platform")
  expect_true(res$pass)  # warnings don't block
  expect_true(any(grepl("different platforms", res$warnings)))
})

test_that("check_compatibility notes when platform consistency can't be checked at all", {
  mat <- matrix(rnorm(20), nrow = 5, dimnames = list(paste0("g", 1:5), paste0("s", 1:4)))
  meta <- data.frame(sample_id = paste0("s", 1:4), batch = c("A", "A", "B", "B"),
                     group = c("a", "b", "a", "b"), stringsAsFactors = FALSE)
  res <- check_compatibility(mat, meta)
  expect_true(any(grepl("cannot be checked automatically", res$warnings)))
})

test_that("check_batch_group_confounding classifies not_confounded, fully_confounded, and partially_confounded correctly", {
  not_confounded <- data.frame(batch = c("A", "A", "B", "B"), group = c("x", "y", "x", "y"))
  expect_equal(check_batch_group_confounding(not_confounded)$classification, "not_confounded")

  fully_confounded <- data.frame(batch = c("A", "A", "B", "B"), group = c("x", "x", "y", "y"))
  expect_equal(check_batch_group_confounding(fully_confounded)$classification, "fully_confounded")

  # batch A is entirely group "x" (1 distinct group), batch B has both "x" and "y" (2 distinct) --
  # only some batches are single-group, so this is partial, not full, confounding
  partially_confounded <- data.frame(batch = c("A", "A", "A", "B", "B"), group = c("x", "x", "x", "x", "y"))
  expect_equal(check_batch_group_confounding(partially_confounded)$classification, "partially_confounded")
})

test_that("run_combat refuses a method/data-type mismatch in both directions", {
  raw_mat <- matrix(sample(100:5000, 40, replace = TRUE), nrow = 10,
                    dimnames = list(paste0("g", 1:10), paste0("s", 1:4)))
  meta <- data.frame(sample_id = paste0("s", 1:4), batch = c("A", "A", "B", "B"),
                     group = c("x", "y", "x", "y"), stringsAsFactors = FALSE)
  expect_error(run_combat(raw_mat, meta, method = "combat"), "combat_seq")

  norm_mat <- matrix(rnorm(40, mean = 8), nrow = 10, dimnames = list(paste0("g", 1:10), paste0("s", 1:4)))
  expect_error(run_combat(norm_mat, meta, method = "combat_seq"), "ComBat_seq\\(\\) expects integer counts")
})

test_that("run_combat auto-dispatches to combat_seq for raw counts and runs successfully", {
  set.seed(1)
  raw_mat <- matrix(rpois(400, lambda = 200) + rep(c(0, 300), each = 200), nrow = 20,
                    dimnames = list(paste0("g", 1:20), paste0("s", 1:20)))
  meta <- data.frame(sample_id = paste0("s", 1:20),
                     batch = rep(c("A", "B"), each = 10),
                     group = rep(c("x", "y"), 10),
                     stringsAsFactors = FALSE)
  corrected <- run_combat(raw_mat, meta)
  expect_equal(attr(corrected, "method_used"), "combat_seq")
  expect_equal(dim(corrected), dim(raw_mat))
})
