#!/usr/bin/env Rscript
# run_all_tests.R
#
# Runs every skill's regression test suite (tests/test_*.R) from the repo root and prints
# a consolidated pass/fail summary, so you don't have to cd into each skill directory and
# run its tests one at a time. Run with: Rscript run_all_tests.R
#
# Exits with status 1 if any skill's suite has a failure or errors out, 0 otherwise --
# suitable as a pre-commit/CI gate.

suppressMessages(library(testthat))

repo_root <- getwd()
skills <- c("bulk-geo-data-prep", "bulk-deg-analysis", "bulk-enrichment-analysis",
           "bulk-ppi-network", "bulk-combat-correction")

# Parses the last "[ FAIL n | WARN n | SKIP n | PASS n ]" summary line testthat's default
# reporter prints -- observed consistently across every test run in this project, so this
# is a reliable (if slightly informal) way to get pass/fail counts without depending on a
# specific testthat reporter class's internal structure, which varies across versions.
parse_summary_line <- function(output_lines) {
  summary_lines <- grep("^\\[ FAIL", output_lines, value = TRUE)
  if (length(summary_lines) == 0) return(NULL)
  nums <- as.integer(regmatches(tail(summary_lines, 1), gregexpr("[0-9]+", tail(summary_lines, 1)))[[1]])
  list(fail = nums[1], warn = nums[2], skip = nums[3], pass = nums[4])
}

results <- list()

for (skill in skills) {
  skill_dir <- file.path(repo_root, skill)
  test_dir <- file.path(skill_dir, "tests")
  if (!dir.exists(test_dir)) {
    results[[skill]] <- list(status = "NO_TESTS", detail = "tests/ directory not found")
    next
  }
  test_files <- list.files(test_dir, pattern = "^test_.*\\.R$")
  if (length(test_files) == 0) {
    results[[skill]] <- list(status = "NO_TESTS", detail = "no test_*.R files found")
    next
  }

  setwd(skill_dir)
  for (tf in test_files) {
    key <- paste0(skill, "/", tf)
    result <- tryCatch({
      out <- capture.output(testthat::test_file(file.path("tests", tf)), type = "output")
      summary <- parse_summary_line(out)
      if (is.null(summary)) {
        list(status = "ERROR", detail = "no summary line found in test output")
      } else if (summary$fail > 0) {
        list(status = "FAIL", fail = summary$fail, warn = summary$warn, pass = summary$pass)
      } else {
        list(status = "PASS", warn = summary$warn, pass = summary$pass)
      }
    }, error = function(e) list(status = "ERROR", detail = conditionMessage(e)))
    results[[key]] <- result
  }
  setwd(repo_root)
}

cat("\n=== Consolidated test summary ===\n")
any_bad <- FALSE
for (key in names(results)) {
  r <- results[[key]]
  if (r$status == "PASS") {
    cat(sprintf("[PASS] %-55s %d passed%s\n", key, r$pass, if (r$warn > 0) sprintf(" (%d warnings)", r$warn) else ""))
  } else if (r$status == "FAIL") {
    cat(sprintf("[FAIL] %-55s %d failed, %d passed\n", key, r$fail, r$pass))
    any_bad <- TRUE
  } else if (r$status == "NO_TESTS") {
    cat(sprintf("[SKIP] %-55s %s\n", key, r$detail))
  } else {
    cat(sprintf("[ERROR] %-54s %s\n", key, r$detail))
    any_bad <- TRUE
  }
}

cat("\n")
if (any_bad) {
  cat("One or more suites failed or errored.\n")
  quit(status = 1)
} else {
  cat("All suites passed.\n")
  quit(status = 0)
}
