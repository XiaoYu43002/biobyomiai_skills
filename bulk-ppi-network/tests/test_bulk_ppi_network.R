# Regression tests for the deterministic parts of bulk-ppi-network.
# Run with: testthat::test_file("tests/test_bulk_ppi_network.R")
# Uses only synthetic data -- no network access, no real STRING API calls -- so these run
# fast and catch regressions in the dedup/topology/contract-writing logic without needing
# a live STRINGdb connection. Real STRINGdb mapping/interaction fetching is validated
# separately against real bulk-deg-analysis output, not in this offline suite.

suppressMessages(library(testthat))

skill_root <- Sys.getenv("BULK_PPI_SKILL_ROOT", unset = "..")
source(file.path(skill_root, "scripts/build_ppi_network.R"))
source(file.path(skill_root, "scripts/plot_ppi_network.R"))

test_that("dedupe_interactions collapses STRINGdb's doubled A->B/B->A rows to one per unordered pair", {
  interactions <- data.frame(
    from = c("A", "B", "C", "A"),
    to   = c("B", "A", "D", "C"),
    combined_score = c(500, 500, 300, 700),
    stringsAsFactors = FALSE
  )
  deduped <- dedupe_interactions(interactions)
  expect_equal(nrow(deduped), 3)  # A-B (either order), C-D, A-C
  expect_false(any(duplicated(t(apply(deduped[, c("from", "to")], 1, sort)))))
})

test_that("dedupe_interactions handles zero-row input without erroring", {
  empty <- data.frame(from = character(0), to = character(0), combined_score = numeric(0))
  deduped <- dedupe_interactions(empty)
  expect_equal(nrow(deduped), 0)
})

test_that("dedupe_string_mapping collapses many:1 gene-symbol-to-STRING_id mappings by lowest padj", {
  mapped <- data.frame(
    gene_id = c("ENSG1", "ENSG2", "ENSG3"),
    gene_symbol = c("SYM1_ALIAS_A", "SYM1_ALIAS_B", "SYM2"),
    padj = c(0.03, 0.001, 0.02),
    log2FC = c(1.5, 1.6, 2.0),
    STRING_id = c("9606.ENSP001", "9606.ENSP001", "9606.ENSP002"),
    stringsAsFactors = FALSE
  )
  result <- dedupe_string_mapping(mapped)
  expect_equal(nrow(result), 2)
  expect_false(any(duplicated(result$STRING_id)))
  # the ENSP001 row kept should be the one with lower padj (SYM1_ALIAS_B, padj=0.001)
  expect_equal(result$gene_symbol[result$STRING_id == "9606.ENSP001"], "SYM1_ALIAS_B")
})

test_that("build_ppi_graph produces a graph with no duplicate vertices even with many:1 mapping and doubled edges", {
  mapped <- data.frame(
    gene_id = c("ENSG1", "ENSG2", "ENSG3"),
    gene_symbol = c("SYM1", "SYM2", "SYM3"),
    STRING_id = c("P1", "P2", "P3"),
    stringsAsFactors = FALSE
  )
  interactions <- data.frame(
    from = c("P1", "P2"),
    to   = c("P2", "P1"),
    combined_score = c(600, 600),
    stringsAsFactors = FALSE
  )
  g <- build_ppi_graph(interactions, mapped)
  expect_equal(igraph::vcount(g), 3)   # P3 kept as isolated node
  expect_equal(igraph::ecount(g), 1)   # doubled edge collapsed to one
})

test_that("compute_network_topology computes degree correctly and flags top-N as hubs, excluding zero-degree nodes from hub status", {
  mapped <- data.frame(
    gene_id = c("ENSG1", "ENSG2", "ENSG3", "ENSG4"),
    gene_symbol = c("HUB", "MID", "LEAF", "ISOLATED"),
    STRING_id = c("P1", "P2", "P3", "P4"),
    stringsAsFactors = FALSE
  )
  interactions <- data.frame(
    from = c("P1", "P1", "P2"),
    to   = c("P2", "P3", "P3"),
    combined_score = c(500, 500, 500),
    stringsAsFactors = FALSE
  )
  g <- build_ppi_graph(interactions, mapped)
  topology <- compute_network_topology(g, mapped, top_n = 2)

  expect_equal(topology$degree[topology$gene_symbol == "HUB"], 2)
  expect_equal(topology$degree[topology$gene_symbol == "ISOLATED"], 0)
  expect_true(topology$is_hub[topology$gene_symbol == "HUB"])
  expect_false(topology$is_hub[topology$gene_symbol == "ISOLATED"])
  expect_equal(sum(topology$is_hub), 2)  # top_n = 2
})

test_that("write_ppi_contract writes edges and nodes tables with the expected contract columns", {
  mapped <- data.frame(
    gene_id = c("ENSG1", "ENSG2"),
    gene_symbol = c("SYM1", "SYM2"),
    STRING_id = c("P1", "P2"),
    stringsAsFactors = FALSE
  )
  interactions <- data.frame(from = "P1", to = "P2", combined_score = 500, stringsAsFactors = FALSE)
  g <- build_ppi_graph(interactions, mapped)
  topology <- compute_network_topology(g, mapped, top_n = 1)

  tmp <- tempfile()
  dir.create(tmp)
  paths <- write_ppi_contract(g, topology, mapped, tmp, "TestA_vs_TestB")

  edges <- read.delim(paths$edges_path, stringsAsFactors = FALSE)
  nodes <- read.delim(paths$nodes_path, stringsAsFactors = FALSE)
  expect_setequal(colnames(edges), c("string_id_a", "string_id_b", "gene_symbol_a", "gene_symbol_b", "combined_score"))
  expect_setequal(colnames(nodes), c("gene_id", "gene_symbol", "string_id", "degree", "is_hub"))
  expect_equal(nrow(nodes), 2)  # both genes present, no dropped isolated nodes
})
