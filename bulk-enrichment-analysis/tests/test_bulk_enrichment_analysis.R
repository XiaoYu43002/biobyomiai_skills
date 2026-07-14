# Regression tests for bulk-enrichment-analysis's input-shaping and contract logic.
# Run with: testthat::test_file("tests/test_bulk_enrichment_analysis.R")
#
# Scope note: this suite deliberately does NOT call enrichGO/gseGO/enrichKEGG/gseKEGG --
# those need real annotation databases (and, for KEGG, live network access to rest.kegg.jp,
# which was observed to be unreliable even from a normal dev environment during manual
# testing). What's tested here is the input-shaping logic that determines whether those
# calls would even receive correct data: build_ora_input(), build_gsea_ranked_list(),
# map_to_entrez(), and collapse_entrez_map_by_rank() -- the last one is a direct regression
# test for a real bug found in manual testing (see docs/bulk-enrichment-analysis.md):
# multiple Ensembl IDs mapping to the same Entrez ID broke gseKEGG() with
# "Duplicate values in names(stats) not allowed" before this collapse was added.

suppressMessages(library(testthat))

skill_root <- Sys.getenv("BULK_ENRICH_SKILL_ROOT", unset = "..")

# run_enrichment_analysis.R attaches org.*.eg.db at library-load time via load_org_db(),
# but the input-shaping functions under test here don't need a real org db loaded -- source
# with a stub so this suite doesn't require network/Bioconductor annotation packages beyond
# what's already installed for the family.
source(file.path(skill_root, "scripts/run_enrichment_analysis.R"))

test_that("build_ora_input selects the significant subset and uses the full comparison as universe", {
  deg <- data.frame(
    gene_id = paste0("ENSG", 1:10),
    log2FC = c(3, -3, 2.5, 0.2, -0.1, 1.5, -2, 0.05, 4, -0.3),
    padj = c(0.001, 0.01, 0.04, 0.5, 0.9, 0.03, 0.02, 0.8, 0.001, 0.6),
    stringsAsFactors = FALSE
  )
  input <- build_ora_input(deg, padj_threshold = 0.05, log2fc_threshold = 1)

  expect_setequal(input$genes, c("ENSG1", "ENSG2", "ENSG3", "ENSG6", "ENSG7", "ENSG9"))
  expect_equal(input$universe, deg$gene_id)  # universe is EVERY tested gene, not just significant
  expect_equal(input$n_significant, 6)
})

test_that("build_ora_input treats NA padj as not significant rather than erroring", {
  deg <- data.frame(gene_id = c("A", "B"), log2FC = c(3, 3), padj = c(NA, 0.001), stringsAsFactors = FALSE)
  input <- build_ora_input(deg)
  expect_equal(input$genes, "B")
})

test_that("build_gsea_ranked_list returns the full gene list ranked by log2FC descending, never filtered by significance", {
  deg <- data.frame(
    gene_id = paste0("ENSG", 1:5),
    log2FC = c(0.1, 3, -2, 1, -0.5),
    padj = c(0.9, 0.001, 0.001, 0.9, 0.9),  # note: most of these are NOT significant
    stringsAsFactors = FALSE
  )
  ranked <- build_gsea_ranked_list(deg)

  expect_length(ranked, 5)  # all 5 genes present, including non-significant ones
  expect_equal(names(ranked)[1], "ENSG2")  # highest log2FC first
  expect_equal(names(ranked)[5], "ENSG3")  # lowest log2FC last
  expect_true(all(diff(ranked) <= 0))  # sorted descending
})

test_that("build_gsea_ranked_list drops genes with NA in the ranking column", {
  deg <- data.frame(gene_id = c("A", "B", "C"), log2FC = c(1, NA, -1), padj = c(0.1, 0.1, 0.1),
                    stringsAsFactors = FALSE)
  ranked <- build_gsea_ranked_list(deg)
  expect_setequal(names(ranked), c("A", "C"))
})

test_that("collapse_entrez_map_by_rank resolves many-Ensembl-to-one-Entrez ambiguity by keeping the highest |rank| candidate -- regression test for the gseKEGG duplicate-names bug", {
  # ENSG1 and ENSG2 both map to Entrez 100 (a real, common situation) -- without collapsing,
  # building a named-by-Entrez ranked vector would produce two entries named "100", which
  # fgsea rejects with "Duplicate values in names(stats) not allowed".
  id_map <- data.frame(
    ENSEMBL = c("ENSG1", "ENSG2", "ENSG3"),
    ENTREZID = c("100", "100", "200"),
    stringsAsFactors = FALSE
  )
  ranked <- c(ENSG1 = 2.0, ENSG2 = -5.0, ENSG3 = 1.0)  # ENSG2 has larger |rank| than ENSG1

  collapsed <- collapse_entrez_map_by_rank(id_map, ranked)

  expect_false(any(duplicated(collapsed$ENTREZID)))
  expect_equal(collapsed$ENSEMBL[collapsed$ENTREZID == "100"], "ENSG2")  # kept the stronger candidate
  expect_equal(nrow(collapsed), 2)

  # verify this actually produces a validly-named vector downstream, the way run_gsea_kegg() uses it
  ranked_entrez <- setNames(ranked[collapsed$ENSEMBL], collapsed$ENTREZID)
  expect_false(any(duplicated(names(ranked_entrez))))
})

test_that("map_to_entrez maps real Ensembl IDs to Entrez via org.Hs.eg.db and drops unmapped/invalid ones", {
  suppressMessages(library(org.Hs.eg.db))
  # TSPAN6 and TNMD are real, stable Ensembl IDs; the third is not a valid Ensembl gene ID
  mapped <- map_to_entrez(c("ENSG00000000003", "ENSG00000000005", "ENSG00000_NOT_REAL"), org.Hs.eg.db)

  expect_true(all(c("ENSG00000000003", "ENSG00000000005") %in% mapped$ENSEMBL))
  expect_false("ENSG00000_NOT_REAL" %in% mapped$ENSEMBL)  # unmapped ID dropped
  expect_false(any(is.na(mapped$ENTREZID)))
})

test_that("write_enrichment_contract writes a TSV with the clusterProfiler result's columns", {
  df <- data.frame(ID = c("GO:1", "GO:2"), Description = c("a", "b"), p.adjust = c(0.01, 0.02))

  tmp <- tempfile(); dir.create(tmp)
  out_path <- write_enrichment_contract(df, tmp, "ora_go-bp_Test_vs_Control")

  expect_true(file.exists(out_path))
  written <- read.delim(out_path)
  expect_equal(nrow(written), 2)
  expect_setequal(colnames(written), c("ID", "Description", "p.adjust"))
})

test_that("append_enrichment_manifest appends without clobbering existing manifest entries", {
  tmp <- tempfile(); dir.create(tmp)
  write(jsonlite::toJSON(list(steps = list(
    list(skill = "bulk-geo-data-prep", accession = "GSE1")
  )), auto_unbox = TRUE), file.path(tmp, "project_manifest.json"))

  append_enrichment_manifest(list(skill = "bulk-enrichment-analysis", comparison = "A_vs_B"), tmp)

  manifest <- jsonlite::fromJSON(file.path(tmp, "project_manifest.json"), simplifyVector = FALSE)
  expect_length(manifest$steps, 2)
  expect_equal(manifest$steps[[1]]$skill, "bulk-geo-data-prep")
  expect_equal(manifest$steps[[2]]$skill, "bulk-enrichment-analysis")
})

test_that("load_deg_comparison stops with the available comparison list when the requested one isn't found", {
  tmp <- tempfile(); dir.create(file.path(tmp, "03_deg_results"), recursive = TRUE)
  write.table(
    data.frame(gene_id = "A", gene_symbol = "A", log2FC = 1, pvalue = 0.1, padj = 0.1,
              comparison = "X_vs_Y", method = "DESeq2"),
    file.path(tmp, "03_deg_results", "deg_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE
  )
  expect_error(load_deg_comparison(tmp, "Nonexistent_vs_Comparison"), "not found in deg_results.tsv")
  expect_silent(load_deg_comparison(tmp, "X_vs_Y"))
})
