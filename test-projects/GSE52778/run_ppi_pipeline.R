#!/usr/bin/env Rscript
# Reference pipeline: bulk-ppi-network end-to-end against GSE52778's real DEG results.
# Uses a stricter threshold than bulk-deg-analysis's default (padj<0.05, |log2FC|>=1 gives
# 2110 genes -- unreadable as a network); padj<0.01, |log2FC|>=1.5 gives a manageable ~165.

skill_root <- "D:/bulkrnaproject/bulk-ppi-network"
project_root <- "D:/bulkrnaproject/test-projects/GSE52778"

source(file.path(skill_root, "scripts/build_ppi_network.R"))
source(file.path(skill_root, "scripts/plot_ppi_network.R"))

comparison <- "Dexamethasone_vs_Untreated"

gene_set <- build_ppi_gene_set(project_root, comparison, padj_threshold = 0.01, log2fc_threshold = 1.5)

cache_dir <- file.path(project_root, "00_raw", "string_cache")
string_db <- init_string_db(organism = "human", score_threshold = 400, cache_dir = cache_dir)

mapped <- map_genes_to_string(string_db, gene_set)
cat("mapped:", nrow(mapped), "of", nrow(gene_set),
    " (unmapped:", attr(mapped, "n_unmapped"), ")\n")

interactions <- get_ppi_interactions(string_db, mapped)
g <- build_ppi_graph(interactions, mapped)
cat("graph: vertices=", vcount(g), " edges=", ecount(g), "\n")

topology <- compute_network_topology(g, mapped, top_n = 10)
cat("\ntop hub candidates:\n")
print(head(topology[, c("gene_symbol", "degree", "is_hub")], 10))

paths <- write_ppi_contract(g, topology, mapped, project_root, comparison)
plot_path <- file.path(project_root, "06_ppi_network", sprintf("network_plot_%s.png", comparison))
plot_ppi_network(g, topology, plot_path)

append_ppi_manifest(
  list(skill = "bulk-ppi-network", comparison = comparison, organism = "human",
       score_threshold = 400, n_significant_genes = nrow(gene_set),
       n_mapped = nrow(mapped), n_unmapped = attr(mapped, "n_unmapped")),
  project_root
)
cat("\nwrote:", paths$edges_path, "\n")
cat("wrote:", paths$nodes_path, "\n")
cat("wrote:", plot_path, "\n")
