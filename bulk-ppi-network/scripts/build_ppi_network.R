#!/usr/bin/env Rscript
# build_ppi_network.R
#
# STRING PPI network construction for bulk-ppi-network. See SKILL.md for the workflow and
# references/string-network-construction.md for the STRINGdb quirks this code works around
# (doubled interaction rows, network access domain, score threshold judgment call). This is
# a starting point, not a black box -- read it before running.
#
# Requires: STRINGdb, igraph, jsonlite

suppressMessages({
  library(STRINGdb)
  library(igraph)
  library(jsonlite)
})

STRING_SPECIES <- list(
  human = 9606,
  mouse = 10090,
  rat   = 10116,
  fly   = 7227
)

#' Read deg_results.tsv, subset to one comparison, and derive the significant gene set for
#' PPI network construction. Mirrors bulk-enrichment-analysis's build_ora_input() -- same
#' principle (never build this from anything other than the comparison's own tested genes),
#' reimplemented locally since skills in this family don't share code, only data contracts.
build_ppi_gene_set <- function(project_root, comparison, padj_threshold = 0.05, log2fc_threshold = 1) {
  deg_path <- file.path(project_root, "03_deg_results", "deg_results.tsv")
  if (!file.exists(deg_path)) stop(sprintf("deg_results.tsv not found at %s -- run bulk-deg-analysis first", deg_path))
  deg_all <- read.delim(deg_path, stringsAsFactors = FALSE)
  subset <- deg_all[deg_all$comparison == comparison, ]
  if (nrow(subset) == 0) {
    stop(sprintf("comparison '%s' not found in deg_results.tsv -- available: %s",
                comparison, paste(unique(deg_all$comparison), collapse = ", ")))
  }
  sig <- subset$padj < padj_threshold & abs(subset$log2FC) >= log2fc_threshold
  sig[is.na(sig)] <- FALSE
  if (sum(sig) == 0) {
    stop(sprintf("no significant genes at padj<%s, |log2FC|>=%s for comparison '%s'",
                padj_threshold, log2fc_threshold, comparison))
  }
  # padj/log2FC are carried through (not just gene_id/gene_symbol) so
  # dedupe_string_mapping() has a principled tie-break when multiple gene symbols map to
  # the same STRING protein ID -- see that function's docs.
  subset[sig, c("gene_id", "gene_symbol", "padj", "log2FC")]
}

#' Create a STRINGdb object. cache_dir MUST be a persistent directory, not tempdir() --
#' see references/string-network-construction.md for why (avoids ~100MB re-download per run).
init_string_db <- function(organism = "human", version = "12.0", score_threshold = 400, cache_dir) {
  species <- STRING_SPECIES[[organism]]
  if (is.null(species)) {
    stop(sprintf("No STRING species code configured for organism '%s' -- must be one of: %s",
                organism, paste(names(STRING_SPECIES), collapse = ", ")))
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  STRINGdb$new(version = version, species = species, score_threshold = score_threshold,
              input_directory = cache_dir)
}

#' Collapse a STRING-mapped gene table down to one row per STRING_id. Multiple gene
#' symbols/gene_ids commonly map to the same STRING protein entry (aliases, historic
#' records) -- this is the same class of many:1 mapping ambiguity as
#' bulk-geo-data-prep's build_expression_matrix() and bulk-enrichment-analysis's
#' collapse_entrez_map_by_rank(), and left unresolved it makes igraph's vertex list contain
#' duplicate names and fail outright (not just silently wrong -- it errors). The tie-break
#' here is "most significant" (lowest padj) rather than "highest expression" since there's
#' no expression magnitude at this stage -- padj is the closest equivalent measure of which
#' alias's row is the more reliable one to represent this network node.
dedupe_string_mapping <- function(mapped) {
  mapped <- mapped[order(mapped$STRING_id, mapped$padj), ]
  mapped[!duplicated(mapped$STRING_id), ]
}

#' Map gene symbols to STRING IDs, then collapse to one row per STRING_id via
#' dedupe_string_mapping(). Reports (via the returned n_unmapped attribute) how many input
#' genes failed to map rather than silently dropping them -- caller should surface this to
#' the user.
map_genes_to_string <- function(string_db, gene_set) {
  mapped <- string_db$map(gene_set, "gene_symbol", removeUnmappedRows = TRUE)
  n_unmapped <- nrow(gene_set) - nrow(mapped)
  unmapped_symbols <- setdiff(gene_set$gene_symbol, mapped$gene_symbol)

  mapped <- dedupe_string_mapping(mapped)

  attr(mapped, "n_unmapped") <- n_unmapped
  attr(mapped, "unmapped_symbols") <- unmapped_symbols
  mapped
}

#' Fetch interactions among the mapped STRING IDs. Returns STRINGdb's raw output --
#' deliberately NOT deduplicated here, so dedupe_interactions() remains the single place
#' that handles the doubled-edge quirk (easier to test in isolation).
get_ppi_interactions <- function(string_db, mapped) {
  string_db$get_interactions(mapped$STRING_id)
}

#' Collapse STRINGdb's doubled A->B / B->A interaction rows into one row per unordered
#' pair. See references/string-network-construction.md -- get_interactions() returns each
#' undirected edge twice with identical combined_score; building a graph from the raw
#' output silently doubles every node's degree.
dedupe_interactions <- function(interactions) {
  if (nrow(interactions) == 0) return(interactions)
  ordered_pairs <- t(apply(interactions[, c("from", "to")], 1, sort))
  key <- paste(ordered_pairs[, 1], ordered_pairs[, 2], sep = "||")
  interactions[!duplicated(key), ]
}

#' Build an igraph object from deduplicated interactions, including isolated mapped genes
#' with no interactions (as vertices with degree 0) -- don't drop genes just because STRING
#' found no partners for them. Passing the full deduped data.frame (not just from/to) to
#' graph_from_data_frame() attaches combined_score as an edge attribute automatically --
#' no need to re-match edges to scores afterward.
build_ppi_graph <- function(interactions, mapped) {
  deduped <- dedupe_interactions(interactions)
  graph_from_data_frame(deduped[, c("from", "to", "combined_score")], directed = FALSE,
                        vertices = data.frame(name = mapped$STRING_id))
}

#' Compute per-node degree and flag the top-N highest-degree nodes as hub candidates.
#' This is deliberately "simple topology" (per SKILL.md) -- degree centrality only, no
#' claim about which hub is biologically important.
compute_network_topology <- function(g, mapped, top_n = 10) {
  deg <- degree(g)
  node_df <- data.frame(
    string_id = names(deg),
    degree = as.integer(deg),
    stringsAsFactors = FALSE
  )
  node_df <- merge(mapped, node_df, by.x = "STRING_id", by.y = "string_id", all.x = TRUE)
  node_df <- node_df[order(-node_df$degree), ]
  node_df$is_hub <- FALSE
  if (nrow(node_df) > 0) {
    hub_cutoff <- min(top_n, sum(node_df$degree > 0))
    if (hub_cutoff > 0) node_df$is_hub[seq_len(hub_cutoff)] <- TRUE
  }
  node_df
}

#' Write ppi_edges_{comparison}.tsv and ppi_nodes_{comparison}.tsv per contract.
#' g is expected to already be deduplicated (i.e. built via build_ppi_graph()) -- edges
#' are read directly from it, not re-deduplicated here.
write_ppi_contract <- function(g, node_topology, mapped, project_root, comparison) {
  out_dir <- file.path(project_root, "06_ppi_network")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  deduped <- as_data_frame(g, what = "edges")
  symbol_lookup <- setNames(mapped$gene_symbol, mapped$STRING_id)
  edges_df <- data.frame(
    string_id_a = deduped$from,
    string_id_b = deduped$to,
    gene_symbol_a = symbol_lookup[deduped$from],
    gene_symbol_b = symbol_lookup[deduped$to],
    combined_score = deduped$combined_score,
    stringsAsFactors = FALSE
  )
  edges_path <- file.path(out_dir, sprintf("ppi_edges_%s.tsv", comparison))
  write.table(edges_df, edges_path, sep = "\t", quote = FALSE, row.names = FALSE)

  nodes_df <- node_topology[, c("gene_id", "gene_symbol", "STRING_id", "degree", "is_hub")]
  colnames(nodes_df) <- c("gene_id", "gene_symbol", "string_id", "degree", "is_hub")
  nodes_path <- file.path(out_dir, sprintf("ppi_nodes_%s.tsv", comparison))
  write.table(nodes_df, nodes_path, sep = "\t", quote = FALSE, row.names = FALSE)

  list(edges_path = edges_path, nodes_path = nodes_path)
}

#' Append a run record to project_manifest.json (same audit-log format the rest of the
#' family uses).
append_ppi_manifest <- function(entry, project_root) {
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
