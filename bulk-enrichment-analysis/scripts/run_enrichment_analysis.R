#!/usr/bin/env Rscript
# run_enrichment_analysis.R
#
# GO/KEGG ORA + GSEA for bulk-enrichment-analysis. See SKILL.md for the workflow and
# references/ora-vs-gsea.md for why build_ora_input()/build_gsea_ranked_list() are the
# only sanctioned way to shape input for these two families of functions. This is a
# starting point, not a black box -- read it before running.
#
# Requires: clusterProfiler, DOSE, jsonlite, and one of org.Hs.eg.db / org.Mm.eg.db /
#           org.Rn.eg.db / org.Dm.eg.db

suppressMessages({
  library(clusterProfiler)
  library(DOSE)
  library(jsonlite)
})

ORG_PACKAGES <- list(
  human = "org.Hs.eg.db",
  mouse = "org.Mm.eg.db",
  rat   = "org.Rn.eg.db",
  fly   = "org.Dm.eg.db"
)

KEGG_ORGANISM_CODES <- list(
  human = "hsa",
  mouse = "mmu",
  rat   = "rno",
  fly   = "dme"
)

#' Load the org.*.eg.db package for an organism and return the db object.
load_org_db <- function(organism) {
  pkg <- ORG_PACKAGES[[organism]]
  if (is.null(pkg)) stop(sprintf("No annotation package configured for organism '%s' -- must be one of: %s",
                                 organism, paste(names(ORG_PACKAGES), collapse = ", ")))
  suppressMessages(library(pkg, character.only = TRUE))
  get(pkg)
}

#' Read deg_results.tsv and subset to one comparison. Stops with the available comparison
#' list if the requested one isn't present, rather than silently returning zero rows.
load_deg_comparison <- function(project_root, comparison) {
  deg_path <- file.path(project_root, "03_deg_results", "deg_results.tsv")
  if (!file.exists(deg_path)) stop(sprintf("deg_results.tsv not found at %s -- run bulk-deg-analysis first", deg_path))
  deg_all <- read.delim(deg_path, stringsAsFactors = FALSE)
  subset <- deg_all[deg_all$comparison == comparison, ]
  if (nrow(subset) == 0) {
    stop(sprintf("comparison '%s' not found in deg_results.tsv -- available: %s",
                comparison, paste(unique(deg_all$comparison), collapse = ", ")))
  }
  subset
}

#' Build ORA's two required inputs (significant gene set + universe) from one comparison's
#' deg_results.tsv rows. The universe is deliberately every tested gene_id in this subset,
#' not a generic/whole-genome list -- see references/ora-vs-gsea.md for why.
build_ora_input <- function(deg_subset, padj_threshold = 0.05, log2fc_threshold = 1) {
  sig <- deg_subset$padj < padj_threshold & abs(deg_subset$log2FC) >= log2fc_threshold
  sig[is.na(sig)] <- FALSE
  list(genes = deg_subset$gene_id[sig], universe = deg_subset$gene_id, n_significant = sum(sig))
}

#' Build GSEA's required input: every tested gene ranked by rank_by (log2FC by default),
#' sorted decreasing. Never filtered to significant genes -- see references/ora-vs-gsea.md.
build_gsea_ranked_list <- function(deg_subset, rank_by = "log2FC") {
  deg_subset <- deg_subset[!is.na(deg_subset[[rank_by]]), ]
  ranked <- setNames(deg_subset[[rank_by]], deg_subset$gene_id)
  sort(ranked, decreasing = TRUE)
}

#' Map a vector of Ensembl gene IDs to Entrez IDs for KEGG (which doesn't understand
#' Ensembl IDs). Drops unmapped IDs. Note this does NOT collapse the reverse ambiguity
#' (multiple Ensembl IDs mapping to the SAME Entrez ID, which is common) -- callers that
#' need a unique-per-Entrez-ID result (GSEA, which requires uniquely-named values) must
#' collapse further themselves; see collapse_entrez_map_by_rank() for GSEA's case, and
#' run_ora_kegg()'s use of unique() for ORA's case (order doesn't matter there, so a plain
#' unique() on the resulting Entrez IDs is sufficient).
map_to_entrez <- function(ensembl_ids, org_db) {
  mapped <- tryCatch(
    AnnotationDbi::select(org_db, keys = ensembl_ids, keytype = "ENSEMBL", columns = "ENTREZID"),
    error = function(e) NULL
  )
  if (is.null(mapped)) stop("Ensembl -> Entrez mapping failed -- check organism/org_db is correct")
  mapped[!is.na(mapped$ENTREZID), ]
}

#' Collapse an Ensembl->Entrez mapping down to one row per Entrez ID, keeping whichever
#' Ensembl candidate has the largest absolute ranking value. Needed before building a
#' GSEA input keyed by Entrez ID -- fgsea requires unique names, and multiple Ensembl IDs
#' commonly map to the same Entrez ID. Same principle as bulk-geo-data-prep's
#' build_expression_matrix() collapse: never average/sum ambiguous mappings together,
#' since that fabricates a value that doesn't correspond to any single real measurement --
#' pick the strongest single candidate instead.
collapse_entrez_map_by_rank <- function(id_map, ranked) {
  id_map$rank_value <- ranked[id_map$ENSEMBL]
  id_map <- id_map[order(id_map$ENTREZID, -abs(id_map$rank_value)), ]
  id_map[!duplicated(id_map$ENTREZID), ]
}

#' GO ORA. Requires no network access (uses the local org.*.eg.db package).
run_ora_go <- function(deg_subset, org_db, ont = "BP", padj_threshold = 0.05, log2fc_threshold = 1,
                       qvalue_cutoff = 0.2) {
  input <- build_ora_input(deg_subset, padj_threshold, log2fc_threshold)
  if (length(input$genes) == 0) {
    stop(sprintf("no significant genes at padj<%s, |log2FC|>=%s -- lower thresholds or check the comparison",
                padj_threshold, log2fc_threshold))
  }
  enrichGO(gene = input$genes, universe = input$universe, OrgDb = org_db, keyType = "ENSEMBL",
          ont = ont, pAdjustMethod = "BH", qvalueCutoff = qvalue_cutoff, readable = TRUE)
}

#' KEGG ORA. Connects to rest.kegg.jp on every call -- see references/kegg-network-access.md.
run_ora_kegg <- function(deg_subset, org_db, kegg_organism = "hsa", padj_threshold = 0.05,
                         log2fc_threshold = 1, qvalue_cutoff = 0.2) {
  input <- build_ora_input(deg_subset, padj_threshold, log2fc_threshold)
  if (length(input$genes) == 0) {
    stop(sprintf("no significant genes at padj<%s, |log2FC|>=%s -- lower thresholds or check the comparison",
                padj_threshold, log2fc_threshold))
  }
  id_map <- map_to_entrez(input$universe, org_db)
  # multiple Ensembl IDs can map to the same Entrez ID -- dedupe so the hypergeometric
  # test's universe/gene-set sizes don't double-count a gene under two different rows.
  # Order doesn't matter for ORA's gene/universe vectors, so a plain unique() suffices
  # (unlike GSEA's case, which needs a ranking-aware collapse -- see collapse_entrez_map_by_rank()).
  sig_entrez <- unique(id_map$ENTREZID[id_map$ENSEMBL %in% input$genes])
  universe_entrez <- unique(id_map$ENTREZID)
  enrichKEGG(gene = sig_entrez, universe = universe_entrez, organism = kegg_organism,
            pAdjustMethod = "BH", qvalueCutoff = qvalue_cutoff)
}

#' GO GSEA. Requires no network access.
run_gsea_go <- function(deg_subset, org_db, ont = "BP", rank_by = "log2FC", seed = TRUE) {
  ranked <- build_gsea_ranked_list(deg_subset, rank_by)
  gseGO(geneList = ranked, OrgDb = org_db, keyType = "ENSEMBL", ont = ont, pAdjustMethod = "BH", seed = seed)
}

#' KEGG GSEA. Connects to rest.kegg.jp on every call -- see references/kegg-network-access.md.
run_gsea_kegg <- function(deg_subset, org_db, kegg_organism = "hsa", rank_by = "log2FC", seed = TRUE) {
  ranked <- build_gsea_ranked_list(deg_subset, rank_by)
  id_map <- map_to_entrez(names(ranked), org_db)
  id_map <- collapse_entrez_map_by_rank(id_map, ranked)
  ranked_entrez <- setNames(ranked[id_map$ENSEMBL], id_map$ENTREZID)
  ranked_entrez <- sort(ranked_entrez, decreasing = TRUE)
  gseKEGG(geneList = ranked_entrez, organism = kegg_organism, pAdjustMethod = "BH", seed = seed)
}

#' Main dispatcher: load one comparison's deg_results.tsv rows and run one mode/database
#' combination. Returns the raw clusterProfiler result object (enrichResult or gseaResult)
#' with mode/database/comparison/ont attached as attributes for write_enrichment_contract().
run_enrichment_analysis <- function(project_root, comparison, organism = "human",
                                    database = c("go", "kegg"), mode = c("ora", "gsea"),
                                    ont = "BP", padj_threshold = 0.05, log2fc_threshold = 1,
                                    rank_by = "log2FC") {
  database <- match.arg(database)
  mode <- match.arg(mode)
  deg_subset <- load_deg_comparison(project_root, comparison)
  org_db <- load_org_db(organism)
  kegg_code <- KEGG_ORGANISM_CODES[[organism]]

  result <- if (database == "go" && mode == "ora") {
    run_ora_go(deg_subset, org_db, ont, padj_threshold, log2fc_threshold)
  } else if (database == "go" && mode == "gsea") {
    run_gsea_go(deg_subset, org_db, ont, rank_by)
  } else if (database == "kegg" && mode == "ora") {
    run_ora_kegg(deg_subset, org_db, kegg_code, padj_threshold, log2fc_threshold)
  } else {
    run_gsea_kegg(deg_subset, org_db, kegg_code, rank_by)
  }

  attr(result, "mode") <- mode
  attr(result, "database") <- database
  attr(result, "comparison") <- comparison
  attr(result, "ont") <- if (database == "go") ont else NA
  result
}

#' Write an enrichment result's table to the contract output directory. label should
#' uniquely identify mode+database+ont+comparison (see SKILL.md's output contract naming).
write_enrichment_contract <- function(result, project_root, label) {
  out_dir <- file.path(project_root, "05_enrichment")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_path <- file.path(out_dir, paste0(label, ".tsv"))
  df <- as.data.frame(result)
  write.table(df, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  out_path
}

#' Append a run record to project_manifest.json (same audit-log format the rest of the
#' family uses).
append_enrichment_manifest <- function(entry, project_root) {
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
