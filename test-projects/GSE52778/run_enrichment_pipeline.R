#!/usr/bin/env Rscript
# Integration test for bulk-enrichment-analysis, using the real deg_results.tsv already
# produced by bulk-deg-analysis for GSE52778 (Dexamethasone_vs_Untreated, 2110 sig genes).

skill_root <- "D:/bulkrnaproject/bulk-enrichment-analysis"
project_root <- "D:/bulkrnaproject/test-projects/GSE52778"

source(file.path(skill_root, "scripts/run_enrichment_analysis.R"))
source(file.path(skill_root, "scripts/plot_enrichment_results.R"))

comparison <- "Dexamethasone_vs_Untreated"
out_dir <- file.path(project_root, "05_enrichment")

cat("=== GO ORA (BP) ===\n")
ora_go <- run_enrichment_analysis(project_root, comparison, organism = "human",
                                  database = "go", mode = "ora", ont = "BP")
cat("n enriched terms:", nrow(as.data.frame(ora_go)), "\n")
print(head(as.data.frame(ora_go)[, c("ID", "Description", "GeneRatio", "p.adjust")]))
label <- "ora_go-bp_Dexamethasone_vs_Untreated"
write_enrichment_contract(ora_go, project_root, label)
ora_dotplot(ora_go, file.path(out_dir, paste0("dotplot_", label, ".png")))
ora_barplot(ora_go, file.path(out_dir, paste0("barplot_", label, ".png")))

cat("\n=== GO GSEA (BP) ===\n")
gsea_go <- run_enrichment_analysis(project_root, comparison, organism = "human",
                                   database = "go", mode = "gsea", ont = "BP")
cat("n enriched terms:", nrow(as.data.frame(gsea_go)), "\n")
print(head(as.data.frame(gsea_go)[, c("ID", "Description", "NES", "p.adjust")]))
label2 <- "gsea_go-bp_Dexamethasone_vs_Untreated"
write_enrichment_contract(gsea_go, project_root, label2)
gsea_running_score_plot(gsea_go, file.path(out_dir, paste0("running_score_", label2, ".png")))

cat("\n=== KEGG ORA (network call) ===\n")
ora_kegg <- tryCatch(
  run_enrichment_analysis(project_root, comparison, organism = "human", database = "kegg", mode = "ora"),
  error = function(e) { cat("KEGG ORA failed:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(ora_kegg)) {
  cat("n enriched pathways:", nrow(as.data.frame(ora_kegg)), "\n")
  print(head(as.data.frame(ora_kegg)[, c("ID", "Description", "GeneRatio", "p.adjust")]))
  label3 <- "ora_kegg_Dexamethasone_vs_Untreated"
  write_enrichment_contract(ora_kegg, project_root, label3)
  ora_dotplot(ora_kegg, file.path(out_dir, paste0("dotplot_", label3, ".png")))
}

cat("\n=== KEGG GSEA (network call) ===\n")
gsea_kegg <- tryCatch(
  run_enrichment_analysis(project_root, comparison, organism = "human", database = "kegg", mode = "gsea"),
  error = function(e) { cat("KEGG GSEA failed:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(gsea_kegg)) {
  cat("n enriched pathways:", nrow(as.data.frame(gsea_kegg)), "\n")
  label4 <- "gsea_kegg_Dexamethasone_vs_Untreated"
  write_enrichment_contract(gsea_kegg, project_root, label4)
  gsea_running_score_plot(gsea_kegg, file.path(out_dir, paste0("running_score_", label4, ".png")))
}

append_enrichment_manifest(
  list(skill = "bulk-enrichment-analysis", comparison = comparison,
       modes_run = c("ora_go", "gsea_go", "ora_kegg", "gsea_kegg")),
  project_root
)
cat("\ndone\n")
