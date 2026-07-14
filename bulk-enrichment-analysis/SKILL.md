---
name: bulk-enrichment-analysis
version: 1.1.0
description: Run GO/KEGG over-representation analysis (ORA) and/or GSEA on a bulk-deg-analysis results table (deg_results.tsv), producing enrichment tables plus dotplot/barplot/running-score visualizations. Use this whenever the user asks for "pathway analysis", "GO enrichment", "KEGG enrichment", "GSEA", "what pathways are enriched in my DEGs", or references a deg_results.tsv / DEG comparison and wants biological pathway context. Do NOT use this for the DEG analysis itself (bulk-deg-analysis), for protein-protein interaction networks (bulk-ppi-network), or for deep biological interpretation of *why* a pathway matters (report the enrichment statistics, don't editorialize about mechanism).
compatibility: |
  Requires R with Bioconductor packages: clusterProfiler, enrichplot, DOSE, jsonlite (CRAN),
  and one of org.Hs.eg.db / org.Mm.eg.db / org.Rn.eg.db / org.Dm.eg.db depending on organism.
  Requires testthat (CRAN) only to run tests/test_bulk_enrichment_analysis.R -- not needed
  to use the skill itself.
  GO-based enrichment needs no network access (uses local org.*.eg.db packages).
  KEGG-based enrichment (enrichKEGG/gseKEGG) connects to rest.kegg.jp on EVERY call, not
  just first use -- see references/kegg-network-access.md. No credentials required.
---

# Bulk RNA-seq Enrichment Analysis (GO/KEGG ORA + GSEA)

## Overview

This skill takes one comparison's rows from `bulk-deg-analysis`'s `deg_results.tsv` and runs GO and/or
KEGG enrichment — either ORA (over-representation analysis, using a significant-gene subset) or GSEA
(gene set enrichment analysis, using the full ranked gene list) — producing contract-formatted tables
and standard visualizations (dotplot, barplot, running-score plot). It does not interpret *why* a
pathway is biologically important — it reports enrichment statistics and lets the user (or their own
domain knowledge) draw conclusions.

The single most consequential thing this skill gets right or wrong is **not mixing up ORA and GSEA
input shapes** — they need structurally different gene lists (a filtered significant subset + universe
vs. an unfiltered full ranked list), and handing either method the other's input produces a
plausible-looking but statistically meaningless result. See `references/ora-vs-gsea.md` before running
anything.

## When to use this skill

Use whenever the user:
- Has a `deg_results.tsv` (from `bulk-deg-analysis`) and wants pathway/GO/KEGG context for one comparison
- Asks for "GSEA", "GO enrichment", "KEGG enrichment", or "pathway analysis" on DEG results
- Wants dotplot/barplot/running-score visualizations of enrichment results

Do not use for running the DEG analysis itself (`bulk-deg-analysis`, which produces this skill's input),
for protein-protein interaction network analysis (`bulk-ppi-network`), or for biological interpretation
beyond reporting the statistics.

## Workflow

1. **Load the comparison's rows** from `project_root/03_deg_results/deg_results.tsv`, filtered to the
   `comparison` the user wants (inspect `unique(deg_results$comparison)` and ask if not specified — same
   principle as `bulk-deg-analysis`'s comparison selection).
2. **Confirm mode(s) and database(s)** with the user if not already clear: ORA and/or GSEA, GO and/or
   KEGG. Running all four combinations by default is reasonable when the user just says "run enrichment
   analysis" without specifics, but confirm before spending a KEGG network call the user didn't ask for.
3. **Build the correct input shape for the mode** using `build_ora_input()` (ORA) or
   `build_gsea_ranked_list()` (GSEA) from `scripts/run_enrichment_analysis.R` — never construct these
   gene lists ad hoc; see `references/ora-vs-gsea.md` for why these two functions are the only
   sanctioned way to shape this skill's input.
4. **Run the analysis** via `run_ora_go()` / `run_ora_kegg()` / `run_gsea_go()` / `run_gsea_kegg()`, or
   the `run_enrichment_analysis()` dispatcher. KEGG calls require network access on every call (see
   `references/kegg-network-access.md`) — mention this before the first KEGG call in a session.
5. **Write outputs** with `write_enrichment_contract()` (results table) and
   `scripts/plot_enrichment_results.R`'s plotting functions (dotplot/barplot for ORA, running-score plot
   for GSEA). Append a `project_manifest.json` entry recording comparison, mode, database, organism, and
   thresholds used.

## Output contract

Write into `project_root/05_enrichment/`:

- `{mode}_{database}_{ont-or-blank}_{comparison}.tsv` — e.g. `ora_go-bp_Dexamethasone_vs_Untreated.tsv`,
  `gsea_kegg_Dexamethasone_vs_Untreated.tsv`. Columns follow clusterProfiler's own `enrichResult`/
  `gseaResult` table shape (ID, Description, GeneRatio/enrichmentScore, pvalue, p.adjust, qvalue, genes)
  — not forced into a custom schema, since no downstream skill in this family currently consumes
  enrichment output programmatically (unlike `deg_results.tsv`, which `bulk-ppi-network` reads).
- `dotplot_{label}.png`, `barplot_{label}.png` (ORA), `running_score_{label}.png` (GSEA) — one set per
  mode/database/comparison combination run.

## Common pitfalls

- **Never build an ORA universe from anything other than this comparison's tested genes.** Using the
  whole genome or a generic database gene list as background inflates significance — the universe must
  be exactly the `gene_id`s present in `deg_results.tsv` for this comparison (see
  `references/ora-vs-gsea.md`).
- **Never filter GSEA's input to significant genes.** It needs the full ranked list; filtering defeats
  the method's whole approach and produces degenerate results.
- **KEGG needs Entrez IDs, not Ensembl.** `deg_results.tsv`'s `gene_id` is Ensembl (per the family's data
  contract) — `run_ora_kegg()`/`run_gsea_kegg()` map internally via the organism's `org.*.eg.db`; don't
  pass Ensembl IDs directly to `enrichKEGG()`/`gseKEGG()`.
- **KEGG is a network call every time, not just once.** Don't assume it's cached/offline after first
  use like `bulk-geo-data-prep`'s reference data downloads — tell the user before the first KEGG call.
- **Report statistics, not mechanism.** State enrichment scores/p-values/gene members; don't speculate
  about why a pathway is relevant to the user's biology.

## Scripts

- `scripts/run_enrichment_analysis.R` — `build_ora_input()` / `build_gsea_ranked_list()` (the only
  sanctioned input shapers, see `references/ora-vs-gsea.md`), `map_to_entrez()` (Ensembl→Entrez for
  KEGG), `run_ora_go()` / `run_ora_kegg()` / `run_gsea_go()` / `run_gsea_kegg()`, `run_enrichment_analysis()`
  (main dispatcher given a `deg_results.tsv` path + comparison + mode + database), `write_enrichment_contract()`,
  `append_enrichment_manifest()`.
- `scripts/plot_enrichment_results.R` — `ora_dotplot()`, `ora_barplot()`, `gsea_running_score_plot()`.
  All write PNG files.

These are starting points, not black boxes — read them before running, especially
`references/ora-vs-gsea.md` and `references/kegg-network-access.md`.

## Tests

`tests/test_bulk_enrichment_analysis.R` is a synthetic-data regression suite (GO-only, no network)
covering `build_ora_input()`/`build_gsea_ranked_list()`'s correctness and the contract-writing
validation. Real GO/KEGG execution (which needs the actual annotation databases and, for KEGG, network
access) is validated separately against real `bulk-deg-analysis` output, not in this offline suite. Run
with `Rscript -e 'testthat::test_file("tests/test_bulk_enrichment_analysis.R")'` from this skill's root
directory.

## Examples

- "Run GO enrichment on the Dexamethasone vs Untreated DEGs" — ORA, GO, single comparison
- "Run GSEA against KEGG for this comparison" — GSEA, KEGG, needs network access, uses the full ranked
  gene list not just significant genes
- "What pathways come up for my significant genes?" — ORA (implied by "significant genes"), likely both
  GO and KEGG unless the user narrows it down
