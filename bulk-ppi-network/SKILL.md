---
name: bulk-ppi-network
version: 1.0.0
description: Build a protein-protein interaction (PPI) network from significant genes in a bulk-deg-analysis results table (deg_results.tsv) using the STRING database, with degree-based hub gene identification and network visualization. Use this whenever the user asks for "PPI network", "protein interaction network", "STRING analysis", "find hub genes", or wants to see how their significant DEGs interact at the protein level. Do NOT use this for the DEG analysis itself (bulk-deg-analysis), for GO/KEGG pathway enrichment (bulk-enrichment-analysis), or for complex network pharmacology conclusions beyond degree/hub-based topology.
compatibility: |
  Requires R with packages: STRINGdb (Bioconductor), igraph (CRAN), jsonlite (CRAN).
  Requires testthat (CRAN) only to run tests/test_bulk_ppi_network.R -- not needed to use
  the skill itself.
  Requires outbound network access to stringdb-downloads.org -- downloads ~100MB of
  per-species/version reference data (protein aliases, info, links) ONCE per species,
  cached in a persistent input_directory thereafter. This is the only skill in the family
  besides bulk-enrichment-analysis's KEGG path that requires network access; unlike KEGG
  (a per-call dependency), this is a one-time cache like bulk-geo-data-prep's NCBI
  downloads. See references/string-network-construction.md.
  No credentials or API keys required.
---

# Bulk RNA-seq PPI Network Analysis (STRING)

## Overview

This skill takes the significant genes from one `bulk-deg-analysis` comparison and builds a
protein-protein interaction network via the STRING database, then reports simple topology (node
degree, hub gene candidates) and a network visualization. It does not draw network pharmacology
conclusions (drug targets, mechanism hypotheses) — it reports which genes are highly connected and
lets the user interpret biological significance.

The two things this skill must get right: **the STRING interaction data has a quirk that silently
doubles degree if not handled** (see `references/string-network-construction.md`), and **the score
threshold controlling network density is a judgment call**, not a value to pick silently.

## When to use this skill

Use whenever the user:
- Has a `deg_results.tsv` (from `bulk-deg-analysis`) and wants a PPI network for the significant genes
- Asks for "STRING analysis", "hub genes", or "protein interaction network"

Do not use for the DEG analysis itself (`bulk-deg-analysis`), GO/KEGG enrichment
(`bulk-enrichment-analysis`), or network pharmacology / drug-target interpretation beyond degree-based
topology.

## Workflow

1. **Load the comparison's significant genes** from `project_root/03_deg_results/deg_results.tsv`,
   filtered to the `comparison` and significance thresholds the user wants (same principle as
   `bulk-enrichment-analysis`'s ORA input — ask which comparison if not specified).
2. **Confirm organism and score threshold** with the user if not already clear. Score threshold has no
   single correct default — read `references/string-network-construction.md` before picking one
   silently.
3. **Map genes to STRING IDs** with `scripts/build_ppi_network.R`'s `map_genes_to_string()`. Report how
   many genes failed to map rather than silently dropping them.
4. **Fetch interactions and build the network** with `get_ppi_interactions()` +
   `build_ppi_graph()` — the latter deduplicates STRING's doubled A→B/B→A edge rows before constructing
   the `igraph` object; never build the graph directly from raw interaction data (see
   `references/string-network-construction.md`).
5. **Compute topology**: `compute_network_topology()` returns per-node degree and flags the top-N
   highest-degree nodes as hub candidates. Report the statistics; don't declare which hub is
   "biologically important."
6. **Write outputs**: `write_ppi_contract()` (edges + nodes tables) and `plot_ppi_network()`
   (network visualization). Append a `project_manifest.json` entry recording comparison, organism,
   score threshold, and mapping statistics.

## Output contract

Write into `project_root/06_ppi_network/`:

- `ppi_edges_{comparison}.tsv` — `string_id_a, string_id_b, gene_symbol_a, gene_symbol_b, combined_score`
  (one row per unique undirected edge, already deduplicated)
- `ppi_nodes_{comparison}.tsv` — `gene_id, gene_symbol, string_id, degree, is_hub` (all mapped input
  genes, including isolated nodes with degree 0 — don't drop genes just because STRING found no
  interactions for them)
- `network_plot_{comparison}.png`

No downstream skill in this family currently reads PPI network output programmatically, so the table
shape isn't a cross-skill contract the way `deg_results.tsv` is — but it still must land on disk, not
just render in a conversation.

## Common pitfalls

- **Never build the igraph object directly from `get_interactions()`'s output.** It returns each edge
  twice (A→B and B→A) — deduplicate with `dedupe_interactions()` first, or every node's degree will be
  silently doubled.
- **Never call `string_db$map()` directly.** Multiple gene symbols commonly map to the same STRING
  protein ID (many:1) — `map_genes_to_string()` collapses this via `dedupe_string_mapping()` (tie-break:
  lowest `padj`), otherwise `igraph::graph_from_data_frame()` errors on duplicate vertex names.
- **Don't silently pick a score threshold.** 400/700/150 represent genuinely different trade-offs
  (density vs. confidence) — tell the user what was used and why.
- **Don't drop unmapped genes silently.** Some significant genes won't map to a STRING ID (discontinued
  symbols, no protein-level data) — report the count and which genes, don't just filter quietly.
- **Report topology, not mechanism.** "Gene X has degree 15, the highest in this network" is this
  skill's job; "Gene X is a promising drug target because..." is not.
- **Use a persistent `input_directory` for STRINGdb**, not a temp directory — otherwise every run
  re-downloads ~100MB of reference data that should be cached once per species/version.

## Scripts

- `scripts/build_ppi_network.R` — `build_ppi_gene_set()` (significant genes from a `deg_results.tsv`
  comparison, mirrors `bulk-enrichment-analysis`'s `build_ora_input()`), `init_string_db()`,
  `map_genes_to_string()` (includes `dedupe_string_mapping()`'s many:1 collapse internally),
  `get_ppi_interactions()`, `dedupe_interactions()`, `build_ppi_graph()`,
  `compute_network_topology()`, `write_ppi_contract()`, `append_ppi_manifest()`.
- `scripts/plot_ppi_network.R` — `plot_ppi_network()`, local `igraph`-based rendering (not STRINGdb's
  server-round-trip `get_png()` — see `references/string-network-construction.md` for why).

These are starting points, not black boxes — read them before running, especially
`references/string-network-construction.md`.

## Tests

`tests/test_bulk_ppi_network.R` is a synthetic-data regression suite (no network) covering
`dedupe_interactions()`'s correctness (the doubled-edge quirk), `compute_network_topology()`'s degree
and hub-flagging logic, and contract-writing validation. Real STRINGdb mapping/interaction fetching
(which needs network access) is validated separately against real `bulk-deg-analysis` output. Run with
`Rscript -e 'testthat::test_file("tests/test_bulk_ppi_network.R")'` from this skill's root directory.

## Examples

- "Build a PPI network for the significant genes in Dexamethasone vs Untreated" — standard case, default
  score threshold, ask organism if unclear
- "What are the hub genes in this network?" — same input, focus of the report is
  `compute_network_topology()`'s degree ranking
- "Use high-confidence interactions only" — score_threshold = 700 instead of the 400 default
