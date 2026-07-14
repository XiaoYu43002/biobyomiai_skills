# STRING network construction

## Network access: what actually gets contacted, and when

`STRINGdb$new()` and its methods (`$map()`, `$get_interactions()`) download static per-species/version
data files from **`stringdb-downloads.org`** — not `string-db.org` itself, despite the package and
website both being called "STRING". Three files, downloaded once per (species, STRING version) pair
and cached in `input_directory`:

- `{species}.protein.aliases.v{version}.txt.gz` (~19MB for human) — used by `$map()`
- `{species}.protein.info.v{version}.txt.gz` (~2MB) — protein metadata
- `{species}.protein.links.v{version}.txt.gz` (~79MB for human) — used by `$get_interactions()`,
  downloaded lazily on first call, not at `STRINGdb$new()` time

**Always pass a persistent `input_directory`** (e.g. `project_root/00_raw/string_cache/`), not a temp
directory — without it, every skill invocation re-downloads ~100MB. This is a one-time-per-species
cache, the same model as `bulk-geo-data-prep`'s NCBI reference downloads, not a per-call network
dependency like `bulk-enrichment-analysis`'s KEGG calls.

This skill deliberately does **not** use `STRINGdb$get_png()` or `$post_payload()` (STRINGdb's built-in
convenience methods that render network images by round-tripping through STRING's own web server) —
visualization here is done locally with `igraph::plot()` on the interaction data already downloaded,
to avoid an additional per-call network dependency beyond the documented one-time data cache.

## A critical STRINGdb quirk: `get_interactions()` returns duplicated edges

`string_db$get_interactions(ids)` returns each undirected interaction as **two rows** — once as
A→B and once as B→A, both with identical `combined_score`. Building an `igraph` object directly from
this data.frame creates a multigraph with double-counted edges, which silently doubles every node's
degree. `scripts/build_ppi_network.R`'s `dedupe_interactions()` collapses each unordered pair to one
row before graph construction — never skip this step or build the graph directly from
`get_interactions()`'s raw output.

## Species and score threshold

| organism | STRING species (NCBI taxid) |
|---|---|
| human | 9606 |
| mouse | 10090 |
| rat | 10116 |
| fly | 7227 |

`score_threshold` (STRING's combined confidence score, 0–1000) is a judgment call, not a fixed rule —
give the default and a clear explanation rather than silently picking one thresholds tier:

- **400 (medium confidence, default)** — reasonable starting point for exploratory network construction
- **700 (high confidence)** — fewer, more reliable edges; prefer this if the user wants to minimize
  false-positive interactions over network completeness
- **150 (low confidence)** — more edges, more likely to include false positives; only appropriate if
  the user explicitly wants maximum coverage and will filter/interpret cautiously themselves

Don't silently raise or lower this without telling the user — it changes which genes end up connected
at all, which changes which genes look like hubs.

## Gene mapping

`string_db$map()` matches on gene symbol (or other supported ID types) against STRING's alias table —
some input genes won't map (discontinued symbols, non-standard aliases, genes STRING doesn't have
protein-level data for). Report how many genes failed to map rather than silently dropping them —
`removeUnmappedRows = TRUE` is required for `get_interactions()` to work, but the caller needs to know
what was lost.

**A second mapping quirk, in the opposite direction**: multiple gene symbols (aliases, historic
records for the same gene) commonly map to the *same* STRING protein ID. Left unresolved, this makes
`igraph::graph_from_data_frame()`'s vertex list contain duplicate names, which errors outright (this is
one of the few contract violations in this family that fails loudly rather than silently — but it's
still worth preventing explicitly rather than relying on the crash). `dedupe_string_mapping()` collapses
to one row per `STRING_id` before graph construction, tie-breaking on lowest `padj` (the closest
equivalent to `bulk-geo-data-prep`'s "keep highest expression" rule when there's no expression magnitude
available at this stage). Always call `map_genes_to_string()` (which applies this internally) rather
than calling `string_db$map()` directly.

## Network size

STRING networks grow quickly with input gene count — a few hundred significant genes can already
produce a dense, visually unreadable network. There's no hard cap in this skill, but if the input gene
set is very large (low `padj`/`log2FC` thresholds producing thousands of significant genes), consider
telling the user the network will be dense and ask whether they want a stricter significance threshold
for this specific step, rather than silently plotting an unreadable hairball.
