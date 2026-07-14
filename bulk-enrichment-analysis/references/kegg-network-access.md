# KEGG network access

This is the one part of `bulk-enrichment-analysis` that talks to the network, and it's worth being
explicit about exactly when and why, per the family's security disclosure requirements.

## What connects to the network, and when

`clusterProfiler::enrichKEGG()` and `clusterProfiler::gseKEGG()` fetch pathway gene sets from KEGG's
REST API (`rest.kegg.jp`) **every time they run** — unlike `bulk-geo-data-prep`'s one-time reference
data downloads, this is a per-call network dependency, not a first-use-only cache. Any workflow step
that calls `run_ora_kegg()` or `run_gsea_kegg()` will make an outbound request. GO-based enrichment
(`run_ora_go()`, `run_gsea_go()`) uses the locally-installed `org.*.eg.db` annotation package and needs
no network access at all.

Tell the user before running KEGG-based enrichment for the first time in a session, the same way
`bulk-ppi-network`'s SKILL.md discloses its STRING API dependency — don't let it be a surprise.

## Organism support

| organism | org.*.eg.db package | KEGG organism code |
|---|---|---|
| human | org.Hs.eg.db | hsa |
| mouse | org.Mm.eg.db | mmu |
| rat | org.Rn.eg.db | rno |
| fly | org.Dm.eg.db | dme |

If KEGG's REST API is unreachable (network issue, KEGG service outage) or the organism code is wrong,
`enrichKEGG()`/`gseKEGG()` fail with a clear error from clusterProfiler itself — don't swallow that
error and silently skip KEGG, surface it and let the user decide whether to retry, skip KEGG for this
run, or fall back to GO-only enrichment.

## No credentials involved

KEGG's REST API used by clusterProfiler for academic/non-commercial use requires no API key or
authentication. If a user's use case requires KEGG's paid/commercial FTP data service instead (out of
scope for what this skill does), that's a separate license arrangement the user would need to set up
themselves — this skill never prompts for or stores any KEGG credentials.
