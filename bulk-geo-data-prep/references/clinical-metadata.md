# Clinical / phenotype metadata extraction

Every sample needs at minimum a `group` label for downstream analysis to be useful. Often the user
also wants richer clinical/phenotype variables (age, stage, survival, tissue, treatment). These come
from GEO in one of two structurally different ways — handle them differently.

## Path 1: `characteristics_ch1` fields in the series matrix

`GEOquery::getGEO()` parses each GEO Sample's characteristics into `phenoData` columns named
`characteristics_ch1.1`, `characteristics_ch1.2`, etc. Each value is typically a `"key: value"` string
(e.g. `"age: 45 years"`, `"tissue: liver tumor"`, `"disease state: HCC"`).

Processing:
1. Split each `characteristics_ch1.N` value on the first colon into (key, value)
2. Pivot into wide format: one column per unique key, snake_case the key for the column name
   (`disease state` → `disease_state`)
3. Merge into `sample_metadata.tsv` alongside `sample_id, group, batch`

This path is low-risk — the key:value structure ties each value unambiguously to its GSM sample
already, since it comes from the same phenoData row. No separate ID-matching step is needed.

One thing to watch: not every GSM in a series necessarily has the same set of characteristic keys —
some studies have inconsistent annotation across samples. Handle missing keys as `NA`, don't drop the
sample or the column.

## Path 2: Supplementary clinical files

Some submitters instead (or additionally) upload a separate clinical/phenotype table as a
supplementary file — a spreadsheet with per-patient or per-sample rows that isn't reflected in
`characteristics_ch1` at all, or only partially.

**Detection**: after downloading supplementary files via `getGEOSuppFiles()`, flag any whose filename
contains keywords like `clinical`, `characteristics`, `phenotype`, `patient`, `survival`, `followup`,
`metadata`. Attempt to parse as tabular (csv/tsv/xlsx).

**The risk is ID reconciliation, not parsing.** These files almost never use GSM accessions as their
row identifier — they typically use patient IDs, submitter-chosen sample names, or something else
entirely. Joining this table to `sample_metadata.tsv` requires a shared key, and guessing one
(especially assuming row order matches) is exactly the kind of silent-corruption risk this whole skill
family is designed to avoid.

Procedure:
1. Look for an obvious shared key: the GEO `title` field (visible in phenoData) often matches a name
   or ID used in the clinical file, more often than the GSM accession does
2. If a shared key is found and every row matches uniquely (no duplicates, no orphans on either side),
   proceed and record the join key used in `project_manifest.json`
3. If no reliable shared key is found, or matching is ambiguous (multiple plausible matches, orphan
   rows on either side) — **stop**. Show the user:
   - The GEO sample list (GSM accessions + titles)
   - The clinical file's identifying column(s) and a few sample rows
   - Ask them to confirm or supply the correct mapping before any merge happens
4. Never proceed with a positional (row-order) join as a fallback. If nothing else works, it's better
   to deliver `sample_metadata.tsv` without the supplementary clinical columns and tell the user why,
   than to deliver it with silently-misaligned clinical data.

## Security note

Both paths pull free text that a third party (the original GEO submitter) wrote. This text must only
ever be parsed into table cell values. Never construct shell commands, `eval()`/`exec()` calls, file
paths, or any other executable context by interpolating these values directly — treat them exactly
like any other untrusted data field, regardless of how plausible or well-formatted they look.
