# Data source decision tree

This is the single most consequential decision this skill makes. Getting it wrong doesn't error out —
it silently hands DESeq2/edgeR the wrong kind of numbers and produces plausible-looking but incorrect
results. Work through these in order for every accession.

## Step 1: Check for NCBI-generated RNA-seq counts (human and mouse only)

NCBI runs its own pipeline (HISAT2 alignment + featureCounts) over historical human RNA-seq submissions
to GEO, and is rolling this out for mouse. When available, this is the most reliable source because
the format is completely standardized across every series — prefer it over parsing whatever the
submitter happened to upload.

**How to check availability**: fetch `https://www.ncbi.nlm.nih.gov/geo/download/?acc={GSE}` and look
for a reference to `rnaseq_counts` files, or attempt the direct download URL pattern:

```
https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc={GSE}&format=file&file={GSE}_raw_counts_{ASSEMBLY}_NCBI.tsv.gz
```

For human, `{ASSEMBLY}` is `GRCh38.p13`. For mouse, the assembly string may differ and availability is
newer/less complete — verify the download actually succeeds (non-trivial gzip content) rather than
assuming the URL pattern works for every accession.

If this succeeds, also fetch:
- The normalized counts matrix (FPKM/TPM) — same URL pattern with `type=rnaseq_counts` but the
  normalized file name, useful for QC/visualization, **not** as DESeq2/edgeR input
- The gene annotation table — needed to get gene symbols alongside the Gene IDs used in the count
  matrix

**Caveats to carry forward into the manifest and, if relevant, flag to the user**:
- Counts may not match the original publication — NCBI's pipeline is one specific processing choice,
  not necessarily what the submitter used
- Only a >50% alignment rate and "transcriptomic" SRA type are required for inclusion — minimal
  quality filtering, so still run the QC step in the main workflow
- A study may mix RNA-seq with other assay types (e.g., RIP-seq) under one GEO Series — check that all
  samples pulled into the matrix are actually meant to be compared
- NCBI does **not** correct for cross-study batch effects — if combining multiple GSE accessions this
  way, batch correction downstream is still necessary, this step doesn't substitute for it

If unavailable (wrong organism, series predates the pipeline, or series isn't RNA-seq), go to Step 2.

## Step 2: Parse the series matrix, then verify what kind of values it actually contains

Use `GEOquery::getGEO(GSE)` to pull the series matrix. Before treating the expression values as raw
counts, check:

- Are all values non-negative integers? (`all(x == round(x))` on a sample of the matrix)
- Is the dynamic range consistent with raw counts (values commonly in the hundreds/thousands, not
  bounded to a narrow 0–20 range typical of log2-transformed data)?

If both hold, this is very likely raw counts — proceed, but note in the manifest that this came from
the submitter's own upload, not a standardized pipeline, so cross-accession comparability isn't
guaranteed.

If the values look normalized (decimals, log-scale range, or explicitly labeled FPKM/TPM/RMA in the
series description), **do not treat as raw counts**. Go to Step 3 to look for a raw-counts source, or
if none exists, mark the dataset processed-only in the manifest and tell the user directly: DESeq2 and
edgeR are not appropriate for this data as-is; limma on the processed values remains an option, or the
skill's Step 2 output can still feed `bulk-wgcna-network` and clustering-based QC, which don't require
raw counts.

## Step 3: Check supplementary files for raw counts

Use `GEOquery::getGEOSuppFiles(GSE)` to list and download supplementary files. Look for filenames
containing patterns like `counts`, `raw`, `featurecounts`, `htseq`. These are often either one combined
matrix or one file per sample (GSM) that needs to be assembled into a matrix — if per-sample, match
filenames to GSM accessions carefully (the mapping is usually in the filename or requires cross-
referencing the GEO record, not guessed from download order).

If a plausible raw-counts file is found, verify it the same way as Step 2 (integer values, GEO sample
count matches) before accepting it.

If nothing usable is found after Steps 1–3, the dataset only has processed data available. State this
plainly rather than silently proceeding as if raw counts existed.

## Multi-accession projects

When the user wants to combine multiple GSE accessions, run Steps 1–3 independently for each one, then
before merging:
- Confirm all accessions are the same organism and (ideally) same platform type (RNA-seq vs
  microarray) — mixing is possible but changes what "gene overlap" and "comparability" mean, and the
  user should be told explicitly if platforms differ
- Report how many genes are shared across all accessions' gene ID spaces before intersecting — a large
  drop in gene count is a signal worth surfacing, not silently accepting
- Multiple accessions almost always means the next step in the pipeline should be
  `bulk-combat-correction`, not straight into `bulk-deg-analysis` — mention this to the user
