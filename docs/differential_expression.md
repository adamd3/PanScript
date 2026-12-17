# Differential expression with PanScript output

PanScript stops at normalised expression matrices. This page shows how to take its output into
[DESeq2](https://bioconductor.org/packages/DESeq2/) for differential expression (DE), and what
to watch for with genes that some isolates lack.

## What to use

| File | Role in DE |
|---|---|
| `gene_counts/raw_counts.tsv` | Counts, length-scaled between isolates (not normalised). The input for DESeq2. |
| `gene_counts/size_factors.tsv` | PanScript's core-genome size factors, one per sample. Give these to DESeq2 rather than letting it estimate its own. |
| `gene_counts/gene_info.tsv` | Gene names, annotations, and whether each gene is core. |
| `pipeline_info/metadata_final_*.tsv` | Your metadata, with one row per sample (`sample_name`). |

**Why use PanScript's size factors?** DESeq2 can only estimate size factors from genes with no
missing values. If you subset samples, or drop genes, it re-estimates them from whatever is left.
PanScript's size factors come from the core genome across *all* samples (see
[normalisation.md](normalisation.md)). Setting them explicitly keeps the library-size
normalisation the same in every comparison you make.

## Rules for genes absent from some isolates

- **Never replace `NA` with 0.** `NA` means the gene isn't in that isolate's genome. A 0 would
  claim the gene is present but silent, and DESeq2 would report spurious "down-regulation" in
  isolates that simply don't carry it.
- DESeq2 doesn't accept `NA`. So test each gene only in samples whose isolates carry it. The
  simplest way is to keep the genes present in **every sample of the comparison** (see the example
  below), which includes all core genes.
- Comparing carriers with non-carriers is a question about **gene content**, not expression.
  Answer it from the Panaroo presence/absence table, not with DE.

## Example: conditions within isolates

The most common design is the same isolates grown under two conditions, with replicates. In
this example the metadata have a `condition` column.

```r
library(DESeq2)

raw  <- read.delim("results/gene_counts/raw_counts.tsv", row.names = 1, check.names = FALSE)
sf   <- read.delim("results/gene_counts/size_factors.tsv", check.names = FALSE)
meta <- read.delim(Sys.glob("results/pipeline_info/metadata_final_*.tsv"), check.names = FALSE)
meta <- meta[match(colnames(raw), meta$sample_name), ]

# samples in the comparison, then genes present in all of them
use  <- meta$condition %in% c("control", "treated")
cnt  <- as.matrix(raw[, use])
cnt  <- cnt[complete.cases(cnt), ]
cols <- meta[use, ]
cols$condition     <- factor(cols$condition, levels = c("control", "treated"))
cols$dna_sample_id <- factor(cols$dna_sample_id)

dds <- DESeqDataSetFromMatrix(round(cnt), colData = cols,
                              design = ~ dna_sample_id + condition)
sizeFactors(dds) <- sf$size_factor[match(colnames(dds), sf$sample)]
dds <- DESeq(dds)          # keeps the size factors set above
res <- results(dds, contrast = c("condition", "treated", "control"))
```

- `round()`: length scaling makes `raw_counts` non-integer, and DESeq2 needs integers. The
  rounding error is small next to the counting noise.
- `~ dna_sample_id + condition` compares the conditions within each isolate. Drop
  `dna_sample_id` if each isolate has only one sample per condition and you want to compare
  across isolates. Keep it whenever isolates appear in both conditions.
- To test an accessory gene, repeat the analysis on the samples whose isolates carry it.
  `n_isolates` and `core` in `gene_info.tsv` show which genes those are. Genes with the same
  carriage pattern can be tested together.

## Alternative: unscaled counts with normalisation factors

`raw_counts` are kallisto's counts × (median length / the isolate's effective length). Instead of
rounding scaled counts, you can give DESeq2 the unscaled counts and put the length adjustment in
per-gene, per-sample normalisation factors, as tximport does:

```r
counts <- read.delim(Sys.glob("results/kallisto_quant/kallisto_merged_counts_*.tsv"),
                     row.names = 1, check.names = FALSE)
lens   <- read.delim(Sys.glob("results/kallisto_quant/kallisto_merged_lens_*.tsv"),
                     row.names = 1, check.names = FALSE)
info   <- read.delim("results/gene_counts/gene_info.tsv", row.names = 1, check.names = FALSE)
# ... choose samples (use) and complete genes as above, on counts ...
genes <- rownames(cnt)
nf <- as.matrix(lens[genes, colnames(cnt)]) / info[genes, "median_eff_length"]
nf <- sweep(nf, 2, sf$size_factor[match(colnames(cnt), sf$sample)], "*")
dds <- DESeqDataSetFromMatrix(round(cnt), colData = cols, design = ~ dna_sample_id + condition)
normalizationFactors(dds) <- nf
dds <- DESeq(dds)
```

Both give near-identical results. The second keeps the original counts for DESeq2's dispersion
estimates, which matters most for genes whose length differs strongly between isolates.

## Comparisons between groups of isolates

For comparisons such as lineage A against lineage B, the isolates are the replicates. But
isolates share ancestry, so they aren't independent, and a DE test will overstate significance
for differences that follow the phylogeny. For population-level questions, consider a model that
accounts for relatedness, for example a linear mixed model with a kinship matrix
([pyseer](https://pyseer.readthedocs.io/) with `--lmm`), using log-transformed `norm_counts` as
the phenotype.
