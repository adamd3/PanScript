# PanScript: output

Everything is written to `--outdir` (default `./results`). By default files are copies
(`--publish_dir_mode copy`), so Nextflow's `work/` directory can be deleted after the run.

- [gene_counts/](#gene_counts): the expression matrices, and loci per gene
- [reference_diagnostic/](#reference_diagnostic): optional, what a single reference genome would miss
- [multiqc/](#multiqc): one QC report for the whole run
- [kallisto_quant/](#kallisto_quant): per-sample quantification and merged matrices
- [fastp/](#fastp): read trimming and QC
- [umap_samples/](#umap_samples): sample UMAP
- [pipeline_info/](#pipeline_info): input checks, metadata and software versions

## gene_counts

Three gene × sample matrices, one row per Panaroo gene group and one column per sample
(`sample_name`). All values are on a **linear scale** (not log-transformed). A gene that is absent
from an isolate's genome is `NA`, not 0.

| File | What it is | Compare |
|---|---|---|
| `raw_counts.tsv` | Read counts adjusted **only** for ortholog length differences between isolates (scaled to the gene group's median length). Not normalised for library size. | Nothing directly; it's the input for your own normalisation or DE analysis |
| `norm_counts.tsv` | `raw_counts` divided by DESeq2 size factors estimated on the core genome. | The same gene across samples |
| `ntpm.tsv` | Normalised transcripts per million (nTPM): counts per unit of each isolate's own gene length, divided by the core-genome size factors, scaled so per-sample totals average 10<sup>6</sup>. | Between genes and across samples |

nTPM differs from standard TPM in one way: library size comes from the core-genome size factors,
not from each sample's own total, so differences in accessory gene content between isolates don't
distort it. Per-sample totals are approximately rather than exactly 10<sup>6</sup>. Unlike kallisto's
TPM, nTPM divides by the gene length, not kallisto's effective length, which overstates short
genes in bacterial RNA-seq (since v2.3.1; see [normalisation.md](normalisation.md)).

See [normalisation.md](normalisation.md) for the formulas and the reasoning.

Also in `gene_counts/` (since v2.3.0):

| File | What it is |
|---|---|
| `gene_info.tsv` | One row per gene group: Panaroo gene name and annotation, number of isolates and samples carrying it, `core` (present in every sample, so used for the size factors) and `median_eff_length` (the length `raw_counts` are scaled to). |
| `size_factors.tsv` | Each sample's core-genome size factor, the number of core genes, and how many of them the size factors actually rest on (`n_core_genes_used`: core genes with reads in every sample). The run warns if that is below 500. Use these size factors for differential expression ([differential_expression.md](differential_expression.md)). |

`n_loci.tsv` has the same rows and columns as the matrices and gives the
**number of loci** whose counts make up each value: usually 1, 2 or more where Panaroo lists
several loci for a gene group in that isolate (a split gene, or extra copies), and `NA` where the
value is `NA`. Use it to tell copy-number differences from expression differences. The merged
values for a gene with several loci are a rate **per copy**: counts and effective lengths are both
summed over the loci, so `raw_counts`, `norm_counts` and nTPM already divide out the extra copies.
Don't adjust them for copy number a second time.

## reference_diagnostic

Only with `--reference_isolate <isolate>`, an isolate column of the Panaroo gene presence/absence
file (for example a standard reference genome added to the Panaroo run). It answers "how much would
a single-reference analysis miss in my collection?":

| File | What it is |
|---|---|
| `reference_diagnostic_samples.tsv` | One row per sample: gene groups present, how many of them the reference lacks (and how many of those have ≥ 10 reads), reads assigned, and the number and fraction of reads in groups the reference lacks (`frac_reads_in_absent_groups`). |
| `reference_diagnostic_groups.tsv` | One row per gene group that the reference lacks and at least one sample has, with the samples and isolates carrying it, its total reads, its median share of a sample's reads and its Panaroo annotation, most reads first. |

A one-line summary is also printed in the run log. Reads are kallisto counts merged per gene group,
before length scaling or normalisation. Only **missing** genes are counted. Reads from genes the
reference has but in a diverged form are also lost against a reference, so the fraction is a lower
bound. A collection where it's small (a few %) is clonal enough that a single reference may do; one
where it's large gains most from isolate-specific quantification.

## multiqc

`multiqc_report.html`: one report across all samples, made with [MultiQC](https://multiqc.info/):

- **General statistics**: one row per sample with reads kept by fastp, duplication, GC content
  and the kallisto pseudo-alignment rate.
- **fastp**: read quality, adapter content and filtering, before and after trimming.
- **kallisto**: reads processed and pseudo-aligned per sample. A low rate can mean the wrong
  strandedness, contamination or the wrong FASTA.
- **Strandedness check** and **Panaroo loci missing from FASTA**: the input-check tables from
  `pipeline_info/` (below).

`multiqc_report_data/` has the same numbers as text files. Skip the report with `--skip_multiqc`.

## kallisto_quant

- `kallisto_<sample>/`: kallisto's output for each sample (`abundance.tsv` with `est_counts`,
  `eff_length` and `tpm` per locus of that isolate, and `run_info.json`).
- `<sample>.kallisto.log`: kallisto's log for each sample (reads processed and pseudo-aligned).
- `kallisto_merged_counts_*.tsv`, `kallisto_merged_lens_*.tsv` and
  `kallisto_merged_gene_lengths_*.tsv` (since v2.3.1): estimated counts, effective lengths and gene
  lengths mapped from loci to Panaroo gene groups (gene group × sample). When a gene is split into
  several loci in an isolate, its counts and lengths are summed. These are the inputs to the
  normalisation; most users want `gene_counts/` instead.

## fastp

`<sample>.fastp.html`, `.json` and `.log`: [fastp](https://github.com/OpenGene/fastp)'s report
for each sample. With `--save_trimmed`, the trimmed reads are saved in `fastp/trimmed/`. Not
produced with `--skip_trimming`.

## umap_samples

- `umap_<group>.png`: UMAP of the samples, coloured by the `--group` metadata column.
- `umap_coordinates.tsv`: the coordinates behind the plot.

The UMAP is computed on log2(`norm_counts` + 1) of the core genes (present in every sample), with
`n_neighbors` = 15 (or 3 with fewer than 15 samples, and always fewer than the number of samples),
and a fixed `--seed`, so it's reproducible.

## pipeline_info

| File | What it is |
|---|---|
| `metadata_final_*.tsv` | The metadata as used by the run (with a `paired` column added, and for single-end runs the `fragment_len`/`fragment_sd` used for each sample). |
| `missing_loci.tsv` | One row per locus that Panaroo lists for an isolate but that isn't in its FASTA (empty if none). Those loci can't be quantified. Flags: `refound_stop` / `refound_len` (Panaroo "refound" genes), `split_partial` (only some loci of a split gene are missing, so it's undercounted), `split_all_missing`. |
| `fasta_loci_summary.tsv` | Per sample: loci listed, loci missing and gene groups affected. |
| `strandedness_check.tsv` | Per sample: reads tested, the share pseudo-aligning in each orientation, the inferred strandedness, the strandedness specified, whether they agree, the strandedness used for quantification and where it came from (`used_source`: inferred, the consensus of the other samples, or specified). |
| `software_versions.yml` | Versions of the pipeline, Nextflow, the container image and every tool used. Useful for a methods section. |
