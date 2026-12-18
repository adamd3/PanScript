# Changelog

All notable changes to PanScript. Versions follow [semantic versioning](https://semver.org/).

## v2.3.1 (2026-12-18)

DOI: [10.5281/zenodo.25370058](https://doi.org/10.5281/zenodo.25370058)

Same container image (`adamd3/panscript:2.0.0`). Changes `ntpm.tsv` only.

### Changes to outputs

- **nTPM now divides by the gene length, not kallisto's effective length.** Affects `ntpm.tsv`
  only: `raw_counts.tsv`, `norm_counts.tsv` and every other matrix are unchanged.
  - Why: bacterial RNA-seq fragments tile the genome across gene boundaries (measured in the
    paired-end *M. tuberculosis* showcase data), so counts are proportional to gene length.
    kallisto's effective length (about length − fragment length) assumes fragments sit inside
    transcripts.
  - Size of the effect: in a simulation with known truth, the old nTPM overstated genes under
    150 bp about 7-fold (single-end) and 5-fold (paired-end), and understated genes over 1 kb
    1.3–1.6-fold. The gene-length divisor was within 0.2 log2 of the truth in every length bin.
  - Existing runs can be corrected without re-running kallisto. Run
    `bin/merge_kallisto_lens.py --field length` to make the new merged gene-length table, then
    `bin/DESeq2_normalise_counts.R ... -L <that table>`.
- New file `kallisto_quant/kallisto_merged_gene_lengths_*.tsv`: gene lengths per gene group and
  sample, the nTPM divisor.

## v2.3.0 (2026-12-18)

DOI: [10.5281/zenodo.25365791](https://doi.org/10.5281/zenodo.25365791)

Same container image as v2.2.0 (`adamd3/panscript:2.0.0`): no tool versions changed.

New optional features. **Existing outputs are unchanged** at the default settings (same matrices
as v2.2.0). For an existing v2.2.0 run, the new files can also be made without re-running
kallisto, by running these on the run's outputs: `bin/merge_kallisto_counts.py ... --n_loci_outf n_loci.tsv`,
`bin/DESeq2_normalise_counts.R ... -g <gene_presence_absence.csv>` (`gene_info.tsv`,
`size_factors.tsv`) and `bin/reference_diagnostic.py`.

- `gene_counts/n_loci.tsv`: number of loci behind each value of the matrices (split genes,
  extra copies), so copy number can be told apart from expression.
- `--reference_isolate`: reports, per sample, how many gene groups a nominated reference isolate
  lacks and what fraction of reads fall in them (`reference_diagnostic/`), i.e. how much a
  single-reference analysis would miss.
- `gene_counts/gene_info.tsv`: per gene group, the Panaroo gene name and annotation, number of
  isolates and samples carrying it, whether it is core (used for the size factors), and the
  median effective length that `raw_counts` are scaled to.
- `gene_counts/size_factors.tsv`: each sample's core-genome size factor, with the number of core
  genes and how many the estimate uses. The run warns if fewer than 500 are used.
- A warning listing samples whose pseudo-alignment rate is below `--min_pseudoaligned` (default
  30%).
- New guide, `docs/differential_expression.md`: DESeq2 with PanScript's size factors, and
  handling genes absent from some isolates.
- `--kmer_size` (default 31): k-mer length of the kallisto index; 21 recovers reads lost to
  sequencing errors with short reads (under about 60 bp).

## v2.2.0 (2026-12-15)

DOI: [10.5281/zenodo.25226735](https://doi.org/10.5281/zenodo.25226735)

Same container image as v2.1.0 (`adamd3/panscript:2.0.0`): no tool versions changed. Paired-end
results are identical to v2.1.0; single-end results change (below).

### Changes to outputs

- **Single-end data: short genes no longer undercounted.** kallisto now runs with
  `--single-overhang` for single-end samples (new parameter `--single_overhang`, default `true`).
  Previously kallisto discarded reads whose assumed fragment ran past the end of a gene, so genes
  shorter than the fragment length were undercounted about 30-fold, and every gene lost the reads
  near its end. In the single-end test data, counts rose about 36-fold for genes of 100–150 bp,
  2.2-fold at 150–200 bp, and 9% for genes over 1 kb. Effective lengths are unchanged, so nTPM now
  overstates genes shorter than about two fragment lengths (see `docs/usage.md`).
  `--single_overhang false` reproduces v2.1.0. Paired-end results are unchanged.

## v2.1.0 (2026-12-08)

DOI: [10.5281/zenodo.24972259](https://doi.org/10.5281/zenodo.24972259)

Developed with test runs on three showcase datasets (*M. tuberculosis*, 479 paired-end samples; *S. pyogenes*, 441
single-end; *P. aeruginosa*, 413 single-end). Same container image as v2.0.0
(`adamd3/panscript:2.0.0`): no tool versions changed.

### Changes to outputs

- **Median gene length over isolates, not samples:** when length-scaling counts, each isolate
  counts once, however many RNA-seq samples it has (each isolate's median over its samples
  first). Results are unchanged when every isolate has the same number of samples.
- **Sample names kept as given** in `raw_counts.tsv`, `norm_counts.tsv` and `ntpm.tsv`
  (previously R changed names such as `PA-01` to `PA.01` and `1234` to `X1234`).

### Other changes

- `--strandedness auto` no longer stops the run when a sample's strandedness can't be determined
  (for example 67% forward): it gets the strandedness shared by all the determined samples, with
  a warning. The run stops only if those disagree or none was determined.
  `strandedness_check.tsv` has a new `used_source` column and is sorted by sample.
- Single-end fragment length can be set per sample with optional `fragment_len`/`fragment_sd`
  metadata columns (blank cells use `--fragment_len`/`--fragment_sd`). The values used are
  recorded in `pipeline_info/metadata_final_*.tsv`, and the run warns when single-end samples
  use the defaults (150/20).
- One kallisto index per isolate, shared by its samples and the strandedness check (previously
  built twice per sample).
- The metadata check stops the run if a `sample_name` is repeated or a `dna_sample_id` has more
  than one `fasta`.
- Relative paths in the metadata are also looked up relative to the metadata file's directory
  when they don't exist relative to the launch directory.
- New `-profile test_pe`: simulated paired-end reads with known truth.
- CI also tests the Singularity, Apptainer and conda profiles, and the paired-end test.
- New pipeline diagram.

## v2.0.0 (2026-11-19)

The first release as **PanScript** (previously StrainQuant). Versions before 2026 count as 1.x.

### Changes to outputs

- **New normalised expression measure:** `ntpm.tsv` (normalised TPM) replaces `rpkm_counts.tsv`.
  It's computed with core-genome DESeq2 size factors, so differences in accessory gene content
  between isolates don't distort it (see `docs/normalisation.md`).
- **Linear output matrices:** `norm_counts.tsv` was previously log2(x+1)-transformed; all matrices
  are now on a linear scale. The UMAP log-transforms its input itself.
- **Split genes are summed:** when a gene is split into several loci in an isolate, counts and
  effective lengths are now summed (previously averaged), so the median gene length reflects the
  intact gene. The per-isolate expression rate is unchanged.
- **Panaroo status suffixes are handled:** locus IDs flagged by Panaroo (`_len`, `_pseudo`,
  `_stop`) are now matched to their sequences. Previously these genes were `NA`; on the test data
  this adds 41–47 genes per isolate.
- **All genes are output:** the `--perc` gene filter and the `gene_set_ST_*.tsv` files were
  removed; genes absent from an isolate are `NA`.
- **TMM normalisation removed** (`--norm_method`); DESeq2 size factors only.
- **fastp replaces Trim Galore and FastQC** for trimming and read QC (fastp default settings;
  extra options with `--fastp_args`).
- **UMAP rewritten in Python** (umap-learn) with a fixed `--seed`, so plots are reproducible.
  Coordinates are saved in `umap_coordinates.tsv`.

### New features

- **Strandedness check and `--strandedness auto` (the default):** each library's strandedness is
  inferred from a subsample of reads and used for quantification; a mismatch with an explicitly
  set `--strandedness` gives a warning. Results in `pipeline_info/strandedness_check.tsv`.
- **Missing-loci check:** loci that Panaroo lists but that are missing from an isolate's FASTA
  are reported (`pipeline_info/missing_loci.tsv`, `fasta_loci_summary.tsv`); the run stops if more
  than `--max_missing_loci` of an isolate's loci are missing.
- **MultiQC report** (`multiqc/multiqc_report.html`) across all samples; skip with
  `--skip_multiqc`.
- **Software versions** recorded in `pipeline_info/software_versions.yml`.
- **Parameter validation and `--help`** generated from `nextflow_schema.json`; misspelt
  parameters are reported.
- **`--publish_dir_mode`** (default `copy`): results no longer break if `work/` is deleted.
- **`scripts/prepare_inputs_from_panaroo.py`:** builds the per-isolate gene FASTAs (including
  Panaroo's refound genes) and a metadata template from a Panaroo output directory.
- **Apptainer profile.**

### Breaking changes

- **Nextflow 24.10.0 or later** is required.
- **Single-end and paired-end samples can't be mixed** in one run (the run stops with an error).
- **Site-specific profiles removed** (`cambridge`, `slurm`): put cluster settings in your own
  config and pass it with `-c` (see `docs/usage.md`).
- **`--max_cpus`, `--max_memory` and `--max_time` removed:** use `process.resourceLimits` in a
  config file.
- **`--cachedir` removed:** set `NXF_SINGULARITY_CACHEDIR` / `NXF_APPTAINER_CACHEDIR`.
- **`-profile test` no longer selects Docker:** use `-profile test,docker` (or another software
  profile).

### Reproducibility

- One container image, `adamd3/panscript:2.0.0`, built from `environment.yml` with every tool
  version pinned and always version-tagged (never `latest`).
- CI runs unit tests and the test profile on the minimum supported and latest Nextflow, and
  checks the outputs against a stored baseline.
