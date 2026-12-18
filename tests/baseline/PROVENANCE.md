# Baseline provenance

The reference outputs that later changes are checked against (see `tests/README.md`).

**Current baseline: v4, after Panaroo status suffixes are stripped when matching locus IDs
(R12/Q12), on top of v3 (Phase 2: fastp, Python UMAP, pinned container, `--strandedness auto`).**

| Item | Value |
|------|-------|
| Date | 2026-11-19 |
| Pipeline code | `fix/panaroo-suffixes` (branched from `dev` @ `1472222`) |
| Command | `nextflow run . -profile test,docker --outdir <results> -w <work>` (no overrides) |
| Nextflow | 23.10.1 (Java 11, macOS arm64; container under amd64 emulation) |
| Container | `adamd3/panscript:2.0.0-dev` = `sha256:b97d5bec60caf57a5a68ca6a16151dbc76d3d511a8847abd4c6d588d8f2e3fb3` (identical image first published as `adamd3/strainseq:2.0.0-dev` before the rename to PanScript) (amd64; built from this repo's `environment.yml` + `Dockerfile`) |
| Tools in container | kallisto 0.51.1 · fastp 1.4.0 · Python 3.11.13 · pandas 2.3.1 · numpy 2.3.2 · umap-learn 0.6.0 · matplotlib 3.10.9 · R 4.4.3 · DESeq2 1.46.0 · optparse 1.7.5 · matrixStats 1.5.0 · tidyverse 2.0.0 |
| Inputs | `configs/test.config`, which downloads `test_data/` from GitHub `main` (3 *P. aeruginosa* isolates, single-end, about 100k reads each) |
| Parameters | defaults: `strandedness=auto` (inferred forward for all 3 samples), `fragment_len=150`, `fragment_sd=20`, `group=majority_ST`, `seed=42`, fastp defaults |

## Contents
- `gene_counts/`: `raw_counts.tsv`, `norm_counts.tsv`, `ntpm.tsv` (all linear; NA = absent)
- `kallisto_quant/`: merged `est_counts` and `eff_length` matrices, plus each sample's
  `abundance.tsv` and `run_info.json`
- `fastp/`: fastp JSON reports
- `pipeline_info/`: processed metadata, `missing_loci.tsv`, `fasta_loci_summary.tsv`,
  `strandedness_check.tsv`
- `umap_samples/`: `umap_coordinates.tsv` (deterministic with the fixed seed, so it's compared)
  and the plot

## Later updates
- 2026-12-08 (D7): `pipeline_info/strandedness_check.tsv` re-captured: new `used_source` column, rows sorted by sample. No matrix changed.
- 2026-12-08 (D6): `pipeline_info/metadata_final_meta_merged.tsv` re-captured: it now records the
  `fragment_len`/`fragment_sd` used for each single-end sample (150/20, the defaults). No matrix
  changed.
- 2026-12-15 (D8): kallisto now runs with `--single-overhang` for single-end reads (new default,
  `--single_overhang true`). Re-captured: `kallisto_quant/` (abundance and run_info for each
  sample, merged counts), `gene_counts/` (all three matrices) and
  `pipeline_info/strandedness_check.tsv`. Pseudo-alignment rose from 51.1/50.7/47.4% to
  59.6/59.1/55.5%. Summed counts by gene length, new/old: 100–150 bp ×36, 150–200 bp ×2.2,
  200–300 bp ×1.55, 0.5–1 kb ×1.18, > 1 kb ×1.09; 103 genes ≤ 100 bp went from 0 to some counts.
  Effective lengths (`kallisto_merged_lens`) and UMAP coordinates unchanged; strandedness still
  forward for all three samples. `--single_overhang false` reproduces the previous baseline.
- 2026-12-17 (v2.3.0): added `gene_counts/n_loci.tsv` and `reference_diagnostic/` (the test profile sets `--reference_isolate Pseudomonas_aeruginosa_PAO1_107_converted`: PAO1 lacks 9.7–18.4% of the samples' reads). Later the same day, also `gene_counts/size_factors.tsv` and `gene_counts/gene_info.tsv`. New files only: every existing file is unchanged.
- 2026-12-18 (v2.3.1): `gene_counts/ntpm.tsv` re-captured: nTPM now divides by the gene length, not kallisto's effective length; short genes (< 150 bp) −2.4 log2, genes ≥ 1 kb +1.0 log2 (median new/old). Added `kallisto_quant/kallisto_merged_gene_lengths_*.tsv`. Every other file unchanged (`raw_counts`, `norm_counts` byte-identical).

## Known properties of this baseline
- fastp keeps 99.0–99.4% of reads. Pseudo-alignment: 59.6% (ZG205864), 59.1% (ZG301975),
  55.5% (ZG302367) (51.1/50.7/47.4% before `--single-overhang`, 2026-12-15).
- **The size factors can't be trusted as a check on normalisation.** At about 100k reads per
  sample, most core genes have counts of 0–2. Normalisation maths is checked with synthetic data in
  `tests/unit/`.
- No Panaroo locus is missing from the isolate FASTAs (`pipeline_info/missing_loci.tsv` is empty).
  8236 gene groups have a value in at least one sample; 5713 are core (non-NA in all 3).

## History
Retrieve an old version with `git show <commit>:tests/baseline/<file>`.

- **v0** (commit `cf2084e`): code identical to `main` @ `87be5d8`, test profile with
  `strandedness=2`. Only 2.6–6.1% of reads pseudo-aligned, because the library is forward-stranded.
- **v1** (commit `7ff012e`): code identical to `main` @ `87be5d8`, with `strandedness = 1`. This is the
  pre-publication-changes reference (Trim Galore, log2 outputs, averaged split genes, RPKM).
- **v2** (commit `a067dd2`): after the Phase 1 normalisation changes, using the old
  `adamd3/strainseq:latest` image (`sha256:0e549c29…`) with Trim Galore 0.6.10.
- **v3** (commit `1472222`): after Phase 2. Compared with v2: fastp instead of Trim Galore (merged-count
  Spearman 0.999, nTPM 0.997; same genes and NA pattern), the UMAP is now Python with a fixed seed,
  and all other tool versions are unchanged. `--strandedness auto` gives the same result as v2's
  explicit `1`.
- **v4** (this version): Panaroo status suffixes (`_len`, `_pseudo`, `_stop`) are stripped when
  matching locus IDs (PROGRESS.md R12). Compared with v3: 41/42/47 more genes quantified per isolate
  (all previously listed in `missing_loci.tsv`; their sequences were in the FASTA under the plain
  ID), 53 new rows, 39 more core genes (5674 → 5713). No existing kallisto value changed; 6
  `raw_counts`/`norm_counts` values in 4 rows moved because a gene's median length gained an
  isolate; size factors unchanged; nTPM is v3 × 0.997163 everywhere (only the global constant
  changed). kallisto `abundance.tsv` files and UMAP coordinates are identical.
  **Also reproduced exactly (2026-11-19) with the v2.0.0 release image `adamd3/panscript:2.0.0`**
  (`sha256:7a1fbe6c1d3dd916f37d60b515fb04c9253e785b0f38f5646e7e3443ff49422b` on Docker Hub; adds MultiQC 1.35 and numba/matplotlib cache settings;
  every other tool version unchanged) on Nextflow 24.10.0, and on 26.10.6 with the 2.0.0-dev image.
