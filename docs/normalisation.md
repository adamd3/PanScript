# How expression values are normalised

This document explains how the pipeline turns kallisto output into the expression matrices it
reports, and why. It's the reference for the README's Output section and for the manuscript
Methods. **Keep it in sync with `bin/merge_kallisto_*.py` and `bin/DESeq2_normalise_counts.R`**;
`tests/unit/test_normalisation.py` checks the code against these formulas.

> **Status (2026-11-18):** describes the pipeline as of `feat/normalisation` (PROGRESS.md P2–P6).

## The problem

Each isolate is quantified against its **own** gene set, and genes are then matched across isolates
through Panaroo orthologous groups. That causes three complications that single-reference RNA-Seq
doesn't have:

1. **Ortholog length varies.** The same gene group can differ in length between isolates, so raw
   counts for a group aren't comparable across isolates even at equal expression.
2. **Gene content varies.** Accessory genes are absent (NA) in some isolates. Any library-size
   measure that sums over "all genes" is therefore summing over a *different set of genes* in each
   sample.
3. **Genes can be split.** In some isolates a gene group is represented by 2+ loci
   (`;`-separated in the Panaroo table). In others it's a single locus.

## Notation

For gene group *g* in sample *s* (from isolate *i(s)*):

- *c<sub>gs</sub>*: kallisto `est_counts` for that isolate's locus or loci in group *g*
- *L<sub>gs</sub>*: kallisto `eff_length` for that locus or loci
- *M<sub>g</sub>* = median length of group *g* **over isolates** (ignoring NA): first each
  isolate's length *L<sub>gi</sub>* = median of *L<sub>gs</sub>* over that isolate's samples, then
  the median of *L<sub>gi</sub>* over isolates
- *sf<sub>s</sub>*: DESeq2 size factor for sample *s*

## Steps

### 1. Split genes (`bin/merge_kallisto_{counts,lens}.py`)
When a gene group maps to several loci in an isolate, their counts and effective lengths are both
**summed** over the loci that kallisto quantified. *L<sub>gs</sub>* is then the total length of the
gene in that isolate, and the rate *c/L* is the pooled rate over its loci. If none of the loci were
quantified (all missing from the isolate FASTA), the value is NA, not 0. The number of loci
behind each value is reported in `gene_counts/n_loci.tsv`. Because the rate is pooled, a gene with
two full-length copies gets the per-copy rate, so the matrices are already adjusted for copy number.

**Matching locus IDs.** In `gene_presence_absence.csv`, Panaroo appends status suffixes to some
locus IDs: `_len` (length differs from the rest of the group), `_pseudo` (invalid gene) and `_stop`
(premature stop codon, in older versions), sometimes more than one (for example `_len_stop`). These
aren't part of the sequence ID in the isolate FASTA. Each locus is therefore matched on its raw ID
first, then with those suffixes stripped one at a time; the first ID that kallisto (or the FASTA)
knows is used. This is done the same way in the merge scripts and in `CHECK_FASTA_LOCI`.

Loci that Panaroo lists but that are missing from the isolate's FASTA (under any of those IDs)
can't be quantified. They're reported in `pipeline_info/missing_loci.tsv` (`CHECK_FASTA_LOCI`), with
a `split_partial` flag when only some loci of a split gene are missing, because that gene is then
undercounted.

(Before 2026-11-19, IDs were matched literally. In the test data that left 41–47 loci per isolate
unmatched, all of them Panaroo "refound" genes listed as `*_stop` or `*_len` whose sequences were in
the FASTA under the plain ID. Those genes were NA, 39 of them core genes.)

(Before 2026-11-18 both were averaged. That gave the same rate, but it made *M<sub>g</sub>* the
length of a fragment: in the test data, the median length of affected genes was typically half the
true length.)

### 2. Ortholog length scaling → `raw_counts.tsv`
*r<sub>gs</sub>* = *c<sub>gs</sub>* / *L<sub>gs</sub>* × *M<sub>g</sub>*

This is the number of reads the gene would have received if it had the group's median length in
every isolate. It removes length differences **between isolates for the same gene**. It is **not**
normalised for library size, and **not** comparable between different genes.

*M<sub>g</sub>* is a median over isolates, not samples, so an isolate with several RNA-seq samples
(replicates, conditions) counts once, like every other isolate. Effective lengths of one isolate's
samples differ slightly (kallisto adjusts them for each sample's fragment length distribution),
hence the median within each isolate first. (Before 2026-11-20 the median was over samples. That
gives the same result when every isolate has the same number of samples, as in the test data.)

### 3. Size factors from the core genome
DESeq2 median-of-ratios size factors *sf<sub>s</sub>* are estimated from the matrix of rounded
*r<sub>gs</sub>*, restricted to genes with **no NA in any sample** (the core genome). The size
factors are then applied to every non-NA value in that sample, accessory genes included.

Two consequences of "no NA in any sample":
- A core gene is also left out if it's NA in just one sample because its locus is missing from
  that isolate's FASTA (listed in `pipeline_info/missing_loci.tsv`).
- As in any median-of-ratios estimate, DESeq2 also ignores genes with a zero count in any
  sample (their geometric mean is 0). So the size factors come from core genes expressed in
  every sample.

The size factors, the number of core genes and the number actually used are written to
`gene_counts/size_factors.tsv` (since v2.3.0). The run warns if fewer than 500 core genes are used.

The reasoning: median-of-ratios needs the same genes in every sample. The core genome usually has
thousands of genes, which is plenty for a robust estimate. And median-of-ratios isn't thrown off
by a few highly expressed or strongly changing genes.

Note: very shallow libraries (for example the ~100k-read test dataset) give degenerate size
factors. Most core genes then have counts of 0–2, and the median ratio sits on exact ties.

### 4. Library-size normalisation → `norm_counts.tsv`
*n<sub>gs</sub>* = *r<sub>gs</sub>* / *sf<sub>s</sub>*

These values are corrected for ortholog length variation and library size, so they're comparable
**across samples for the same gene**. They're still not comparable between genes, because longer
genes get more reads. This is the recommended matrix for between-sample analyses of a given gene
(clustering, ordination, plotting one gene across isolates).

### 5. Between-gene comparable expression → `ntpm.tsv` (nTPM)
*x<sub>gs</sub>* = *c<sub>gs</sub>* / *L<sub>gs</sub>* / *sf<sub>s</sub>* (the same as
*n<sub>gs</sub>* / *M<sub>g</sub>*, because the median length cancels)

nTPM<sub>gs</sub> = *K* · *x<sub>gs</sub>*, with *K* = 10<sup>6</sup> / mean<sub>s</sub>( Σ<sub>g</sub> *x<sub>gs</sub>* )

Here the sum is over the genes present (non-NA) in each sample. *K* is one constant for the whole
dataset. It only puts values on a familiar TPM-like scale: per-sample totals average 10<sup>6</sup>.

**Why not ordinary TPM?** TPM divides each sample by its *own* total, Σ<sub>g</sub>
*c<sub>gs</sub>*/*L<sub>gs</sub>*, which is summed over that isolate's genes. Isolates have
different accessory genes, so that total depends on gene content. An isolate carrying many (or
highly expressed) accessory genes would get smaller TPMs for *every* core gene, even with
identical core expression. Using the core-genome size factors avoids this.
(`tests/unit`, `AccessoryGeneRobustnessTest`: adding one highly expressed accessory gene to one
isolate shifts its core-gene TPMs by more than 20%, but leaves every between-sample nTPM
comparison unchanged.)

**What nTPM can be compared across:**
- *Between genes within a sample*: yes. Within a sample, the value is proportional to reads per
  unit of the isolate's own transcript length, exactly as TPM is.
- *Across samples*: yes. Library size is handled by the core-genome size factors, so it doesn't
  depend on gene content.
- *Difference from strict TPM*: per-sample totals are **approximately**, not exactly,
  10<sup>6</sup>. In the test data, totals were 0.94–1.06 × 10<sup>6</sup>. Within each sample,
  nTPM ÷ kallisto's own TPM was constant (0.94–1.07) across all non-split genes.

**Caveats** (the same as for any TPM, plus one specific to pangenomes): reads that map to several
similar genes (paralogs); how accurately effective lengths are estimated (kallisto subtracts about
one fragment length per locus, so for split genes the summed effective length is slightly
shorter than the intact gene); sequence and position bias; and sequence divergence within an
ortholog group. **Single-end data, short genes:** PanScript runs kallisto with
`--single-overhang` (default since v2.2.0), so reads from genes shorter than the fragment length
are counted, but kallisto's effective length for these genes is still about length − fragment
length. nTPM therefore overstates genes shorter than about two fragment lengths: about 7-fold for
genes under 150 bp in a simulation of the showcase single-end data (without the option they were
understated 4–20-fold). Real paired-end data (*M. tuberculosis*, BWA against each isolate's own
assembly) show that fragments are laid down regardless of gene boundaries, so this is a real
effect rather than a simulation artefact. A corrected length for single-end nTPM is being
calibrated. Counts, and so `raw_counts` and `norm_counts`, are correct (see
[usage.md](usage.md#short-genes-single-end-data)).

**Name:** "nTPM", file `ntpm.tsv`. The "n" stands for *normalised*: library size comes from
core-genome size factors rather than each sample's own total. The name follows the Human
Protein Atlas's use of "nTPM" for TPM normalised across samples, although their method (TMM on
TPM) differs from ours, so state our size-factor method wherever the term is used.

### 6. Output scale
All output matrices are **linear** (not log-transformed). Users should apply their own transform
(such as log2(*x*+1) or DESeq2's VST) for analysis. (Before 2026-11-18, `norm_counts.tsv` and
the old `rpkm_counts.tsv` were silently log2(*x*+1).)

**UMAP:** `bin/umap_samples.py` applies log2(*x*+1) to `norm_counts` itself, then drops NA rows (so only
core genes are used). Its input is therefore identical to before the switch to linear outputs. Since
2026-11 the UMAP uses umap-learn (Python, standard algorithm via `compatibility_layout=True`) with a
fixed `--seed`, so it's reproducible. The earlier R `umap` version used a random seed on every run.

## Output summary

| File | Ortholog length | Library size | Between-gene comparable | Scale |
|------|-----------------|--------------|-------------------------|-------|
| `raw_counts.tsv` | ✓ (scaled to median length) | ✗ | ✗ | counts (non-integer), linear |
| `norm_counts.tsv` | ✓ | ✓ (core-genome DESeq2) | ✗ | counts, linear |
| `ntpm.tsv` | ✓ (own effective length) | ✓ (core-genome DESeq2) | ✓ | TPM-like, linear |

Absent genes are NA in all matrices.
