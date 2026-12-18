#!/usr/bin/env python3
"""How much expression would a single reference genome miss?

Given one nominated reference isolate (a column of the Panaroo
gene_presence_absence table), report for each RNA-seq sample how many of its
gene groups the reference lacks and what fraction of its assigned reads fall in
them. Those reads have no counterpart in the reference, so a reference-based
quantification would lose (or misassign) them.

This measures missing genes only. Genes the reference has but in a diverged
form also lose reads against a reference, so the numbers here are a lower bound
on what a single-reference approach misses.

Reads are kallisto est_counts merged per gene group (before any length scaling
or normalisation), so fractions are fractions of each sample's reads assigned
to gene groups.

Outputs:
  <prefix>_samples.tsv  one row per sample
  <prefix>_groups.tsv   one row per gene group the reference lacks that is
                        present in at least one sample, most reads first
A one-line summary is printed to stdout (shown in the Nextflow log).
"""

import argparse
import sys

import pandas as pd

# a gene group counts as expressed in a sample at this many reads or more
MIN_READS = 10
# Panaroo annotation columns copied to the groups table when present
ANNOTATION_COLUMNS = ["Non-unique Gene name", "Non.unique.Gene.name", "Annotation"]


def reference_groups(gpa_file, reference):
    """Return (set of all groups, set of groups present in the reference, annotations)."""
    header = pd.read_csv(gpa_file, nrows=0).columns
    if reference not in header:
        sys.exit(f"ERROR: --reference_isolate '{reference}' is not an isolate column of "
                 "the gene presence/absence file. "
                 "Use the isolate's name as it appears in the Panaroo output; add the "
                 "reference genome to the Panaroo run if it isn't there.")
    annot = [c for c in ANNOTATION_COLUMNS if c in header]
    gpa = pd.read_csv(gpa_file, usecols=["Gene", reference] + annot, dtype=str,
                      low_memory=False).set_index("Gene")
    ref = gpa[reference].fillna("").str.strip()
    present = set(ref.index[ref != ""])
    return set(gpa.index), present, gpa[annot]


def diagnose(counts, sample_isolate, present_in_ref, annotations):
    absent = [g for g in counts.index if g not in present_in_ref]
    counts_abs = counts.loc[absent]
    total = counts.sum(axis=0, min_count=1)
    in_absent = counts_abs.sum(axis=0)

    samples = pd.DataFrame({
        "sample": counts.columns,
        "dna_sample_id": [sample_isolate.get(s, "") for s in counts.columns],
        "groups_present": counts.notna().sum(axis=0).values,
        "groups_absent_from_reference": counts_abs.notna().sum(axis=0).values,
        f"groups_absent_expressed_ge{MIN_READS}_reads":
            (counts_abs >= MIN_READS).sum(axis=0).values,
        "reads_assigned": total.round(2).values,
        "reads_in_absent_groups": in_absent.round(2).values,
    })
    samples["frac_reads_in_absent_groups"] = (
        samples["reads_in_absent_groups"] / samples["reads_assigned"]).round(5)

    frac = counts_abs.div(total, axis=1)
    groups = pd.DataFrame({
        "n_samples_present": counts_abs.notna().sum(axis=1),
        "n_isolates_present": counts_abs.notna().T.groupby(
            counts_abs.columns.map(lambda s: sample_isolate.get(s, s))).any().sum(axis=0),
        f"n_samples_expressed_ge{MIN_READS}_reads": (counts_abs >= MIN_READS).sum(axis=1),
        "total_reads": counts_abs.sum(axis=1).round(2),
        "median_frac_of_sample_reads": frac.median(axis=1, skipna=True).round(6),
    })
    groups = groups[groups["n_samples_present"] > 0]
    groups = groups.join(annotations, how="left")
    groups = groups.sort_values("total_reads", ascending=False)
    groups.index.name = "feature_id"
    return samples, groups


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gene_presence_absence", required=True)
    p.add_argument("--merged_counts", required=True,
                   help="kallisto_merged_counts_*.tsv (gene groups x samples)")
    p.add_argument("--metadata", required=True, help="metadata with sample_name, dna_sample_id")
    p.add_argument("--reference", required=True)
    p.add_argument("--out_prefix", default="reference_diagnostic")
    a = p.parse_args(argv)

    all_groups, present, annotations = reference_groups(a.gene_presence_absence, a.reference)
    counts = pd.read_csv(a.merged_counts, sep="\t", index_col=0)
    meta = pd.read_csv(a.metadata, sep="\t", dtype=str)
    sample_isolate = dict(zip(meta["sample_name"], meta["dna_sample_id"]))

    samples, groups = diagnose(counts, sample_isolate, present, annotations)
    samples.to_csv(f"{a.out_prefix}_samples.tsv", sep="\t", index=False, na_rep="NA")
    groups.to_csv(f"{a.out_prefix}_groups.tsv", sep="\t", na_rep="NA")

    f = samples["frac_reads_in_absent_groups"].dropna() * 100
    print(f"Reference diagnostic: {a.reference} lacks {len(all_groups) - len(present)} of "
          f"{len(all_groups)} gene groups; {len(groups)} of them are present in the samples. "
          f"A median {f.median():.1f}% of each sample's reads (range {f.min():.1f}-{f.max():.1f}%) "
          f"fall in them (missing genes only, so a lower bound). "
          "See reference_diagnostic/.")


if __name__ == "__main__":
    main()
