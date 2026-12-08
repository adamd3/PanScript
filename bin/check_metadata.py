#!/usr/bin/env python3

import argparse
import pandas as pd
import numpy as np
import os.path
import sys

def parse():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "sample_file",
        help = "tsv file containing sample metadata"
    )
    parser.add_argument("outf", help="File for output")
    parser.add_argument("--fragment_len", type=float, default=150,
                        help="fragment length mean for single-end samples without a value")
    parser.add_argument("--fragment_sd", type=float, default=20,
                        help="fragment length sd for single-end samples without a value")
    args = parser.parse_args()
    check_meta(**vars(args))

# pipeline defaults (nextflow.config); single-end runs that rely on them get a warning
DEFAULT_FRAGMENT_LEN, DEFAULT_FRAGMENT_SD = 150.0, 20.0


def fmt(x):
    return f"{x:g}"


def fill_fragment_lengths(sample_dat, fragment_len, fragment_sd):
    """Single-end samples: fragment length mean/sd from the optional metadata
    columns, else from --fragment_len/--fragment_sd. Writes the values used
    into the fragment_len/fragment_sd columns and returns a warning (or "")."""
    used_default = []
    for col, param in (("fragment_len", fragment_len), ("fragment_sd", fragment_sd)):
        given = (sample_dat[col] if col in sample_dat.columns
                 else pd.Series(np.nan, index=sample_dat.index))
        given = given.astype(str).str.strip().replace({"": np.nan, "nan": np.nan})
        num = pd.to_numeric(given, errors="coerce")
        bad = given.notna() & ~(num > 0)
        if bad.any():
            sys.exit(f"ERROR: {col} must be a positive number; invalid values for: "
                     + ", ".join(f"{n} ({v})" for n, v in
                                 zip(sample_dat.loc[bad, "sample_name"], given[bad])))
        used_default.append(num.isna())
        sample_dat[col] = num.fillna(param).map(fmt)
    from_params = used_default[0] | used_default[1]
    if (from_params.any() and fragment_len == DEFAULT_FRAGMENT_LEN
            and fragment_sd == DEFAULT_FRAGMENT_SD):
        n = int(from_params.sum())
        return (f"{n} single-end sample(s) are quantified with the default fragment "
                f"length (mean {fmt(DEFAULT_FRAGMENT_LEN)}, sd {fmt(DEFAULT_FRAGMENT_SD)}). It "
                "can't be estimated from single-end reads, and it affects kallisto's effective "
                "lengths, so length-scaled counts and nTPM (short genes most). Set it from the "
                "library preparation with --fragment_len/--fragment_sd, or per sample with "
                "fragment_len/fragment_sd columns in the metadata. The values used are in "
                "pipeline_info/metadata_final_*.tsv.")
    return ""


def check_meta(sample_file, outf, fragment_len=150, fragment_sd=20):
    sample_dat = pd.read_csv(sample_file, sep = "\t")
    # remove empty rows
    sample_dat.replace("", float("NaN"), inplace=True)
    sample_dat.dropna(subset = ["dna_sample_id"], inplace=True)
    # single-end and paired-end samples can't be mixed in one run: kallisto is
    # run in one mode for every sample (PROGRESS.md R5/Q4)
    has_fq2 = sample_dat["fastq2"].astype(str).str.strip().ne("") & sample_dat["fastq2"].notna()
    if has_fq2.any() and not has_fq2.all():
        single = sample_dat.loc[~has_fq2, "sample_name"].astype(str).tolist()
        paired = sample_dat.loc[has_fq2, "sample_name"].astype(str).tolist()
        sys.exit(
            "ERROR: the metadata mixes single-end samples (no fastq2: "
            + ", ".join(single) + ") and paired-end samples (fastq2 given: "
            + ", ".join(paired) + "). All samples in a run must be either single-end or "
            "paired-end. Run them as separate pipeline runs.")
    # sample names label every output (kallisto directories, matrix columns)
    dup = sample_dat["sample_name"][sample_dat["sample_name"].duplicated()].astype(str).unique()
    if len(dup):
        sys.exit("ERROR: sample_name must be unique; repeated: " + ", ".join(dup))
    # samples from the same isolate (dna_sample_id) share one kallisto index,
    # so they must use the same FASTA
    n_fasta = sample_dat.groupby("dna_sample_id")["fasta"].nunique()
    if (n_fasta > 1).any():
        bad = n_fasta[n_fasta > 1].index.astype(str).tolist()
        sys.exit("ERROR: each dna_sample_id must have a single fasta, but these have "
                 "more than one: " + ", ".join(bad) + ". Samples from the same isolate "
                 "must point to the same FASTA file.")
    sample_dat['paired'] = "1" if has_fq2.all() else "0"
    if has_fq2.all():
        # paired-end: kallisto estimates the fragment length from the read pairs
        given = [c for c in ("fragment_len", "fragment_sd") if c in sample_dat.columns
                 and sample_dat[c].astype(str).str.strip().replace("nan", "").ne("").any()]
        if given:
            print("/".join(given) + " in the metadata is ignored for paired-end "
                  "samples: kallisto estimates the fragment length from the read pairs.")
    else:
        msg = fill_fragment_lengths(sample_dat, fragment_len, fragment_sd)
        if msg:
            print(msg)
    sample_dat.to_csv(outf, index=False, sep='\t')

if __name__ == "__main__":
    parse()
