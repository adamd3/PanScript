#!/usr/bin/env python3
"""Check library strandedness against the --strandedness setting.

Subcommands (CHECK_STRANDEDNESS runs subsample + infer per sample;
RESOLVE_STRANDEDNESS runs resolve once on all samples):

  subsample  write the first N reads of one or two FASTQ files (gzip or plain)
  infer      compare kallisto pseudoalignment of the subsample run with
             --fr-stranded and with --rf-stranded, infer the library type and
             report whether it agrees with the --strandedness parameter. With
             --specified auto, the inferred value is used (column
             used_strandedness).
  resolve    combine the per-sample tables. With --strandedness auto, a sample
             whose strandedness is undetermined gets the value shared by all
             the samples that were determined (with a warning); the run stops
             only if those disagree or none was determined.

Inference (thresholds follow nf-core/rnaseq): with f = fr / (fr + rf),
  f >= 0.8         -> forward-stranded  (--strandedness 1)
  f <= 0.2         -> reverse-stranded  (--strandedness 2)
  0.4 <= f <= 0.6  -> unstranded        (--strandedness 0)
  otherwise        -> undetermined
"""

import argparse
import gzip
import json
import sys

LABELS = {0: "unstranded", 1: "forward", 2: "reverse"}


def open_any(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def subsample(args):
    for i, path in enumerate(args.reads, start=1):
        n = 0
        with open_any(path) as fin, gzip.open(f"{args.out}_{i}.fq.gz", "wt") as fout:
            for line_no, line in enumerate(fin):
                if line_no >= 4 * args.n:
                    break
                fout.write(line)
                n = line_no // 4 + 1
        print(f"{path}: wrote {n} reads", file=sys.stderr)


def classify(fr, rf, stranded=0.8, unstranded_band=(0.4, 0.6)):
    total = fr + rf
    if total == 0:
        return None, float("nan")
    f = fr / total
    if f >= stranded:
        return 1, f
    if rf / total >= stranded:   # not f <= 1 - stranded: 1 - 0.8 != 0.2 in floats
        return 2, f
    if unstranded_band[0] <= f <= unstranded_band[1]:
        return 0, f
    return None, f


def infer(args):
    fr = json.load(open(args.fr))
    rf = json.load(open(args.rf))
    inferred, f = classify(fr["n_pseudoaligned"], rf["n_pseudoaligned"])
    auto = args.specified == "auto"
    specified = "auto" if auto else int(args.specified)
    if auto:
        agrees = None
        used = inferred          # None if undetermined -> error below
    else:
        agrees = inferred == specified if inferred is not None else None
        used = specified
    row = {
        "sample": args.sample,
        "reads_tested": fr["n_processed"],
        "pseudoaligned_fr": fr["n_pseudoaligned"],
        "pseudoaligned_rf": rf["n_pseudoaligned"],
        "fraction_fr": round(f, 4),
        "inferred": LABELS.get(inferred, "undetermined"),
        "inferred_strandedness": "" if inferred is None else inferred,
        "specified_strandedness": specified,
        "agrees": "n/a (auto)" if auto else {True: "yes", False: "NO", None: "unknown"}[agrees],
        "used_strandedness": "" if used is None else used,
        "used_source": ("inferred" if used is not None else "") if auto else "specified",
    }
    with open(args.out, "w") as fh:
        fh.write("\t".join(row) + "\n")
        fh.write("\t".join(str(v) for v in row.values()) + "\n")

    pct = f"{f:.0%} of stranded pseudoalignments are forward"
    if auto:
        return                   # undetermined samples are handled by `resolve`
    if agrees is False:
        print(f"Sample {args.sample}: library looks {LABELS[inferred]}-stranded ({pct}), but "
              f"--strandedness {specified} ({LABELS[specified]}) was used. Consider "
              f"--strandedness {inferred}. See pipeline_info/strandedness_check.tsv")
    elif agrees is None:
        print(f"Sample {args.sample}: could not determine library strandedness ({pct}). "
              f"Check --strandedness {specified} ({LABELS[specified]}). "
              f"See pipeline_info/strandedness_check.tsv")


def resolve(args):
    """Combine per-sample tables; under auto, fill undetermined samples with
    the consensus of the determined ones."""
    rows, header = [], None
    for path in args.tables:
        with open(path) as fh:
            lines = fh.read().splitlines()
        header = header or lines[0].split("\t")
        rows += [dict(zip(header, l.split("\t"))) for l in lines[1:] if l.strip()]
    rows.sort(key=lambda r: r["sample"])
    undetermined = [r for r in rows if r["used_strandedness"] == ""]
    if undetermined:     # only possible with --strandedness auto
        clear = {r["inferred_strandedness"] for r in rows if r["used_strandedness"] != ""}
        n_clear = len(rows) - len(undetermined)
        names = ", ".join(f"{r['sample']} ({float(r['fraction_fr']):.0%} forward)"
                          if r["fraction_fr"] != "nan" else f"{r['sample']} (no pseudoalignments)"
                          for r in undetermined)
        rule = "forward needs >= 80% forward, reverse <= 20%, unstranded 40-60%"
        if len(clear) != 1:
            why = ("no sample's strandedness could be determined" if not clear else
                   "the samples that were determined disagree ("
                   + ", ".join(f"{sum(r['inferred_strandedness'] == c for r in rows)} "
                               f"{LABELS[int(c)]}" for c in sorted(clear)) + ")")
            sys.exit(f"ERROR: --strandedness auto could not determine library strandedness for "
                     f"{len(undetermined)} sample(s) [{rule}]: {names}. They can't be given the "
                     f"run's consensus, because {why}. Set --strandedness explicitly (0, 1 or "
                     f"2), or run samples with different library types separately. See "
                     f"pipeline_info/strandedness_check.tsv")
        value = clear.pop()
        for r in undetermined:
            r["used_strandedness"] = value
            r["used_source"] = f"consensus of {n_clear} samples"
        print(f"{len(undetermined)} sample(s) had undetermined strandedness [{rule}] and were "
              f"quantified as {LABELS[int(value)]}-stranded (--strandedness {value}), the value "
              f"inferred for all {n_clear} other samples: {names}. "
              f"See pipeline_info/strandedness_check.tsv")
    with open(args.out, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r[h] for h in header) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("subsample")
    s.add_argument("--n", type=int, default=200000)
    s.add_argument("--out", required=True, help="prefix; writes <out>_1.fq.gz [<out>_2.fq.gz]")
    s.add_argument("reads", nargs="+")
    i = sub.add_parser("infer")
    i.add_argument("--fr", required=True, help="run_info.json from --fr-stranded run")
    i.add_argument("--rf", required=True, help="run_info.json from --rf-stranded run")
    i.add_argument("--sample", required=True)
    i.add_argument("--specified", choices=["0", "1", "2", "auto"], required=True,
                   help="the --strandedness parameter (auto: use the inferred value)")
    i.add_argument("--out", required=True)
    r = sub.add_parser("resolve")
    r.add_argument("--out", required=True)
    r.add_argument("tables", nargs="+", help="per-sample tables written by infer")
    a = p.parse_args()
    {"subsample": subsample, "infer": infer, "resolve": resolve}[a.cmd](a)


if __name__ == "__main__":
    main()
