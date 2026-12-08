#!/usr/bin/env python3
"""Unit tests for bin/strandedness_check.py (PROGRESS.md P8)."""

import gzip
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "strandedness_check.py"
spec = importlib.util.spec_from_file_location("strandedness_check", SCRIPT)
sc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sc)


class ClassifyTest(unittest.TestCase):
    def test_thresholds(self):
        self.assertEqual(sc.classify(900, 100)[0], 1)    # f = 0.9 forward
        self.assertEqual(sc.classify(800, 200)[0], 1)    # boundary 0.8
        self.assertEqual(sc.classify(100, 900)[0], 2)    # reverse
        self.assertEqual(sc.classify(200, 800)[0], 2)    # boundary 0.2
        self.assertEqual(sc.classify(500, 500)[0], 0)    # unstranded
        self.assertIsNone(sc.classify(700, 300)[0])      # ambiguous
        self.assertIsNone(sc.classify(0, 0)[0])          # nothing aligned

    def test_test_dataset_values(self):
        # observed on the test data (PROGRESS.md R10): forward-stranded
        self.assertEqual(sc.classify(50508, 6059)[0], 1)
        self.assertEqual(sc.classify(50003, 2817)[0], 1)


class ScriptTest(unittest.TestCase):
    def setUp(self):
        self.d = Path(tempfile.mkdtemp(prefix="sq_strand_"))

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_script(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), *args], cwd=self.d,
                              capture_output=True, text=True)

    def write_fq(self, name, n):
        with gzip.open(self.d / name, "wt") as fh:
            for i in range(n):
                fh.write(f"@r{i}\nACGT\n+\nIIII\n")

    def test_subsample_paired_and_short_input(self):
        self.write_fq("a_1.fq.gz", 10)
        self.write_fq("a_2.fq.gz", 10)
        r = self.run_script("subsample", "--n", "4", "--out", "sub", "a_1.fq.gz", "a_2.fq.gz")
        self.assertEqual(r.returncode, 0, r.stderr)
        for i in (1, 2):
            lines = gzip.open(self.d / f"sub_{i}.fq.gz", "rt").read().splitlines()
            self.assertEqual(len(lines), 16)
            self.assertEqual(lines[0], "@r0")
        # fewer reads than requested: keeps them all
        r = self.run_script("subsample", "--n", "100", "--out", "s2", "a_1.fq.gz")
        self.assertEqual(len(gzip.open(self.d / "s2_1.fq.gz", "rt").read().splitlines()), 40)

    def infer(self, fr, rf, specified):
        for mode, n in [("fr", fr), ("rf", rf)]:
            (self.d / f"{mode}.json").write_text(json.dumps(
                {"n_processed": 1000, "n_pseudoaligned": n}))
        r = self.run_script("infer", "--fr", "fr.json", "--rf", "rf.json", "--sample", "S1",
                     "--specified", str(specified), "--out", "out.tsv")
        self.assertEqual(r.returncode, 0, r.stderr)
        return r, pd.read_csv(self.d / "out.tsv", sep="\t", keep_default_na=False).iloc[0]

    def test_agreement_is_silent(self):
        r, row = self.infer(500, 50, specified=1)
        self.assertEqual(row["inferred"], "forward")
        self.assertEqual(row["agrees"], "yes")
        self.assertEqual(r.stdout.strip(), "")

    def test_mismatch_warns_with_suggestion(self):
        r, row = self.infer(500, 50, specified=2)
        self.assertEqual(row["agrees"], "NO")
        self.assertIn("--strandedness 1", r.stdout)

    def test_used_strandedness_is_specified_value(self):
        _, row = self.infer(500, 50, specified=2)       # mismatch still uses 2
        self.assertEqual(row["used_strandedness"], 2)

    def test_auto_uses_inferred_value(self):
        r, row = self.infer(50, 500, specified="auto")
        self.assertEqual(row["inferred"], "reverse")
        self.assertEqual(row["used_strandedness"], 2)
        self.assertEqual(row["agrees"], "n/a (auto)")
        self.assertEqual(r.stdout.strip(), "")

    def test_auto_undetermined_left_for_resolve(self):
        r, row = self.infer(700, 300, specified="auto")
        self.assertEqual(row["inferred"], "undetermined")
        self.assertEqual(row["used_strandedness"], "")
        self.assertEqual(r.stdout.strip(), "")

    def test_undetermined_warns(self):
        r, row = self.infer(700, 300, specified=1)
        self.assertEqual(row["inferred"], "undetermined")
        self.assertEqual(row["agrees"], "unknown")
        self.assertIn("could not determine", r.stdout)


class ResolveTest(unittest.TestCase):
    """Combining per-sample results; auto consensus for undetermined samples."""

    setUp = ScriptTest.setUp
    tearDown = ScriptTest.tearDown
    run_script = ScriptTest.run_script

    def sample(self, name, fr, rf, specified="auto"):
        for mode, n in [("fr", fr), ("rf", rf)]:
            (self.d / f"{mode}.json").write_text(json.dumps(
                {"n_processed": 1000, "n_pseudoaligned": n}))
        r = self.run_script("infer", "--fr", "fr.json", "--rf", "rf.json", "--sample", name,
                            "--specified", str(specified), "--out", f"{name}.tsv")
        self.assertEqual(r.returncode, 0, r.stderr)
        return f"{name}.tsv"

    def resolve(self, tables):
        r = self.run_script("resolve", "--out", "all.tsv", *tables)
        out = (pd.read_csv(self.d / "all.tsv", sep="\t", keep_default_na=False, dtype=str)
               if (self.d / "all.tsv").exists() else None)
        return r, out

    def test_all_determined_unchanged_and_sorted(self):
        t = [self.sample("S2", 900, 50), self.sample("S1", 950, 30)]
        r, out = self.resolve(t)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(out["sample"].tolist(), ["S1", "S2"])
        self.assertEqual(out["used_strandedness"].tolist(), ["1", "1"])
        self.assertEqual(out["used_source"].tolist(), ["inferred", "inferred"])
        self.assertEqual(r.stdout.strip(), "")

    def test_undetermined_gets_consensus_with_warning(self):
        t = [self.sample("A", 900, 50), self.sample("B", 950, 30),
             self.sample("C", 670, 330), self.sample("D", 0, 0)]
        r, out = self.resolve(t)
        self.assertEqual(r.returncode, 0, r.stderr)
        o = out.set_index("sample")
        self.assertEqual(o.loc["C", "used_strandedness"], "1")
        self.assertEqual(o.loc["D", "used_strandedness"], "1")
        self.assertEqual(o.loc["C", "used_source"], "consensus of 2 samples")
        self.assertEqual(o.loc["C", "inferred"], "undetermined")   # the evidence is kept
        self.assertIn("2 sample(s) had undetermined strandedness", r.stdout)
        self.assertIn("C (67% forward)", r.stdout)
        self.assertIn("D (no pseudoalignments)", r.stdout)

    def test_determined_samples_disagree_is_an_error(self):
        t = [self.sample("A", 900, 50), self.sample("B", 30, 950), self.sample("C", 670, 330)]
        r, _ = self.resolve(t)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("disagree (1 forward, 1 reverse)", r.stderr)
        self.assertIn("C (67% forward)", r.stderr)

    def test_none_determined_is_an_error(self):
        r, _ = self.resolve([self.sample("A", 670, 330), self.sample("B", 300, 700)])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("no sample's strandedness could be determined", r.stderr)

    def test_mixed_library_types_without_undetermined_allowed(self):
        # each sample keeps its own inferred value, as before
        r, out = self.resolve([self.sample("A", 900, 50), self.sample("B", 30, 950)])
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(out["used_strandedness"].tolist(), ["1", "2"])

    def test_specified_mode_passes_through(self):
        t = [self.sample("A", 900, 50, 1), self.sample("B", 670, 330, 1)]
        r, out = self.resolve(t)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(out["used_strandedness"].tolist(), ["1", "1"])
        self.assertEqual(out["used_source"].tolist(), ["specified", "specified"])
        self.assertEqual(r.stdout.strip(), "")


if __name__ == "__main__":
    unittest.main()
