"""Tests for n_loci.tsv (bin/merge_kallisto_counts.py --n_loci_outf) and the
reference diagnostic (bin/reference_diagnostic.py), on the synthetic dataset
of test_normalisation.py."""

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_normalisation import BIN, SAMPLES, build_dataset, write_inputs  # noqa: E402

# gene groups the reference lacks in the diagnostic test
REF_ABSENT = ["acc1", "acc2", "split1"]


def run(cmd, cwd):
    return subprocess.run([sys.executable] + cmd, cwd=cwd, capture_output=True, text=True)


class NLociTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="sq_nloci_"))
        write_inputs(cls.tmp, build_dataset())
        r = run([str(BIN / "merge_kallisto_counts.py"), "--gene_presence_absence=gpa.csv",
                 "--metadata_merged=meta.tsv", "--outf=counts.tsv",
                 "--n_loci_outf=n_loci.tsv"], cls.tmp)
        assert r.returncode == 0, r.stderr
        cls.n = pd.read_csv(cls.tmp / "n_loci.tsv", sep="\t", index_col=0)
        cls.counts = pd.read_csv(cls.tmp / "counts.tsv", sep="\t", index_col=0)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_same_shape_as_counts(self):
        self.assertEqual(list(self.n.index), list(self.counts.index))
        self.assertEqual(list(self.n.columns), list(self.counts.columns))
        self.assertEqual(self.n.index.name, "feature_id")

    def test_values(self):
        n = self.n
        self.assertEqual(n.loc["core1", "sA"], 1)
        self.assertEqual(n.loc["split1", "sA"], 2)      # two loci summed
        self.assertEqual(n.loc["split1", "sB"], 1)
        self.assertEqual(n.loc["split3", "sA"], 1)      # one of two loci quantified
        self.assertEqual(n.loc["split4", "sA"], 2)      # one locus listed with _len
        self.assertEqual(n.loc["sfx1", "sB"], 1)        # suffixed ID resolved
        self.assertTrue(np.isnan(n.loc["split2", "sA"]))   # no locus quantified
        self.assertTrue(np.isnan(n.loc["acc1", "sC"]))     # absent from isolate
        self.assertTrue(np.isnan(n.loc["sfxmiss", "sA"]))

    def test_na_pattern_matches_counts(self):
        np.testing.assert_array_equal(self.n.isna().to_numpy(),
                                      self.counts.isna().to_numpy())


class ReferenceDiagnosticTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.genes = build_dataset()
        cls.tmp = Path(tempfile.mkdtemp(prefix="sq_refdiag_"))
        write_inputs(cls.tmp, cls.genes)
        gpa = pd.read_csv(cls.tmp / "gpa.csv", dtype=str)
        gpa.loc[gpa["Gene"].isin(REF_ABSENT), "REF"] = ""
        gpa.to_csv(cls.tmp / "gpa.csv", index=False)
        r = run([str(BIN / "merge_kallisto_counts.py"), "--gene_presence_absence=gpa.csv",
                 "--metadata_merged=meta.tsv", "--outf=counts.tsv"], cls.tmp)
        assert r.returncode == 0, r.stderr
        cls.result = run([str(BIN / "reference_diagnostic.py"),
                          "--gene_presence_absence", "gpa.csv",
                          "--merged_counts", "counts.tsv", "--metadata", "meta.tsv",
                          "--reference", "REF", "--out_prefix", "rd"], cls.tmp)
        assert cls.result.returncode == 0, cls.result.stderr
        cls.samples = pd.read_csv(cls.tmp / "rd_samples.tsv", sep="\t", index_col=0)
        cls.groups = pd.read_csv(cls.tmp / "rd_groups.tsv", sep="\t", index_col=0)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def expected_reads(self, s, groups):
        tot = 0.0
        for g in groups:
            loci = self.genes[g][s]
            if loci:
                tot += sum(l[1] for l in loci if l[1] is not None)
        return tot

    def test_fraction_of_reads(self):
        for s in SAMPLES:
            absent = self.expected_reads(s, REF_ABSENT)
            total = self.expected_reads(s, list(self.genes))
            row = self.samples.loc[s]
            self.assertAlmostEqual(row["reads_in_absent_groups"], absent, places=2)
            self.assertAlmostEqual(row["reads_assigned"], total, places=2)
            self.assertAlmostEqual(row["frac_reads_in_absent_groups"], absent / total, places=4)

    def test_group_counts(self):
        # acc1 in A and B, acc2 in B only, split1 in all three
        self.assertEqual(self.samples.loc["sA", "groups_absent_from_reference"], 2)
        self.assertEqual(self.samples.loc["sB", "groups_absent_from_reference"], 3)
        self.assertEqual(self.samples.loc["sC", "groups_absent_from_reference"], 1)
        self.assertEqual(set(self.groups.index), set(REF_ABSENT))
        self.assertEqual(self.groups.loc["acc2", "n_isolates_present"], 1)
        self.assertEqual(self.groups.loc["split1", "n_samples_present"], 3)
        self.assertEqual(self.groups.loc["split1", "total_reads"], 200.0 + 410.0 + 95.0)

    def test_summary_message(self):
        self.assertIn("REF lacks 3 of", self.result.stdout)

    def test_unknown_reference_stops(self):
        r = run([str(BIN / "reference_diagnostic.py"), "--gene_presence_absence", "gpa.csv",
                 "--merged_counts", "counts.tsv", "--metadata", "meta.tsv",
                 "--reference", "NOPE"], self.tmp)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("is not an isolate column", r.stderr)


if __name__ == "__main__":
    unittest.main()
