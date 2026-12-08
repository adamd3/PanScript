#!/usr/bin/env python3
"""Unit tests for bin/check_metadata.py (paired-end detection, PROGRESS.md R5/Q4)."""

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "check_metadata.py"


class CheckMetadataTest(unittest.TestCase):
    def setUp(self):
        self.d = Path(tempfile.mkdtemp(prefix="sq_meta_"))

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_script(self, fastq2, dna=None, names=None, fasta=None, extra=None, args=()):
        n = len(fastq2)
        df = pd.DataFrame({"rna_sample_id": [f"R{i}" for i in range(n)],
                      "dna_sample_id": dna or [f"D{i}" for i in range(n)],
                      "sample_name": names or [f"S{i}" for i in range(n)],
                      "fastq1": [f"r{i}_1.fq.gz" for i in range(n)],
                      "fastq2": fastq2,
                      "fasta": fasta or [f"d{i}.fna" for i in range(n)]})
        for col, vals in (extra or {}).items():
            df[col] = vals
        df.to_csv(self.d / "meta.tsv", sep="\t", index=False)
        return subprocess.run([sys.executable, str(SCRIPT), "meta.tsv", "out.tsv", *args],
                              cwd=self.d, capture_output=True, text=True)

    def paired_column(self):
        return pd.read_csv(self.d / "out.tsv", sep="\t", dtype=str)["paired"].tolist()

    def test_all_single_end(self):
        r = self.run_script(["", "", ""])
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(self.paired_column(), ["0", "0", "0"])

    def test_all_paired_end(self):
        r = self.run_script(["r0_2.fq.gz", "r1_2.fq.gz"])
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(self.paired_column(), ["1", "1"])

    def test_mixed_is_rejected(self):
        r = self.run_script(["r0_2.fq.gz", "", "r2_2.fq.gz"])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("mixes single-end samples (no fastq2: S1)", r.stderr)
        self.assertIn("paired-end samples (fastq2 given: S0, S2)", r.stderr)


class FragmentLengthTest(unittest.TestCase):
    """Single-end fragment length: per-sample columns, parameters, warning (PROGRESS D6)."""

    setUp = CheckMetadataTest.setUp
    tearDown = CheckMetadataTest.tearDown
    run_script = CheckMetadataTest.run_script

    def out(self):
        return pd.read_csv(self.d / "out.tsv", sep="\t", dtype=str, keep_default_na=False)

    def test_defaults_filled_and_warned(self):
        r = self.run_script(["", ""])
        self.assertEqual(r.returncode, 0, r.stderr)
        o = self.out()
        self.assertEqual(o["fragment_len"].tolist(), ["150", "150"])
        self.assertEqual(o["fragment_sd"].tolist(), ["20", "20"])
        self.assertIn("2 single-end sample(s) are quantified with the default", r.stdout)

    def test_parameters_used_without_warning(self):
        r = self.run_script(["", ""], args=["--fragment_len", "250", "--fragment_sd", "30"])
        self.assertEqual(r.returncode, 0, r.stderr)
        o = self.out()
        self.assertEqual(o["fragment_len"].tolist(), ["250", "250"])
        self.assertEqual(o["fragment_sd"].tolist(), ["30", "30"])
        self.assertEqual(r.stdout.strip(), "")

    def test_per_sample_columns_override_with_blanks_falling_back(self):
        r = self.run_script(["", "", ""], extra={"fragment_len": ["300", "", "212.5"],
                                                 "fragment_sd": ["40", "", "25"]},
                            args=["--fragment_len", "180", "--fragment_sd", "22"])
        self.assertEqual(r.returncode, 0, r.stderr)
        o = self.out()
        self.assertEqual(o["fragment_len"].tolist(), ["300", "180", "212.5"])
        self.assertEqual(o["fragment_sd"].tolist(), ["40", "22", "25"])
        self.assertEqual(r.stdout.strip(), "")

    def test_all_samples_in_metadata_no_warning(self):
        r = self.run_script(["", ""], extra={"fragment_len": ["300", "280"],
                                             "fragment_sd": ["40", "35"]})
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(r.stdout.strip(), "")

    def test_invalid_value_rejected(self):
        for bad in ("abc", "0", "-5"):
            r = self.run_script(["", ""], extra={"fragment_len": ["300", bad]})
            self.assertNotEqual(r.returncode, 0, bad)
            self.assertIn("fragment_len must be a positive number", r.stderr)
            self.assertIn("S1", r.stderr)

    def test_paired_end_ignores_columns_with_warning(self):
        r = self.run_script(["r0_2.fq.gz", "r1_2.fq.gz"], extra={"fragment_len": ["300", "300"]})
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("ignored for paired-end", r.stdout)

    def test_paired_end_without_columns_unchanged(self):
        r = self.run_script(["r0_2.fq.gz", "r1_2.fq.gz"])
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertNotIn("fragment_len", self.out().columns)
        self.assertEqual(r.stdout.strip(), "")


class IsolateConsistencyTest(CheckMetadataTest):
    """Replicates share an isolate's index, so names and FASTAs must be consistent."""

    def test_replicates_of_one_isolate_accepted(self):
        r = self.run_script(["", "", ""], dna=["D0", "D0", "D1"],
                            fasta=["d0.fna", "d0.fna", "d1.fna"])
        self.assertEqual(r.returncode, 0, r.stderr)

    def test_isolate_with_two_fastas_rejected(self):
        r = self.run_script(["", "", ""], dna=["D0", "D0", "D1"],
                            fasta=["d0.fna", "other.fna", "d1.fna"])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("single fasta", r.stderr)
        self.assertIn("D0", r.stderr)

    def test_duplicate_sample_name_rejected(self):
        r = self.run_script(["", "", ""], names=["S0", "S0", "S1"])
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("unique", r.stderr)


if __name__ == "__main__":
    unittest.main()
