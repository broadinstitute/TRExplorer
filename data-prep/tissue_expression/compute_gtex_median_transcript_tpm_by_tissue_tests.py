import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from compute_gtex_median_transcript_tpm_by_tissue import compute_median_tpm_by_tissue, \
    select_gtex_tissues_and_samples

SCRIPT_DIR = Path(__file__).parent


class SelectTissuesTests(unittest.TestCase):

    def test_select_gtex_tissues_and_samples(self):
        included, columns, counts = select_gtex_tissues_and_samples(
            ["s1", "s2", "s3", "s4"], {"s1": "Liver", "s2": "Lung", "s3": "Liver", "s4": "WholeBlood"},
            ["Liver", "Lung", "WholeBlood"], 2)
        self.assertEqual(included, ["Liver"])
        self.assertEqual(columns, {"Liver": [0, 2], "Lung": [1], "WholeBlood": [3]})
        self.assertEqual(counts, {"Liver": 2, "Lung": 1, "WholeBlood": 1})

    def test_unknown_tissue_or_sample(self):
        with self.assertRaises(ValueError):
            select_gtex_tissues_and_samples(["s1"], {"s1": "Mystery"}, ["Liver"], 1)
        # An unknown tissue below the minimum is left out without an error
        self.assertEqual(select_gtex_tissues_and_samples(["s1"], {"s1": "Mystery"}, ["Liver"], 2)[0], [])
        with self.assertRaises(ValueError):
            select_gtex_tissues_and_samples(["s1"], {}, ["Liver"], 1)

    def test_compute_median_tpm_by_tissue(self):
        rows = np.array([[1.0, 4.0, 2.0, 9.0], [0.0, 0.0, 5.0, 1.0]])
        medians = compute_median_tpm_by_tissue(rows, [np.array([0, 1]), np.array([1, 2, 3])])
        np.testing.assert_array_equal(medians, [[1.0, 4.0], [0.0, 1.0]])


class EndToEndTests(unittest.TestCase):

    def test_small_made_up_table(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            with gzip.open(d / "tpm.txt.gz", "wt") as f:
                f.write("transcript_id\tgene_id\tGTEX-1\tGTEX-2\tGTEX-3\tGTEX-4\n")
                f.write("T1.1\tG1.1\t1.0\t3.0\t0.5\t7.0\n")
                f.write("T2.1\tG1.1\t0.0\t0.02\t0.0\t0.0\n")
            (d / "attributes.txt").write_text(
                "SAMPID\tSMTSD\nGTEX-1\tLiver\nGTEX-2\tLiver\nGTEX-3\tWhole Blood\nGTEX-4\tWhole Blood\n"
                "GTEX-5\tLung\n")
            subprocess.run([sys.executable, str(SCRIPT_DIR / "compute_gtex_median_transcript_tpm_by_tissue.py"),
                            "--transcript-tpm-tsv", str(d / "tpm.txt.gz"), "--sample-attributes-tsv",
                            str(d / "attributes.txt"), "--min-samples-per-tissue", "2", "--output-dir", str(d)],
                           check=True, capture_output=True, cwd=SCRIPT_DIR)
            with gzip.open(d / "GTExV10_median_transcript_TPM_by_tissue.tsv.gz", "rt") as f:
                self.assertEqual(f.read(), "transcript_id\tgene_id\tLiver\tWholeBlood\n"
                                           "T1.1\tG1.1\t1\t0.5\n"
                                           "T2.1\tG1.1\t0\t0\n")
            self.assertEqual((d / "GTExV10_tissues.tsv").read_text(),
                             "tissue\ttissue_display_name\tnum_samples\tincluded\n"
                             "Liver\tLiver\t2\tyes\nWholeBlood\tWhole Blood\t2\tyes\n")


if __name__ == "__main__":
    unittest.main()
