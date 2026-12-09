import gzip
import tempfile
import unittest
from pathlib import Path

import numpy as np

from check_gtex_pext_against_gnomad_base_level_file import compare_pext_values, compute_pext_at_bases, \
    is_inside_intervals, read_merged_catalog_intervals, remove_version


class PextAtBasesTests(unittest.TestCase):

    def test_compute_pext_at_bases(self):
        # Transcript A codes [100, 200), transcript B codes [150, 160) and [180, 190); the gene also has a non-coding
        # transcript C (in the gene total only)
        coding_transcripts = [
            {"transcript_id": "A.1", "coding_sequence_intervals": [(100, 200)]},
            {"transcript_id": "B.1", "coding_sequence_intervals": [(150, 160), (180, 190)]},
        ]
        median_by_transcript_id = {"A.1": np.array([3.0, 0.0]), "B.1": np.array([1.0, 0.0]), "C.1": np.array([4.0, 0.0])}
        gene_total = np.array([8.0, 0.0])
        pext = compute_pext_at_bases([120, 155, 185, 250], coding_transcripts, median_by_transcript_id, gene_total)
        np.testing.assert_array_equal(pext[:, 0], [3 / 8, 4 / 8, 4 / 8, 0])
        self.assertTrue(np.isnan(pext[:, 1]).all())

    def test_transcript_missing_from_medians_counts_as_zero(self):
        pext = compute_pext_at_bases([5], [{"transcript_id": "X.1", "coding_sequence_intervals": [(0, 10)]}], {},
                                     np.array([2.0]))
        np.testing.assert_array_equal(pext, [[0.0]])


class CompareTests(unittest.TestCase):

    def test_compare_pext_values(self):
        ours = np.array([0.5, np.nan, np.nan, 0.2, 0.3])
        gnomad = np.array([0.505, 0.0, 0.4, np.nan, 0.32])
        result = compare_pext_values(ours, gnomad, True, 0.01)
        # Pair 2 agrees on "not expressed" and is left out; pair 3 and 4 have only one number; pair 5 is too far
        np.testing.assert_array_equal(result["compared"], [True, False, True, True, True])
        np.testing.assert_array_equal(result["within"], [True, False, False, False, False])

    def test_nan_mark(self):
        result = compare_pext_values(np.array([np.nan, np.nan]), np.array([np.nan, 0.0]), False, 0.01)
        np.testing.assert_array_equal(result["compared"], [False, True])


class CatalogIntervalTests(unittest.TestCase):

    def test_merged_intervals(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "catalog.bed.gz"
            with gzip.open(path, "wt") as f:
                f.write("chr1\t10\t20\tA\nchr1\t15\t30\tC\nchr1\t40\t50\tG\n")
            starts, ends = read_merged_catalog_intervals(path)["chr1"]
        self.assertEqual((starts.tolist(), ends.tolist()), ([10, 40], [30, 50]))
        np.testing.assert_array_equal(is_inside_intervals(np.array([9, 10, 29, 30, 45, 60]), starts, ends),
                                      [False, True, True, False, True, False])

    def test_remove_version(self):
        self.assertEqual(remove_version("ENSG00000130203.10"), "ENSG00000130203")


if __name__ == "__main__":
    unittest.main()
