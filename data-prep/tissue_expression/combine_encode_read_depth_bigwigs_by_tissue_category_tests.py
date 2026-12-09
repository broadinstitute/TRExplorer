import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pyBigWig

from combine_encode_read_depth_bigwigs_by_tissue_category import get_stranded_experiments_of_tissue_category, \
    get_tissue_category_bigwig_path
from compute_encode_total_rna_read_depth_for_one_experiment import get_saved_depth_bigwig_paths
from compute_encode_total_rna_read_depth_for_one_experiment_tests import write_bigwig

SCRIPT_PATH = Path(__file__).parent / "combine_encode_read_depth_bigwigs_by_tissue_category.py"

# Experiment, tissue group, whether its replicates are stranded
EXPERIMENTS = [
    ("E1", "liver (postnatal)", True),
    ("E2", "liver (postnatal)", True),
    ("E3", "liver (embryonic)", True),
    ("E4", "liver (embryonic)", False),
    ("E5", "heart (postnatal)", True),
]
CHROM_LENGTHS = [("chr1", 110), ("chr2", 50)]
# Each experiment's bins, as (chrom, start, end, value). Bins 25-50 and 75-100 are missing from some files, bin 50-75
# from all, E1 has no chr2, and the last chr1 bin is 10 bp long.
BINS = {
    "E1": [("chr1", 0, 25, 1), ("chr1", 25, 50, 5), ("chr1", 75, 100, 1), ("chr1", 100, 110, 4)],
    "E2": [("chr1", 0, 25, 2), ("chr1", 100, 110, 4), ("chr2", 0, 25, 6)],
    "E3": [("chr1", 0, 25, 3), ("chr1", 25, 50, 7), ("chr1", 100, 110, 4), ("chr2", 0, 25, 8)],
    "E4": [("chr1", 0, 25, 1000), ("chr1", 25, 50, 1000), ("chr2", 0, 25, 1000)],
    "E5": [("chr1", 0, 25, 1000)],
}


class TestCombineBigwigsByTissueCategory(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.dir = Path(self.temp_dir.name)
        self.manifest_path = self.dir / "manifest.tsv"
        self.manifest_path.write_text("experiment\ttissue_group\treplicate\thas_only_unstranded_signal\n" + "".join(
            f"{e}\t{group}\t1_1\t{'' if stranded else 'yes'}\n" for e, group, stranded in EXPERIMENTS))
        self.tissue_category_path = self.dir / "tissue_to_tissue_category.tsv"
        self.tissue_category_path.write_text(
            "source\ttissue\ttissue_display_name\ttissue_category\ttissue_category_code\tdisplay_color\n"
            "TissueCategory\tLiver\tLiver\tLiver\tLI\t#AABB66\n"
            "TissueCategory\tHeart\tHeart\tHeart\tHE\t#9900FF\n"
            "ENCODETotalRNA\tliver (postnatal)\tliver\tLiver\tLI\t\n"
            "ENCODETotalRNA\tliver (embryonic)\tliver\tLiver\tLI\t\n"
            "ENCODETotalRNA\theart (postnatal)\theart\tHeart\tHE\t\n")
        self.results_dir = self.dir / "experiments"
        self.results_dir.mkdir()
        for experiment, _, stranded in EXPERIMENTS:
            chrom_lengths = [(c, n) for c, n in CHROM_LENGTHS if any(b[0] == c for b in BINS[experiment])]
            for strand, path in get_saved_depth_bigwig_paths(self.results_dir, experiment, stranded, 25).items():
                # The minus-strand files store positive values; make them differ from the plus strand
                scale = 10 if strand == "minus_strand" else 1
                write_bigwig(path, chrom_lengths, [(c, s, e, v * scale) for c, s, e, v in BINS[experiment]])

    def tearDown(self):
        self.temp_dir.cleanup()

    def run_script(self, strand):
        result = subprocess.run([
            sys.executable, str(SCRIPT_PATH), "--tissue-category", "Liver", "--strand", strand,
            "--manifest-tsv", str(self.manifest_path), "--tissue-to-tissue-category-tsv", str(self.tissue_category_path),
            "--experiment-results-dir", str(self.results_dir), "--window-size", "50", "--output-dir", str(self.dir / "out"),
        ], check=True, capture_output=True, text=True)
        bigwig = pyBigWig.open(str(get_tissue_category_bigwig_path(self.dir / "out", "Liver", strand)))
        intervals = {chrom: bigwig.intervals(chrom) for chrom in bigwig.chroms()}
        chroms = bigwig.chroms()
        bigwig.close()
        return result.stdout, chroms, intervals

    def test_get_stranded_experiments_of_tissue_category(self):
        rows = [{"experiment": e, "tissue_group": g, "has_only_unstranded_signal": "" if s else "yes"}
                for e, g, s in EXPERIMENTS]
        category_by_tissue_group = {"liver (postnatal)": "Liver", "liver (embryonic)": "Liver",
                                    "heart (postnatal)": "Heart"}
        self.assertEqual(get_stranded_experiments_of_tissue_category(rows, category_by_tissue_group, "Liver"),
                         ["E1", "E2", "E3"])

    def test_plus_strand_median_of_experiments(self):
        # Medians over E1, E2 and E3 (the unstranded E4 and the heart E5 are left out): bin 0-25 median of 1, 2, 3;
        # 25-50 of 5, 0 (missing from E2), 7; 50-75 and 75-100 are 0 and left out; the 10 bp bin 100-110 is 4; chr2's
        # bin 0-25 is the median of 0 (E1 has no chr2), 6 and 8.
        stdout, chroms, intervals = self.run_script("plus_strand")
        self.assertIn("Liver plus_strand: median of 3 experiments", stdout)
        self.assertEqual(chroms, dict(CHROM_LENGTHS))
        self.assertEqual(intervals["chr1"], ((0, 25, 2.0), (25, 50, 5.0), (100, 110, 4.0)))
        self.assertEqual(intervals["chr2"], ((0, 25, 6.0),))

    def test_minus_strand_medians_are_negative(self):
        _, _, intervals = self.run_script("minus_strand")
        self.assertEqual(intervals["chr1"], ((0, 25, -20.0), (25, 50, -50.0), (100, 110, -40.0)))
        self.assertEqual(intervals["chr2"], ((0, 25, -60.0),))


if __name__ == "__main__":
    unittest.main()
