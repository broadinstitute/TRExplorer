import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pyBigWig

from combine_encode_read_depth_bigwigs_by_tissue_category import find_runs_of_equal_nonzero_values, \
    get_stranded_experiments_of_tissue_category, get_tissue_category_bigwig_path
from compute_encode_total_rna_read_depth_for_one_experiment import get_replicate_multipliers_json_path
from compute_encode_total_rna_read_depth_for_one_experiment_tests import compute_md5, write_bigwig

SCRIPT_PATH = Path(__file__).parent / "combine_encode_read_depth_bigwigs_by_tissue_category.py"

CHROM_LENGTHS = [("chr1", 30), ("chr2", 10)]
# Experiment, tissue group, replicate, multiplier, and the replicate's plus-strand signal as (chrom, start, end, value),
# or None for a replicate with only an unstranded signal file. E1's two replicates have different multipliers; E3 has
# no chr2.
REPLICATES = [
    ("E1", "liver (postnatal)", "1_1", 1, [("chr1", 0, 10, 2), ("chr1", 10, 20, 4), ("chr2", 0, 10, 1)]),
    ("E1", "liver (postnatal)", "2_1", 3, [("chr1", 0, 10, 2), ("chr1", 20, 25, 1)]),
    ("E2", "liver (embryonic)", "1_1", 2, [("chr1", 0, 5, 1), ("chr1", 5, 20, 3), ("chr2", 0, 10, 1)]),
    ("E3", "liver (postnatal)", "1_1", 1, [("chr1", 0, 30, 3)]),
    ("E4", "liver (embryonic)", "1_1", 1, None),
    ("E5", "heart (postnatal)", "1_1", 1, [("chr1", 0, 30, 1000), ("chr2", 0, 10, 1000)]),
]
# Per base, E1 is (2 * 1 + 2 * 3) / 2 = 4 on 0-10, (4 + 0) / 2 = 2 on 10-20, (0 + 1 * 3) / 2 = 1.5 on 20-25 and 0 after;
# E2 is 2 on 0-5, 6 on 5-20 and 0 after; E3 is 3 everywhere on chr1. The medians are 3, 4, 3 and 1.5 on 0-5, 5-10,
# 10-20 and 20-25, and 0 (left out) on 25-30. On chr2, the median of 0.5, 2 and 0 (E3 has no chr2) is 0.5.
EXPECTED_RUNS = {"chr1": ((0, 5, 3.0), (5, 10, 4.0), (10, 20, 3.0), (20, 25, 1.5)), "chr2": ((0, 10, 0.5),)}


class TestFindRuns(unittest.TestCase):

    def test_runs_of_equal_values_without_zero_runs(self):
        starts, ends, values = find_runs_of_equal_nonzero_values(np.array([0, 0, 2, 2, 2, 5, 0, 5, 5], dtype=np.float32))
        self.assertEqual((starts.tolist(), ends.tolist(), values.tolist()), ([2, 5, 7], [5, 6, 9], [2, 5, 5]))
        self.assertEqual([len(a) for a in find_runs_of_equal_nonzero_values(np.zeros(4, dtype=np.float32))], [0, 0, 0])


class TestCombineBigwigsByTissueCategory(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.dir = Path(self.temp_dir.name)
        self.multipliers_dir = self.dir / "replicate_multipliers"
        self.multipliers_dir.mkdir()
        kinds = ["plus_strand_signal", "minus_strand_signal"]
        manifest_lines = ["\t".join(["experiment", "tissue_group", "replicate", "has_only_unstranded_signal"] + [
            f"{kind}_{field}" for kind in kinds for field in ("accession", "url", "md5")])]
        replicates_by_experiment = {}
        for experiment, tissue_group, replicate, multiplier, plus_signal in REPLICATES:
            fields = [experiment, tissue_group, replicate, "yes" if plus_signal is None else ""]
            for kind, sign in zip(kinds, (1, -1)):
                if plus_signal is None:
                    fields += ["", "", ""]
                    continue
                accession = f"{experiment}_{replicate}_{kind}"
                path = self.dir / "source" / f"{accession}.bigWig"
                path.parent.mkdir(exist_ok=True)
                # Minus-strand files hold negative values
                write_bigwig(path, [(c, n) for c, n in CHROM_LENGTHS if any(s[0] == c for s in plus_signal)],
                             [(c, s, e, sign * v) for c, s, e, v in plus_signal])
                fields += [accession, path.as_uri(), compute_md5(path)]
            manifest_lines.append("\t".join(fields))
            replicates_by_experiment.setdefault(experiment, []).append({"replicate": replicate, "multiplier": multiplier})
        self.manifest_path = self.dir / "manifest.tsv"
        self.manifest_path.write_text("\n".join(manifest_lines) + "\n")
        for experiment, replicates in replicates_by_experiment.items():
            get_replicate_multipliers_json_path(self.multipliers_dir, experiment).write_text(
                json.dumps({"experiment": experiment, "replicates": replicates}))
        self.tissue_category_path = self.dir / "tissue_to_tissue_category.tsv"
        self.tissue_category_path.write_text(
            "source\ttissue\ttissue_display_name\ttissue_category\ttissue_category_code\tdisplay_color\n"
            "TissueCategory\tLiver\tLiver\tLiver\tLI\t#AABB66\n"
            "TissueCategory\tHeart\tHeart\tHeart\tHE\t#9900FF\n"
            "ENCODETotalRNA\tliver (postnatal)\tliver\tLiver\tLI\t\n"
            "ENCODETotalRNA\tliver (embryonic)\tliver\tLiver\tLI\t\n"
            "ENCODETotalRNA\theart (postnatal)\theart\tHeart\tHE\t\n")

    def tearDown(self):
        self.temp_dir.cleanup()

    def run_script(self, strand, window_size):
        """Runs the script and returns (its output, the bigWig's chromosome lengths, its intervals and its value at
        each base) for the Liver category."""
        output_dir = self.dir / f"out_{window_size}"
        result = subprocess.run([
            sys.executable, str(SCRIPT_PATH), "--tissue-category", "Liver", "--strand", strand,
            "--manifest-tsv", str(self.manifest_path), "--tissue-to-tissue-category-tsv", str(self.tissue_category_path),
            "--replicate-multipliers-dir", str(self.multipliers_dir), "--window-size", str(window_size),
            "--download-dir", str(self.dir / "downloads"), "--output-dir", str(output_dir),
        ], check=True, capture_output=True, text=True)
        bigwig = pyBigWig.open(str(get_tissue_category_bigwig_path(output_dir, "Liver", strand)))
        chroms = bigwig.chroms()
        intervals = {chrom: bigwig.intervals(chrom) for chrom in chroms}
        values = {chrom: np.nan_to_num(bigwig.values(chrom, 0, length, numpy=True)) for chrom, length in chroms.items()}
        bigwig.close()
        return result.stdout, chroms, intervals, values

    def test_get_stranded_experiments_of_tissue_category(self):
        rows = [{"experiment": e, "tissue_group": g, "has_only_unstranded_signal": "yes" if s is None else ""}
                for e, g, _, _, s in REPLICATES]
        category_by_tissue_group = {"liver (postnatal)": "Liver", "liver (embryonic)": "Liver",
                                    "heart (postnatal)": "Heart"}
        self.assertEqual(get_stranded_experiments_of_tissue_category(rows, category_by_tissue_group, "Liver"),
                         ["E1", "E2", "E3"])

    def test_plus_strand_median_of_experiments_as_runs(self):
        stdout, chroms, intervals, _ = self.run_script("plus_strand", 1_000_000)
        self.assertIn("Liver plus_strand: median of 3 experiments (4 replicates)", stdout)
        self.assertEqual(chroms, dict(CHROM_LENGTHS))
        self.assertEqual(intervals, EXPECTED_RUNS)

    def test_minus_strand_medians_are_negative(self):
        _, _, intervals, _ = self.run_script("minus_strand", 1_000_000)
        self.assertEqual(intervals, {chrom: tuple((s, e, -v) for s, e, v in runs) for chrom, runs in EXPECTED_RUNS.items()})

    def test_small_windows_give_the_same_values(self):
        _, _, _, values = self.run_script("plus_strand", 7)
        for chrom, runs in EXPECTED_RUNS.items():
            expected = np.zeros(dict(CHROM_LENGTHS)[chrom])
            for start, end, value in runs:
                expected[start:end] = value
            np.testing.assert_array_equal(values[chrom], expected)


if __name__ == "__main__":
    unittest.main()
