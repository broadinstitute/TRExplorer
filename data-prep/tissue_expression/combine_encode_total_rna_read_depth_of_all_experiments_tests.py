import gzip
import json
import tempfile
import unittest
from pathlib import Path

import pysam

from combine_encode_total_rna_read_depth_of_all_experiments import DATA_FILE_NAME, combine_chromosome, \
    concatenate_chromosomes, get_experiments_and_tissue_groups, read_replicate_multipliers
from compute_encode_total_rna_read_depth_for_one_experiment import CHROMOSOMES, READ_DEPTH_TSV_COLUMNS, \
    get_read_depth_tsv_path, get_replicate_multipliers_json_path

# Each experiment's summed values of the chr1 and chr2 loci ("" for no value)
SUMMED_VALUES = {
    "E_heart": {"chr1": ["1.5", "", ""], "chr2": ["7"]},
    "E_brain": {"chr1": ["2", "3.25", ""], "chr2": [""]},
    "E_liver": {"chr1": ["0", "", ""], "chr2": [""]},
}
LOCUS_IDS = {"chr1": ["1-100-110-CAG", "1-500-520-A", "1-900-910-AC"], "chr2": ["2-50-60-CA"]}


class TestCombineAndConcatenate(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.dir = Path(self.temp_dir.name)
        self.results_dir = self.dir / "experiments"
        self.results_dir.mkdir()
        # Out of order on purpose: the manifest order is by tissue group, then experiment
        self.manifest_path = self.dir / "manifest.tsv"
        self.manifest_path.write_text("experiment\ttissue_group\treplicate\n"
                                      "E_liver\tliver (postnatal)\t1_1\n"
                                      "E_heart\theart (embryonic)\t2_1\n"
                                      "E_heart\theart (embryonic)\t1_1\n"
                                      "E_brain\tbrain (postnatal)\t1_1\n")
        for experiment, values_by_chrom in SUMMED_VALUES.items():
            for chrom in CHROMOSOMES:
                with gzip.open(get_read_depth_tsv_path(self.results_dir, experiment, chrom), "wt") as f:
                    f.write("\t".join(READ_DEPTH_TSV_COLUMNS) + "\n")
                    for locus_id, value in zip(LOCUS_IDS.get(chrom, []), values_by_chrom.get(chrom, [])):
                        f.write(f"{locus_id}\t9\t9\t{value}\n")
            replicates = [{"replicate": "1_1", "multiplier": 0.123456, "fitted_to_formula_multiplier_ratio": 1.04,
                           "genes_used": 250, "fraction_of_genes_within_2_fold": 0.8,
                           "median_intron_to_exon_depth_ratio": 0.05, "flagged_for_too_few_genes": False,
                           "flagged_for_fitted_to_formula_ratio": False}]
            if experiment == "E_heart":
                # A replicate whose check had no usable genes
                replicates.append({"replicate": "2_1", "multiplier": 2.5, "fitted_to_formula_multiplier_ratio": None,
                                   "genes_used": 0, "fraction_of_genes_within_2_fold": None,
                                   "median_intron_to_exon_depth_ratio": None, "flagged_for_too_few_genes": True,
                                   "flagged_for_fitted_to_formula_ratio": True})
            get_replicate_multipliers_json_path(self.results_dir, experiment).write_text(json.dumps(
                {"experiment": experiment, "tissue_group": "", "flank_size": 200, "replicates": replicates}))

    def tearDown(self):
        self.temp_dir.cleanup()

    def combine_and_concatenate(self, tissue_group=None):
        experiments, tissue_group_of_experiment = get_experiments_and_tissue_groups(self.manifest_path, tissue_group)
        combined_dir = self.dir / "combined"
        for chrom in CHROMOSOMES:
            combine_chromosome(chrom, experiments, self.results_dir, combined_dir)
        return experiments, concatenate_chromosomes(
            experiments, tissue_group_of_experiment, read_replicate_multipliers(self.results_dir, experiments),
            combined_dir, self.dir / "output")

    def read_row_of_locus(self, data_path, row_index, chrom, start, end):
        """Returns (row index fields, data row fields) of the one row index line at chrom:start-end."""
        [line] = list(row_index.fetch(chrom, start, end))
        fields = line.split("\t")
        with open(data_path, "rb") as f:
            f.seek(int(fields[5]))
            row = gzip.decompress(f.read(int(fields[6]))).decode()
        self.assertTrue(row.startswith(f"{fields[4]}\t"))
        return fields, row.rstrip("\n").split("\t")

    def test_combined_table_read_back_through_its_row_index(self):
        experiments, data_path = self.combine_and_concatenate()
        self.assertEqual(experiments, ["E_brain", "E_heart", "E_liver"])
        self.assertEqual(data_path.name, DATA_FILE_NAME)
        row_index = pysam.TabixFile(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz"))
        self.assertEqual(tuple(row_index.header[:6]), (
            "##experiments=E_brain,E_heart,E_liver",
            "##experiment_tissue_groups=brain (postnatal)|heart (embryonic)|liver (postnatal)",
            "##experiment_multipliers=0.1235|0.1235,2.5|0.1235",
            "##experiment_fitted_to_formula_multiplier_ratios=1.04|1.04,|1.04",
            "##experiment_median_intron_to_exon_depth_ratios=0.05|0.05,|0.05",
            "##flank_size_bp=200"))
        self.assertEqual(row_index.header[6].split("\t"), [
            "#chrom", "start_0based", "end", "LocusId", "row_id", "row_byte_offset", "row_compressed_byte_length"])

        fields, row = self.read_row_of_locus(data_path, row_index, "1", 100, 101)
        self.assertEqual(fields[:5], ["1", "100", "110", "1-100-110-CAG", "1-100-110-CAG"])
        self.assertEqual(row, ["1-100-110-CAG", "2", "1.5", "0"])
        self.assertEqual(self.read_row_of_locus(data_path, row_index, "1", 500, 501)[1], ["1-500-520-A", "3.25", "", ""])
        self.assertEqual(self.read_row_of_locus(data_path, row_index, "2", 50, 51)[1], ["2-50-60-CA", "", "7", ""])
        # A locus with no value in any experiment has no row
        self.assertEqual(list(row_index.fetch("1", 900, 910)), [])
        with gzip.open(data_path, "rt") as f:
            self.assertEqual(f.readline(), "#LocusId\tE_brain\tE_heart\tE_liver\n")

    def test_tissue_group_limits_the_experiments(self):
        experiments, data_path = self.combine_and_concatenate("heart (embryonic)")
        self.assertEqual(experiments, ["E_heart"])
        row_index = pysam.TabixFile(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz"))
        self.assertEqual(self.read_row_of_locus(data_path, row_index, "1", 100, 101)[1], ["1-100-110-CAG", "1.5"])
        self.assertEqual(list(row_index.fetch("1", 500, 501)), [])

    def test_tables_listing_different_loci_are_rejected(self):
        with gzip.open(get_read_depth_tsv_path(self.results_dir, "E_liver", "chr2"), "wt") as f:
            f.write("\t".join(READ_DEPTH_TSV_COLUMNS) + "\n2-51-60-CA\t\t\t1\n")
        with self.assertRaises(ValueError):
            combine_chromosome("chr2", ["E_brain", "E_liver"], self.results_dir, self.dir / "combined")
        with gzip.open(get_read_depth_tsv_path(self.results_dir, "E_liver", "chr2"), "wt") as f:
            f.write("\t".join(READ_DEPTH_TSV_COLUMNS) + "\n2-50-60-CA\t\t\t1\n2-70-80-CA\t\t\t1\n")
        with self.assertRaises(ValueError):
            combine_chromosome("chr2", ["E_brain", "E_liver"], self.results_dir, self.dir / "combined")


if __name__ == "__main__":
    unittest.main()
