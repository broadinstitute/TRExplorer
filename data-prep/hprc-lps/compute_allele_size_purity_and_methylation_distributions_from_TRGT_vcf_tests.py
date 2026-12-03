import tempfile
import unittest
from pathlib import Path

from compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf import (
    bin_value,
    extract_purity_and_methylation_cells_from_sample_field,
    format_distribution,
    parse_vcf_and_compute_distributions,
)

# Positions of AL, AP and AM in TRGT's FORMAT keys GT:AL:ALLR:SD:MC:MS:AP:AM.
AL_INDEX = 1
AP_INDEX = 6
AM_INDEX = 7


class BinValueTests(unittest.TestCase):

    def test_edges_of_the_0_02_grid(self):
        # Python's round() sends exact halves to the even integer: 0.01 / 0.02 is 0.5 (rounds to 0),
        # 0.03 / 0.02 is 1.5 (rounds to 2), 0.99 / 0.02 is 49.5 (rounds to 50).
        self.assertEqual(bin_value(0.01), 0.0)
        self.assertEqual(bin_value(0.03), 0.04)
        self.assertEqual(bin_value(0.99), 1.0)
        self.assertEqual(bin_value(1.0), 1.0)


class ExtractPurityAndMethylationCellsFromSampleFieldTests(unittest.TestCase):

    def extract(self, sample_field, am_index=AM_INDEX, motif_length=5):
        return extract_purity_and_methylation_cells_from_sample_field(
            sample_field, AL_INDEX, AP_INDEX, am_index, motif_length)

    def test_diploid(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95,0.88:0.1,0.73")
        self.assertEqual(purity_cells, [(10, 0.96), (12, 0.88)])
        self.assertEqual(methylation_cells, [(10, 0.1), (12, 0.72)])

    def test_hemizygous(self):
        purity_cells, methylation_cells = self.extract("0:51:51-51:10:10:0(0-50):0.95:0.4")
        self.assertEqual(purity_cells, [(10, 0.96)])
        self.assertEqual(methylation_cells, [(10, 0.4)])

    def test_no_call_genotypes_skip_the_sample(self):
        for sample_field in ["./.:.,.:.:.:.:.:.,.:.,.", ".:.:.:.:.:.:.:."]:
            self.assertEqual(self.extract(sample_field), ([], []), sample_field)

    def test_no_call_genotype_skips_the_sample_even_when_values_are_present(self):
        self.assertEqual(self.extract("./.:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95,0.88:0.1,0.73"),
                         ([], []))

    def test_partial_genotype_counts_the_called_allele(self):
        purity_cells, methylation_cells = self.extract(
            "./1:.,30:.,30-30:0,8:.,6:.,0(0-30):.,0.9:.,0.5")
        self.assertEqual(purity_cells, [(6, 0.9)])
        self.assertEqual(methylation_cells, [(6, 0.5)])

    def test_no_am_in_format(self):
        # FORMAT GT:AL:ALLR:SD:MC:MS:AP, so am_index is None.
        purity_cells, methylation_cells = self.extract(
            "0/0:13,13:13-13,13-13:1,0:3,3:0(0-12),0(0-12):0.923077,0.923077", am_index=None, motif_length=4)
        self.assertEqual(purity_cells, [(3, 0.92), (3, 0.92)])
        self.assertEqual(methylation_cells, [])

    def test_am_dot_is_skipped(self):
        purity_cells, methylation_cells = self.extract(
            "0/0:13,13:13-13,13-13:1,0:3,3:0(0-12),0(0-12):0.923077,0.923077:.,.", motif_length=4)
        self.assertEqual(purity_cells, [(3, 0.92), (3, 0.92)])
        self.assertEqual(methylation_cells, [])

        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95,0.88:.,0.3")
        self.assertEqual(purity_cells, [(10, 0.96), (12, 0.88)])
        self.assertEqual(methylation_cells, [(12, 0.3)])

    def test_ap_that_does_not_parse_skips_only_that_purity_cell(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):abc,0.88:0.1,0.2")
        self.assertEqual(purity_cells, [(12, 0.88)])
        self.assertEqual(methylation_cells, [(10, 0.1), (12, 0.2)])

    def test_am_that_does_not_parse_skips_only_that_methylation_cell(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95,0.88:abc,0.2")
        self.assertEqual(purity_cells, [(10, 0.96), (12, 0.88)])
        self.assertEqual(methylation_cells, [(12, 0.2)])

    def test_fewer_ap_and_am_values_than_alleles(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95:0.1")
        self.assertEqual(purity_cells, [(10, 0.96)])
        self.assertEqual(methylation_cells, [(10, 0.1)])

    def test_sample_field_too_short_to_reach_ap_skips_the_sample(self):
        self.assertEqual(self.extract("0/1:51,60"), ([], []))

    def test_sample_field_too_short_to_reach_am_keeps_purity_cells(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95,0.88")
        self.assertEqual(purity_cells, [(10, 0.96), (12, 0.88)])
        self.assertEqual(methylation_cells, [])

    def test_repeat_count_is_allele_length_floor_divided_by_motif_length(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:0,14:0-0,14-14:1,1:0,4:.,0(0-14):0.5,0.6:0.1,0.2", motif_length=3)
        self.assertEqual(purity_cells, [(0, 0.5), (4, 0.6)])
        self.assertEqual(methylation_cells, [(0, 0.1), (4, 0.2)])

    def test_values_on_bin_edges(self):
        purity_cells, methylation_cells = self.extract(
            "0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.99,1.0:0.01,0.03")
        self.assertEqual(purity_cells, [(10, 1.0), (12, 1.0)])
        self.assertEqual(methylation_cells, [(10, 0.0), (12, 0.04)])

    def test_nan_purity_raises(self):
        with self.assertRaises(ValueError):
            self.extract("0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):nan,0.88:0.1,0.2")


class ParseVcfAndComputeDistributionsTests(unittest.TestCase):

    def test_cells_are_counted_into_every_stratum_of_each_included_sample(self):
        vcf_lines = [
            "##fileformat=VCFv4.2",
            "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                       "SAMPLE1", "SAMPLE2", "SAMPLE3"]),
            "\t".join(["chr21", "100", ".", "A", "<ALT>", ".", ".",
                       "TRID=21-100-130-CAG;END=130;MOTIFS=CAG;STRUC=<TR:21-100-130-CAG>",
                       "GT:AL:ALLR:SD:MC:MS:AP:AM",
                       "0/1:30,33:30-30,33-33:5,5:10,11:.,.:0.95,0.9:0.1,0.2",
                       "0/0:30,30:30-30,30-30:5,5:10,10:.,.:0.95,0.95:.,.",
                       "0/0:30,30:30-30,30-30:5,5:10,10:.,.:0.95,0.95:0.5,0.5"]),
        ]
        sample_index_to_strata = {
            0: ["", "AFR_female", "AFR", "female"],
            1: ["", "EUR_male", "EUR", "male"],
        }
        with tempfile.TemporaryDirectory() as temp_dir:
            vcf_path = Path(temp_dir) / "example.vcf"
            vcf_path.write_text("\n".join(vcf_lines) + "\n")
            results = list(parse_vcf_and_compute_distributions(vcf_path, sample_index_to_strata))

        self.assertEqual(len(results), 1)
        locus_ids, interval, vc, trid, purity_counters, methylation_counters = results[0]
        self.assertEqual(locus_ids, ["21-100-130-CAG"])
        self.assertEqual(interval, "21:100-130")
        self.assertEqual(vc, "")
        self.assertEqual(trid, "21-100-130-CAG")

        self.assertEqual(format_distribution(purity_counters[""]), "10/0.96:3,11/0.9:1")
        self.assertEqual(format_distribution(purity_counters["AFR"]), "10/0.96:1,11/0.9:1")
        self.assertEqual(format_distribution(purity_counters["EUR_male"]), "10/0.96:2")
        self.assertEqual(format_distribution(methylation_counters[""]), "10/0.1:1,11/0.2:1")
        self.assertEqual(format_distribution(methylation_counters["female"]), "10/0.1:1,11/0.2:1")
        self.assertNotIn("EUR", methylation_counters)


if __name__ == "__main__":
    unittest.main()
