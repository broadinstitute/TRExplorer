import collections
import unittest

from check_HPRC256_lps_values_against_lps_recomputed_from_allele_sequences import compare_row

# The record's POS (4) is the 1-based position of its padding base, the G at 0-based position 3, which adds no copy of
# CAG in front of the alleles
REFERENCE = {"chr1": "NNNG" + "CAG" * 5 + "NNNN"}

# Allele 0 is the reference allele (5 CAG copies), allele 1 has 4 copies and then CTG
UNIQUE_ALLELES = "CAGCAGCAGCAGCAG|CAG,CAG,CAG,CAG,CAG|3|1;CAGCAGCAGCAGCTG|CAG,CAG,CAG,CAG,CTG|1|0"


def make_line(per_sample_entries, unique_alleles=UNIQUE_ALLELES):
    """Returns a row of the per-sample data file for the locus 1-4-19-CAG genotyped on its own."""
    return "\t".join(["1", "4", "19", "1-4-19-CAG", "1:4-19", "", "1-4-19-CAG", per_sample_entries, unique_alleles])


class CompareRowTests(unittest.TestCase):

    def test_stored_values_equal_to_the_recomputed_lps(self):
        examples = collections.defaultdict(list)
        tallies, reference_allele_row = compare_row(
            make_line("00|EUR|XX|5,4|5,5|0,1||;01|AFR|XY|5|5|0||;02|EAS|XX|.|.|.||"), REFERENCE, 5, examples)
        self.assertEqual(tallies[("without padding base", "all", 0)], 3)
        self.assertEqual(tallies[("with padding base", "all", 0)], 3)
        self.assertEqual(tallies["sample_alleles_that_differ_without_padding_base"], 0)
        self.assertEqual(tallies[("rows", "standalone")], 1)
        self.assertEqual(dict(examples), {})
        # (LocusId, interval, record type, reference allele length, LPS without and with the padding base, stored
        # value, number of sample alleles that are the reference allele)
        self.assertEqual(reference_allele_row, ("1-4-19-CAG", "1:4-19", "standalone", 15, 5, 5, 5, 2))

    def test_a_stored_value_that_differs_is_counted_and_kept_as_an_example(self):
        examples = collections.defaultdict(list)
        tallies, _ = compare_row(make_line("00|EUR|XX|5,7|5,5|0,1||"), REFERENCE, 5, examples)
        self.assertEqual(tallies[("without padding base", "all", 3)], 1)
        self.assertEqual(tallies["sample_alleles_that_differ_without_padding_base"], 1)
        self.assertEqual(tallies[("rows with an allele that differs without the padding base", "standalone")], 1)
        self.assertEqual(examples[3], [(3, "1-4-19-CAG", "1:4-19", "00", 7, 4, 4, "G", 15, "CAGCAGCAGCAGCTG")])

    def test_a_padding_base_that_would_add_a_copy_is_tallied_only_with_the_padding_base(self):
        # The padding base G and an allele that starts with AG make one more GAG copy
        tallies, _ = compare_row(
            "\t".join(["1", "4", "13", "1-4-13-GAG", "1:4-13", "", "1-4-13-GAG", "00|EUR|XX|2|9|0||",
                       "AGGAGGAGC|AGG,AGG,AGC|1|1"]), REFERENCE, 5, collections.defaultdict(list))
        self.assertEqual(tallies[("without padding base", "all", 0)], 1)
        self.assertEqual(tallies[("with padding base", "all", -1)], 1)
        self.assertEqual(tallies["sample_alleles_that_differ_without_padding_base"], 0)

    def test_carriers_of_the_reference_allele_with_different_values_raise_an_error(self):
        with self.assertRaises(ValueError):
            compare_row(make_line("00|EUR|XX|5|5|0||;01|AFR|XY|6|5|0||"), REFERENCE, 5, collections.defaultdict(list))

    def test_a_row_without_allele_sequences_is_counted(self):
        tallies, reference_allele_row = compare_row(make_line("00|EUR|XX|5|5|||", unique_alleles=""), REFERENCE, 5,
                                                    collections.defaultdict(list))
        self.assertEqual(dict(tallies), {"rows_without_allele_sequences": 1})
        self.assertIsNone(reference_allele_row)


if __name__ == "__main__":
    unittest.main()
