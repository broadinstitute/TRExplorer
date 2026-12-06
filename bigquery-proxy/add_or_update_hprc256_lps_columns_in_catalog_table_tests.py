import io
import unittest

from add_or_update_hprc256_lps_columns_in_catalog_table import compare_catalog_table_rows_with_new_values, \
    get_hprc256_lps_column_values, list_problems_that_stop_the_fill
from global_constants import HPRC256_LPS_COLUMN_NAMES

TYMS_LOCUS_ID = "18-666891-667632-GATGGT"


def make_lookup_record(**values):
    """Returns a parse_allele_histograms_from_tsv lookup record with the strict-lps values of TYMS (2026-12-05), with
    made-up ranks, overridden by values."""
    return {
        "locus_id": TYMS_LOCUS_ID,
        "allele_size_histogram": "4x:2,5x:25,6x:197,7x:153,8x:75,9x:48,10x:7,11x:5",
        "biallelic_histogram": "4/6:1,5/6:12,6/6:33",
        "min_allele": 4, "mode_allele": 6, "stdev": 1.19, "median": 7.0, "99th_percentile": 10.0, "max_allele": 11,
        "unique_allele_lengths": 8, "num_called_alleles": 512,
        "stdev_rank_by_motif": 3, "stdev_rank_total_number_by_motif": 40, "stdev_rank_percentile": 0.95,
        # The shorter alleles' min, mode, stdev, median, 99th percentile, max and number of called alleles
        "short_allele_statistics": "4\t6\t0.79\t6.0\t9.0\t9\t256",
        "narrowest_interval": "18:666891-667632",
        "num_intervals_that_include_this_locus_id": 1,
        **values,
    }


def make_table_row(locus_id, column_values, narrowest_interval, num_intervals):
    """Returns a catalog table row like the ones iterate_over_hprc256_columns_of_catalog_table yields, as a dict."""
    return {"LocusId": locus_id, "HPRC256_NarrowestInterval": narrowest_interval,
            "HPRC256_NumIntervalsThatIncludeThisLocusId": num_intervals, **column_values}


class GetHprc256LpsColumnValuesTests(unittest.TestCase):

    def test_returns_the_28_columns_in_order_with_none_for_missing_and_empty_values(self):
        column_values = get_hprc256_lps_column_values(make_lookup_record(allele_size_histogram=""), 7)
        self.assertEqual(list(column_values), HPRC256_LPS_COLUMN_NAMES)
        self.assertIsNone(column_values["HPRC256_AlleleHistogram"])
        self.assertIsNone(column_values["HPRC256_HemiAlleleMax"])
        self.assertEqual(column_values["HPRC256_ReferenceLPSRepeatCount"], 7)
        self.assertEqual(column_values["HPRC256_ShortAlleleNumCalledAlleles"], 256)
        self.assertEqual(column_values["HPRC256_ModeAllele"], 6)


class CompareCatalogTableRowsWithNewValuesTests(unittest.TestCase):

    def setUp(self):
        self.hprc256_lookup = {
            TYMS_LOCUS_ID: make_lookup_record(),
            "1-100-130-CAG": make_lookup_record(locus_id="1-100-130-CAG", narrowest_interval="1:100-130",
                                                mode_allele=10),
            "1-200-230-CAG": make_lookup_record(locus_id="1-200-230-CAG", narrowest_interval="1:190-240",
                                                num_intervals_that_include_this_locus_id=2),
            # Not in the table
            "1-900-930-CAG": make_lookup_record(locus_id="1-900-930-CAG", narrowest_interval="1:900-930"),
        }
        self.reference_lps_repeat_count_by_locus = {
            TYMS_LOCUS_ID: 7, "1-100-130-CAG": 10, "1-200-230-CAG": 10, "1-900-930-CAG": 10}
        # TYMS's trgt-lps values (2026-12-02), where the reference allele's value was 20
        trgt_lps_values = dict(get_hprc256_lps_column_values(self.hprc256_lookup[TYMS_LOCUS_ID], 20), **{
            "HPRC256_AlleleHistogram": "18x:76,19x:54,20x:91", "HPRC256_ModeAllele": 20, "HPRC256_Median": 20.0,
            "HPRC256_MaxAllele": 32, "HPRC256_Stdev": 3.16})
        self.values_of_1_100_130_cag = get_hprc256_lps_column_values(self.hprc256_lookup["1-100-130-CAG"], 10)
        self.table_rows = [
            make_table_row(TYMS_LOCUS_ID, trgt_lps_values, "18:666891-667632", 1),
            # The same values as in the TSV
            make_table_row("1-100-130-CAG", self.values_of_1_100_130_cag, "1:100-130", 1),
            # Another interval than in the TSV
            make_table_row("1-200-230-CAG", get_hprc256_lps_column_values(self.hprc256_lookup["1-200-230-CAG"], 10),
                           "1:200-230", 1),
            # Values (e.g. from the catalog JSON) but no interval and no row in the TSV
            make_table_row("1-300-330-CAG", self.values_of_1_100_130_cag, None, None),
            # No values and no row in the TSV
            make_table_row("1-400-430-CAG", dict.fromkeys(HPRC256_LPS_COLUMN_NAMES), None, None),
        ]

    def compare(self, staging_tsv_file=None):
        return compare_catalog_table_rows_with_new_values(
            self.table_rows, self.hprc256_lookup, self.reference_lps_repeat_count_by_locus, staging_tsv_file)

    def test_counts(self):
        self.assertEqual(dict(self.compare()["counts"]), {
            "table_rows": 5,
            "loci_to_write": 3,
            "loci_whose_interval_differs": 1,
            "loci_that_would_be_set_to_null": 1,
            "loci_with_a_changed_value": 2,
            # TYMS (20 and 20), 1-100-130-CAG (10 and 10), 1-200-230-CAG (6 and 10) and 1-300-330-CAG (10 and 10)
            "loci_with_a_mode_allele_and_a_reference_lps_before": 4,
            "loci_where_the_mode_allele_equals_the_reference_lps_before": 3,
            # TYMS (6 and 7), 1-100-130-CAG (10 and 10) and 1-200-230-CAG (6 and 10)
            "loci_with_a_mode_allele_and_a_reference_lps_after": 3,
            "loci_where_the_mode_allele_equals_the_reference_lps_after": 1,
        })

    def test_examples(self):
        comparison = self.compare()
        self.assertEqual(comparison["examples_of_loci_whose_interval_differs"],
                         [("1-200-230-CAG", ("1:200-230", 1), ("1:190-240", 2))])
        self.assertEqual(comparison["examples_of_loci_that_would_be_set_to_null"], ["1-300-330-CAG"])

    def test_counts_by_column(self):
        comparison = self.compare()
        columns_that_change_at_tyms = {"HPRC256_AlleleHistogram", "HPRC256_ModeAllele", "HPRC256_Median",
                                       "HPRC256_MaxAllele", "HPRC256_Stdev", "HPRC256_ReferenceLPSRepeatCount"}
        self.assertEqual(comparison["num_changed_values_by_column"], {
            # Each column that has a value at 1-300-330-CAG changes there (to NULL)
            column_name: (column_name in columns_that_change_at_tyms)
            + (self.values_of_1_100_130_cag[column_name] is not None)
            for column_name in HPRC256_LPS_COLUMN_NAMES})
        self.assertEqual(comparison["num_values_to_write_by_column"], {
            column_name: 0 if column_name.startswith("HPRC256_HemiAllele") else 3
            for column_name in HPRC256_LPS_COLUMN_NAMES})

    def test_writes_the_staging_tsv_rows_of_the_table_loci_that_the_tsv_has(self):
        staging_tsv_file = io.StringIO()
        self.compare(staging_tsv_file)
        lines = staging_tsv_file.getvalue().split("\n")
        self.assertEqual(lines[0].split("\t"), ["LocusId"] + HPRC256_LPS_COLUMN_NAMES)
        self.assertEqual([line.split("\t", 1)[0] for line in lines[1:]],
                         [TYMS_LOCUS_ID, "1-100-130-CAG", "1-200-230-CAG", ""])
        # The values as the declared types write them, with an empty value for NULL
        self.assertEqual(lines[1].split("\t"), [
            TYMS_LOCUS_ID, "4x:2,5x:25,6x:197,7x:153,8x:75,9x:48,10x:7,11x:5", "4/6:1,5/6:12,6/6:33",
            "4", "6", "1.19", "7.0", "10.0", "11", "9.0", "9", "", "", "4", "6", "0.79", "6.0", "256",
            "", "", "", "", "", "8", "512", "3", "40", "0.95", "7"])


class ListProblemsThatStopTheFillTests(unittest.TestCase):

    def test_an_interval_difference_always_stops_the_fill_and_setting_loci_to_null_unless_allowed(self):
        def make_comparison(**counts):
            return {"counts": {"loci_whose_interval_differs": 0, "loci_that_would_be_set_to_null": 0, **counts}}

        self.assertEqual(list_problems_that_stop_the_fill(make_comparison(), False), [])
        for allow_setting_loci_without_a_tsv_row_to_null in False, True:
            self.assertEqual(len(list_problems_that_stop_the_fill(
                make_comparison(loci_whose_interval_differs=1), allow_setting_loci_without_a_tsv_row_to_null)), 1)
        self.assertEqual(len(list_problems_that_stop_the_fill(
            make_comparison(loci_that_would_be_set_to_null=2), False)), 1)
        self.assertEqual(list_problems_that_stop_the_fill(make_comparison(loci_that_would_be_set_to_null=2), True), [])


if __name__ == "__main__":
    unittest.main()
