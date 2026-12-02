import unittest

import pandas as pd

from AoU_LPS_row_to_locus_assignment import assign_lps_rows_to_the_loci_with_their_motif, \
    compute_variation_cluster_span, explode_trids_into_loci


class ExplodeTridsIntoLociTests(unittest.TestCase):

    def test_cluster_gives_one_row_per_locus_with_its_motif(self):
        df = explode_trids_into_loci(pd.DataFrame([{"TRID": "1-100-120-CA,1-130-140-T"}]))
        self.assertEqual(list(df["LocusId"]), ["1-100-120-CA", "1-130-140-T"])
        self.assertEqual(list(df["Motif"]), ["CA", "T"])

    def test_malformed_locus_raises(self):
        with self.assertRaises(ValueError):
            explode_trids_into_loci(pd.DataFrame([{"TRID": "1-100-120"}]))


class ComputeVariationClusterSpanTests(unittest.TestCase):

    def test_cluster_spans_from_its_first_locus_start_to_its_last_locus_end(self):
        self.assertEqual(compute_variation_cluster_span("4-100-120-CA,4-90-110-T,4-130-145-G"), "4:90-145")

    def test_single_locus_has_no_span(self):
        self.assertIsNone(compute_variation_cluster_span("4-100-120-CA"))


class AssignLpsRowsToTheLociWithTheirMotifTests(unittest.TestCase):

    def assign(self, rows, called_alleles_by_trid):
        return assign_lps_rows_to_the_loci_with_their_motif(
            pd.DataFrame(rows, columns=["TRID", "LPS_Motif", "N_motif"]), pd.Series(called_alleles_by_trid))

    def test_row_goes_to_the_cluster_locus_with_the_same_motif_on_the_same_strand(self):
        # TG is the reverse complement of CA, which describes a neighbouring run, so it isn't assigned
        result = self.assign([("1-100-120-AC,1-130-140-T", "CA", 9), ("1-200-220-CA", "TG", 9)],
                             {"1-100-120-AC,1-130-140-T": 10, "1-200-220-CA": 10})
        self.assertEqual(list(result["LocusId"]), ["1-100-120-AC"])
        self.assertEqual(list(result["Motif"]), ["AC"])
        self.assertEqual(list(result["NumCalledAlleles"]), [10])

    def test_row_matching_two_loci_of_its_cluster_goes_to_both(self):
        result = self.assign([("1-100-120-CA,1-130-140-AC,1-150-160-T", "CA", 9)],
                             {"1-100-120-CA,1-130-140-AC,1-150-160-T": 10})
        self.assertEqual(list(result["LocusId"]), ["1-100-120-CA", "1-130-140-AC"])

    def test_row_covering_half_of_the_alleles_or_fewer_is_dropped(self):
        result = self.assign([("1-100-120-CA", "CA", 5), ("1-200-220-CA", "CA", 6)],
                             {"1-100-120-CA": 10, "1-200-220-CA": 10})
        self.assertEqual(list(result["LocusId"]), ["1-200-220-CA"])

    def test_rows_keep_their_input_order_and_columns(self):
        rows = [("1-300-320-CA", "CA", 9), ("1-100-120-CA,1-200-220-T", "T", 9)]
        result = self.assign(rows, {"1-300-320-CA": 10, "1-100-120-CA,1-200-220-T": 10})
        self.assertEqual(list(result["LocusId"]), ["1-300-320-CA", "1-200-220-T"])
        self.assertEqual(list(result.columns), ["TRID", "LPS_Motif", "N_motif", "LocusId", "Motif", "NumCalledAlleles"])

    def test_trid_without_called_alleles_raises(self):
        with self.assertRaises(ValueError):
            self.assign([("1-100-120-CA", "CA", 9)], {"1-200-220-CA": 10})

    def test_trid_with_two_numbers_of_called_alleles_raises(self):
        called_alleles_by_trid = pd.Series([10, 12], index=["1-100-120-CA", "1-100-120-CA"])
        with self.assertRaises(ValueError):
            assign_lps_rows_to_the_loci_with_their_motif(
                pd.DataFrame([("1-100-120-CA", "CA", 9)], columns=["TRID", "LPS_Motif", "N_motif"]),
                called_alleles_by_trid)


if __name__ == "__main__":
    unittest.main()
