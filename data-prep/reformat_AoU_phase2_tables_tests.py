import pathlib
import tempfile
import unittest

import pandas as pd

from reformat_AoU_phase2_tables import add_short_and_hemizygous_allele_columns, assign_lps_rows_to_loci, \
    assign_total_length_rows_to_loci, compute_trid_span, convert_to_repeats_and_rank_stdev_by_motif, \
    read_table_without_duplicate_rows


def lps_row(trid, lps_motif, n_motif, std=1.0, size=30.0):
    return {"TRID": trid, "LPS_Motif": lps_motif, "N_motif": n_motif, "0thPercentile": size, "50thPercentile": size,
            "99thPercentile": size, "100thPercentile": size, "mode": size, "std": std}


def length_row(trid, n=10, std=1.0, size=30.0):
    return {"TRID": trid, "N": n, "0thPercentile": size, "50thPercentile": size, "99thPercentile": size,
            "100thPercentile": size, "mode": size, "std": std}


class ReadTableWithoutDuplicateRowsTests(unittest.TestCase):

    def test_exact_copies_are_dropped_and_the_smallest_tied_mode_is_kept(self):
        rows = [length_row("1-100-120-CA", size=30.0), length_row("1-100-120-CA", size=30.0),
                {**length_row("1-200-220-CA"), "mode": 40}, {**length_row("1-200-220-CA"), "mode": 20},
                {**length_row("1-300-320-CA", std=2.0), "mode": 40}, {**length_row("1-300-320-CA", std=3.0), "mode": 20}]
        with tempfile.TemporaryDirectory() as temp_dir:
            path = pathlib.Path(temp_dir) / "table.txt.gz"
            pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
            df = read_table_without_duplicate_rows(path, list(rows[0]))
        self.assertEqual(list(df["TRID"]), ["1-100-120-CA", "1-200-220-CA", "1-300-320-CA", "1-300-320-CA"])
        self.assertEqual(df.loc[df["TRID"] == "1-200-220-CA", "mode"].tolist(), [20])
        # rows that differ in more than the mode are both kept, for the callers to handle
        self.assertEqual(sorted(df.loc[df["TRID"] == "1-300-320-CA", "std"]), [2.0, 3.0])


class ComputeTridSpanTests(unittest.TestCase):

    def test_single_locus_and_cluster(self):
        self.assertEqual(compute_trid_span("1-100-120-CA"), 20)
        self.assertEqual(compute_trid_span("1-100-120-CA,1-118-150-T"), 50)


class AssignLpsRowsToLociTests(unittest.TestCase):
    """The motif matching and majority rule are tested in AoU_LPS_row_to_locus_assignment_tests.py."""

    def assign(self, rows, called_alleles_by_trid):
        return assign_lps_rows_to_loci(pd.DataFrame(rows), pd.Series(called_alleles_by_trid))

    def test_row_is_assigned_to_its_locus_with_the_number_of_called_alleles(self):
        result = self.assign([lps_row("1-100-120-AC,1-130-140-T", "CA", 9)], {"1-100-120-AC,1-130-140-T": 10})
        self.assertEqual(list(result["LocusId"]), ["1-100-120-AC"])
        self.assertEqual(list(result["NumCalledAlleles"]), [10])

    def test_row_without_a_stdev_is_dropped(self):
        result = self.assign([lps_row("1-100-120-CA", "CA", 9, std=float("nan"))], {"1-100-120-CA": 10})
        self.assertEqual(len(result), 0)

    def test_narrowest_trid_is_used(self):
        result = self.assign([lps_row("1-100-120-CA,1-130-140-T", "CA", 9, size=40.0),
                              lps_row("1-100-120-CA", "CA", 9, size=20.0)],
                             {"1-100-120-CA,1-130-140-T": 10, "1-100-120-CA": 10})
        self.assertEqual(list(result["TRID"]), ["1-100-120-CA"])
        self.assertEqual(list(result["50thPercentile"]), [20.0])

    def test_locus_with_different_rows_in_two_trids_of_the_same_span_is_dropped(self):
        result = self.assign([lps_row("1-100-120-CA,1-130-140-T", "CA", 9, std=1.0),
                              lps_row("1-100-120-CA,1-125-130-G,1-130-140-T", "CA", 9, std=2.0)],
                             {"1-100-120-CA,1-130-140-T": 10, "1-100-120-CA,1-125-130-G,1-130-140-T": 10})
        self.assertEqual(len(result), 0)

    def test_own_trid_is_used_over_a_cluster_of_the_same_span(self):
        # The cluster's loci span 1-100 to 1-120, the same as the locus itself
        result = self.assign([lps_row("1-105-110-G,1-100-120-CA", "CA", 9, std=1.0),
                              lps_row("1-100-120-CA", "CA", 9, std=2.0)],
                             {"1-105-110-G,1-100-120-CA": 10, "1-100-120-CA": 10})
        self.assertEqual(list(result["TRID"]), ["1-100-120-CA"])
        self.assertEqual(list(result["std"]), [2.0])

    def test_locus_with_two_different_rows_in_its_trid_is_dropped(self):
        result = self.assign([lps_row("1-100-120-CA", "CA", 9, std=1.0), lps_row("1-100-120-CA", "CA", 9, std=2.0)],
                             {"1-100-120-CA": 10})
        self.assertEqual(len(result), 0)


class AssignTotalLengthRowsToLociTests(unittest.TestCase):

    def test_locus_in_a_cluster_gets_the_narrowest_cluster(self):
        result = assign_total_length_rows_to_loci(pd.DataFrame([
            length_row("1-100-120-CA", size=20.0),
            length_row("1-100-120-CA,1-130-140-T", size=40.0),
            length_row("1-50-60-G,1-100-120-CA,1-130-140-T", size=90.0),
        ])).set_index("LocusId")
        self.assertEqual(result.loc["1-100-120-CA", "TRID"], "1-100-120-CA,1-130-140-T")
        self.assertEqual(result.loc["1-130-140-T", "TRID"], "1-100-120-CA,1-130-140-T")
        self.assertEqual(result.loc["1-50-60-G", "TRID"], "1-50-60-G,1-100-120-CA,1-130-140-T")
        self.assertEqual(result.loc["1-100-120-CA", "NumCalledAlleles"], 10)

    def test_locus_whose_narrowest_clusters_disagree_gets_nothing(self):
        # Both clusters span 1-100 to 1-140
        result = assign_total_length_rows_to_loci(pd.DataFrame([
            length_row("1-100-120-CA,1-130-140-T", size=40.0),
            length_row("1-100-120-CA,1-125-130-G,1-130-140-T", size=44.0),
        ]))
        self.assertNotIn("1-100-120-CA", set(result["LocusId"]))
        self.assertNotIn("1-130-140-T", set(result["LocusId"]))
        self.assertEqual(list(result["LocusId"]), ["1-125-130-G"])

    def test_narrowest_clusters_with_the_same_statistics_give_one_row(self):
        result = assign_total_length_rows_to_loci(pd.DataFrame([
            length_row("1-100-120-CA,1-130-140-T", size=40.0),
            length_row("1-100-120-CA,1-125-130-G,1-130-140-T", size=40.0),
        ])).set_index("LocusId")
        self.assertEqual(result.loc["1-100-120-CA", "TRID"], "1-100-120-CA,1-125-130-G,1-130-140-T")

    def test_narrowest_clusters_whose_stdevs_differ_only_in_the_last_digits_give_one_row(self):
        result = assign_total_length_rows_to_loci(pd.DataFrame([
            length_row("1-100-120-CA,1-130-140-T", std=0.4885995078912319),
            length_row("1-100-120-CA,1-125-130-G,1-130-140-T", std=0.4885995078912349),
        ]))
        self.assertIn("1-100-120-CA", set(result["LocusId"]))

    def test_locus_in_no_cluster_gets_its_own_trid(self):
        result = assign_total_length_rows_to_loci(pd.DataFrame([length_row("1-100-120-CA")]))
        self.assertEqual(list(result["TRID"]), ["1-100-120-CA"])

    def test_two_different_rows_for_one_trid_raise(self):
        with self.assertRaises(ValueError):
            assign_total_length_rows_to_loci(pd.DataFrame([length_row("1-100-120-CA", std=1.0),
                                                           length_row("1-100-120-CA", std=2.0)]))


class ConvertToRepeatsAndRankStdevByMotifTests(unittest.TestCase):

    def test_sizes_are_divided_by_the_motif_length_and_rounded_down(self):
        result = convert_to_repeats_and_rank_stdev_by_motif(pd.DataFrame([{
            "LocusId": "1-100-130-CAG", "Motif": "CAG", "TRID": "1-100-130-CAG", "NumCalledAlleles": 10,
            "0thPercentile": 7.0, "50thPercentile": 31.0, "99thPercentile": 44.9, "100thPercentile": 60.0,
            "mode": 30, "std": 3.0}]))
        row = result.iloc[0]
        self.assertEqual((row["MinAllele"], row["ModeAllele"], row["Median"], row["99thPercentile"], row["MaxAllele"]),
                         (2, 10, 10.0, 14.0, 20))
        self.assertAlmostEqual(row["Stdev"], 1.0)

    def test_stdev_is_ranked_among_loci_with_the_same_canonical_motif(self):
        rows = [{"LocusId": locus_id, "Motif": motif, "TRID": locus_id, "NumCalledAlleles": 10,
                 "0thPercentile": 6.0, "50thPercentile": 6.0, "99thPercentile": 6.0, "100thPercentile": 6.0,
                 "mode": 6, "std": std}
                for locus_id, motif, std in [("1-1-7-CA", "CA", 2.0), ("1-10-16-TG", "TG", 4.0),
                                             ("1-20-26-AC", "AC", 2.0), ("1-30-36-AAT", "AAT", 1.0)]]
        result = convert_to_repeats_and_rank_stdev_by_motif(pd.DataFrame(rows)).set_index("LocusId")
        self.assertEqual(result.loc["1-10-16-TG", "StdevRankByMotif"], 1)
        # tied loci share the better rank
        self.assertEqual(result.loc["1-1-7-CA", "StdevRankByMotif"], 2)
        self.assertEqual(result.loc["1-20-26-AC", "StdevRankByMotif"], 2)
        self.assertEqual(result.loc["1-1-7-CA", "StdevRankTotalNumberByMotif"], 3)
        self.assertAlmostEqual(result.loc["1-10-16-TG", "StdevRankPercentile"], 1.0)
        self.assertAlmostEqual(result.loc["1-1-7-CA", "StdevRankPercentile"], 2 / 3)
        self.assertEqual(result.loc["1-30-36-AAT", "StdevRankTotalNumberByMotif"], 1)

    def test_stdevs_that_differ_only_in_the_last_digits_get_the_same_rank(self):
        rows = [{"LocusId": locus_id, "Motif": "A", "TRID": locus_id, "NumCalledAlleles": 10,
                 "0thPercentile": 15.0, "50thPercentile": 16.0, "99thPercentile": 16.0, "100thPercentile": 16.0,
                 "mode": 16, "std": std}
                for locus_id, std in [("1-1-16-A", 0.0208969234286), ("1-20-35-A", 0.0208969234289),
                                      ("1-40-55-A", 0.01)]]
        result = convert_to_repeats_and_rank_stdev_by_motif(pd.DataFrame(rows)).set_index("LocusId")
        self.assertEqual(result.loc["1-1-16-A", "StdevRankByMotif"], 1)
        self.assertEqual(result.loc["1-20-35-A", "StdevRankByMotif"], 1)
        self.assertEqual(result.loc["1-40-55-A", "StdevRankByMotif"], 3)

    def test_variation_cluster_span_is_set_only_for_rows_from_a_cluster(self):
        rows = [{"LocusId": locus_id, "Motif": "CA", "TRID": trid, "NumCalledAlleles": 10,
                 "0thPercentile": 6.0, "50thPercentile": 6.0, "99thPercentile": 6.0, "100thPercentile": 6.0,
                 "mode": 6, "std": 1.0}
                for locus_id, trid in [("1-100-120-CA", "1-100-120-CA,1-130-140-CA"),
                                       ("1-130-140-CA", "1-100-120-CA,1-130-140-CA"), ("1-300-320-CA", "1-300-320-CA")]]
        result = convert_to_repeats_and_rank_stdev_by_motif(pd.DataFrame(rows)).set_index("LocusId")
        self.assertEqual(result.loc["1-100-120-CA", "VariationClusterSpan"], "1:100-140")
        self.assertEqual(result.loc["1-130-140-CA", "VariationClusterSpan"], "1:100-140")
        self.assertIsNone(result.loc["1-300-320-CA", "VariationClusterSpan"])


class AddShortAndHemizygousAlleleColumnsTests(unittest.TestCase):

    def add(self, short_allele_rows):
        per_locus = pd.DataFrame([
            {"LocusId": "1-100-130-CAG", "Motif": "CAG", "TRID": "1-100-130-CAG"},
            {"LocusId": "1-200-210-A", "Motif": "A", "TRID": "1-190-199-T,1-200-210-A"},
            {"LocusId": "X-100-130-CAG", "Motif": "CAG", "TRID": "X-100-130-CAG"},
            {"LocusId": "1-300-330-CAG", "Motif": "CAG", "TRID": "1-300-330-CAG"},
        ])
        rows = [{"TRID": trid, "N": n, "0thPercentile": 7.0, "50thPercentile": 31.0, "99thPercentile": p99,
                 "100thPercentile": p100, "mode": 30, "std": 3.0}
                for trid, n, p99, p100 in short_allele_rows]
        return add_short_and_hemizygous_allele_columns(per_locus, pd.DataFrame(rows)).set_index("LocusId")

    def test_every_statistic_is_converted_to_repeats(self):
        result = self.add([("1-100-130-CAG", 1145, 44.5, 60.0), ("X-100-130-CAG", 396, 31.0, 33.0)])
        autosomal = result.loc["1-100-130-CAG"]
        self.assertEqual((autosomal["ShortAlleleMin"], autosomal["ShortAlleleMode"], autosomal["ShortAlleleMedian"],
                          autosomal["ShortAllele99thPercentile"], autosomal["ShortAlleleMax"],
                          autosomal["ShortAlleleNumCalledAlleles"]), (2, 10, 10.0, 14.0, 20, 1145))
        self.assertAlmostEqual(autosomal["ShortAlleleStdev"], 1.0)
        self.assertTrue(pd.isna(autosomal["HemiAlleleMin"]))
        # on chrX the shorter-allele table holds the male calls, so the hemizygous columns repeat them
        chrx = result.loc["X-100-130-CAG"]
        self.assertEqual((chrx["HemiAlleleMin"], chrx["HemiAlleleMode"], chrx["HemiAlleleMedian"],
                          chrx["HemiAlleleNumCalledAlleles"]), (2, 10, 10.0, 396))
        self.assertAlmostEqual(chrx["HemiAlleleStdev"], 1.0)

    def test_values_come_from_the_locus_trid_in_repeats_and_hemizygous_ones_only_on_chrX_and_chrY(self):
        result = self.add([("1-100-130-CAG", 1145, 44.5, 60.0), ("1-190-199-T,1-200-210-A", 1145, 12.0, 15.0),
                           ("X-100-130-CAG", 396, 31.0, 33.0)])
        self.assertEqual((result.loc["1-100-130-CAG", "ShortAllele99thPercentile"],
                          result.loc["1-100-130-CAG", "ShortAlleleMax"]), (14.0, 20))
        self.assertEqual(result.loc["1-200-210-A", "ShortAlleleMax"], 15)
        self.assertTrue(pd.isna(result.loc["1-100-130-CAG", "HemiAllele99thPercentile"]))
        self.assertTrue(pd.isna(result.loc["1-100-130-CAG", "HemiAlleleMax"]))
        self.assertEqual((result.loc["X-100-130-CAG", "HemiAllele99thPercentile"],
                          result.loc["X-100-130-CAG", "HemiAlleleMax"]), (10.0, 11))
        self.assertEqual(result.loc["X-100-130-CAG", "ShortAlleleMax"], 11)
        # no row for this TRID
        self.assertTrue(pd.isna(result.loc["1-300-330-CAG", "ShortAlleleMax"]))

    def test_rows_counting_more_alleles_than_samples_or_conflicting_are_left_out(self):
        result = self.add([("1-100-130-CAG", 12269, 44.5, 60.0), ("X-100-130-CAG", 397, 31.0, 33.0),
                           ("1-190-199-T,1-200-210-A", 1145, 12.0, 15.0),
                           ("1-190-199-T,1-200-210-A", 1145, 12.0, 16.0)])
        self.assertTrue(result["ShortAlleleMax"].isna().all())


if __name__ == "__main__":
    unittest.main()
