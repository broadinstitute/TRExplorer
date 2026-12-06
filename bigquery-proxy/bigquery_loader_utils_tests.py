import gzip
import json
import os
import tempfile
import unittest

from bigquery_loader_utils import build_fill_sql, build_staging_rows, \
    check_that_hprc256_reference_allele_trgt_lps_tsv_matches_the_per_sample_data, compute_hprc256_reference_lps_repeat_count, \
    compute_interval_span, compute_reference_lps_repeat_count_in_interval, describe_hprc256_per_sample_data_tsv, \
    read_hprc256_reference_allele_trgt_lps_values, \
    get_catalog_column_schema_fields, get_garg_2019_and_2020_column_values, get_tanudisastro_2024_column_values, \
    get_zhang_2025_column_values, parse_all_samples_distribution_column, parse_asm305_motif_frequencies_tsv, \
    convert_asm305_allele_size_values, parse_asm305_allele_size_histograms_and_statistics_tsv, \
    parse_hprc256_motif_frequencies_tsv, read_staging_rows_from_annotated_catalog_field, ASM305_STDEV_COLUMN_NAMES, \
    format_asm305_stdev_rank_values_text, rank_asm305_stdev_values_among_loci_with_the_same_motif
from global_constants import ASM305_ALLELE_SIZE_COLUMN_NAMES, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, \
    ASM305_STDEV_RANK_COLUMN_NAMES, GARG_2019_AND_2020_COLUMN_NAMES, HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES, \
    TANUDISASTRO_2024_COLUMN_NAMES, ZHANG_2025_COLUMN_NAMES


class ComputeReferenceLpsRepeatCountInIntervalTests(unittest.TestCase):

    def test_reference_lps_uses_the_interval_coordinates(self):
        chrom_sequence = "NNNN" + "AC" * 5 + "GG" + "AC" * 2
        self.assertEqual(compute_reference_lps_repeat_count_in_interval(chrom_sequence, "1:4-14", "AC"), 5)
        self.assertEqual(compute_reference_lps_repeat_count_in_interval(chrom_sequence, "1:4-10", "AC"), 3)


class ComputeHprc256ReferenceLpsRepeatCountTests(unittest.TestCase):

    CHROM_SEQUENCE = "NNNN" + "CCCTT" * 10 + "CCTT" + "CCCTT" * 3

    def test_uses_the_trgt_lps_value_of_the_reference_allele_at_the_interval(self):
        trgt_lps_values = {("1-4-71-CCCTT", "1:4-71"): 13}
        self.assertEqual(compute_hprc256_reference_lps_repeat_count(
            self.CHROM_SEQUENCE, "1:4-71", "1-4-71-CCCTT", trgt_lps_values), 13)

    def test_counts_consecutive_copies_where_there_is_no_trgt_lps_value(self):
        # Another interval of the same LocusId, and a LocusId with no value
        trgt_lps_values = {("1-4-71-CCCTT", "1:0-71"): 13}
        self.assertEqual(compute_hprc256_reference_lps_repeat_count(
            self.CHROM_SEQUENCE, "1:4-71", "1-4-71-CCCTT", trgt_lps_values), 10)
        self.assertEqual(compute_hprc256_reference_lps_repeat_count(self.CHROM_SEQUENCE, "1:4-71", "1-4-71-CCCTT", {}), 10)

    @staticmethod
    def write_reference_allele_trgt_lps_tsv(tsv_path, source_lines):
        with gzip.open(tsv_path, "wt") as tsv_file:
            tsv_file.write("".join(f"{line}\n" for line in source_lines)
                           + "LocusId\tinterval\treference_allele_strict_lps\treference_allele_trgt_lps\n"
                           "4-93448788-93448861-CCCTT\t4:93448788-93448861\t14\t13\n")

    def test_read_trgt_lps_values(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            tsv_path = os.path.join(temp_dir, "reference_allele_trgt_lps_values.tsv.gz")
            self.write_reference_allele_trgt_lps_tsv(
                tsv_path, ["##source_per_sample_data_tsv_name=per_sample.tsv.gz", "##source_per_sample_data_tsv_size_in_bytes=5"])
            self.assertEqual(read_hprc256_reference_allele_trgt_lps_values(tsv_path),
                             {("4-93448788-93448861-CCCTT", "4:93448788-93448861"): 13})

    def test_check_passes_for_a_tsv_built_from_the_per_sample_data_file(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            per_sample_data_tsv = os.path.join(temp_dir, "per_sample.tsv.gz")
            with open(per_sample_data_tsv, "w") as per_sample_data_file:
                per_sample_data_file.write("12345")
            tsv_path = os.path.join(temp_dir, "reference_allele_trgt_lps_values.tsv.gz")
            self.write_reference_allele_trgt_lps_tsv(tsv_path, describe_hprc256_per_sample_data_tsv(per_sample_data_tsv))
            self.assertEqual(describe_hprc256_per_sample_data_tsv(per_sample_data_tsv), [
                "##source_per_sample_data_tsv_name=per_sample.tsv.gz", "##source_per_sample_data_tsv_size_in_bytes=5"])
            check_that_hprc256_reference_allele_trgt_lps_tsv_matches_the_per_sample_data(tsv_path, per_sample_data_tsv)

    def test_check_stops_for_a_tsv_built_from_other_per_sample_data(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            per_sample_data_tsv = os.path.join(temp_dir, "per_sample.tsv.gz")
            with open(per_sample_data_tsv, "w") as per_sample_data_file:
                per_sample_data_file.write("12345")
            tsv_path = os.path.join(temp_dir, "reference_allele_trgt_lps_values.tsv.gz")
            # Written from a per-sample data file of another size, and from one that the TSV doesn't name
            for source_lines in (["##source_per_sample_data_tsv_name=per_sample.tsv.gz",
                                  "##source_per_sample_data_tsv_size_in_bytes=4"], []):
                self.write_reference_allele_trgt_lps_tsv(tsv_path, source_lines)
                with self.assertRaises(SystemExit):
                    check_that_hprc256_reference_allele_trgt_lps_tsv_matches_the_per_sample_data(tsv_path, per_sample_data_tsv)


class ComputeIntervalSpanTests(unittest.TestCase):

    def test_span(self):
        self.assertEqual(compute_interval_span("1:100-150"), 50)

    def test_malformed_interval_sorts_last(self):
        self.assertEqual(compute_interval_span(""), float("inf"))
        self.assertEqual(compute_interval_span("1:100"), float("inf"))


class ParseAllSamplesDistributionColumnTests(unittest.TestCase):

    def write_tsv(self, lines):
        path = os.path.join(self.temp_dir.name, "distributions.tsv.gz")
        with gzip.open(path, "wt") as f:
            f.write("\n".join(lines) + "\n")
        return path

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_pins_to_the_narrowest_interval_and_reports_the_interval_used(self):
        path = self.write_tsv([
            "locus_id\tinterval\tvc\ttrid\tAlleleSizeAndMethylationDistribution",
            "L1\t1:100-200\t\tT1\twide",
            "L1\t1:100-150\t\tT2\tnarrow",
            # L2 has no row at its pinned interval 1:300-320, so it falls back to the narrowest one it has
            "L2\t1:300-400\t\tT3\tfallback",
        ])
        lookup = parse_all_samples_distribution_column(
            path, "AlleleSizeAndMethylationDistribution",
            narrowest_interval_by_locus={"L1": "1:100-150", "L2": "1:300-320"})
        self.assertEqual(lookup, {
            "L1": {"distribution": "narrow", "interval": "1:100-150"},
            "L2": {"distribution": "fallback", "interval": "1:300-400"},
        })


class ParseHprc256MotifFrequenciesTsvTests(unittest.TestCase):

    HEADER = "\t".join(["LocusId", "interval"] + HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES)

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.temp_dir.cleanup()

    def write_tsv(self, lines):
        path = os.path.join(self.temp_dir.name, "motif_frequencies.tsv.gz")
        with gzip.open(path, "wt") as f:
            f.write("\n".join(lines) + "\n")
        return path

    def test_keeps_only_the_row_at_the_narrowest_interval_and_returns_ints_for_the_counts(self):
        path = self.write_tsv([
            self.HEADER,
            "21-39511106-39511115-TG\t21:39511100-39511200\tTG:900,TA:10,other:300\t2\t480",
            "21-39511106-39511115-TG\t21:39511106-39511115\tTG:1845,other:715\t1\t512",
        ])
        motif_frequencies_by_locus = parse_hprc256_motif_frequencies_tsv(
            path, {"21-39511106-39511115-TG": "21:39511106-39511115"})
        self.assertEqual(motif_frequencies_by_locus, {
            "21-39511106-39511115-TG": {
                "HPRC256_MotifFrequencies": "TG:1845,other:715",
                "HPRC256_NumUniqueMotifs": 1,
                "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512,
            },
        })
        values = motif_frequencies_by_locus["21-39511106-39511115-TG"]
        self.assertIsInstance(values["HPRC256_NumUniqueMotifs"], int)
        self.assertIsInstance(values["HPRC256_NumHaplotypesCountedInMotifFrequencies"], int)

    def test_skips_loci_not_in_the_map_and_loci_with_no_row_at_their_narrowest_interval(self):
        path = self.write_tsv([
            self.HEADER,
            "1-100-130-CAG\t1:100-130\tCAG:500\t1\t500",
            # not in the map
            "1-200-230-CAG\t1:200-230\tCAG:400\t1\t400",
            # its narrowest interval is 1:290-340, which has no row
            "1-300-330-CAG\t1:300-330\tCAG:300\t1\t300",
        ])
        self.assertEqual(set(parse_hprc256_motif_frequencies_tsv(
            path, {"1-100-130-CAG": "1:100-130", "1-300-330-CAG": "1:290-340"})), {"1-100-130-CAG"})

    def test_exits_on_a_duplicate_locus_id_and_interval(self):
        path = self.write_tsv([
            self.HEADER,
            "1-100-130-CAG\t1:100-130\tCAG:500\t1\t500",
            "1-100-130-CAG\t1:100-130\tCAG:400\t1\t400",
        ])
        with self.assertRaises(SystemExit):
            parse_hprc256_motif_frequencies_tsv(path, {"1-100-130-CAG": "1:100-130"})

    def test_exits_on_a_wrong_header(self):
        path = self.write_tsv([
            "LocusId\tinterval\tHPRC256_MotifFrequencies\tHPRC256_NumUniqueMotifs",
            "1-100-130-CAG\t1:100-130\tCAG:500\t1",
        ])
        with self.assertRaises(SystemExit):
            parse_hprc256_motif_frequencies_tsv(path, {"1-100-130-CAG": "1:100-130"})


class ParseAsm305MotifFrequenciesTsvTests(unittest.TestCase):

    HEADER = "\t".join(["LocusId"] + ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES)

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.temp_dir.cleanup()

    def write_tsv(self, lines):
        path = os.path.join(self.temp_dir.name, "Asm305_motif_frequencies_by_locus.tsv.gz")
        with gzip.open(path, "wt") as f:
            f.write("\n".join(lines) + "\n")
        return path

    def test_returns_every_locus_with_ints_for_the_counts(self):
        path = self.write_tsv([
            self.HEADER,
            "21-100-109-CAG\tCAG:13\t1\t4",
            "X-300-306-A\tA:17\t1\t3",
        ])
        motif_frequencies_by_locus = parse_asm305_motif_frequencies_tsv(path)
        self.assertEqual(motif_frequencies_by_locus, {
            "21-100-109-CAG": {"Asm305_MotifFrequencies": "CAG:13", "Asm305_NumUniqueMotifs": 1,
                               "Asm305_NumHaplotypesCountedInMotifFrequencies": 4},
            "X-300-306-A": {"Asm305_MotifFrequencies": "A:17", "Asm305_NumUniqueMotifs": 1,
                            "Asm305_NumHaplotypesCountedInMotifFrequencies": 3},
        })
        self.assertIsInstance(motif_frequencies_by_locus["X-300-306-A"]["Asm305_NumUniqueMotifs"], int)

    def test_exits_on_a_duplicate_locus_id(self):
        path = self.write_tsv([self.HEADER, "21-100-109-CAG\tCAG:13\t1\t4", "21-100-109-CAG\tCAG:12\t1\t4"])
        with self.assertRaises(SystemExit):
            parse_asm305_motif_frequencies_tsv(path)

    def test_exits_on_a_wrong_header(self):
        path = self.write_tsv([
            "\t".join(["LocusId", "interval"] + ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES),
            "21-100-109-CAG\t21:100-109\tCAG:13\t1\t4",
        ])
        with self.assertRaises(SystemExit):
            parse_asm305_motif_frequencies_tsv(path)


class ParseAsm305AlleleSizeHistogramsAndStatisticsTsvTests(unittest.TestCase):

    # The 48 values of 1-14665-14682-G in the real TSV, in the order of ASM305_ALLELE_SIZE_COLUMN_NAMES (the male-only
    # HemiAllele* values are empty, as at every autosomal locus)
    AUTOSOMAL_VALUES = (
        "4x:1,6x:1,7x:20\t4/7:1,6/7:1,7/7:9\t4\t7\t0.65\t7\t7\t7\t7\t7\t\t\t4\t7\t0.88\t7\t11\t\t\t\t\t\t3\t22\t"
        "17x:22\t17/17:11\t17\t17\t0.00\t17\t17\t17\t17\t17\t\t\t17\t17\t0.00\t17\t11\t\t\t\t\t\t1\t22")
    AUTOSOMAL_VALUES_BY_COLUMN = dict(zip(ASM305_ALLELE_SIZE_COLUMN_NAMES, AUTOSOMAL_VALUES.split("\t")))
    # The TSV's columns, in its order, with one more that no catalog column holds, which isn't kept
    HEADER_COLUMNS = (["LocusId"] + ASM305_ALLELE_SIZE_COLUMN_NAMES[:24] + ["Asm305_StatisticWithoutACatalogColumn"]
                      + ASM305_ALLELE_SIZE_COLUMN_NAMES[24:])
    HEADER = "\t".join(HEADER_COLUMNS)

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.temp_dir.cleanup()

    def write_tsv(self, lines):
        path = os.path.join(self.temp_dir.name, "Asm305_allele_size_histograms_and_statistics_by_locus.tsv.gz")
        with gzip.open(path, "wt") as f:
            f.write("\n".join(lines) + "\n")
        return path

    def build_row(self, locus_id, values_by_column=None, header_columns=None):
        """Returns a TSV row of the locus with the values of AUTOSOMAL_VALUES_BY_COLUMN, other than those in
        values_by_column, for the columns of header_columns (default: HEADER_COLUMNS)."""
        values = {**self.AUTOSOMAL_VALUES_BY_COLUMN, "Asm305_StatisticWithoutACatalogColumn": "not kept",
                  **(values_by_column or {})}
        return "\t".join([locus_id] + [values[c] for c in (header_columns or self.HEADER_COLUMNS)[1:]])

    def test_keeps_the_48_statistics_and_the_ranks_as_text_that_converts_to_the_declared_types(self):
        allele_size_values_text_by_locus = parse_asm305_allele_size_histograms_and_statistics_tsv(
            self.write_tsv([self.HEADER, self.build_row("1-14665-14682-G")]))
        # The only locus with its motif: rank 1 of 1 for both standard deviations
        self.assertEqual(allele_size_values_text_by_locus, {
            "1-14665-14682-G": self.AUTOSOMAL_VALUES + "\t1\t1\t1.0\t1\t1\t1.0",
        })
        allele_size_columns = convert_asm305_allele_size_values(allele_size_values_text_by_locus["1-14665-14682-G"])
        self.assertEqual(list(allele_size_columns), ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES)
        expected_values_of_some_columns = {
            "Asm305_AlleleHistogram": "4x:1,6x:1,7x:20", "Asm305_MinAllele": 4, "Asm305_Stdev": 0.65,
            "Asm305_Median": 7.0, "Asm305_ShortAlleleStdev": 0.88, "Asm305_ShortAlleleNumCalledAlleles": 11,
            "Asm305_HemiAllele99thPercentile": None, "Asm305_HemiAlleleNumCalledAlleles": None,
            "Asm305_UniqueAlleleLengths": 3, "Asm305_NumCalledAlleles": 22,
            "Asm305TotalLength_BiallelicHistogram": "17/17:11", "Asm305TotalLength_Stdev": 0.0,
            "Asm305TotalLength_UniqueAlleleLengths": 1,
            "Asm305_StdevRankByMotif": 1, "Asm305_StdevRankPercentile": 1.0,
            "Asm305TotalLength_StdevRankTotalNumberByMotif": 1,
        }
        self.assertEqual({c: allele_size_columns[c] for c in expected_values_of_some_columns},
                         expected_values_of_some_columns)
        for column_name, expected_type in [("Asm305_MinAllele", int), ("Asm305_Median", float),
                                           ("Asm305TotalLength_Stdev", float), ("Asm305_StdevRankByMotif", int),
                                           ("Asm305_StdevRankPercentile", float)]:
            self.assertIsInstance(allele_size_columns[column_name], expected_type, column_name)

    def test_empty_values_are_none(self):
        empty_columns = ["Asm305_BiallelicHistogram", "Asm305_Stdev", "Asm305TotalLength_BiallelicHistogram",
                         "Asm305TotalLength_Stdev"]
        allele_size_values_text_by_locus = parse_asm305_allele_size_histograms_and_statistics_tsv(self.write_tsv([
            self.HEADER, self.build_row("Y-2781479-2781500-AT", dict.fromkeys(empty_columns, ""))]))
        allele_size_columns = convert_asm305_allele_size_values(allele_size_values_text_by_locus["Y-2781479-2781500-AT"])
        self.assertEqual({c: allele_size_columns[c] for c in empty_columns + ASM305_STDEV_RANK_COLUMN_NAMES},
                         dict.fromkeys(empty_columns + ASM305_STDEV_RANK_COLUMN_NAMES))
        self.assertEqual(allele_size_columns["Asm305_AlleleHistogram"], "4x:1,6x:1,7x:20")

    def test_ranks_each_standard_deviation_among_the_loci_with_the_same_canonical_motif(self):
        # (LocusId, Asm305_Stdev, Asm305TotalLength_Stdev). CAG, AGC and CTG have the same canonical motif (AGC), as do
        # A and T (A). The last locus has no Asm305_Stdev, so it is left out of that ranking and its totals.
        loci = [
            ("1-100-115-CAG", "2.00", "0.00"),
            ("1-200-215-AGC", "1.00", "3.00"),
            ("2-300-315-CTG", "1.00", "3.00"),
            ("3-400-415-CAG", "0.50", "1.00"),
            ("1-500-510-A", "0.00", "0.00"),
            ("X-600-610-T", "0.00", "2.00"),
            ("X-700-710-A", "", "5.00"),
        ]
        path = self.write_tsv([self.HEADER] + [
            self.build_row(locus_id, {"Asm305_Stdev": lps_stdev, "Asm305TotalLength_Stdev": total_length_stdev})
            for locus_id, lps_stdev, total_length_stdev in loci])
        allele_size_values_text_by_locus = parse_asm305_allele_size_histograms_and_statistics_tsv(path)
        rank_values_by_locus = {
            locus_id: tuple(convert_asm305_allele_size_values(values_text)[c] for c in ASM305_STDEV_RANK_COLUMN_NAMES)
            for locus_id, values_text in allele_size_values_text_by_locus.items()}
        # (rank, total, percentile) of Asm305_Stdev, then of Asm305TotalLength_Stdev. Rank 1 is the highest standard
        # deviation, tied loci share the better rank, and percentile = (total - rank + 1) / total.
        self.assertEqual(rank_values_by_locus, {
            "1-100-115-CAG": (1, 4, 1.0, 4, 4, 0.25),
            "1-200-215-AGC": (2, 4, 0.75, 1, 4, 1.0),
            "2-300-315-CTG": (2, 4, 0.75, 1, 4, 1.0),
            "3-400-415-CAG": (4, 4, 0.25, 3, 4, 0.5),
            "1-500-510-A": (1, 2, 1.0, 3, 3, 1 / 3),
            "X-600-610-T": (1, 2, 1.0, 2, 3, 2 / 3),
            "X-700-710-A": (None, None, None, 1, 3, 1.0),
        })
        # The text keeps each percentile exactly
        self.assertEqual(allele_size_values_text_by_locus["X-600-610-T"].split("\t")[-1], repr(2 / 3))

    def test_ranking_no_loci_gives_empty_arrays(self):
        self.assertEqual([len(values) for values in rank_asm305_stdev_values_among_loci_with_the_same_motif([], [])],
                         [0, 0, 0])

    def test_rank_values_text_is_empty_for_a_locus_without_a_standard_deviation(self):
        self.assertEqual(format_asm305_stdev_rank_values_text(float("nan"), float("nan"), float("nan")), "\t\t")
        self.assertEqual(format_asm305_stdev_rank_values_text(2.0, 3.0, 2 / 3), f"2\t3\t{2 / 3!r}")

    def test_rank_columns_are_named_after_the_standard_deviation_columns_they_rank(self):
        self.assertEqual(ASM305_STDEV_RANK_COLUMN_NAMES, [
            f"{stdev_column_name}{suffix}" for stdev_column_name in ASM305_STDEV_COLUMN_NAMES
            for suffix in ("RankByMotif", "RankTotalNumberByMotif", "RankPercentile")])
        self.assertTrue(set(ASM305_STDEV_COLUMN_NAMES) <= set(ASM305_ALLELE_SIZE_COLUMN_NAMES))

    def test_exits_on_a_duplicate_locus_id(self):
        path = self.write_tsv([self.HEADER, self.build_row("1-14665-14682-G"), self.build_row("1-14665-14682-G")])
        with self.assertRaisesRegex(SystemExit, "more than one row for LocusId 1-14665-14682-G"):
            parse_asm305_allele_size_histograms_and_statistics_tsv(path)

    def test_exits_on_a_header_that_lacks_a_kept_column(self):
        header_columns = [c for c in self.HEADER_COLUMNS if c != "Asm305TotalLength_ShortAlleleMedian"]
        path = self.write_tsv(["\t".join(header_columns), self.build_row("1-14665-14682-G", header_columns=header_columns)])
        with self.assertRaisesRegex(SystemExit, r"lacks \['Asm305TotalLength_ShortAlleleMedian'\]"):
            parse_asm305_allele_size_histograms_and_statistics_tsv(path)

    def test_exits_on_a_header_that_does_not_start_with_locus_id(self):
        path = self.write_tsv(["\t".join(["interval"] + self.HEADER_COLUMNS),
                               "1:14665-14682\t" + self.build_row("1-14665-14682-G")])
        with self.assertRaisesRegex(SystemExit, "starts with interval"):
            parse_asm305_allele_size_histograms_and_statistics_tsv(path)

    def test_exits_on_a_row_with_too_few_columns(self):
        path = self.write_tsv([self.HEADER, self.build_row("1-14665-14682-G").rsplit("\t", 1)[0]])
        with self.assertRaisesRegex(SystemExit, "Line 2 .* has 49 columns instead of 50"):
            parse_asm305_allele_size_histograms_and_statistics_tsv(path)


class BuildStagingRowsTests(unittest.TestCase):
    def test_zhang_2025_rows_have_details_as_a_json_string(self):
        details = {"zhangLocusId": "Human_STR_7", "lengthEffectSourceLibrary": "hSTR2",
                   "hSTR2": {"lengthEffectSlope": 0.1, "lengthEffectFDR": 0.01, "pearsonR": 0.2}}
        lookup = {
            "1-100-130-CAG": {"LengthEffectTestResult": "significant", "LengthEffectSlope": 0.1,
                              "LengthEffectFDR": 0.01, "Details": details},
            "1-200-230-A": {"LengthEffectTestResult": "not enough data", "LengthEffectSlope": None,
                            "LengthEffectFDR": None, "Details": {"zhangLocusId": "Human_STR_8"}},
        }
        rows = build_staging_rows(lookup, ZHANG_2025_COLUMN_NAMES, get_zhang_2025_column_values)
        self.assertEqual(rows[0], {
            "LocusId": "1-100-130-CAG",
            "Zhang2025_LengthEffectTestResult": "significant",
            "Zhang2025_LengthEffectSlope": 0.1,
            "Zhang2025_LengthEffectFDR": 0.01,
            "Zhang2025_Details": json.dumps(details),
        })
        self.assertEqual(rows[1]["LocusId"], "1-200-230-A")
        self.assertEqual((rows[1]["Zhang2025_LengthEffectSlope"], rows[1]["Zhang2025_LengthEffectFDR"]), (None, None))
        self.assertEqual(set(rows[1]), {"LocusId"} | set(ZHANG_2025_COLUMN_NAMES))

    def test_tanudisastro_2024_rows_have_details_as_a_json_string_and_nulls_for_missing_values(self):
        details = {"associations": [
            {"cellType": "B_naive", "eGene": "CAMK4", "pvalue": 2.81e-28, "effectSize": -0.1883},
            {"cellType": "CD4_Naive", "eGene": "ENSG00000288965", "pvalue": 2.2e-20, "effectSize": 0.1449,
             "fineMappingPIP": 0.991}]}
        lookup = {
            "5-111240306-111240319-A": {"SignificantCellTypes": "B_naive,CD4_Naive", "MinPvalue": 2.81e-28,
                                        "FineMappingMaxPIP": 0.991, "ChromatinAccessibilityCellTypes": "B_naive",
                                        "Details": details},
            "1-200-230-A": {"SignificantCellTypes": "NK", "MinPvalue": 1e-5, "FineMappingMaxPIP": None,
                            "ChromatinAccessibilityCellTypes": None, "Details": {"associations": []}},
        }
        rows = build_staging_rows(lookup, TANUDISASTRO_2024_COLUMN_NAMES, get_tanudisastro_2024_column_values)
        self.assertEqual(rows[0], {
            "LocusId": "5-111240306-111240319-A",
            "Tanudisastro2024_SignificantCellTypes": "B_naive,CD4_Naive",
            "Tanudisastro2024_MinPvalue": 2.81e-28,
            "Tanudisastro2024_Details": json.dumps(details),
            "Tanudisastro2024_FineMappingMaxPIP": 0.991,
            "Tanudisastro2024_ChromatinAccessibilityCellTypes": "B_naive",
        })
        self.assertEqual((rows[1]["Tanudisastro2024_FineMappingMaxPIP"],
                          rows[1]["Tanudisastro2024_ChromatinAccessibilityCellTypes"]), (None, None))
        self.assertEqual(set(rows[1]), {"LocusId"} | set(TANUDISASTRO_2024_COLUMN_NAMES))

    def test_garg_2019_and_2020_rows_have_details_as_json_strings_and_nulls_for_unmatched_datasets(self):
        autism_dmrs = [{"dmrHg38": "chr1:100-200", "methylationChange": "hypomethylated", "numProbandsWithDMR": 1}]
        schizophrenia_dmrs = [
            {"dmrHg38": "chr1:150-250", "methylationChange": "hypermethylated", "numIndividualsWithDMR": 2},
            {"dmrHg38": "chr1:240-300", "methylationChange": "hypomethylated", "numIndividualsWithDMR": 1},
        ]
        garg_2020_dmrs = [{"trHg38": "chr2:100-130", "methylationChange": "hypermethylated", "numIndividualsWithDMR": 71}]
        lookup = {
            "1-120-260-CGG": {"Garg2019_AutismDMRs": autism_dmrs, "Garg2019_SchizophreniaDMRs": schizophrenia_dmrs},
            "2-100-130-GCC": {"Garg2020_DMRs": garg_2020_dmrs},
        }
        rows = build_staging_rows(lookup, GARG_2019_AND_2020_COLUMN_NAMES, get_garg_2019_and_2020_column_values)
        self.assertEqual(rows, [
            {
                "LocusId": "1-120-260-CGG",
                "Garg2019_AutismDMRMethylationChange": "hypomethylated",
                "Garg2019_AutismDMRDetails": json.dumps(autism_dmrs),
                "Garg2019_SchizophreniaDMRMethylationChange": "hypermethylated,hypomethylated",
                "Garg2019_SchizophreniaDMRDetails": json.dumps(schizophrenia_dmrs),
                "Garg2020_NumIndividualsWithDMR": None,
                "Garg2020_DMRDetails": None,
            },
            {
                "LocusId": "2-100-130-GCC",
                "Garg2019_AutismDMRMethylationChange": None,
                "Garg2019_AutismDMRDetails": None,
                "Garg2019_SchizophreniaDMRMethylationChange": None,
                "Garg2019_SchizophreniaDMRDetails": None,
                "Garg2020_NumIndividualsWithDMR": 71,
                "Garg2020_DMRDetails": json.dumps(garg_2020_dmrs),
            },
        ])

    def test_values_that_dont_match_the_columns_exit(self):
        with self.assertRaises(SystemExit):
            build_staging_rows({"1-100-130-CAG": {}}, ["ColumnA", "ColumnB"], lambda entry: {"ColumnA": 1})


class BuildFillSqlTests(unittest.TestCase):
    def test_copies_matching_rows_and_clears_the_other_rows_that_have_a_value(self):
        self.assertEqual(
            build_fill_sql("project.dataset.catalog_1", "project.dataset.staging_1", ZHANG_2025_COLUMN_NAMES),
            "MERGE `project.dataset.catalog_1` T USING `project.dataset.staging_1` S ON T.LocusId = S.LocusId "
            "WHEN MATCHED THEN UPDATE SET "
            "T.Zhang2025_LengthEffectTestResult = S.Zhang2025_LengthEffectTestResult, "
            "T.Zhang2025_LengthEffectSlope = S.Zhang2025_LengthEffectSlope, "
            "T.Zhang2025_LengthEffectFDR = S.Zhang2025_LengthEffectFDR, "
            "T.Zhang2025_Details = S.Zhang2025_Details "
            "WHEN NOT MATCHED BY SOURCE AND (T.Zhang2025_LengthEffectTestResult IS NOT NULL OR "
            "T.Zhang2025_LengthEffectSlope IS NOT NULL OR T.Zhang2025_LengthEffectFDR IS NOT NULL OR "
            "T.Zhang2025_Details IS NOT NULL) "
            "THEN UPDATE SET T.Zhang2025_LengthEffectTestResult = NULL, T.Zhang2025_LengthEffectSlope = NULL, "
            "T.Zhang2025_LengthEffectFDR = NULL, T.Zhang2025_Details = NULL")

    def test_one_column(self):
        self.assertEqual(
            build_fill_sql("project.dataset.catalog_1", "project.dataset.staging_1", ["CentromereAndSatelliteRegion"]),
            "MERGE `project.dataset.catalog_1` T USING `project.dataset.staging_1` S ON T.LocusId = S.LocusId "
            "WHEN MATCHED THEN UPDATE SET T.CentromereAndSatelliteRegion = S.CentromereAndSatelliteRegion "
            "WHEN NOT MATCHED BY SOURCE AND (T.CentromereAndSatelliteRegion IS NOT NULL) "
            "THEN UPDATE SET T.CentromereAndSatelliteRegion = NULL")


class GetCatalogColumnSchemaFieldsTests(unittest.TestCase):
    def test_uses_the_types_declared_in_global_constants(self):
        self.assertEqual([(field.name, field.field_type) for field in get_catalog_column_schema_fields(
            ZHANG_2025_COLUMN_NAMES + GARG_2019_AND_2020_COLUMN_NAMES)], [
            ("Zhang2025_LengthEffectTestResult", "STRING"),
            ("Zhang2025_LengthEffectSlope", "FLOAT"),
            ("Zhang2025_LengthEffectFDR", "FLOAT"),
            ("Zhang2025_Details", "STRING"),
            ("Garg2019_AutismDMRMethylationChange", "STRING"),
            ("Garg2019_AutismDMRDetails", "STRING"),
            ("Garg2019_SchizophreniaDMRMethylationChange", "STRING"),
            ("Garg2019_SchizophreniaDMRDetails", "STRING"),
            ("Garg2020_NumIndividualsWithDMR", "INTEGER"),
            ("Garg2020_DMRDetails", "STRING"),
        ])

    def test_hprc256_motif_frequency_columns_are_declared_in_global_constants(self):
        self.assertEqual([(field.name, field.field_type) for field in get_catalog_column_schema_fields(
            HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES)], [
            ("HPRC256_MotifFrequencies", "STRING"),
            ("HPRC256_NumUniqueMotifs", "INTEGER"),
            ("HPRC256_NumHaplotypesCountedInMotifFrequencies", "INTEGER"),
        ])

    def test_asm305_allele_size_columns_are_declared_in_global_constants_with_the_hprc256_types(self):
        fields = get_catalog_column_schema_fields(ASM305_ALLELE_SIZE_COLUMN_NAMES)
        self.assertEqual(len(fields), 48)
        self.assertEqual([field.field_type for field in fields], [
            field.field_type for field in get_catalog_column_schema_fields([
                c.replace("Asm305", "HPRC256") for c in ASM305_ALLELE_SIZE_COLUMN_NAMES])])
        self.assertEqual([(field.name, field.field_type) for field in fields[:5]], [
            ("Asm305_AlleleHistogram", "STRING"),
            ("Asm305_BiallelicHistogram", "STRING"),
            ("Asm305_MinAllele", "INTEGER"),
            ("Asm305_ModeAllele", "INTEGER"),
            ("Asm305_Stdev", "FLOAT"),
        ])

    def test_asm305_stdev_rank_columns_have_the_types_of_the_hprc256_ones(self):
        self.assertEqual(
            [field.field_type for field in get_catalog_column_schema_fields(ASM305_STDEV_RANK_COLUMN_NAMES)],
            [field.field_type for field in get_catalog_column_schema_fields([
                c.replace("Asm305", "HPRC256") for c in ASM305_STDEV_RANK_COLUMN_NAMES])])
        self.assertEqual([field.field_type for field in get_catalog_column_schema_fields(
            ASM305_STDEV_RANK_COLUMN_NAMES)], ["INTEGER", "INTEGER", "FLOAT", "INTEGER", "INTEGER", "FLOAT"])


class ReadStagingRowsFromAnnotatedCatalogFieldTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.catalog_path = os.path.join(self.temp_dir.name, "catalog.json.gz")

    def tearDown(self):
        self.temp_dir.cleanup()

    def write_catalog(self, records):
        with gzip.open(self.catalog_path, "wt") as f:
            json.dump(records, f)

    def test_returns_the_loci_that_have_a_value(self):
        self.write_catalog([
            {"LocusId": "1-100-130-CAG", "CentromereAndSatelliteRegion": "HSat3", "Source": "Some source"},
            {"LocusId": "1-200-230-CAG", "CentromereAndSatelliteRegion": None},
            {"LocusId": "1-300-330-CAG", "CentromereAndSatelliteRegion": "GAP,HSat3"},
        ])
        self.assertEqual(read_staging_rows_from_annotated_catalog_field(
            self.catalog_path, "CentromereAndSatelliteRegion"), [
            {"LocusId": "1-100-130-CAG", "CentromereAndSatelliteRegion": "HSat3"},
            {"LocusId": "1-300-330-CAG", "CentromereAndSatelliteRegion": "GAP,HSat3"},
        ])

    def test_reads_decimal_numbers_as_floats(self):
        # the BigQuery client can't serialize the Decimal values that ijson returns by default
        self.write_catalog([
            {"LocusId": "1-100-130-CAG", "UCSC_SegDupMaxSequenceIdentity": 0.992918},
            {"LocusId": "1-200-230-CAG", "UCSC_SegDupMaxSequenceIdentity": None},
            {"LocusId": "1-300-330-CAG", "UCSC_SegDupMaxSequenceIdentity": 1.0},
        ])
        rows = read_staging_rows_from_annotated_catalog_field(self.catalog_path, "UCSC_SegDupMaxSequenceIdentity")
        self.assertEqual(rows, [
            {"LocusId": "1-100-130-CAG", "UCSC_SegDupMaxSequenceIdentity": 0.992918},
            {"LocusId": "1-300-330-CAG", "UCSC_SegDupMaxSequenceIdentity": 1.0},
        ])
        self.assertEqual([type(row["UCSC_SegDupMaxSequenceIdentity"]) for row in rows], [float, float])

    def test_exits_when_records_lack_the_field(self):
        self.write_catalog([
            {"LocusId": "1-100-130-CAG", "CentromereAndSatelliteRegion": "HSat3"},
            {"LocusId": "1-200-230-CAG"},
        ])
        with self.assertRaises(SystemExit):
            read_staging_rows_from_annotated_catalog_field(self.catalog_path, "CentromereAndSatelliteRegion")

    def test_exits_when_a_locus_id_appears_twice(self):
        self.write_catalog([
            {"LocusId": "1-100-130-CAG", "CentromereAndSatelliteRegion": "HSat3"},
            {"LocusId": "1-100-130-CAG", "CentromereAndSatelliteRegion": "ct"},
        ])
        with self.assertRaises(SystemExit):
            read_staging_rows_from_annotated_catalog_field(self.catalog_path, "CentromereAndSatelliteRegion")


if __name__ == "__main__":
    unittest.main()
