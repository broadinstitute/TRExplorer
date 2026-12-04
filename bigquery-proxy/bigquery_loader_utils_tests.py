import gzip
import json
import os
import tempfile
import unittest

from bigquery_loader_utils import build_fill_sql, build_staging_rows, compute_hprc256_reference_lps_repeat_count, \
    compute_interval_span, compute_longest_pure_segment_repeat_count, compute_reference_lps_repeat_count_in_interval, \
    read_hprc256_reference_allele_trgt_lps_values, \
    get_catalog_column_schema_fields, get_garg_2019_and_2020_column_values, get_tanudisastro_2024_column_values, \
    get_zhang_2025_column_values, parse_all_samples_distribution_column, parse_asm305_motif_frequencies_tsv, \
    parse_hprc256_motif_frequencies_tsv, read_staging_rows_from_annotated_catalog_field
from global_constants import ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, GARG_2019_AND_2020_COLUMN_NAMES, \
    HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES, TANUDISASTRO_2024_COLUMN_NAMES, ZHANG_2025_COLUMN_NAMES


class ComputeLongestPureSegmentRepeatCountTests(unittest.TestCase):

    def test_pure_repeat(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("CAGCAGCAG", "CAG"), 3)

    def test_interrupted_repeat_counts_the_longest_run(self):
        # The ATXN1 locus 6-16358840-16358859-CAGCTG: CAGGTG interrupts the run, leaving 2 pure copies
        self.assertEqual(compute_longest_pure_segment_repeat_count("CAGGTGCAGCTGCAGCTGC", "CAGCTG"), 2)

    def test_run_can_start_at_any_offset(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("TTCAGCAGCAGCAGT", "CAG"), 4)

    def test_lowercase_reference_bases_count(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("cagCAGcag", "CAG"), 3)

    def test_motif_absent(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("AAAAAA", "CAG"), 0)

    def test_run_broken_by_a_one_base_deletion(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("CCCTT" * 70 + "CCTT" + "CCCTT" * 15 + "CC", "CCCTT"), 70)

    def test_homopolymer_and_overlapping_motif_occurrences(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("AAAAGAAAAAAAAG", "A"), 8)
        # AGA also occurs at overlapping positions (AGAGA), which don't extend a run
        self.assertEqual(compute_longest_pure_segment_repeat_count("AGAGAGAAGAGAGAGAGA", "AGA"), 2)

    def test_empty_sequence_or_motif(self):
        self.assertEqual(compute_longest_pure_segment_repeat_count("", "CA"), 0)
        self.assertEqual(compute_longest_pure_segment_repeat_count("ACGT", ""), 0)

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

    def test_read_trgt_lps_values(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            tsv_path = os.path.join(temp_dir, "reference_allele_trgt_lps_values.tsv.gz")
            with gzip.open(tsv_path, "wt") as tsv_file:
                tsv_file.write("LocusId\tinterval\treference_allele_strict_lps\treference_allele_trgt_lps\n"
                               "4-93448788-93448861-CCCTT\t4:93448788-93448861\t14\t13\n")
            self.assertEqual(read_hprc256_reference_allele_trgt_lps_values(tsv_path),
                             {("4-93448788-93448861-CCCTT", "4:93448788-93448861"): 13})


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
