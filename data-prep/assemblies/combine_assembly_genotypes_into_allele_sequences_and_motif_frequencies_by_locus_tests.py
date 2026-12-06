import contextlib
import gzip
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pysam
from str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms import HEADER_FIELDS, compute_row

import combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus as combine_module
from combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus import (
    ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS,
    ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS,
    CHROMOSOMES_IN_OUTPUT_ORDER,
    build_entry_prefixes_of_genomes,
    build_per_sample_entries_and_allele_sizes,
    build_unique_alleles_string,
    combine_chromosome,
    compute_allele_size_histograms_and_statistics,
    compute_lps_of_each_allele_record,
    concatenate_chromosomes,
    get_called_allele_sequences,
    get_sample_code_width,
    get_split_file_path,
    main,
    read_genome_population_and_sex_table,
    split_genotype_tsv_by_chromosome,
)

GENOTYPE_TSV_HEADER = "Chrom\tStart0Based\tEnd\tLocusId\tMotif\tZygosity\tAllele1Sequence\tAllele2Sequence\tNoCallReason"

GLOBAL_CONSTANTS_PATH = Path(__file__).resolve().parent.parent.parent / "bigquery-proxy" / "global_constants.py"

ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES = [
    column_suffix for column_suffix, _ in ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS]
ALLELE_SIZE_STATISTICS_COMPUTE_ROW_FIELDS = [
    compute_row_field for _, compute_row_field in ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS]

# The HPRC256 catalog columns whose values don't come from the fields of the converter's compute_row (see
# ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS), by their names without the dataset prefix
HPRC256_CATALOG_COLUMN_SUFFIXES_NOT_FROM_COMPUTE_ROW = {
    "StdevRankByMotif", "StdevRankTotalNumberByMotif", "StdevRankPercentile", "NumIntervalsThatIncludeThisLocusId",
    "NarrowestInterval", "Interval", "ReferenceLPSRepeatCount", "AlleleSizeAndPurityDistribution",
    "AlleleSizeAndMethylationDistribution", "MethylationInterval", "MotifFrequencies", "NumUniqueMotifs",
    "NumHaplotypesCountedInMotifFrequencies",
}

# A CCCTT allele with one base missing in its middle: 25 CCCTTs, CCTT, then 25 CCCTTs. Its LPS, the longest run of
# exact CCCTT copies, is 25, where trgt-lps 0.11.0 gives 50 (checked by running it), so the tests that expect 25 fail if
# the LPS is switched back to trgt-lps.
CCCTT_ALLELE_WITH_ONE_BASE_MISSING = "CCCTT" * 25 + "CCTT" + "CCCTT" * 25

# A TYMS-like allele (TRExplorer issue #28, 18-666891-667632-GATGGT): runs of GATGGT separated by single GATGGA copies,
# 6 + 1 + 11 + 1 + 9 = 28 copies in all. Its LPS is 11, the longest run of exact GATGGT copies.
GATGGT_ALLELE_WITH_GATGGA_INTERRUPTIONS = "GATGGT" * 6 + "GATGGA" + "GATGGT" * 11 + "GATGGA" + "GATGGT" * 9


def genotype_tsv_row(locus_id, zygosity, allele1_sequence, allele2_sequence, no_call_reason=""):
    """Returns a genotype TSV row for a LocusId with "chr", e.g. "chr21-100-109-CAG"."""
    chrom, start_0based, end_1based, motif = locus_id.split("-")
    return "\t".join([chrom, start_0based, end_1based, locus_id, motif, zygosity, allele1_sequence, allele2_sequence,
                      no_call_reason])


def write_gzipped_lines(path, lines):
    with gzip.open(path, "wt") as gzipped_file:
        for line in lines:
            gzipped_file.write(line + "\n")


def write_genome_population_and_sex_tsv(path, rows):
    """Writes a genome population and sex table with the given (sample_id, population, sex) rows."""
    path.write_text("sample_id\tpopulation\tsex\tpopulation_source\n" + "".join(
        f"{sample_id}\t{population}\t{sex}\ttest\n" for sample_id, population, sex in rows))


def read_tsv_rows_by_locus_id(tsv_text):
    """Returns the header fields of a TSV's text and {LocusId: {column: value}} of its rows."""
    lines = tsv_text.rstrip("\n").split("\n")
    header_fields = lines[0].split("\t")
    rows_by_locus_id = {}
    for line in lines[1:]:
        row = dict(zip(header_fields, line.split("\t")))
        rows_by_locus_id[row["LocusId"]] = row
    return header_fields, rows_by_locus_id


def build_expected_allele_size_histograms_and_statistics_lines(sizes_by_locus_id, sex_by_sample_id):
    """Returns the rows that compute_row gives for each locus's LPS and total length sizes, as the allele size
    histograms and statistics TSV should hold them, without the header line.

    Args:
        sizes_by_locus_id (dict): LocusId -> (LPS sizes by sample id, total length sizes by sample id).
        sex_by_sample_id (dict): sample_id -> "female" or "male".
    """
    lines = []
    for locus_id, (lps_sizes_by_sample_id, total_length_sizes_by_sample_id) in sizes_by_locus_id.items():
        values = [locus_id]
        for sizes_by_sample_id in (lps_sizes_by_sample_id, total_length_sizes_by_sample_id):
            row = compute_row(locus_id, locus_id.split("-")[3],
                              [size for sizes in sizes_by_sample_id.values() for size in sizes],
                              sizes_by_sample_id, sample_id_to_sex=sex_by_sample_id)
            values += [str(row[compute_row_field]) for compute_row_field in ALLELE_SIZE_STATISTICS_COMPUTE_ROW_FIELDS]
        lines.append("\t".join(values))
    return lines


class GetCalledAlleleSequencesTests(unittest.TestCase):
    def test_diploid_calls_give_both_alleles(self):
        self.assertEqual(get_called_allele_sequences("HOM", "", "CAGCAG", "CAGCAG"), ["CAGCAG", "CAGCAG"])
        self.assertEqual(get_called_allele_sequences("HET", "", "CAGCAG", "CAG"), ["CAGCAG", "CAG"])

    def test_empty_sequence_of_a_diploid_call_is_an_allele_with_no_bases(self):
        self.assertEqual(get_called_allele_sequences("HET", "", "TGTG", ""), ["TGTG", ""])

    def test_hemizygous_call_gives_the_present_allele(self):
        self.assertEqual(get_called_allele_sequences("HEMI", "", "", "AAAA"), ["AAAA"])
        self.assertEqual(get_called_allele_sequences("HEMI", "", "AAAA", ""), ["AAAA"])
        self.assertEqual(get_called_allele_sequences("HEMI", "", "", ""), [""])

    def test_no_calls_give_nothing(self):
        self.assertEqual(get_called_allele_sequences("HOM", "boundary indel", "CAG", "CAG"), [])
        self.assertEqual(get_called_allele_sequences("", "", "", ""), [])

    def test_sequences_are_uppercased(self):
        self.assertEqual(get_called_allele_sequences("HOM", "", "cagCAG", "CAGcag"), ["CAGCAG", "CAGCAG"])


class BuildUniqueAllelesStringTests(unittest.TestCase):
    def test_sorted_by_count_then_reference_first_then_sequence(self):
        self.assertEqual(
            build_unique_alleles_string({"CAGCAG": 3, "CAGCAGCAG": 3, "CAGCAA": 1}, "CAGCAGCAG", "CAG"),
            "CAGCAGCAG|CAG,CAG,CAG|3|1;CAGCAG|CAG,CAG|3|0;CAGCAA|CAG,CAA|1|0")

    def test_reference_allele_is_listed_with_count_0_when_no_haplotype_carries_it(self):
        self.assertEqual(build_unique_alleles_string({"CAGCAG": 2}, "CAGCAGCAG", "CAG"),
                         "CAGCAG|CAG,CAG|2|0;CAGCAGCAG|CAG,CAG,CAG|0|1")

    def test_skipped_allele_gets_its_skip_reason(self):
        self.assertEqual(build_unique_alleles_string({"CAGNAG": 1}, "CAGCAG", "CAG"),
                         "CAGNAG||1|0|contains_invalid_bases;CAGCAG|CAG,CAG|0|1")

    def test_allele_with_no_bases(self):
        self.assertEqual(build_unique_alleles_string({"": 1, "TGTG": 1}, "TGTG", "TG"), "TGTG|TG,TG|1|1;||1|0")


class SampleCodeTests(unittest.TestCase):
    def test_code_order_is_plain_string_order_as_in_hprc256(self):
        # The first 6 rows of Asm305_genotype_tsvs.tsv, in its order, which lists HG005 before HG00438
        self.assertEqual(combine_module.sort_sample_ids_into_code_order(["CHM1_CHM13", "HG002", "HG005", "HG00438",
                                                                         "HG00621", "HG00673"]),
                         ["CHM1_CHM13", "HG002", "HG00438", "HG005", "HG00621", "HG00673"])

    def test_code_width_is_the_number_of_hex_digits_of_the_last_position(self):
        self.assertEqual(get_sample_code_width(1), 1)
        self.assertEqual(get_sample_code_width(16), 1)
        self.assertEqual(get_sample_code_width(17), 2)
        self.assertEqual(get_sample_code_width(256), 2)
        self.assertEqual(get_sample_code_width(257), 3)
        self.assertEqual(get_sample_code_width(305), 3)
        self.assertEqual(get_sample_code_width(4097), 4)

    def test_305_genomes_get_codes_000_to_130(self):
        sample_ids = [f"G{position}" for position in range(305)]
        population_and_sex_by_sample_id = {sample_id: ("MID" if position % 2 else "EUR",
                                                       "male" if position % 3 else "female")
                                           for position, sample_id in enumerate(sample_ids)}
        entry_prefixes = build_entry_prefixes_of_genomes(sample_ids, population_and_sex_by_sample_id)
        self.assertEqual(len(entry_prefixes), 305)
        self.assertEqual(entry_prefixes[0], "000|EUR|XX")
        self.assertEqual(entry_prefixes[1], "001|MID|XY")
        self.assertEqual(entry_prefixes[255], "0ff|MID|XX")
        self.assertEqual(entry_prefixes[256], "100|EUR|XY")
        self.assertEqual(entry_prefixes[304], "130|EUR|XY")

    def test_256_samples_get_2_digit_codes_as_in_hprc256(self):
        sample_ids = [f"G{position}" for position in range(256)]
        entry_prefixes = build_entry_prefixes_of_genomes(
            sample_ids, {sample_id: ("AFR", "female") for sample_id in sample_ids})
        self.assertEqual([entry_prefixes[0], entry_prefixes[255]], ["00|AFR|XX", "ff|AFR|XX"])


class BuildPerSampleEntriesAndAlleleSizesTests(unittest.TestCase):
    # 6 genomes at a CAG locus: HET, HOM, HEMI, HEMI with both sequences empty, a no-call, and a genome with no row.
    # The LPS values are made up, so they differ from the total lengths.
    SAMPLE_IDS = ["G0", "G1", "G2", "G3", "G4", "G5"]
    ENTRY_PREFIXES = ["0|EUR|XX", "1|AFR|XY", "2|MID|XY", "3|SAS|XY", "4|EAS|XX", "5|AMR|XX"]
    GENOME_ROWS_BY_SAMPLE_ID = {
        "G0": ("HET", "", "CAGCAGCA", "cagcagcagcag"),  # 8 bp is 2 whole CAG copies; the sequence is uppercased
        "G1": ("HOM", "", "CAGCAGCAGCAG", "CAGCAGCAGCAG"),
        "G2": ("HEMI", "", "", "CAGCAGCA"),
        "G3": ("HEMI", "", "", ""),
        "G4": ("HOM", "boundary indel", "CAGCAGCAGCAG", "CAGCAGCAGCAG"),
    }
    ALLELE_SEQUENCES = ["CAGCAGCAGCAG", "CAGCAGCA", "CAGCAGCAG", ""]
    LPS_OF_EACH_ALLELE_RECORD = [40, 20, 30, 0]

    def test_entries_and_sizes(self):
        per_sample_entries, lps_sizes_by_sample_id, total_length_sizes_by_sample_id = \
            build_per_sample_entries_and_allele_sizes(self.GENOME_ROWS_BY_SAMPLE_ID, self.SAMPLE_IDS,
                                                      self.ENTRY_PREFIXES, self.ALLELE_SEQUENCES,
                                                      self.LPS_OF_EACH_ALLELE_RECORD, "CAG")
        self.assertEqual(per_sample_entries.split(";"), [
            "0|EUR|XX|20,40|2,4|1,0||",  # Allele1Sequence's values first, total length rounded down
            "1|AFR|XY|40,40|4,4|0,0||",
            "2|MID|XY|20|2|1||",  # hemizygous: one value in each field
            "3|SAS|XY|0|0|3||",  # hemizygous with an allele with no bases
            "4|EAS|XX|.|.|.||",  # a no-call
            "5|AMR|XX|.|.|.||",  # no row at the locus
        ])
        self.assertEqual(lps_sizes_by_sample_id, {"G0": [20, 40], "G1": [40, 40], "G2": [20], "G3": [0]})
        self.assertEqual(total_length_sizes_by_sample_id, {"G0": [2, 4], "G1": [4, 4], "G2": [2], "G3": [0]})

    def test_every_entry_has_the_8_hprc256_fields(self):
        per_sample_entries, _, _ = build_per_sample_entries_and_allele_sizes(
            self.GENOME_ROWS_BY_SAMPLE_ID, self.SAMPLE_IDS, self.ENTRY_PREFIXES, self.ALLELE_SEQUENCES,
            self.LPS_OF_EACH_ALLELE_RECORD, "CAG")
        for entry in per_sample_entries.split(";"):
            self.assertEqual(len(entry.split("|")), len(combine_module.PER_SAMPLE_ENTRY_FIELDS))

    def test_histograms_and_statistics_come_from_compute_row(self):
        lps_sizes_by_sample_id = {"G0": [20, 40], "G1": [40, 40], "G2": [20], "G3": [0]}
        sex_by_sample_id = {"G0": "female", "G1": "male", "G2": "male", "G3": "male"}
        values = compute_allele_size_histograms_and_statistics("X-100-112-CAG", "CAG", lps_sizes_by_sample_id,
                                                               sex_by_sample_id)
        row = compute_row("X-100-112-CAG", "CAG", [20, 40, 40, 40, 20, 0], lps_sizes_by_sample_id,
                          sample_id_to_sex=sex_by_sample_id)
        self.assertEqual(values, [str(row[compute_row_field])
                                  for compute_row_field in ALLELE_SIZE_STATISTICS_COMPUTE_ROW_FIELDS])
        # Hand-computed. The sizes are 0, 20, 20, 40, 40, 40; the shorter allele of each genome is 20, 40, 20 and 0; the
        # hemizygous alleles (male genomes with 1 allele, on chrX) are 20 and 0.
        value_by_column_suffix = dict(zip(ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES, values))
        self.assertEqual(value_by_column_suffix, {
            "AlleleHistogram": "0x:1,20x:2,40x:3",
            # A hemizygous genome counts as homozygous in the genotype histogram, as for HPRC256
            "BiallelicHistogram": "0/0:1,20/20:1,20/40:1,40/40:1",
            "MinAllele": "0", "ModeAllele": "40", "Stdev": "14.91", "Median": "30", "99thPercentile": "40",
            "MaxAllele": "40",
            "ShortAllele99thPercentile": "39.4", "ShortAlleleMax": "40",
            "HemiAllele99thPercentile": "19.8", "HemiAlleleMax": "20",
            "ShortAlleleMin": "0", "ShortAlleleMode": "20", "ShortAlleleStdev": "14.14", "ShortAlleleMedian": "20",
            "ShortAlleleNumCalledAlleles": "4",
            "HemiAlleleMin": "0", "HemiAlleleMode": "0", "HemiAlleleStdev": "10.00", "HemiAlleleMedian": "10",
            "HemiAlleleNumCalledAlleles": "2",
            "UniqueAlleleLengths": "3", "NumCalledAlleles": "6",
        })


class AlleleSizeHistogramsAndStatisticsColumnsTests(unittest.TestCase):
    def test_compute_row_fields_are_converter_output_fields(self):
        for compute_row_field in ALLELE_SIZE_STATISTICS_COMPUTE_ROW_FIELDS:
            self.assertIn(compute_row_field, HEADER_FIELDS)

    def test_columns_are_prefixed_like_the_hprc256_catalog_columns(self):
        self.assertEqual(len(ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS), 1 + 2 * 24)
        self.assertEqual(ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS,
                         ["LocusId"]
                         + [f"Asm305_{column_suffix}" for column_suffix in ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES]
                         + [f"Asm305TotalLength_{column_suffix}"
                            for column_suffix in ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES])

    @unittest.skipUnless(GLOBAL_CONSTANTS_PATH.is_file(), f"{GLOBAL_CONSTANTS_PATH} isn't there")
    def test_columns_are_the_hprc256_catalog_columns_that_come_from_compute_row_in_catalog_order(self):
        module_spec = importlib.util.spec_from_file_location("global_constants", GLOBAL_CONSTANTS_PATH)
        global_constants = importlib.util.module_from_spec(module_spec)
        module_spec.loader.exec_module(global_constants)
        catalog_column_names = [column["name"] for column in global_constants.MAIN_BIGQUERY_TABLE_COLUMNS]
        for catalog_column_prefix in ("HPRC256_", "HPRC256TotalLength_"):
            catalog_column_suffixes = [name[len(catalog_column_prefix):] for name in catalog_column_names
                                       if name.startswith(catalog_column_prefix)]
            self.assertEqual(ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES, [
                column_suffix for column_suffix in catalog_column_suffixes
                if column_suffix not in HPRC256_CATALOG_COLUMN_SUFFIXES_NOT_FROM_COMPUTE_ROW], catalog_column_prefix)


class ComputeLpsOfEachAlleleRecordTests(unittest.TestCase):
    def test_lps_is_the_longest_run_of_exact_motif_copies(self):
        # An allele with no bases has LPS 0, and TGTGTGT ends with a partial TG that isn't counted
        self.assertEqual(compute_lps_of_each_allele_record(["", "TGTGTGT", "TGTGTG"], "TG"), [0, 3, 3])

    def test_an_interruption_splits_the_run(self):
        # CAG,CAG,CAA,CAG,CAG: total length 5 copies, but the longest run of exact CAGs is 2
        self.assertEqual(compute_lps_of_each_allele_record(["CAGCAGCAGCAG", "CAGCAGCAACAGCAG"], "CAG"), [4, 2])

    def test_one_base_missing_splits_the_run(self):
        # A strict count gives 25, where trgt-lps 0.11.0 gives 50 (it joins the two runs across the missing base)
        self.assertEqual(compute_lps_of_each_allele_record([CCCTT_ALLELE_WITH_ONE_BASE_MISSING], "CCCTT"), [25])

    def test_tyms_like_allele_gets_its_longest_exact_run(self):
        # TRExplorer issue #28: trgt-lps 0.11.0 gives TYMS a median of 20, though no allele has more than 11 exact
        # GATGGT copies in a row. The strict count is the longest run, 11, not the 28 copies of the whole allele.
        self.assertEqual(compute_lps_of_each_allele_record([GATGGT_ALLELE_WITH_GATGGA_INTERRUPTIONS], "GATGGT"), [11])
        self.assertEqual(len(GATGGT_ALLELE_WITH_GATGGA_INTERRUPTIONS) // len("GATGGT"), 28)


class ReadGenomePopulationAndSexTableTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.tsv_path = Path(self.temp_dir.name) / "genome_population_and_sex.tsv"

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_reads_population_and_sex(self):
        write_genome_population_and_sex_tsv(self.tsv_path, [("S1", "EUR", "male"), ("S2", "MID", "female")])
        self.assertEqual(read_genome_population_and_sex_table(self.tsv_path, ["S2", "S1"]),
                         {"S1": ("EUR", "male"), "S2": ("MID", "female")})

    def test_genome_missing_from_the_table_raises(self):
        write_genome_population_and_sex_tsv(self.tsv_path, [("S1", "EUR", "male")])
        with self.assertRaisesRegex(ValueError, "doesn't list the manifest's genomes"):
            read_genome_population_and_sex_table(self.tsv_path, ["S1", "S2"])

    def test_genome_missing_from_the_manifest_raises(self):
        write_genome_population_and_sex_tsv(self.tsv_path, [("S1", "EUR", "male"), ("S2", "EUR", "male")])
        with self.assertRaisesRegex(ValueError, "doesn't list the manifest's genomes"):
            read_genome_population_and_sex_table(self.tsv_path, ["S1"])

    def test_unknown_population_or_sex_raises(self):
        write_genome_population_and_sex_tsv(self.tsv_path, [("S1", "OCE", "male")])
        with self.assertRaisesRegex(ValueError, "population 'OCE'"):
            read_genome_population_and_sex_table(self.tsv_path, ["S1"])
        write_genome_population_and_sex_tsv(self.tsv_path, [("S1", "EUR", "XY")])
        with self.assertRaisesRegex(ValueError, "sex 'XY'"):
            read_genome_population_and_sex_table(self.tsv_path, ["S1"])

    def test_genome_listed_twice_raises(self):
        write_genome_population_and_sex_tsv(self.tsv_path, [("S1", "EUR", "male"), ("S1", "EUR", "male")])
        with self.assertRaisesRegex(ValueError, "more than once"):
            read_genome_population_and_sex_table(self.tsv_path, ["S1"])


# A reference with 3 loci on chromosome 21 and 3 on chromosome X; the other bases are G.
CHR21_LOCI = {(100, 109): "CAGCAGCAG", (200, 206): "TGTGTG", (400, 412): "CAGCAGCAGCAG"}
CHRX_LOCI = {(300, 306): "AAAAAA", (350, 362): "CAGCAGCAGCAG", (400, 450): "CCCTT" * 10}


def build_reference_sequence(length, loci):
    bases = ["G"] * length
    for (start_0based, end_1based), sequence in loci.items():
        bases[start_0based:end_1based] = sequence
    return "".join(bases)


# Three genomes. Hand-computed results:
# chr21-100-109-CAG: S1 HOM reference, S2 HET reference/one extra CAG, S3 no-call. Alleles CAGCAGCAG x3 and
#     CAGCAGCAGCAG x1, so CAG 3 x 3 + 4 x 1 = 13 pieces from 4 haplotypes.
# chr21-200-206-TG: S1 HET with a 7 bp allele and an allele with no bases; S2 and S3 have no row. TGTGTGT splits into
#     TG,TG,TG,T, whose last T is a partial copy that isn't counted, so TG has 3 pieces from 1 haplotype. The empty
#     allele is listed but not counted. The reference allele TGTGTG has count 0.
# chr21-400-412-CAG: a no-call in every genome, so no row.
# chrX-300-306-A: S1 HEMI with its allele in Allele2Sequence, S2 HET with a 5 bp and a 6 bp allele: AAAAAA x2 and
#     AAAAA x1, so A has 6 x 2 + 5 = 17 pieces from 3 haplotypes.
# chrX-350-362-CAG: only S2 has a row, HET with an interrupted allele CAG,CAG,CAA,CAG,CAG (total length 5, but its
#     longest pure segment is 2 CAGs) and the reference allele, so CAG has 4 + 4 = 8 pieces and CAA 1 from 2
#     haplotypes.
# chrX-400-450-CCCTT: only S3 has a row, HEMI with CCCTT_ALLELE_WITH_ONE_BASE_MISSING (254 bp, total length 50, LPS
#     25), which splits into 25 CCCTTs, CCTT and 25 CCCTTs, so CCCTT has 50 pieces and CCTT 1 from 1 haplotype. The
#     reference allele, 10 CCCTTs, has count 0.
GENOTYPE_TSV_ROWS_BY_SAMPLE_ID = {
    "S1": [genotype_tsv_row("chr21-100-109-CAG", "HOM", "CAGCAGCAG", "CAGCAGCAG"),
           genotype_tsv_row("chr21-200-206-TG", "HET", "TGTGTGT", ""),
           genotype_tsv_row("chr21-400-412-CAG", "", "", "", "boundary indel"),
           genotype_tsv_row("chrX-300-306-A", "HEMI", "", "AAAAAA")],
    "S2": [genotype_tsv_row("chr21-100-109-CAG", "HET", "CAGCAGCAG", "CAGCAGCAGCAG"),
           genotype_tsv_row("chr21-400-412-CAG", "HOM", "CAGCAGCAGCAG", "CAGCAGCAGCAG", "boundary indel"),
           genotype_tsv_row("chrX-300-306-A", "HET", "AAAAA", "AAAAAA"),
           genotype_tsv_row("chrX-350-362-CAG", "HET", "CAGCAGCAACAGCAG", "CAGCAGCAGCAG")],
    "S3": [genotype_tsv_row("chr21-100-109-CAG", "HOM", "CAGCAGCAG", "CAGCAGCAG", "boundary indel"),
           genotype_tsv_row("chrX-400-450-CCCTT", "HEMI", CCCTT_ALLELE_WITH_ONE_BASE_MISSING, "")],
}

POPULATION_AND_SEX_BY_SAMPLE_ID = {"S1": ("EUR", "male"), "S2": ("AFR", "female"), "S3": ("MID", "male")}

CCCTT_ALLELE_WITH_ONE_BASE_MISSING_COMPOSITION = ",".join(["CCCTT"] * 25 + ["CCTT"] + ["CCCTT"] * 25)

# Codes have 1 hex digit for 3 genomes. The lps, total_length and allele_sequence_row_ids fields list Allele1Sequence's
# value, then Allele2Sequence's. The LPS and the total length differ at X-350-362-CAG (2 and 5 for the interrupted
# allele) and at X-400-450-CCCTT (25 and 50; trgt-lps 0.11.0 gives 50 there, so 25 catches a switch back to trgt-lps).
EXPECTED_ALLELE_TABLE_ROWS = [
    "21\t100\t109\t21-100-109-CAG\t21:100-109\t\t21-100-109-CAG\t"
    "0|EUR|XY|3,3|3,3|0,0||;1|AFR|XX|3,4|3,4|0,1||;2|MID|XY|.|.|.||\t"
    "CAGCAGCAG|CAG,CAG,CAG|3|1;CAGCAGCAGCAG|CAG,CAG,CAG,CAG|1|0",
    "21\t200\t206\t21-200-206-TG\t21:200-206\t\t21-200-206-TG\t"
    "0|EUR|XY|3,0|3,0|1,0||;1|AFR|XX|.|.|.||;2|MID|XY|.|.|.||\t"
    "||1|0;TGTGTGT|TG,TG,TG,T|1|0;TGTGTG|TG,TG,TG|0|1",
    "X\t300\t306\tX-300-306-A\tX:300-306\t\tX-300-306-A\t"
    "0|EUR|XY|6|6|0||;1|AFR|XX|5,6|5,6|1,0||;2|MID|XY|.|.|.||\t"
    "AAAAAA|A,A,A,A,A,A|2|1;AAAAA|A,A,A,A,A|1|0",
    "X\t350\t362\tX-350-362-CAG\tX:350-362\t\tX-350-362-CAG\t"
    "0|EUR|XY|.|.|.||;1|AFR|XX|2,4|5,4|1,0||;2|MID|XY|.|.|.||\t"
    "CAGCAGCAGCAG|CAG,CAG,CAG,CAG|1|1;CAGCAGCAACAGCAG|CAG,CAG,CAA,CAG,CAG|1|0",
    "X\t400\t450\tX-400-450-CCCTT\tX:400-450\t\tX-400-450-CCCTT\t"
    "0|EUR|XY|.|.|.||;1|AFR|XX|.|.|.||;2|MID|XY|25|50|0||\t"
    f"{CCCTT_ALLELE_WITH_ONE_BASE_MISSING}|{CCCTT_ALLELE_WITH_ONE_BASE_MISSING_COMPOSITION}|1|0;"
    f"{'CCCTT' * 10}|{','.join(['CCCTT'] * 10)}|0|1",
]

SEX_BY_SAMPLE_ID = {sample_id: sex for sample_id, (_, sex) in POPULATION_AND_SEX_BY_SAMPLE_ID.items()}

# The LPS and total length sizes of each called genome at each locus, from EXPECTED_ALLELE_TABLE_ROWS
SIZES_BY_LOCUS_ID = {
    "21-100-109-CAG": ({"S1": [3, 3], "S2": [3, 4]}, {"S1": [3, 3], "S2": [3, 4]}),
    "21-200-206-TG": ({"S1": [3, 0]}, {"S1": [3, 0]}),
    "X-300-306-A": ({"S1": [6], "S2": [5, 6]}, {"S1": [6], "S2": [5, 6]}),
    "X-350-362-CAG": ({"S2": [2, 4]}, {"S2": [5, 4]}),
    "X-400-450-CCCTT": ({"S3": [25]}, {"S3": [50]}),
}

EXPECTED_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_TSV = "\n".join(
    ["\t".join(ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS)]
    + build_expected_allele_size_histograms_and_statistics_lines(SIZES_BY_LOCUS_ID, SEX_BY_SAMPLE_ID)) + "\n"

# Hand-computed values of some columns, as the converter writes them, so the tests don't only compare compute_row with
# itself. At 21-100-109-CAG the LPS sizes are 3,3 (S1) and 3,4 (S2), whose population standard deviation is 0.43; the
# shorter alleles are 3 and 3; the HemiAllele columns are empty on an autosome. At X-300-306-A the hemizygous S1 (male)
# counts as 6/6 in the genotype histogram and is the only HemiAllele size; the shorter alleles are 6 and 5. At
# X-350-362-CAG and X-400-450-CCCTT the LPS histograms (2 and 4; 25) differ from the total length ones (5 and 4; 50).
HAND_COMPUTED_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_BY_LOCUS_ID = {
    "21-100-109-CAG": {
        "Asm305_AlleleHistogram": "3x:3,4x:1", "Asm305_BiallelicHistogram": "3/3:1,3/4:1",
        "Asm305_MinAllele": "3", "Asm305_ModeAllele": "3", "Asm305_Stdev": "0.43", "Asm305_Median": "3",
        "Asm305_99thPercentile": "3.97", "Asm305_MaxAllele": "4",
        "Asm305_ShortAllele99thPercentile": "3", "Asm305_ShortAlleleMax": "3",
        "Asm305_HemiAllele99thPercentile": "", "Asm305_HemiAlleleMax": "",
        "Asm305_ShortAlleleMin": "3", "Asm305_ShortAlleleMode": "3", "Asm305_ShortAlleleStdev": "0.00",
        "Asm305_ShortAlleleMedian": "3", "Asm305_ShortAlleleNumCalledAlleles": "2",
        "Asm305_HemiAlleleMin": "", "Asm305_HemiAlleleMode": "", "Asm305_HemiAlleleStdev": "",
        "Asm305_HemiAlleleMedian": "", "Asm305_HemiAlleleNumCalledAlleles": "",
        "Asm305_UniqueAlleleLengths": "2", "Asm305_NumCalledAlleles": "4",
        "Asm305TotalLength_AlleleHistogram": "3x:3,4x:1", "Asm305TotalLength_BiallelicHistogram": "3/3:1,3/4:1",
        "Asm305TotalLength_Stdev": "0.43", "Asm305TotalLength_99thPercentile": "3.97",
    },
    "21-200-206-TG": {
        "Asm305_AlleleHistogram": "0x:1,3x:1", "Asm305_BiallelicHistogram": "0/3:1", "Asm305_Stdev": "1.50",
        "Asm305TotalLength_AlleleHistogram": "0x:1,3x:1", "Asm305TotalLength_BiallelicHistogram": "0/3:1",
        "Asm305TotalLength_Stdev": "1.50",
    },
    "X-300-306-A": {
        "Asm305_AlleleHistogram": "5x:1,6x:2", "Asm305_BiallelicHistogram": "5/6:1,6/6:1",
        "Asm305_MinAllele": "5", "Asm305_ModeAllele": "6", "Asm305_Stdev": "0.47", "Asm305_Median": "6",
        "Asm305_99thPercentile": "6", "Asm305_MaxAllele": "6",
        "Asm305_ShortAllele99thPercentile": "5.99", "Asm305_ShortAlleleMax": "6",
        "Asm305_HemiAllele99thPercentile": "6", "Asm305_HemiAlleleMax": "6",
        "Asm305_ShortAlleleMin": "5", "Asm305_ShortAlleleMode": "5", "Asm305_ShortAlleleStdev": "0.50",
        "Asm305_ShortAlleleMedian": "5.5", "Asm305_ShortAlleleNumCalledAlleles": "2",
        "Asm305_HemiAlleleMin": "6", "Asm305_HemiAlleleMode": "6", "Asm305_HemiAlleleStdev": "0.00",
        "Asm305_HemiAlleleMedian": "6", "Asm305_HemiAlleleNumCalledAlleles": "1",
        "Asm305_UniqueAlleleLengths": "2", "Asm305_NumCalledAlleles": "3",
        "Asm305TotalLength_AlleleHistogram": "5x:1,6x:2", "Asm305TotalLength_BiallelicHistogram": "5/6:1,6/6:1",
        "Asm305TotalLength_Stdev": "0.47", "Asm305TotalLength_ShortAllele99thPercentile": "5.99",
        "Asm305TotalLength_ShortAlleleMedian": "5.5", "Asm305TotalLength_HemiAlleleMax": "6",
    },
    "X-350-362-CAG": {
        "Asm305_AlleleHistogram": "2x:1,4x:1", "Asm305_BiallelicHistogram": "2/4:1", "Asm305_Stdev": "1.00",
        "Asm305_HemiAlleleMax": "",  # only the female S2 has a call
        "Asm305TotalLength_AlleleHistogram": "4x:1,5x:1", "Asm305TotalLength_BiallelicHistogram": "4/5:1",
        "Asm305TotalLength_Stdev": "0.50",
    },
    "X-400-450-CCCTT": {
        "Asm305_AlleleHistogram": "25x:1", "Asm305_BiallelicHistogram": "25/25:1", "Asm305_Stdev": "0.00",
        "Asm305_ShortAlleleMax": "25", "Asm305_HemiAlleleMax": "25", "Asm305_HemiAlleleNumCalledAlleles": "1",
        "Asm305TotalLength_AlleleHistogram": "50x:1", "Asm305TotalLength_HemiAlleleMax": "50",
    },
}

EXPECTED_MOTIF_FREQUENCIES_TSV = (
    "LocusId\tAsm305_MotifFrequencies\tAsm305_NumUniqueMotifs\tAsm305_NumHaplotypesCountedInMotifFrequencies\n"
    "21-100-109-CAG\tCAG:13\t1\t4\n"
    "21-200-206-TG\tTG:3\t1\t1\n"
    "X-300-306-A\tA:17\t1\t3\n"
    "X-350-362-CAG\tCAG:8,CAA:1\t2\t2\n"
    "X-400-450-CCCTT\tCCCTT:50,CCTT:1\t2\t1\n")

ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_FILE_NAME = "Asm305_allele_size_histograms_and_statistics_by_locus.tsv.gz"

EXPECTED_OUTPUT_FILE_NAMES = [
    "Asm305_allele_sequences_by_locus.row_offsets.tsv.gz",
    "Asm305_allele_sequences_by_locus.row_offsets.tsv.gz.tbi",
    "Asm305_allele_sequences_by_locus.tsv.gz",
    ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_FILE_NAME,
    "Asm305_motif_frequencies_by_locus.tsv.gz",
]


class EndToEndTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_dir_path = Path(self.temp_dir.name)
        self.reference_fasta_path = self.temp_dir_path / "reference.fa"
        self.reference_fasta_path.write_text(
            f">chr21\n{build_reference_sequence(500, CHR21_LOCI)}\n>chrX\n{build_reference_sequence(500, CHRX_LOCI)}\n")
        pysam.faidx(str(self.reference_fasta_path))
        self.manifest_path = self.temp_dir_path / "manifest.tsv"
        self.manifest_path.write_text("sample_id\tgenotype_tsv\n" + "".join(
            f"{sample_id}\t{sample_id}.tandem_repeat_genotypes.tsv.gz\n" for sample_id in GENOTYPE_TSV_ROWS_BY_SAMPLE_ID))
        self.genome_population_and_sex_tsv_path = self.temp_dir_path / "genome_population_and_sex.tsv"
        write_genome_population_and_sex_tsv(
            self.genome_population_and_sex_tsv_path,
            [(sample_id, population, sex) for sample_id, (population, sex) in POPULATION_AND_SEX_BY_SAMPLE_ID.items()])
        self.split_dir = self.temp_dir_path / "split"
        for sample_id, rows in GENOTYPE_TSV_ROWS_BY_SAMPLE_ID.items():
            genotype_tsv_path = self.temp_dir_path / f"{sample_id}.tandem_repeat_genotypes.tsv.gz"
            write_gzipped_lines(genotype_tsv_path, [GENOTYPE_TSV_HEADER] + rows)
            split_genotype_tsv_by_chromosome(genotype_tsv_path, sample_id, self.split_dir)

    def tearDown(self):
        self.temp_dir.cleanup()

    def combine_one_chromosome(self, chrom, combined_dir, reference_fasta_path=None):
        return combine_chromosome(chrom, list(GENOTYPE_TSV_ROWS_BY_SAMPLE_ID), POPULATION_AND_SEX_BY_SAMPLE_ID,
                                  self.split_dir, reference_fasta_path or self.reference_fasta_path, combined_dir)

    def combine_every_chromosome(self, combined_dir):
        with contextlib.redirect_stdout(io.StringIO()):
            for chrom in CHROMOSOMES_IN_OUTPUT_ORDER:
                self.combine_one_chromosome(chrom, combined_dir)

    def combine_and_concatenate(self, output_dir_name):
        combined_dir = self.temp_dir_path / f"combined_for_{output_dir_name}"
        self.combine_every_chromosome(combined_dir)
        output_dir = self.temp_dir_path / output_dir_name
        with contextlib.redirect_stdout(io.StringIO()):
            concatenate_chromosomes(list(GENOTYPE_TSV_ROWS_BY_SAMPLE_ID), combined_dir, output_dir)
        return output_dir

    def test_split_writes_a_file_for_every_chromosome(self):
        with gzip.open(get_split_file_path(self.split_dir, "S1", "21"), "rt") as split_file:
            self.assertEqual(split_file.read(), (
                "#LocusId\tZygosity\tNoCallReason\tAllele1Sequence\tAllele2Sequence\n"
                "21-100-109-CAG\tHOM\t\tCAGCAGCAG\tCAGCAGCAG\n"
                "21-200-206-TG\tHET\t\tTGTGTGT\t\n"
                "21-400-412-CAG\t\tboundary indel\t\t\n"))
        with gzip.open(get_split_file_path(self.split_dir, "S3", "Y"), "rt") as split_file:
            self.assertEqual(split_file.read(), "#LocusId\tZygosity\tNoCallReason\tAllele1Sequence\tAllele2Sequence\n")
        self.assertEqual(len(list(self.split_dir.iterdir())), 3 * len(CHROMOSOMES_IN_OUTPUT_ORDER))

    def test_combine_and_concatenate(self):
        combined_dir = self.temp_dir_path / "combined"
        self.combine_every_chromosome(combined_dir)
        combined_file_bytes_before = {path.name: path.read_bytes() for path in combined_dir.iterdir()}
        output_dir = self.temp_dir_path / "output"
        with contextlib.redirect_stdout(io.StringIO()):
            total = concatenate_chromosomes(list(GENOTYPE_TSV_ROWS_BY_SAMPLE_ID), combined_dir, output_dir)
        # The chromosomes' outputs are left as they were, so the step can be repeated
        self.assertEqual({path.name: path.read_bytes() for path in combined_dir.iterdir()}, combined_file_bytes_before)

        data_file_path = output_dir / "Asm305_allele_sequences_by_locus.tsv.gz"
        with gzip.open(data_file_path, "rt") as data_file:
            self.assertEqual(data_file.read().split("\n"), [
                "##Asm305_sample_ids_in_code_order=S1,S2,S3",
                "##allele_record_fields=sequence|composition|count|is_ref|skip_reason",
                "##per_sample_entry_fields=code|population|sex|lps|total_length|allele_sequence_row_ids|purity|"
                "methylation",
                "#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\tunique_alleles",
            ] + EXPECTED_ALLELE_TABLE_ROWS + [""])

        # Each row can be read on its own from the offsets in the row index, as the lookup service reads it
        row_index_path = output_dir / "Asm305_allele_sequences_by_locus.row_offsets.tsv.gz"
        with pysam.TabixFile(str(row_index_path)) as row_index:
            self.assertEqual(row_index.header[:2], ["##Asm305_sample_ids_in_code_order=S1,S2,S3",
                                                    "##data_file=Asm305_allele_sequences_by_locus.tsv.gz"])
            row_index_lines = list(row_index.fetch("21", 200, 201)) + list(row_index.fetch("X", 300, 401))
        data_file_bytes = data_file_path.read_bytes()
        rows_read_by_offset = []
        for row_index_line in row_index_lines:
            fields = row_index_line.split("\t")
            row_byte_offset, row_length = int(fields[5]), int(fields[6])
            rows_read_by_offset.append(
                gzip.decompress(data_file_bytes[row_byte_offset:row_byte_offset + row_length]).decode().rstrip("\n"))
        self.assertEqual(rows_read_by_offset, EXPECTED_ALLELE_TABLE_ROWS[1:])

        with gzip.open(output_dir / ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_FILE_NAME, "rt") as histograms_file:
            self.assertEqual(histograms_file.read(), EXPECTED_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_TSV)
        with gzip.open(output_dir / "Asm305_motif_frequencies_by_locus.tsv.gz", "rt") as motif_frequencies_file:
            self.assertEqual(motif_frequencies_file.read(), EXPECTED_MOTIF_FREQUENCIES_TSV)

        self.assertEqual(total["allele_table_rows_written"], 5)
        self.assertEqual(total["motif_frequencies_rows_written"], 5)
        self.assertEqual(total["loci_with_no_called_haplotype"], 1)
        self.assertEqual(total["called_haplotypes"], 4 + 2 + 3 + 2 + 1)
        self.assertEqual(total["haplotypes_counted_in_motif_frequencies"], 4 + 1 + 3 + 2 + 1)
        self.assertEqual(total["haplotypes_left_out_of_motif_frequencies_by_reason"], {"empty composition": 1})
        self.assertEqual(total["genome_entries_with_2_called_haplotypes"], 2 + 1 + 1 + 1)
        self.assertEqual(total["genome_entries_with_1_called_haplotypes"], 1 + 1)
        self.assertEqual(total["genome_entries_with_0_called_haplotypes"], 1 + 2 + 1 + 2 + 2)
        self.assertEqual(sorted(path.name for path in output_dir.iterdir()), EXPECTED_OUTPUT_FILE_NAMES)

    def test_allele_size_histograms_and_statistics_match_hand_computed_values(self):
        output_dir = self.combine_and_concatenate("output")
        with gzip.open(output_dir / ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_FILE_NAME, "rt") as histograms_file:
            header_fields, rows_by_locus_id = read_tsv_rows_by_locus_id(histograms_file.read())
        self.assertEqual(header_fields, ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS)
        self.assertEqual(list(rows_by_locus_id), list(HAND_COMPUTED_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_BY_LOCUS_ID))
        for locus_id, hand_computed_value_by_column in (
                HAND_COMPUTED_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_BY_LOCUS_ID.items()):
            for column, hand_computed_value in hand_computed_value_by_column.items():
                self.assertEqual(rows_by_locus_id[locus_id][column], hand_computed_value, f"{locus_id} {column}")

    def test_same_inputs_give_the_same_bytes(self):
        output_bytes_of_each_run = []
        for run_number in range(2):
            output_dir = self.combine_and_concatenate(f"output_{run_number}")
            output_bytes_of_each_run.append({path.name: path.read_bytes() for path in output_dir.iterdir()})
        self.assertEqual(output_bytes_of_each_run[0], output_bytes_of_each_run[1])

    def test_main_runs_each_subcommand(self):
        split_dir = self.temp_dir_path / "split_by_main"
        with contextlib.redirect_stdout(io.StringIO()):
            for sample_id in GENOTYPE_TSV_ROWS_BY_SAMPLE_ID:
                with mock.patch.object(sys, "argv", [
                        "combine.py", "split-sample-by-chromosome",
                        "--genotype-tsv", str(self.temp_dir_path / f"{sample_id}.tandem_repeat_genotypes.tsv.gz"),
                        "--sample-id", sample_id, "--output-dir", str(split_dir)]):
                    main()
        self.assertEqual({path.name: path.read_bytes() for path in split_dir.iterdir()},
                         {path.name: path.read_bytes() for path in self.split_dir.iterdir()})
        output_bytes, _ = self.combine_and_concatenate_through_main(self.manifest_path, "by_main", split_dir)
        self.assertEqual(gzip.decompress(output_bytes[ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_FILE_NAME]).decode(),
                         EXPECTED_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_TSV)
        self.assertEqual(gzip.decompress(output_bytes["Asm305_motif_frequencies_by_locus.tsv.gz"]).decode(),
                         EXPECTED_MOTIF_FREQUENCIES_TSV)

    def combine_and_concatenate_through_main(self, manifest_path, run_name, split_files_dir=None):
        """Runs combine-chromosome for every chromosome and concatenate-chromosomes through main() with the given
        manifest and split files folder (by default self.split_dir), and returns the bytes of each output file by name,
        and of each combine-chromosome output other than the summary (whose seconds and peak memory vary between
        runs)."""
        combined_dir = self.temp_dir_path / f"combined_{run_name}"
        output_dir = self.temp_dir_path / f"output_{run_name}"
        with contextlib.redirect_stdout(io.StringIO()):
            for chrom in CHROMOSOMES_IN_OUTPUT_ORDER:
                with mock.patch.object(sys, "argv", [
                        "combine.py", "combine-chromosome", "--chromosome", chrom,
                        "--genotype-tsvs-manifest", str(manifest_path),
                        "--genome-population-and-sex-tsv", str(self.genome_population_and_sex_tsv_path),
                        "--split-files-dir", str(split_files_dir or self.split_dir),
                        "--reference-fasta", str(self.reference_fasta_path), "--output-dir", str(combined_dir)]):
                    main()
            with mock.patch.object(sys, "argv", [
                    "combine.py", "concatenate-chromosomes", "--genotype-tsvs-manifest", str(manifest_path),
                    "--combined-dir", str(combined_dir), "--output-dir", str(output_dir)]):
                main()
        return ({path.name: path.read_bytes() for path in output_dir.iterdir()},
                {path.name: path.read_bytes() for path in combined_dir.iterdir()
                 if not path.name.endswith(".summary.json")})

    def test_manifest_row_order_changes_no_output_byte(self):
        # The same 3 genomes, with their rows in another order. If codes followed the manifest's rows, S3 would get
        # code 0 here.
        reordered_manifest_path = self.temp_dir_path / "reordered_manifest.tsv"
        reordered_manifest_path.write_text("sample_id\tgenotype_tsv\n" + "".join(
            f"{sample_id}\t{sample_id}.tandem_repeat_genotypes.tsv.gz\n" for sample_id in ["S3", "S1", "S2"]))
        output_bytes, combined_bytes = self.combine_and_concatenate_through_main(self.manifest_path, "in_order")
        reordered_output_bytes, reordered_combined_bytes = self.combine_and_concatenate_through_main(
            reordered_manifest_path, "reordered")
        self.assertEqual(sorted(output_bytes), EXPECTED_OUTPUT_FILE_NAMES)
        self.assertEqual(reordered_output_bytes, output_bytes)
        self.assertEqual(reordered_combined_bytes, combined_bytes)
        # The codes follow the sample ids in sorted order, which the header lines list
        with gzip.open(self.temp_dir_path / "output_reordered" / "Asm305_allele_sequences_by_locus.tsv.gz",
                       "rt") as data_file:
            self.assertEqual(data_file.readline(), "##Asm305_sample_ids_in_code_order=S1,S2,S3\n")
            self.assertEqual([line.rstrip("\n") for line in data_file if not line.startswith("#")],
                             EXPECTED_ALLELE_TABLE_ROWS)

    def test_missing_split_file_raises(self):
        get_split_file_path(self.split_dir, "S2", "21").unlink()
        with self.assertRaises(FileNotFoundError):
            self.combine_one_chromosome("21", self.temp_dir_path / "combined")

    def test_missing_chromosome_output_raises_and_writes_nothing(self):
        combined_dir = self.temp_dir_path / "combined"
        self.combine_every_chromosome(combined_dir)
        (combined_dir / "Y.summary.json").unlink()
        output_dir = self.temp_dir_path / "output"
        with self.assertRaises(FileNotFoundError):
            concatenate_chromosomes(list(GENOTYPE_TSV_ROWS_BY_SAMPLE_ID), combined_dir, output_dir)
        self.assertFalse(output_dir.exists())

    def test_failed_combine_leaves_an_earlier_runs_outputs_unchanged(self):
        combined_dir = self.temp_dir_path / "combined"
        with contextlib.redirect_stdout(io.StringIO()):
            self.combine_one_chromosome("21", combined_dir)
        file_bytes_before = {path.name: path.read_bytes() for path in combined_dir.iterdir()}
        self.assertEqual(sorted(file_bytes_before), sorted(
            path.name for path in combine_module.get_combined_output_paths(combined_dir, "21").values()))
        # A reference without chromosome 21 makes the run fail at its first locus, after it has opened its outputs
        reference_fasta_without_chr21_path = self.temp_dir_path / "reference_without_chr21.fa"
        reference_fasta_without_chr21_path.write_text(f">chrX\n{build_reference_sequence(500, CHRX_LOCI)}\n")
        pysam.faidx(str(reference_fasta_without_chr21_path))
        with self.assertRaisesRegex(ValueError, "has no contig for chromosome 21"), \
                contextlib.redirect_stdout(io.StringIO()):
            self.combine_one_chromosome("21", combined_dir, reference_fasta_path=reference_fasta_without_chr21_path)
        self.assertEqual({path.name: path.read_bytes() for path in combined_dir.iterdir()
                          if not path.name.endswith(".partial")}, file_bytes_before)


class SplitInputCheckTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_dir_path = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def split_rows(self, rows, header=GENOTYPE_TSV_HEADER):
        genotype_tsv_path = self.temp_dir_path / "S1.tandem_repeat_genotypes.tsv.gz"
        write_gzipped_lines(genotype_tsv_path, [header] + rows)
        return split_genotype_tsv_by_chromosome(genotype_tsv_path, "S1", self.temp_dir_path / "split")

    def test_rows_out_of_order_raise(self):
        with self.assertRaisesRegex(ValueError, "doesn't come after"):
            self.split_rows([genotype_tsv_row("chr21-200-206-TG", "HOM", "TGTGTG", "TGTGTG"),
                             genotype_tsv_row("chr21-100-109-CAG", "HOM", "CAGCAGCAG", "CAGCAGCAG")])

    def test_repeated_locus_raises(self):
        row = genotype_tsv_row("chr21-100-109-CAG", "HOM", "CAGCAGCAG", "CAGCAGCAG")
        with self.assertRaisesRegex(ValueError, "doesn't come after"):
            self.split_rows([row, row])

    def test_unknown_chromosome_raises(self):
        with self.assertRaisesRegex(ValueError, "isn't one of"):
            self.split_rows([genotype_tsv_row("chrUn_KI270742v1-100-109-CAG", "HOM", "CAGCAGCAG", "CAGCAGCAG")])

    def test_missing_column_raises(self):
        with self.assertRaisesRegex(ValueError, "lacks the columns"):
            self.split_rows([], header=GENOTYPE_TSV_HEADER.replace("\tNoCallReason", ""))

    def test_rows_on_different_chromosomes_count_separately(self):
        self.assertEqual(self.split_rows([
            genotype_tsv_row("chr21-100-109-CAG", "HOM", "CAGCAGCAG", "CAGCAGCAG"),
            genotype_tsv_row("chrX-50-56-A", "HOM", "AAAAAA", "AAAAAA"),
            genotype_tsv_row("chr21-200-206-TG", "HOM", "TGTGTG", "TGTGTG")]), {"21": 2, "X": 1})


if __name__ == "__main__":
    unittest.main()
