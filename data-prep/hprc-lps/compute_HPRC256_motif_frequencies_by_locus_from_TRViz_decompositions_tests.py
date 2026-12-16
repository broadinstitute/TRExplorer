import contextlib
import gzip
import io
import itertools
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions import (
    count_motif_pieces_weighted_by_haplotype_count,
    count_motif_rows_without_other,
    format_motif_frequencies_string,
    get_max_length_difference_for_a_piece_to_get_its_own_motif_row,
    get_motif_of_locus_id,
    get_motif_row_of_piece,
    main,
    remove_partial_end_pieces,
)

HPRC256_FIXTURES_DIR = Path(__file__).resolve().parent.parent.parent / "website" / "tests" / "fixtures" / "hprc256"


def compute_output_values_of_allele_data(allele_data, catalog_motif):
    """Returns the (HPRC256_MotifFrequencies, HPRC256_NumUniqueMotifs, HPRC256_NumHaplotypesCountedInMotifFrequencies)
    values of one row's allele_data."""
    weighted_piece_count_by_motif_row, counted_haplotype_count, _ = count_motif_pieces_weighted_by_haplotype_count(
        allele_data, catalog_motif)
    return (format_motif_frequencies_string(weighted_piece_count_by_motif_row),
            count_motif_rows_without_other(weighted_piece_count_by_motif_row),
            counted_haplotype_count)


def read_unique_alleles_from_fixture(locus_id, interval):
    """Returns the uniqueAlleles string of the given interval in a saved lookup-service response."""
    with open(HPRC256_FIXTURES_DIR / f"{locus_id}.json") as fixture_file:
        fixture = json.load(fixture_file)
    for interval_entry in fixture["serviceResponse"]["intervals"]:
        if interval_entry["interval"] == interval:
            return interval_entry["uniqueAlleles"]
    raise ValueError(f"{locus_id} fixture has no interval {interval}")


class MaxLengthDifferenceTests(unittest.TestCase):
    def test_limits(self):
        for catalog_motif_length, expected_max_length_difference in [
                (1, 0), (2, 0), (4, 0), (5, 1), (9, 1), (10, 2), (17, 2), (18, 3), (34, 3), (35, 4), (44, 4),
                (45, 5), (60, 6), (100, 10), (194, 19), (195, 20), (507, 20)]:
            with self.subTest(catalog_motif_length=catalog_motif_length):
                self.assertEqual(get_max_length_difference_for_a_piece_to_get_its_own_motif_row(catalog_motif_length),
                                 expected_max_length_difference)


class GetMotifRowOfPieceTests(unittest.TestCase):
    def test_mononucleotide_motif(self):
        self.assertEqual(get_motif_row_of_piece("A", "A"), "A")
        self.assertEqual(get_motif_row_of_piece("C", "A"), "C")
        self.assertEqual(get_motif_row_of_piece("AC", "A"), "other")

    def test_dinucleotide_motif(self):
        self.assertEqual(get_motif_row_of_piece("TG", "TG"), "TG")
        self.assertEqual(get_motif_row_of_piece("GA", "TG"), "GA")
        self.assertEqual(get_motif_row_of_piece("T", "TG"), "other")
        self.assertEqual(get_motif_row_of_piece("G", "TG"), "other")
        self.assertEqual(get_motif_row_of_piece("TGT", "TG"), "other")

    def test_4bp_motif(self):
        self.assertEqual(get_motif_row_of_piece("AAGG", "AAAG"), "AAGG")
        self.assertEqual(get_motif_row_of_piece("AAG", "AAAG"), "other")
        self.assertEqual(get_motif_row_of_piece("AAAAG", "AAAG"), "other")

    def test_5bp_motif(self):
        self.assertEqual(get_motif_row_of_piece("CCCTT", "CCCTT"), "CCCTT")
        self.assertEqual(get_motif_row_of_piece("CCTT", "CCCTT"), "CCTT")
        self.assertEqual(get_motif_row_of_piece("CCCTTC", "CCCTT"), "CCCTTC")
        self.assertEqual(get_motif_row_of_piece("CCC", "CCCTT"), "other")
        self.assertEqual(get_motif_row_of_piece("CCCTTCC", "CCCTT"), "other")

    def test_9bp_motif(self):
        catalog_motif = "A" * 9
        self.assertEqual(get_motif_row_of_piece("C" * 8, catalog_motif), "C" * 8)
        self.assertEqual(get_motif_row_of_piece("C" * 10, catalog_motif), "C" * 10)
        self.assertEqual(get_motif_row_of_piece("C" * 7, catalog_motif), "other")
        self.assertEqual(get_motif_row_of_piece("C" * 11, catalog_motif), "other")

    def test_17bp_motif(self):
        catalog_motif = "A" * 17
        self.assertEqual(get_motif_row_of_piece("C" * 15, catalog_motif), "C" * 15)
        self.assertEqual(get_motif_row_of_piece("C" * 19, catalog_motif), "C" * 19)
        self.assertEqual(get_motif_row_of_piece("C" * 14, catalog_motif), "other")
        self.assertEqual(get_motif_row_of_piece("C" * 20, catalog_motif), "other")

    def test_18bp_motif(self):
        catalog_motif = "A" * 18
        self.assertEqual(get_motif_row_of_piece("C" * 15, catalog_motif), "C" * 15)
        self.assertEqual(get_motif_row_of_piece("C" * 21, catalog_motif), "C" * 21)
        self.assertEqual(get_motif_row_of_piece("C" * 14, catalog_motif), "other")
        self.assertEqual(get_motif_row_of_piece("C" * 22, catalog_motif), "other")

    def test_long_motif_tolerance_is_capped(self):
        catalog_motif = "A" * 507
        self.assertEqual(get_motif_row_of_piece("C" * 527, catalog_motif), "C" * 527)
        self.assertEqual(get_motif_row_of_piece("C" * 528, catalog_motif), "other")

    def test_pieces_with_non_acgt_characters_go_to_other(self):
        self.assertEqual(get_motif_row_of_piece("TN", "TG"), "other")
        self.assertEqual(get_motif_row_of_piece("tg", "TG"), "other")
        self.assertEqual(get_motif_row_of_piece("CCNTT", "CCCTT"), "other")

    def test_empty_piece_goes_to_other(self):
        self.assertEqual(get_motif_row_of_piece("", "A"), "other")


class RemovePartialEndPiecesTests(unittest.TestCase):
    def test_short_first_and_last_pieces_are_removed(self):
        self.assertEqual(remove_partial_end_pieces(["T", "GT", "GT", "G"], 2), ["GT", "GT"])
        self.assertEqual(remove_partial_end_pieces(["AG", "CAG", "CAG", "CA"], 3), ["CAG", "CAG"])

    def test_short_middle_piece_is_kept(self):
        self.assertEqual(remove_partial_end_pieces(["CAG", "CA", "CAG"], 3), ["CAG", "CA", "CAG"])

    def test_end_pieces_of_motif_length_or_longer_are_kept(self):
        self.assertEqual(remove_partial_end_pieces(["CAGT", "CAG", "CAA"], 3), ["CAGT", "CAG", "CAA"])

    def test_end_piece_within_the_length_tolerance_is_still_removed(self):
        # CCTT would get its own row at a CCCTT locus, but at an end of the allele it is a partial copy
        self.assertEqual(remove_partial_end_pieces(["CCCTT", "CCCTT", "CCTT"], 5), ["CCCTT", "CCCTT"])

    def test_single_short_piece_is_removed(self):
        self.assertEqual(remove_partial_end_pieces(["CC"], 3), [])

    def test_two_short_pieces_are_both_removed(self):
        self.assertEqual(remove_partial_end_pieces(["C", "A"], 3), [])

    def test_no_pieces(self):
        self.assertEqual(remove_partial_end_pieces([], 3), [])

    def test_variation_cluster_interval_removes_longer_end_pieces_too(self):
        self.assertEqual(remove_partial_end_pieces(["GATGT", "GT", "GTC"], 2, is_variation_cluster_interval=True),
                         ["GT"])
        self.assertEqual(remove_partial_end_pieces(["T", "GT", "GT", "G"], 2, is_variation_cluster_interval=True),
                         ["GT", "GT"])

    def test_variation_cluster_interval_keeps_end_pieces_of_motif_length(self):
        self.assertEqual(remove_partial_end_pieces(["CAA", "CAGT", "CAG"], 3, is_variation_cluster_interval=True),
                         ["CAA", "CAGT", "CAG"])

    def test_variation_cluster_interval_single_longer_piece_is_removed(self):
        self.assertEqual(remove_partial_end_pieces(["CAGCA"], 3, is_variation_cluster_interval=True), [])


class CountMotifPiecesTests(unittest.TestCase):
    def test_haplotype_weighting(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count("TGTGTGTTGT|TG,TG,TG,TTG,T|309|1", "TG")
        self.assertEqual(weighted_piece_count_by_motif_row, {"TG": 3 * 309, "other": 309})
        self.assertEqual(counted_haplotype_count, 309)
        self.assertEqual(skipped_haplotype_count_by_reason, {})

    def test_partial_end_pieces_are_counted_nowhere(self):
        # The last T is a partial copy: it adds to no motif row and not to "other", so TG is 100% of the pieces
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count("TGTGTGTGT|TG,TG,TG,TG,T|309|1", "TG")
        self.assertEqual(weighted_piece_count_by_motif_row, {"TG": 4 * 309})
        self.assertEqual(counted_haplotype_count, 309)
        self.assertEqual(skipped_haplotype_count_by_reason, {})

    def test_allele_with_only_partial_end_pieces_adds_nothing(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count("CAGCAG|CAG,CAG|10|1;CA|CA|4|0", "CAG")
        self.assertEqual(weighted_piece_count_by_motif_row, {"CAG": 20})
        self.assertEqual(counted_haplotype_count, 10)
        self.assertEqual(skipped_haplotype_count_by_reason, {"only partial end pieces": 4})

    def test_pieces_of_several_alleles_add_up(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, _ = \
            count_motif_pieces_weighted_by_haplotype_count("TGTG|TG,TG|3|1;TGGA|TG,GA|2|0", "TG")
        self.assertEqual(weighted_piece_count_by_motif_row, {"TG": 2 * 3 + 2, "GA": 2})
        self.assertEqual(counted_haplotype_count, 5)

    def test_allele_with_skip_reason_adds_nothing(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count(
                "CAGCAG|CAG,CAG|10|1;ACGTN||4|0|contains_invalid_bases;*||3|0|spanning_del;AAAA||2|0|too_long", "CAG")
        self.assertEqual(weighted_piece_count_by_motif_row, {"CAG": 20})
        self.assertEqual(counted_haplotype_count, 10)
        self.assertEqual(skipped_haplotype_count_by_reason,
                         {"contains_invalid_bases": 4, "spanning_del": 3, "too_long": 2})

    def test_allele_with_count_0_adds_nothing(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count("CTCTCTCTC|CT,CT,CT,CT,C|0|1;GAGA|GA,GA|0|0", "CT")
        self.assertEqual(weighted_piece_count_by_motif_row, {})
        self.assertEqual(counted_haplotype_count, 0)
        self.assertEqual(skipped_haplotype_count_by_reason, {})

    def test_allele_with_empty_composition_adds_nothing(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count("||391|0", "CT")
        self.assertEqual(weighted_piece_count_by_motif_row, {})
        self.assertEqual(counted_haplotype_count, 0)
        self.assertEqual(skipped_haplotype_count_by_reason, {"empty composition": 391})

    def test_empty_unique_alleles(self):
        weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
            count_motif_pieces_weighted_by_haplotype_count("", "CT")
        self.assertEqual(weighted_piece_count_by_motif_row, {})
        self.assertEqual(counted_haplotype_count, 0)
        self.assertEqual(skipped_haplotype_count_by_reason, {})
        self.assertEqual(format_motif_frequencies_string(weighted_piece_count_by_motif_row), "")
        self.assertEqual(count_motif_rows_without_other(weighted_piece_count_by_motif_row), 0)

    def test_non_acgt_pieces_from_the_mono_di_bypass_go_to_other(self):
        self.assertEqual(compute_output_values_of_allele_data("ACACNNACAC|AC,AC,NN,AC,AC|5|0", "AC"),
                         ("AC:20,other:5", 1, 5))

    def test_rotations_and_reverse_complements_are_not_merged(self):
        self.assertEqual(compute_output_values_of_allele_data("CAGAGCCTG|CAG,AGC,CTG|1|0", "CAG"),
                         ("AGC:1,CAG:1,CTG:1", 3, 1))

    def test_only_counted_alleles_add_to_the_counted_haplotypes(self):
        self.assertEqual(
            compute_output_values_of_allele_data(
                "TGTG|TG,TG|7|1;TTTT|TTTT|3|0;||391|0;TGTGTG|TG,TG,TG|0|0;TGNTG||4|0|contains_invalid_bases", "TG"),
            ("TG:14,other:3", 1, 10))

    def test_record_with_the_wrong_number_of_fields_raises(self):
        with self.assertRaises(ValueError):
            count_motif_pieces_weighted_by_haplotype_count("CAGCAG|CAG,CAG|10", "CAG")


class FormatMotifFrequenciesStringTests(unittest.TestCase):
    def test_sorted_by_count_then_motif_with_other_last(self):
        self.assertEqual(format_motif_frequencies_string({"other": 50, "GA": 3, "TG": 7, "CA": 3}),
                         "TG:7,CA:3,GA:3,other:50")
        self.assertEqual(count_motif_rows_without_other({"other": 50, "GA": 3, "TG": 7, "CA": 3}), 3)

    def test_other_is_left_out_when_its_count_is_0(self):
        self.assertEqual(format_motif_frequencies_string({"TG": 7, "other": 0}), "TG:7")
        self.assertEqual(count_motif_rows_without_other({"TG": 7, "other": 0}), 1)

    def test_only_other(self):
        # An allele whose pieces all go to "other" still counts toward the counted haplotypes.
        self.assertEqual(compute_output_values_of_allele_data("TTTT|TTTT|3|0", "TG"), ("other:3", 0, 3))
        # The first and last T are partial copies of the TG motif, so only the 2 middle ones are counted
        self.assertEqual(compute_output_values_of_allele_data("TTTT|T,T,T,T|3|0", "TG"), ("other:6", 0, 3))


class MinimumShareOfCountedPiecesTests(unittest.TestCase):
    def test_motif_rows_under_0_15_percent_of_the_counted_pieces_are_added_to_other(self):
        # 10,000 counted pieces: 15 is exactly 0.15% and keeps its row; 14 is 0.14% and goes to other
        weighted_piece_count_by_motif_row = {"CAG": 9871, "CAA": 15, "CTG": 14, "other": 100}
        self.assertEqual(format_motif_frequencies_string(weighted_piece_count_by_motif_row), "CAG:9871,CAA:15,other:114")
        self.assertEqual(count_motif_rows_without_other(weighted_piece_count_by_motif_row), 2)

    def test_row_whose_motifs_are_all_under_the_minimum_share_writes_only_other(self):
        # One very common piece of another length, so neither motif reaches 0.15%
        weighted_piece_count_by_motif_row = {"CAG": 1, "CAA": 1, "other": 10000}
        self.assertEqual(format_motif_frequencies_string(weighted_piece_count_by_motif_row), "other:10002")
        self.assertEqual(count_motif_rows_without_other(weighted_piece_count_by_motif_row), 0)


class MotifRowCapTests(unittest.TestCase):
    def test_locus_with_more_motif_rows_than_the_cap(self):
        # 120 different 6 bp motifs, each the only piece of its own allele. Their counts fall in reverse alphabetical
        # order, so keeping the alphabetically first 100 motifs would fail. The motifs at positions 99 and 100 of
        # motifs_by_decreasing_count have the same count, so the motif decides which of them is the 100th row: the one
        # at position 100, which comes first alphabetically even though its allele comes later in the input.
        motifs_by_decreasing_count = sorted(
            ("".join(bases) for bases in itertools.islice(itertools.product("ACGT", repeat=6), 120)), reverse=True)
        haplotype_count_by_motif = {}
        for i, motif in enumerate(motifs_by_decreasing_count):
            if i < 99:
                haplotype_count_by_motif[motif] = 1000 - i
            elif i <= 100:
                haplotype_count_by_motif[motif] = 500
            else:
                haplotype_count_by_motif[motif] = 400 - i
        allele_data = ";".join([f"{motif}|{motif}|{haplotype_count_by_motif[motif]}|0"
                                for motif in motifs_by_decreasing_count] + ["ACACACACAC|ACACACACAC|7|0"])

        motif_frequencies_string, motif_count, counted_haplotype_count = compute_output_values_of_allele_data(
            allele_data, "AAAAAA")

        entries = [entry.split(":") for entry in motif_frequencies_string.split(",")]
        self.assertEqual(len(entries), 101)
        self.assertEqual([motif for motif, _ in entries[:100]],
                         motifs_by_decreasing_count[:99] + [motifs_by_decreasing_count[100]])
        self.assertEqual(entries[99], [motifs_by_decreasing_count[100], "500"])
        self.assertNotIn(motifs_by_decreasing_count[99], [motif for motif, _ in entries])
        dropped_motif_count_total = haplotype_count_by_motif[motifs_by_decreasing_count[99]] + sum(
            haplotype_count_by_motif[motif] for motif in motifs_by_decreasing_count[101:])
        self.assertEqual(entries[100], ["other", str(7 + dropped_motif_count_total)])
        self.assertEqual(sum(int(count) for _, count in entries), sum(haplotype_count_by_motif.values()) + 7)
        self.assertEqual(motif_count, 120)
        self.assertEqual(counted_haplotype_count, sum(haplotype_count_by_motif.values()) + 7)

    def test_capped_motif_rows_create_other(self):
        # The most frequent motifs are kept, not the alphabetically first ones
        self.assertEqual(format_motif_frequencies_string({"A": 1, "C": 2, "G": 3, "T": 1}, max_motif_rows_to_write=2),
                         "G:3,C:2,other:2")
        self.assertEqual(format_motif_frequencies_string({"A": 3, "C": 2}, max_motif_rows_to_write=2), "A:3,C:2")


class RealDataTests(unittest.TestCase):
    """Checks the output for the allele strings saved in the website's HPRC256 lookup-service fixtures."""

    def check_fixture(self, locus_id, interval, expected_motif_frequencies_string, expected_motif_count,
                      expected_counted_haplotype_count):
        allele_data = read_unique_alleles_from_fixture(locus_id, interval)
        self.assertEqual(
            compute_output_values_of_allele_data(allele_data, get_motif_of_locus_id(locus_id)),
            (expected_motif_frequencies_string, expected_motif_count, expected_counted_haplotype_count))

    def test_dinucleotide_locus(self):
        self.assertEqual(read_unique_alleles_from_fixture("21-39511106-39511115-TG", "21:39511106-39511115"),
                         "TGTGTGTGT|TG,TG,TG,TG,T|309|1;GTGTGTGT|G,TG,TG,TG,T|203|0")
        # Both alleles end in a partial T, and the second also starts with a partial G: 4 x 309 + 3 x 203 TG pieces,
        # and nothing in "other"
        self.check_fixture("21-39511106-39511115-TG", "21:39511106-39511115", "TG:1845", 1, 309 + 203)

    def test_8bp_motif_locus(self):
        # 2 of the 42 haplotypes carry alleles made only of partial end pieces, so 40 are counted
        self.check_fixture(
            "21-14671542-14671569-TATGTATA", "21:14671542-14671569",
            "TATGTATA:120,CACATATA:14,TATATACA:14,TATGTGTA:14,ATGTTATA:2,CATATATA:2,TATATACAC:2,TGTGTATA:2,other:18",
            8, 40)

    def test_5bp_motif_locus_with_many_motifs(self):
        allele_data = read_unique_alleles_from_fixture("4-93448788-93448861-CCCTT", "4:93448788-93448861")
        motif_frequencies_string, motif_count, counted_haplotype_count = compute_output_values_of_allele_data(
            allele_data, "CCCTT")
        # Leaving out the 520 partial end pieces (9 of them CCTT) leaves 11,637 counted pieces. 5 motifs have at least
        # 0.15% of them: CCCTT, CCCTTC, CCTT (67), CCCTC (22) and CCCT (20, 0.172%). The pieces of the other motifs
        # of their own length are added to the pieces of other lengths, 54 in all.
        self.assertEqual(motif_frequencies_string, "CCCTT:9220,CCCTTC:2254,CCTT:67,CCCTC:22,CCCT:20,other:54")
        self.assertEqual(motif_count, 5)
        self.assertEqual(counted_haplotype_count, 512)

    def test_locus_with_empty_composition_and_count_0_reference_allele(self):
        self.assertEqual(
            read_unique_alleles_from_fixture("X-7702585-7702594-CT", "X:7702585-7702594"),
            "||391|0;CTCTCTCTCCTCTCTGTCTCCCTGT|CT,CT,CT,CT,C,CT,CT,CT,GT,CT,CC,CT,GT|2|0;CTCTCTCTC|CT,CT,CT,CT,C|0|1")
        # The 391 empty-composition haplotypes and the count-0 reference allele aren't counted.
        self.check_fixture("X-7702585-7702594-CT", "X:7702585-7702594", "CT:18,GT:4,CC:2,other:2", 3, 2)


PER_SAMPLE_TSV_HEADER_LINES = [
    "##HPRC256_sample_ids_in_code_order=HG00096,HG00097",
    "##per_sample_entry_fields=code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation",
    "#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\tunique_alleles",
]

PER_SAMPLE_TSV_DATA_ROWS = [
    # no TRViz data
    "1\t100\t110\t1-100-110-CAG\t1:100-110\t\t1-100-110-CAG\t00|EUR|XY|||.||;01|EUR|XX|||.||\t",
    "21\t39511106\t39511115\t21-39511106-39511115-TG\t21:39511106-39511115\t\t21-39511106-39511115-TG\t"
    "00|EUR|XY|4,4||0,0||;01|EUR|XX|4,3||0,1||\tTGTGTGTGT|TG,TG,TG,TG,T|309|1;GTGTGTGT|G,TG,TG,TG,T|203|0",
    # every allele record is skipped
    "X\t25013529\t25013565\tX-25013529-25013565-NGC\tX:25013529-25013565\t\tX-25013529-25013565-NGC\t"
    "00|EUR|XY|||0||;01|EUR|XX|||0,0||\tGGCCGC||3|1|contains_invalid_bases;||2|0",
    # only "other" pieces
    "X\t7702585\t7702594\tX-7702585-7702594-CT\tX:7702585-7702594\t\tX-7702585-7702594-CT\t"
    "00|EUR|XY|||0||;01|EUR|XX|||0,0||\tCCCC|CCCC|3|0",
    # a variation cluster interval, whose end pieces GATG and TGTC carry flanking bases and are left out
    "2\t200\t206\t2-200-206-TG\t2:198-208\t2:198-208\tVC:2:198-208\t"
    "00|EUR|XY|||0||;01|EUR|XX|||0,0||\tGATGTGTGTGTC|GATG,TG,TG,TGTC|4|0",
]


def write_gzipped_lines(path, lines):
    with gzip.open(path, "wt") as gzipped_file:
        for line in lines:
            gzipped_file.write(line + "\n")


def run_main(argv):
    """Runs main() with the given arguments and returns what it printed."""
    printed_output = io.StringIO()
    with mock.patch.object(sys, "argv", ["compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py"]
                           + argv), contextlib.redirect_stdout(printed_output):
        main()
    return printed_output.getvalue()


class MainTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.temp_dir_path = Path(self.temp_dir.name)

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_end_to_end(self):
        per_sample_tsv_path = self.temp_dir_path / "per_sample.tsv.gz"
        write_gzipped_lines(per_sample_tsv_path, PER_SAMPLE_TSV_HEADER_LINES + PER_SAMPLE_TSV_DATA_ROWS)
        output_tsv_path = self.temp_dir_path / "motif_frequencies.tsv.gz"
        printed_output = run_main(["--per-sample-tsv", str(per_sample_tsv_path),
                                   "--output-tsv", str(output_tsv_path)])

        with gzip.open(output_tsv_path, "rt") as output_tsv_file:
            self.assertEqual(output_tsv_file.read(), (
                "LocusId\tinterval\tHPRC256_MotifFrequencies\tHPRC256_NumUniqueMotifs\t"
                "HPRC256_NumHaplotypesCountedInMotifFrequencies\n"
                "21-39511106-39511115-TG\t21:39511106-39511115\tTG:1845\t1\t512\n"
                "X-7702585-7702594-CT\tX:7702585-7702594\tother:3\t0\t3\n"
                "2-200-206-TG\t2:198-208\tTG:8\t1\t4\n"))
        self.assertIn("Rows read: 5\n", printed_output)
        self.assertIn("Rows with empty unique_alleles: 1\n", printed_output)
        self.assertIn("Rows written: 3\n", printed_output)
        self.assertIn("Rows written with fewer than 10 counted haplotypes: 2\n", printed_output)
        self.assertIn("Rows written with more than 100 motif rows (the rest added to other): 0\n", printed_output)
        self.assertIn("Largest HPRC256_NumUniqueMotifs (before the cap): 1, at 21-39511106-39511115-TG "
                      "21:39511106-39511115\n", printed_output)
        self.assertIn("Rows with unique_alleles but no counted pieces (not written): 1\n", printed_output)
        self.assertIn("Haplotypes counted (summed over rows): 519\n", printed_output)
        self.assertIn("    contains_invalid_bases: 3\n", printed_output)
        self.assertIn("    empty composition: 2\n", printed_output)

        # The same input gives the same bytes, even when written to a file with another name. Two runs within the same
        # second would match even with the current time in the gzip header, so its time field (bytes 4 to 7) is
        # checked directly.
        second_output_tsv_path = self.temp_dir_path / "motif_frequencies_second_run.tsv.gz"
        run_main(["--per-sample-tsv", str(per_sample_tsv_path), "--output-tsv", str(second_output_tsv_path)])
        self.assertEqual(second_output_tsv_path.read_bytes(), output_tsv_path.read_bytes())
        self.assertEqual(output_tsv_path.read_bytes()[4:8], b"\x00\x00\x00\x00")

    def test_summary_names_the_locus_with_the_most_motifs_when_every_row_has_only_other(self):
        # The last data row's only piece, CCCC, isn't a CT motif row, so the run writes one row with 0 motifs
        per_sample_tsv_path = self.temp_dir_path / "per_sample.tsv.gz"
        write_gzipped_lines(per_sample_tsv_path, PER_SAMPLE_TSV_HEADER_LINES + PER_SAMPLE_TSV_DATA_ROWS[3:4])
        printed_output = run_main(["--per-sample-tsv", str(per_sample_tsv_path),
                                   "--output-tsv", str(self.temp_dir_path / "motif_frequencies.tsv.gz")])
        self.assertIn("Largest HPRC256_NumUniqueMotifs (before the cap): 0, at X-7702585-7702594-CT "
                      "X:7702585-7702594\n", printed_output)

    def check_failed_run_leaves_the_earlier_output_unchanged(self, per_sample_tsv_lines, expected_exception):
        """Runs main() on input that makes it fail, and checks that an output from an earlier run is unchanged and no
        partial output is left behind. Returns the raised exception."""
        per_sample_tsv_path = self.temp_dir_path / "per_sample.tsv.gz"
        write_gzipped_lines(per_sample_tsv_path, per_sample_tsv_lines)
        output_tsv_path = self.temp_dir_path / "motif_frequencies.tsv.gz"
        output_tsv_path.write_bytes(b"output of an earlier run")
        with self.assertRaises(expected_exception) as exception_context:
            run_main(["--per-sample-tsv", str(per_sample_tsv_path), "--output-tsv", str(output_tsv_path)])
        self.assertEqual(output_tsv_path.read_bytes(), b"output of an earlier run")
        self.assertEqual(sorted(path.name for path in self.temp_dir_path.iterdir()),
                         ["motif_frequencies.tsv.gz", "per_sample.tsv.gz"])
        return exception_context.exception

    def test_unexpected_column_header_exits_and_leaves_the_earlier_output_unchanged(self):
        exception = self.check_failed_run_leaves_the_earlier_output_unchanged(
            PER_SAMPLE_TSV_HEADER_LINES[:-1] + ["#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tunique_alleles"]
            + PER_SAMPLE_TSV_DATA_ROWS[1:2], SystemExit)
        self.assertIn("column header line", str(exception.code))

    def test_row_with_missing_columns_raises_and_leaves_the_earlier_output_unchanged(self):
        exception = self.check_failed_run_leaves_the_earlier_output_unchanged(
            PER_SAMPLE_TSV_HEADER_LINES + PER_SAMPLE_TSV_DATA_ROWS[1:2] + ["21\t100\t110\t21-100-110-TG"], ValueError)
        self.assertIn("Data row 2", str(exception))


if __name__ == "__main__":
    unittest.main()
