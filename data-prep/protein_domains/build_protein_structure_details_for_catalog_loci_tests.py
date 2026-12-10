import gzip
import json
import tempfile
import unittest
from pathlib import Path

from build_pfam_and_mobidblite_annotations_for_catalog_loci import convert_amino_acid_range_to_genomic_pieces
from build_protein_structure_details_for_catalog_loci import (
    MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS, SiftsSegment, build_protein_structure_details_json,
    check_stored_chain_against_downloaded_file, choose_uniprot_accession, compute_resolution_and_method_rank,
    convert_genomic_interval_to_amino_acid_range, describe_chains_that_resolve_repeat,
    do_sequences_differ_only_by_repeat_copies,
    find_reasons_chain_is_not_eligible_as_default, is_segment_numbered_linearly, parse_fasta_sequences,
    parse_gencode_swissprot_metadata, parse_sifts_segments_tsv, parse_wwpdb_methods, parse_wwpdb_resolutions,
    place_amino_acid_range_in_uniprot_sequence, rank_experimental_chains_and_mark_default_candidates,
    write_column_tsv)

HTT = "P42858"
MBP = "P0AEX9"

# 3iot chain C: maltose-binding protein, then HTT aa 1-25, 27-32 and 37-53 (the construct has 17 Q in place of
# UniProt's 21, aa 18-38)
SEGMENTS_OF_3IOT_CHAIN_C = [
    SiftsSegment(MBP, 1, 358, "1", "358", 27, 384),
    SiftsSegment(HTT, 371, 395, "371", "395", 1, 25),
    SiftsSegment(HTT, 397, 402, "397", "402", 27, 32),
    SiftsSegment(HTT, 403, 419, "403", "419", 37, 53),
]


def make_structure(pdb_id, num_resolved=21, resolution=2.0, method="X-ray", fraction=1.0, repeat_length=21,
                   num_resolved_of_protein=100, num_near=50, chain="A"):
    return {"pdbId": pdb_id, "authorChainId": chain, "method": method, "resolutionInAngstroms": resolution,
            "numRepeatResiduesResolved": num_resolved, "highlightedAuthorResidueRanges": [[18, 38]],
            "fractionOfResolvedChainThatIsThisProtein": fraction, "otherUniprotAccessionsInChain": [],
            "authorResidueRangesOfOtherProteins": [],
            "repeatLengthInStructure": repeat_length, "numResolvedResiduesOfThisProtein": num_resolved_of_protein,
            "numResolvedResiduesOfThisProteinNearRepeat": num_near}


class ConvertGenomicIntervalTests(unittest.TestCase):

    def test_plus_strand(self):
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 130)], "+", 0, 100, 103), (1, 1))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 130)], "+", 0, 104, 109), (2, 3))

    def test_minus_strand(self):
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 130)], "-", 0, 127, 130), (1, 1))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 130)], "-", 0, 121, 126), (2, 3))

    def test_first_frame_1_and_2(self):
        # frame 1: aa 1 is only base 100; frame 2: aa 1 is bases 100-101
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 131)], "+", 1, 100, 101), (1, 1))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 131)], "+", 1, 101, 104), (2, 2))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 131)], "+", 2, 100, 102), (1, 1))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 131)], "+", 2, 102, 103), (2, 2))

    def test_codon_split_across_exons(self):
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 104), (200, 208)], "+", 0, 103, 104),
                         (2, 2))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 104), (200, 208)], "+", 0, 200, 202),
                         (2, 2))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(200, 204), (100, 108)], "-", 0, 106, 201),
                         (2, 2))

    def test_locus_partly_outside_the_coding_sequence(self):
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 130)], "+", 0, 90, 106), (1, 2))
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 130)], "+", 0, 0, 50), None)
        # an intron between the pieces holds no coding base
        self.assertEqual(convert_genomic_interval_to_amino_acid_range([(100, 104), (200, 208)], "+", 0, 150, 160), None)

    def test_round_trip_through_the_existing_converter(self):
        for strand in "+-":
            for first_frame in (0, 1, 2):
                pieces = [(100, 117), (200, 230), (300, 311)] if strand == "+" else [(300, 311), (200, 230), (100, 117)]
                for aa_start in range(2, 10):
                    for aa_end in range(aa_start, 15):
                        genomic = convert_amino_acid_range_to_genomic_pieces(
                            pieces, strand, first_frame, aa_start, aa_end)
                        self.assertEqual(convert_genomic_interval_to_amino_acid_range(
                            pieces, strand, first_frame, genomic[0][0], genomic[-1][1]), (aa_start, aa_end),
                            (strand, first_frame, aa_start, aa_end))


class PlaceAminoAcidRangeTests(unittest.TestCase):
    LEFT = "MATLEKLMKAFESLKSF"
    RIGHT = "PPPPPPPPPPPQLPQPPPQAQPLLPQPQ"

    def test_identical_sequences(self):
        sequence = self.LEFT + "Q" * 21 + self.RIGHT
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(sequence, 18, 38, sequence), (18, 38, None))

    def test_another_isoform(self):
        # UniProt has 5 more amino acids before the repeat's flank
        ensembl = self.LEFT + "Q" * 21 + self.RIGHT
        uniprot = "WWWWW" + ensembl
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 18, 38, uniprot), (23, 43, None))

    def test_different_repeat_count(self):
        ensembl = self.LEFT + "Q" * 19 + self.RIGHT
        uniprot = self.LEFT + "Q" * 23 + self.RIGHT
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 18, 36, uniprot), (18, 40, None))

    def test_flank_found_twice(self):
        ensembl = "A" * 3 + self.LEFT + "Q" * 21 + self.RIGHT
        uniprot = self.LEFT + "W" + self.LEFT + "Q" * 21 + self.RIGHT + "G"
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 21, 41, uniprot),
                         (None, None, "flank_not_found_once_in_uniprot"))

    def test_flank_lengthened_until_it_occurs_once(self):
        # the first 10 amino acids of RIGHT are prolines, which occur twice in its 11 prolines, so 11 are used
        ensembl = self.LEFT + "Q" * 19 + self.RIGHT
        uniprot = "G" + self.LEFT + "Q" * 23 + self.RIGHT
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 18, 36, uniprot), (19, 41, None))
        # a flank that occurs twice even at 30 amino acids
        duplicated = "ACDEFGHIKLMNPQRSTVWY" * 2
        ensembl = duplicated + "QQQ" + self.RIGHT
        uniprot = duplicated + "W" + duplicated + "QQQQ" + self.RIGHT
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 41, 43, uniprot),
                         (None, None, "flank_not_found_once_in_uniprot"))

    def test_sequence_between_the_flanks_that_isnt_a_repeat_copy(self):
        # UniProt has an alternative exon between the flanks, not extra repeat copies
        ensembl = self.LEFT + "QQ" + self.RIGHT
        uniprot = self.LEFT + "RFAVNFQTGFSG" + self.RIGHT
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 18, 19, uniprot),
                         (None, None, "repeat_differs_in_uniprot"))

    def test_do_sequences_differ_only_by_repeat_copies(self):
        self.assertTrue(do_sequences_differ_only_by_repeat_copies("Q" * 19, "Q" * 23))
        self.assertTrue(do_sequences_differ_only_by_repeat_copies("QQHQHQQ", "QQHQHQHQQ"))
        self.assertTrue(do_sequences_differ_only_by_repeat_copies("AAAA", "AGAA"))
        # more extra residues than the shorter sequence has
        self.assertTrue(do_sequences_differ_only_by_repeat_copies("QQ", "QQQQQ"))
        self.assertTrue(do_sequences_differ_only_by_repeat_copies("EQQQH", "EQQQQQQQQQQH"))
        self.assertTrue(do_sequences_differ_only_by_repeat_copies("QLQVQLQ", "QLQVQLQVQLQ"))
        # too little of the shorter sequence to show the period
        self.assertFalse(do_sequences_differ_only_by_repeat_copies("QLQ", "QLQVQLQ"))
        self.assertFalse(do_sequences_differ_only_by_repeat_copies("QQ", "QQRFAV"))
        self.assertFalse(do_sequences_differ_only_by_repeat_copies("", "QQQ"))
        self.assertFalse(do_sequences_differ_only_by_repeat_copies("G", "ITEQPRSQHTLQ"))

    def test_flanks_out_of_order(self):
        ensembl = "ACDEFGHIKL" + "QQ" + "MNPQRSTVWY"
        uniprot = "MNPQRSTVWY" + "ACDEFGHIKL"
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 11, 12, uniprot),
                         (None, None, "flanks_adjacent_overlapping_or_out_of_order_in_uniprot"))
        # UniProt lacks the repeat, so its flanks are next to each other
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(
            "MATLEKLMKAFESLKSF" + "QQQ" + "PLLPQPQAAWWCDE", 18, 20, "MATLEKLMKAFESLKSFPLLPQPQAAWWCDEG"),
            (None, None, "flanks_adjacent_overlapping_or_out_of_order_in_uniprot"))

    def test_repeat_near_a_protein_end(self):
        # a short flank can't tell a shorter isoform's end from UniProt's, so the repeat isn't placed
        ensembl = "MQQQQQ" + self.RIGHT
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 2, 6, "MQQQQQQQ" + self.RIGHT),
                         (None, None, "repeat_near_end_of_ensembl_protein"))
        ensembl = self.LEFT + "QQQQ"
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 18, 21, self.LEFT + "QQQQQQWWWW"),
                         (None, None, "repeat_near_end_of_ensembl_protein"))
        # identical sequences need no flanks
        self.assertEqual(place_amino_acid_range_in_uniprot_sequence(ensembl, 18, 21, ensembl), (18, 21, None))


class ParserTests(unittest.TestCase):

    def test_parse_fasta_sequences(self):
        self.assertEqual(parse_fasta_sequences([">sp|P1|A_HUMAN x\n", "MAC\n", "DE\n", ">sp|P2|B_HUMAN\n", "MK\n"]),
                         {"sp|P1|A_HUMAN x": "MACDE", "sp|P2|B_HUMAN": "MK"})

    def test_parse_gencode_swissprot_metadata(self):
        self.assertEqual(parse_gencode_swissprot_metadata(
            ["ENST1.2\tQ2\tQ2.3\n", "ENST1.2\tP1\tP1.5\n", "ENST2.1\tP3\tP3.1\n"]),
            {"ENST1": ["P1", "Q2"], "ENST2": ["P3"]})

    def test_choose_uniprot_accession(self):
        self.assertEqual(choose_uniprot_accession(["P1", "Q2"], "MK", {"P1": "MA", "Q2": "MK"}), "Q2")
        self.assertEqual(choose_uniprot_accession(["P1", "Q2"], "MW", {"P1": "MA", "Q2": "MK"}), "P1")
        self.assertIsNone(choose_uniprot_accession([], "MW", {}))

    def test_parse_sifts_segments_tsv(self):
        segments = parse_sifts_segments_tsv([
            "# 2026/12/06 - 23:04\n", "PDB\tCHAIN\tSP_PRIMARY\tRES_BEG\tRES_END\tPDB_BEG\tPDB_END\tSP_BEG\tSP_END\n",
            "3iot\tC\tP0AEX9\t1\t358\t1\t358\t27\t384\n", "3iot\tC\tP42858\t371\t430\t371\t\t1\t64\n"])
        self.assertEqual(segments, {("3iot", "C"): [SiftsSegment(MBP, 1, 358, "1", "358", 27, 384),
                                                     SiftsSegment(HTT, 371, 430, "371", "", 1, 64)]})

    def test_parse_wwpdb_resolutions(self):
        self.assertEqual(parse_wwpdb_resolutions([
            "PROTEIN DATA BANK LIST OF IDCODES AND DATA RESOLUTION VALUES\n", "IDCODE       RESOLUTION\n",
            "------  -    ----------\n", "3IOT\t;\t3.5\n", "1D3Z\t;\t-1.00\n"]), {"3iot": 3.5})

    def test_parse_wwpdb_methods(self):
        self.assertEqual(parse_wwpdb_methods(["3iot\tprot\tdiffraction\n", "6x9o\tprot\tEM\n", "1d3z\tprot\tNMR\n",
                                              "9xyz\tprot\tother\n"]),
                         {"3iot": "X-ray", "6x9o": "cryo-EM", "1d3z": "NMR", "9xyz": "other"})


class DescribeChainsTests(unittest.TestCase):

    def describe(self, segments, all_mapped_segments=(), repeat_start=18, repeat_end=38):
        return describe_chains_that_resolve_repeat(
            HTT, repeat_start, repeat_end, [("3iot", "C")], {("3iot", "C"): segments},
            {("3iot", "C"): list(all_mapped_segments)}, {"3iot": "X-ray"}, {"3iot": 3.5})

    def test_is_segment_numbered_linearly(self):
        self.assertTrue(is_segment_numbered_linearly(SiftsSegment(HTT, 1, 10, "5", "14", 3, 12)))
        self.assertFalse(is_segment_numbered_linearly(SiftsSegment(HTT, 1, 10, "5A", "14", 3, 12)))
        self.assertFalse(is_segment_numbered_linearly(SiftsSegment(HTT, 1, 12, "5", "14", 3, 12)))
        self.assertFalse(is_segment_numbered_linearly(SiftsSegment(HTT, 1, 10, "5", "16", 3, 12)))
        self.assertFalse(is_segment_numbered_linearly(SiftsSegment(HTT, 1, 10, "5", "", 3, 12)))

    def test_fusion_chain_with_gaps_and_a_shorter_repeat(self):
        descriptions, skipped = self.describe(SEGMENTS_OF_3IOT_CHAIN_C)
        self.assertEqual(skipped, {})
        self.assertEqual(descriptions, [{
            "pdbId": "3iot", "authorChainId": "C", "method": "X-ray", "resolutionInAngstroms": 3.5,
            "numRepeatResiduesResolved": 16, "highlightedAuthorResidueRanges": [[388, 404]],
            "fractionOfResolvedChainThatIsThisProtein": round(48 / 406, 3), "otherUniprotAccessionsInChain": [MBP],
            "authorResidueRangesOfOtherProteins": [[1, 358]], "repeatLengthInStructure": 17, "numResolvedResiduesOfThisProtein": 48,
            "numResolvedResiduesOfThisProteinNearRepeat": 48,
        }])

    def test_repeat_length_from_all_mapped_residues_when_an_end_is_unresolved(self):
        # aa 36-38 aren't resolved, so the repeat length comes from the segment of all mapped residues
        segments = [SiftsSegment(HTT, 1, 35, "1", "35", 1, 35), SiftsSegment(HTT, 39, 90, "39", "90", 39, 90)]
        descriptions, _ = self.describe(segments, [SiftsSegment(HTT, 1, 90, "1", "90", 1, 90)])
        self.assertEqual(descriptions[0]["numRepeatResiduesResolved"], 18)
        self.assertEqual(descriptions[0]["highlightedAuthorResidueRanges"], [[18, 35]])
        self.assertEqual(descriptions[0]["repeatLengthInStructure"], 21)
        # a mapped segment with a gap leaves the length unknown
        descriptions, _ = self.describe(segments, [SiftsSegment(HTT, 1, 86, "1", "", 1, 90)])
        self.assertIsNone(descriptions[0]["repeatLengthInStructure"])

    def test_chain_without_resolved_repeat_residues_is_left_out(self):
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 90, "1", "90", 95, 184)])
        self.assertEqual((descriptions, skipped), ([], {}))

    def test_insertion_code_in_the_repeat_skips_the_chain(self):
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 90, "1A", "90", 1, 90)])
        self.assertEqual(descriptions, [])
        self.assertEqual(sum(skipped.values()), 1)
        # but a chain with an insertion code elsewhere is kept
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 60, "1", "60", 1, 60),
                                               SiftsSegment(HTT, 61, 90, "61A", "90", 61, 90)])
        self.assertEqual(len(descriptions), 1)
        self.assertEqual(skipped, {})

    def test_fused_partner_with_higher_author_numbers_before_the_repeat_is_kept(self):
        # a fused partner numbered 1002-1106 before HTT numbered 1-90 shares no author number with the repeat
        descriptions, skipped = self.describe([SiftsSegment(MBP, 1, 105, "1002", "1106", 27, 131),
                                               SiftsSegment(HTT, 106, 195, "1", "90", 1, 90)])
        self.assertEqual(skipped, {})
        self.assertEqual(descriptions[0]["highlightedAuthorResidueRanges"], [[18, 38]])

    def test_author_numbers_that_jump_inside_the_repeat_give_one_range_per_run(self):
        # aa 18-25 are numbered 18-25, and aa 30-38 (after a 4 residue insert) are numbered 1001-1009
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 25, "1", "25", 1, 25),
                                               SiftsSegment(HTT, 30, 90, "1001", "1061", 30, 90)])
        self.assertEqual(skipped, {})
        self.assertEqual(descriptions[0]["highlightedAuthorResidueRanges"], [[18, 25], [1001, 1009]])
        self.assertEqual(descriptions[0]["numRepeatResiduesResolved"], 17)

    def test_non_linear_segment_whose_numbers_may_overlap_the_repeat_skips_the_chain(self):
        # the partner's numbers run from 1092 down to 10, so some may equal the repeat's 18-38
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 90, "1", "90", 1, 90),
                                               SiftsSegment(MBP, 91, 190, "1092", "10", 27, 120)])
        self.assertEqual(descriptions, [])
        self.assertEqual(sum(skipped.values()), 1)

    def test_fused_partner_inside_the_repeat_numbered_like_the_protein_skips_the_chain(self):
        # T4 lysozyme sits between aa 25 and 26 of the repeat, numbered on from the protein's own numbers
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 25, "1", "25", 1, 25),
                                               SiftsSegment("P00720", 26, 186, "26", "186", 2, 162),
                                               SiftsSegment(HTT, 187, 251, "187", "251", 26, 90)])
        self.assertEqual(descriptions, [])
        self.assertEqual(skipped, {"other residues of the chain may share the repeat's author numbers": 1})

    def test_chain_with_two_copies_of_the_protein_is_skipped(self):
        descriptions, skipped = self.describe([SiftsSegment(HTT, 1, 90, "1", "90", 1, 90),
                                               SiftsSegment(HTT, 101, 190, "1001", "1090", 1, 90)])
        self.assertEqual(descriptions, [])
        self.assertEqual(skipped, {"the chain holds more than one copy of the repeat": 1})

    def test_author_numbers_shared_with_another_part_of_the_chain_skip_the_chain(self):
        # the fused partner is numbered 1-358 and HTT 1-64, so the repeat's author numbers aren't unique
        descriptions, skipped = self.describe([SiftsSegment(MBP, 1, 358, "1", "358", 27, 384),
                                               SiftsSegment(HTT, 371, 434, "1", "64", 1, 64)])
        self.assertEqual(descriptions, [])
        self.assertEqual(sum(skipped.values()), 1)


class EligibilityAndRankingTests(unittest.TestCase):

    def test_reasons_not_eligible(self):
        self.assertEqual(find_reasons_chain_is_not_eligible_as_default(make_structure("1abc"), 21), [])
        self.assertEqual(find_reasons_chain_is_not_eligible_as_default(make_structure(
            "1abc", num_resolved=16, resolution=3.6, fraction=0.12, repeat_length=17, num_resolved_of_protein=29), 21),
            ["mostly_other_protein", "repeat_mostly_unresolved", "too_few_resolved_residues",
             "repeat_length_not_confirmed", "low_resolution"])
        self.assertEqual(find_reasons_chain_is_not_eligible_as_default(make_structure(
            "1abc", method="NMR", resolution=None), 21), [])
        self.assertEqual(find_reasons_chain_is_not_eligible_as_default(make_structure(
            "1abc", method="cryo-EM", resolution=None), 21), ["low_resolution"])
        self.assertEqual(find_reasons_chain_is_not_eligible_as_default(make_structure(
            "1abc", method="other", resolution=None, repeat_length=None), 21),
            ["repeat_length_not_confirmed", "other_method"])
        # exactly at the thresholds is eligible
        self.assertEqual(find_reasons_chain_is_not_eligible_as_default(make_structure(
            "1abc", num_resolved=8, resolution=3.5, fraction=0.5, repeat_length=10, num_resolved_of_protein=30), 10), [])

    def test_resolution_and_method_rank(self):
        ranks = [compute_resolution_and_method_rank(make_structure("1abc", method=method, resolution=resolution))
                 for method, resolution in [("X-ray", 1.5), ("cryo-EM", 2.0), ("X-ray", 2.4), ("cryo-EM", 3.5),
                                            ("X-ray", 4.0), ("cryo-EM", None), ("NMR", None)]]
        self.assertEqual(ranks, sorted(ranks))
        self.assertEqual(len(set(ranks)), len(ranks))

    def test_ranking(self):
        structures = [
            make_structure("9fus", fraction=0.1),  # not eligible, so after every eligible one
            make_structure("5low", resolution=3.2),
            make_structure("4hig", resolution=1.8),
            make_structure("3emx", resolution=1.8, method="cryo-EM"),
            make_structure("2nmr", method="NMR", resolution=None),
            make_structure("6few", num_resolved=20, resolution=1.0),
            make_structure("1nea", resolution=1.8, num_near=10),
        ]
        ranked, num_entries = rank_experimental_chains_and_mark_default_candidates(structures, 21)
        self.assertEqual([s["pdbId"] for s in ranked], ["4hig", "1nea", "3emx", "5low", "2nmr", "6few", "9fus"])
        self.assertEqual(num_entries, 7)
        self.assertEqual([s["isEligibleAsDefault"] for s in ranked], [True] * 6 + [False])
        self.assertEqual(ranked[-1]["reasonsNotEligibleAsDefault"], ["mostly_other_protein"])

    def test_one_chain_per_entry(self):
        ranked, num_entries = rank_experimental_chains_and_mark_default_candidates([
            make_structure("1abc", chain="B", num_resolved=18), make_structure("1abc", chain="A", fraction=0.2),
            make_structure("1abc", chain="C", num_resolved=19)], 21)
        self.assertEqual([(s["pdbId"], s["authorChainId"]) for s in ranked], [("1abc", "C")])
        self.assertEqual(num_entries, 1)

    def test_cap_on_the_number_listed(self):
        ranked, num_entries = rank_experimental_chains_and_mark_default_candidates(
            [make_structure(f"{i}xyz") for i in range(MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS + 3)], 21)
        self.assertEqual(len(ranked), MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS)
        self.assertEqual(num_entries, MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS + 3)


class OutputTests(unittest.TestCase):

    def test_json_value(self):
        structures, _ = rank_experimental_chains_and_mark_default_candidates([make_structure("1abc")], 21)
        structures[0]["numAtomsInEntry"] = 1234
        value = json.loads(build_protein_structure_details_json(
            {"uniprotAccession": HTT, "repeatAaStartInUniprot": 18, "experimentalStructures": structures}))
        self.assertEqual(value["uniprotAccession"], HTT)
        self.assertEqual(value["experimentalStructures"], [{
            "pdbId": "1abc", "authorChainId": "A", "method": "X-ray", "resolutionInAngstroms": 2.0,
            "numRepeatResiduesResolved": 21, "highlightedAuthorResidueRanges": [[18, 38]],
            "fractionOfResolvedChainThatIsThisProtein": 1.0, "otherUniprotAccessionsInChain": [],
            "authorResidueRangesOfOtherProteins": [], "repeatLengthInStructure": 21, "numAtomsInEntry": 1234, "isEligibleAsDefault": True,
            "reasonsNotEligibleAsDefault": []}])

    def test_write_column_tsv(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "out.tsv.gz"
            write_column_tsv([("1-100-121-CAG", '{"a":"b, c"}')], path)
            with gzip.open(path, "rt") as f:
                self.assertEqual(f.read(), 'LocusId\tProteinStructureDetails\n1-100-121-CAG\t{"a":"b, c"}\n')
            with self.assertRaises(ValueError):
                write_column_tsv([("1-100-121-CAG", "a\tb")], path)


class CheckAgainstDownloadedFileTests(unittest.TestCase):
    MMCIF = """data_3IOT
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.pdbx_PDB_ins_code
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N GLN ? 388 C 1
ATOM 2 CA GLN ? 388 C 1
ATOM 3 CA GLN ? 389 C 1
ATOM 4 CA PRO ? 390 C 1
ATOM 5 CA GLN A 391 C 1
ATOM 6 CA GLN ? 392 B 1
ATOM 7 CA GLN ? 393 C 2
"""

    def test_check(self):
        # 388 and 389 match; 390 is PRO, not Q; 391 has an insertion code, 392 is in chain B and 393 in model 2, so
        # all three are missing
        self.assertEqual(check_stored_chain_against_downloaded_file(
            self.MMCIF, "C", {388: "Q", 389: "Q", 390: "Q", 391: "Q", 392: "Q", 393: "Q"}), (3, 1))


if __name__ == "__main__":
    unittest.main()
