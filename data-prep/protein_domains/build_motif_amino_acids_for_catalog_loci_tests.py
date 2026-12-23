import unittest

from build_motif_amino_acids_for_catalog_loci import (
    compute_amino_acid_purity, find_longest_amino_acid_repeat, format_amino_acids, get_locus_amino_acids)


def make_protein(cds_pieces, strand="+", first_frame=0):
    return {"cdsPieces": cds_pieces, "strand": strand, "firstFrame": first_frame}


class MotifAminoAcidsTests(unittest.TestCase):

    def test_only_amino_acids_that_are_all_copies_of_a_unit_are_collapsed(self):
        for amino_acids, expected in [
                ("Q", "Gln"), ("QQQ", "Gln x 3"), ("QA", "Gln-Ala"), ("QAQA", "(Gln-Ala) x 2"),
                ("QAA", "Gln-Ala-Ala"), ("GGYGG", "Gly-Gly-Tyr-Gly-Gly"), ("GGPGGP", "(Gly-Gly-Pro) x 2"),
                ("PHGGGWGQ", "Pro-His-Gly-Gly-Gly-Trp-Gly-Gln")]:
            self.assertEqual(format_amino_acids(amino_acids), expected)

    def test_locus_amino_acids_are_those_with_all_of_their_codon_in_the_locus(self):
        sequence = "ACDEFGHIKLMNPQRSTVWY"
        # The number of coding bases before the locus sets the frame
        for exon_start, expected in [(100, "ACD"), (97, "CDE"), (96, "DE"), (95, "DE")]:
            self.assertEqual(get_locus_amino_acids(make_protein([(exon_start, 160)]), sequence, 100, 109), expected)
        # On the - strand, the codons are counted from the exon's end
        for exon_end, expected in [(109, "ACD"), (112, "CDE"), (113, "DE")]:
            self.assertEqual(get_locus_amino_acids(
                make_protein([(50, exon_end)], strand="-"), sequence, 100, 109), expected)
        # Only the coding part of the locus counts
        self.assertEqual(get_locus_amino_acids(make_protein([(50, 106)]), sequence * 2, 100, 130), "V")

    def test_the_frame_continues_across_exons_and_incomplete_first_codons(self):
        # The first exon has 4 bases, so the second one starts at the second base of the second codon
        self.assertEqual(get_locus_amino_acids(make_protein([(50, 54), (100, 200)]), "ACDEFGH", 100, 109), "DE")
        # GTF frame 1: the first complete codon starts 1 base into the exon, after an X for the incomplete one
        self.assertEqual(get_locus_amino_acids(make_protein([(100, 200)], first_frame=1), "XCDEFGH", 100, 109), "CD")

    def test_the_longest_uninterrupted_repeat_is_found(self):
        for amino_acids, motif_length, expected in [
                ("QQ", 1, (0, 2)), ("Q", 1, None), ("QA", 1, None), ("", 1, None),
                ("QQQQHQHQQQQQQ", 1, (7, 6)),    # like ATXN1
                ("SSAAA", 1, (2, 3)), ("AASS", 1, (0, 2)),
                ("GGYGGGGYGG", 5, (0, 10)), ("GGYGGGGYG", 5, None),
                # The value starts where the repeat does
                ("PQAQAQ", 2, (1, 5)),
                # 3 codons are enough for a 2-codon motif whose codons are for the same amino acid
                ("QQQ", 2, (0, 3)), ("QAQ", 2, None)]:
            self.assertEqual(find_longest_amino_acid_repeat(amino_acids, motif_length), expected,
                             (amino_acids, motif_length))

    def test_amino_acid_purity(self):
        for amino_acids, motif_amino_acids, motif_start, expected in [
                ("QQQQ", "Q", 0, 1), ("QQQH", "Q", 0, 0.75), ("PQAQAQAQ", "QA", 1, 7 / 8), ("AQAQA", "QA", 1, 1)]:
            self.assertEqual(compute_amino_acid_purity(amino_acids, motif_amino_acids, motif_start), expected)


if __name__ == "__main__":
    unittest.main()
