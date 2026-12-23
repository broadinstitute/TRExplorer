import unittest

from build_motif_amino_acids_for_catalog_loci import (
    MITOCHONDRIAL_CODE, STANDARD_CODE, find_motif_position_of_first_base, format_amino_acids, reverse_complement,
    rotate_motif_to_reading_frame, translate)


def make_protein(cds_pieces, strand="+", first_frame=0):
    return {"cdsPieces": cds_pieces, "strand": strand, "firstFrame": first_frame}


class MotifAminoAcidsTests(unittest.TestCase):

    def test_translate(self):
        self.assertEqual(translate("CAGGAGGCNTAA", STANDARD_CODE), "QEA*")
        self.assertEqual(translate("CAN", STANDARD_CODE), "X")
        self.assertEqual((translate("TGAATAAGA", STANDARD_CODE), translate("TGAATAAGA", MITOCHONDRIAL_CODE)),
                         ("*IR", "WM*"))

    def test_consecutive_copies_are_collapsed(self):
        for amino_acids, expected in [
                ("Q", "Gln"), ("QQQ", "Gln x 3"), ("QA", "Gln-Ala"), ("QAQA", "(Gln-Ala) x 2"),
                ("QAA", "Gln-Ala x 2"), ("PHGGGWGQ", "Pro-His-Gly x 3-Trp-Gly-Gln"),
                ("SQAQAP", "Ser-(Gln-Ala) x 2-Pro"), ("GGPGGP", "(Gly x 2-Pro) x 2")]:
            self.assertEqual(format_amino_acids(amino_acids), expected)

    def test_motif_alignment(self):
        self.assertEqual(find_motif_position_of_first_base("CAGCAGCAG", "CAG"), 0)
        self.assertEqual(find_motif_position_of_first_base("AGCAGCAGC", "CAG"), 1)
        self.assertEqual(find_motif_position_of_first_base("GCAGCCGCG", "GCN"), 0)
        # A 1bp insertion near the end doesn't change the frame that most of the repeat has
        self.assertEqual(find_motif_position_of_first_base("CAG" * 30 + "T" + "CAG" * 5, "CAG"), 0)

    def test_the_reading_frame_gives_the_amino_acid_on_both_strands(self):
        # The number of coding bases before the locus sets the frame
        for exon_start, expected in [(97, "CAG"), (96, "GCA"), (95, "AGC")]:
            self.assertEqual(rotate_motif_to_reading_frame(
                "CAG", "CAG" * 10, 100, make_protein([(exon_start, 200)]))[0], expected)
        # CTG on the + strand is CAG on the - strand
        motif, first_base, aa_index = rotate_motif_to_reading_frame(
            "CTG", "CTG" * 10, 100, make_protein([(50, 136)], strand="-"))
        self.assertEqual((motif, first_base, aa_index), ("CAG", 129, 2))

    def test_the_frame_continues_across_exons_and_incomplete_first_codons(self):
        # The first exon has 4 bases, so the second one starts at the second base of a codon
        self.assertEqual(rotate_motif_to_reading_frame(
            "CAG", "CAG" * 10, 100, make_protein([(50, 54), (100, 200)]))[0], "GCA")
        # GTF frame 1: the first complete codon starts 1 base into the exon
        self.assertEqual(rotate_motif_to_reading_frame(
            "CAG", "CAG" * 10, 100, make_protein([(100, 200)], first_frame=1))[0], "AGC")

    def test_a_locus_that_starts_within_its_motif_gets_the_right_amino_acids(self):
        motif = "CCTCATGGTGGTGGCTGGGGGCAG"    # PRNP
        locus = (motif * 4)[6:]
        rotated, _, _ = rotate_motif_to_reading_frame(motif, locus, 100, make_protein([(100, 400)]))
        self.assertEqual(translate(rotated, STANDARD_CODE), "GGGWGQPH")
        minus_strand = rotate_motif_to_reading_frame(
            reverse_complement(motif), reverse_complement(locus), 100, make_protein([(10, 100 + len(locus))], strand="-"))
        self.assertEqual(translate(minus_strand[0], STANDARD_CODE), "GGGWGQPH")


if __name__ == "__main__":
    unittest.main()
