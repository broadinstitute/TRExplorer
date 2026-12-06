import unittest

from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count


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


if __name__ == "__main__":
    unittest.main()
