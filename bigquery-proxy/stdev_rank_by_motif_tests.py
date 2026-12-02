import unittest

import pandas as pd

from stdev_rank_by_motif import compute_stdev_rank_percentile, rank_stdev_among_loci_with_the_same_motif


class RankStdevAmongLociWithTheSameMotifTests(unittest.TestCase):

    def test_highest_stdev_gets_rank_1_ties_share_the_better_rank_and_motifs_are_ranked_separately(self):
        stdev = pd.Series([4.0, 2.0, 2.0, 1.0, 0.5])
        canonical_motif = pd.Series(["AC", "AC", "AC", "AC", "AAT"])
        rank, total, percentile = rank_stdev_among_loci_with_the_same_motif(stdev, canonical_motif)
        self.assertEqual(rank.tolist(), [1, 2, 2, 4, 1])
        self.assertEqual(total.tolist(), [4, 4, 4, 4, 1])
        self.assertEqual(percentile.tolist(), [1.0, 0.75, 0.75, 0.25, 1.0])

    def test_percentile_of_numbers(self):
        self.assertEqual(compute_stdev_rank_percentile(1, 8), 1.0)
        self.assertEqual(compute_stdev_rank_percentile(8, 8), 0.125)


if __name__ == "__main__":
    unittest.main()
