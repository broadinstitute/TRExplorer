import io
import unittest

from add_or_update_asm305_columns_in_catalog_table import ASM305_COLUMN_NAMES, \
    count_loci_with_a_value_in_each_column, write_staging_tsv
from global_constants import ASM305_ALLELE_SIZE_COLUMN_NAMES, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, \
    ASM305_STDEV_RANK_COLUMN_NAMES

# A locus in both TSVs, one only in the motif frequencies TSV, and one only in the allele size TSV, with only its two
# allele histograms
MOTIF_FREQUENCIES_BY_LOCUS = {
    "1-14665-14682-G": {"Asm305_MotifFrequencies": "G:240,T:22,C:1,other:44", "Asm305_NumUniqueMotifs": 3,
                        "Asm305_NumHaplotypesCountedInMotifFrequencies": 22},
    "1-14069-14081-CCTC": {"Asm305_MotifFrequencies": "CCTC:66", "Asm305_NumUniqueMotifs": 1,
                           "Asm305_NumHaplotypesCountedInMotifFrequencies": 22},
}
# As parse_asm305_allele_size_histograms_and_statistics_tsv returns them: the 48 values of
# ASM305_ALLELE_SIZE_COLUMN_NAMES (here those of 1-14665-14682-G in the real TSV) and then the 6 of
# ASM305_STDEV_RANK_COLUMN_NAMES, as text
ALLELE_SIZE_VALUES_TEXT_BY_LOCUS = {
    "1-14665-14682-G": (
        "4x:1,6x:1,7x:20\t4/7:1,6/7:1,7/7:9\t4\t7\t0.65\t7\t7\t7\t7\t7\t\t\t4\t7\t0.88\t7\t11\t\t\t\t\t\t3\t22\t"
        "17x:22\t17/17:11\t17\t17\t0.00\t17\t17\t17\t17\t17\t\t\t17\t17\t0.00\t17\t11\t\t\t\t\t\t1\t22\t"
        "2\t5\t0.8\t1\t5\t1.0"),
    "Y-2781479-2781500-AT": "\t".join(
        "10x:3" if c in ("Asm305_AlleleHistogram", "Asm305TotalLength_AlleleHistogram") else ""
        for c in ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES),
}
LOCUS_IDS = ["1-14069-14081-CCTC", "1-14665-14682-G", "Y-2781479-2781500-AT"]


class WriteStagingTsvTests(unittest.TestCase):

    def test_writes_the_header_and_each_locus_with_empty_values_where_a_tsv_has_no_value(self):
        staging_tsv_file = io.StringIO()
        write_staging_tsv(staging_tsv_file, LOCUS_IDS, MOTIF_FREQUENCIES_BY_LOCUS, ALLELE_SIZE_VALUES_TEXT_BY_LOCUS)
        lines = staging_tsv_file.getvalue().split("\n")
        self.assertEqual(lines[0].split("\t"), [
            "LocusId", "Asm305_MotifFrequencies", "Asm305_NumUniqueMotifs",
            "Asm305_NumHaplotypesCountedInMotifFrequencies"] + ASM305_ALLELE_SIZE_COLUMN_NAMES
            + ASM305_STDEV_RANK_COLUMN_NAMES)
        self.assertEqual(len(lines[0].split("\t")), 58)
        # The values as the declared types write them: a FLOAT column's "7" becomes "7.0" and "0.00" becomes "0.0"
        self.assertEqual(lines[1:], [
            "1-14069-14081-CCTC\tCCTC:66\t1\t22" + "\t" * 54,
            "\t".join([
                "1-14665-14682-G", "G:240,T:22,C:1,other:44", "3", "22",
                "4x:1,6x:1,7x:20", "4/7:1,6/7:1,7/7:9", "4", "7", "0.65", "7.0", "7.0", "7", "7.0", "7", "", "",
                "4", "7", "0.88", "7.0", "11", "", "", "", "", "", "3", "22",
                "17x:22", "17/17:11", "17", "17", "0.0", "17.0", "17.0", "17", "17.0", "17", "", "",
                "17", "17", "0.0", "17.0", "11", "", "", "", "", "", "1", "22",
                "2", "5", "0.8", "1", "5", "1.0"]),
            "\t".join(["Y-2781479-2781500-AT", "", "", ""] + [
                "10x:3" if c in ("Asm305_AlleleHistogram", "Asm305TotalLength_AlleleHistogram") else ""
                for c in ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES]),
            "",
        ])


class CountLociWithAValueInEachColumnTests(unittest.TestCase):

    def test_counts_the_values_that_are_not_none(self):
        self.assertEqual(count_loci_with_a_value_in_each_column(
            LOCUS_IDS, MOTIF_FREQUENCIES_BY_LOCUS, ALLELE_SIZE_VALUES_TEXT_BY_LOCUS), {
            **dict.fromkeys(ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, 2),
            # Both allele size loci have the allele histograms; only the autosomal one has the other statistics, and
            # neither has the male-only (HemiAllele*) ones
            **{c: 2 if c.endswith("_AlleleHistogram") else 0 if "_HemiAllele" in c else 1
               for c in ASM305_ALLELE_SIZE_COLUMN_NAMES},
            **dict.fromkeys(ASM305_STDEV_RANK_COLUMN_NAMES, 1),
        })

    def test_counts_cover_the_57_columns_in_order(self):
        self.assertEqual(list(count_loci_with_a_value_in_each_column([], {}, {})), ASM305_COLUMN_NAMES)
        self.assertEqual(len(ASM305_COLUMN_NAMES), 57)


if __name__ == "__main__":
    unittest.main()
