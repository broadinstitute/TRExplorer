import tempfile
import unittest
from pathlib import Path

from add_or_update_aou2_short_and_hemizygous_allele_columns_in_catalog_table import read_staging_table

# A value of AoU2High.per_locus.tsv.gz that pandas' default float parser reads as 0.0013113339851077
VALUE_WITH_20_SIGNIFICANT_DIGITS = "0.0013113339851077385"


class ReadStagingTableTests(unittest.TestCase):

    def test_floats_are_read_and_written_back_the_way_the_full_reload_reads_them(self):
        """The fill script stores the same values as load_bigquery_main_table.py, which converts them with float()."""
        with tempfile.TemporaryDirectory() as temp_dir:
            tsv_path = Path(temp_dir) / "AoU2High.per_locus.tsv"
            tsv_path.write_text("LocusId\tShortAlleleStdev\tShortAlleleMax\n"
                                f"1-100-120-CA\t{VALUE_WITH_20_SIGNIFICANT_DIGITS}\t7\n"
                                "1-200-220-CA\t\t\n")
            staging_table = read_staging_table({"AoU2High_": tsv_path}, ["ShortAlleleStdev", "ShortAlleleMax"],
                                               ["ShortAlleleMax"])

            self.assertEqual(staging_table["AoU2High_ShortAlleleStdev"].tolist(),
                             [float(VALUE_WITH_20_SIGNIFICANT_DIGITS)])
            self.assertEqual(staging_table["AoU2High_ShortAlleleMax"].tolist(), [7])

            staging_tsv_path = Path(temp_dir) / "staging.tsv"
            staging_table.to_csv(staging_tsv_path, sep="\t", index=False, na_rep="")
            self.assertEqual(staging_tsv_path.read_text().splitlines()[1],
                             f"1-100-120-CA\t{VALUE_WITH_20_SIGNIFICANT_DIGITS}\t7")


if __name__ == "__main__":
    unittest.main()
