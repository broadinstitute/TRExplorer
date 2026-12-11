import gzip
import subprocess
import tempfile
import unittest
from pathlib import Path

from add_motif_lps_column_to_per_sample_data_file import add_motif_lps_column, build_motif_lps_value, \
    compute_reference_lps, count_haplotypes_with_at_least_min_lps, select_motif_rows_of_record

# Samples S1 and S2 in code order; the strict-lps table and the VCF list them in the other order to check reordering
VCF_TEXT = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##INFO=<ID=TRID,Number=1,Type=String,Description="TRID">
##INFO=<ID=END,Number=1,Type=Integer,Description="END">
##INFO=<ID=MOTIFS,Number=.,Type=String,Description="MOTIFS">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\tS1
chr1\t10\t.\tGCACACAGTGTG\tG\t.\t.\tTRID=VC1;END=21;MOTIFS=CA,GT\tGT\t0/0\t0/1
chr1\t100\t.\tGAAAA\tG\t.\t.\tTRID=1-100-104-A;END=104;MOTIFS=A\tGT\t0/0\t0/1
chr1\t200\t.\tGTTT\tG\t.\t.\tTRID=1-200-203-T;END=203;MOTIFS=T\tGT\t./.\t./.
chr2\t50\t.\tGCAGCAG\tG\t.\t.\tTRID=2-50-56-CAG;END=56;MOTIFS=CAG\tGT\t0/0\t0/0
"""

# VC1 has 2 catalog motifs and 3 discovered ones; 1-100-104-A has 1 discovered one; 1-200-203-T has no call so no row
STRICT_LPS_TABLE_TEXT = """trid\tmotif\tS2\tS1
VC1\tCA\t3,3\t3,0
VC1\tGT\t3,3\t3,0
VC1\tAG\t0,0\t1,1
VC1\tTTC\t3,3\t0,0
VC1\tAAAG\t5,0\t4,4
1-100-104-A\tA\t4,4\t4,0
1-100-104-A\tCT\t0,0\t3,.
2-50-56-CAG\tCAG\t2,2\t2,2
"""

DATA_FILE_HEADER = ("##Test_sample_ids_in_code_order=S1,S2\n"
                    "#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\t"
                    "unique_alleles\n")

DATA_ROWS = [
    ["1", "10", "15", "1-10-15-CA", "1:10-21", "VC1", "VC1", "0|EUR|XX|3,0|.|.||;1|AFR|XY|3,3|.|.||", "x|y|1|0"],
    ["1", "15", "21", "1-15-21-GT", "1:10-21", "VC1", "VC1", "0|EUR|XX|3,0|.|.||;1|AFR|XY|3,3|.|.||", ""],
    ["1", "100", "104", "1-100-104-A", "1:100-104", "", "1-100-104-A", "0|EUR|XX|4,0||||;1|AFR|XY|4,4||||", ""],
    ["1", "200", "203", "1-200-203-T", "1:200-203", "", "1-200-203-T", "0|EUR|XX||||;1|AFR|XY||||", ""],
    ["2", "50", "56", "2-50-56-CAG", "2:50-56", "", "2-50-56-CAG", "0|EUR|XX|2,2||||;1|AFR|XY|2,2||||", ""],
]


def write_inputs(temp_dir, data_rows=DATA_ROWS, strict_lps_table_text=STRICT_LPS_TABLE_TEXT):
    vcf_path = temp_dir / "test.vcf.gz"
    with open(vcf_path, "wb") as vcf_file:
        subprocess.run(["bgzip", "-c"], input=VCF_TEXT.encode(), stdout=vcf_file, check=True)
    strict_lps_table_path = temp_dir / "strict_lps.txt.gz"
    with gzip.open(strict_lps_table_path, "wt") as f:
        f.write(strict_lps_table_text)
    data_file_path = temp_dir / "data.tsv.gz"
    with open(data_file_path, "wb") as f:
        f.write(gzip.compress(DATA_FILE_HEADER.encode()))
        for row in data_rows:
            f.write(gzip.compress(("\t".join(row) + "\n").encode()))
    return data_file_path, vcf_path, strict_lps_table_path


def read_data_rows(data_file_path):
    with gzip.open(data_file_path, "rt") as f:
        return [line.rstrip("\n").split("\t") for line in f if not line.startswith("#")]


class SelectMotifRowsOfRecordTests(unittest.TestCase):
    def test_catalog_motifs_first_then_discovered_by_haplotypes_with_3_or_more_copies(self):
        rows = [("CA", ["3,3"]), ("AG", ["0,0"]), ("TTC", ["3,3"]), ("AAAG", ["5,0"])]
        self.assertEqual([motif for motif, _, _ in select_motif_rows_of_record(["CA"], rows, 30)],
                         ["CA", "TTC", "AAAG", "AG"])

    def test_ties_keep_strict_lps_order_and_the_cap_applies_to_discovered_motifs_only(self):
        rows = [("CA", ["0,0"]), ("GT", ["0,0"]), ("AG", ["3,0"]), ("TC", ["3,0"])]
        self.assertEqual([(motif, is_catalog) for motif, is_catalog, _ in select_motif_rows_of_record(
            ["CA", "GT"], rows, 1)], [("CA", True), ("GT", True), ("AG", False)])

    def test_missing_catalog_motif_row_is_an_error(self):
        with self.assertRaises(ValueError):
            select_motif_rows_of_record(["CA", "GT"], [("CA", ["1,1"])], 30)

    def test_count_haplotypes_ignores_missing_values(self):
        self.assertEqual(count_haplotypes_with_at_least_min_lps(["3,.", ".", ".,.", "2,7", "5"]), 3)


class ComputeReferenceLpsTests(unittest.TestCase):
    def test_discovered_motif_counts_only_bases_outside_catalog_motif_copies(self):
        # strict-lps's own example: the 9 C's run 12 long, but the CCC inside the next CCCTT copy is covered
        reference_sequence = "CCCTT" * 5 + "C" * 9 + "CCCTT" * 5
        self.assertEqual(compute_reference_lps(reference_sequence, "C", False, ["CCCTT"]), 9)
        self.assertEqual(compute_reference_lps(reference_sequence, "CCCTT", True, ["CCCTT"]), 5)

    def test_discovered_motif_inside_a_pure_catalog_repeat_is_0(self):
        self.assertEqual(compute_reference_lps("CCCTT" * 14, "C", False, ["CCCTT"]), 0)

    def test_every_catalog_motif_of_a_cluster_covers_bases(self):
        self.assertEqual(compute_reference_lps("CACACA" + "GTGTGT" + "AAAAA", "A", False, ["CA", "GT"]), 5)


class BuildMotifLpsValueTests(unittest.TestCase):
    def test_no_record_and_no_lps_values_gives_an_empty_value(self):
        self.assertEqual(build_motif_lps_value("1-1-5-A", "0|EUR|XX||||", None), "")

    def test_no_lps_values_gives_an_empty_value_even_when_the_own_motif_has_no_record_row(self):
        # The HPRC256 writer leaves the lps fields empty when the LocusId's motif isn't in the record's INFO/MOTIFS
        record = ({"AC": "0,1 0,0"}, [("AC", "AC|1|0|0,1 0,0"), ("G", "G|0|0|3,0 0,0")])
        self.assertEqual(build_motif_lps_value("1-510-520-TTG", "0|EUR|XX||||;1|AFR|XY||||", record), "")

    def test_lps_values_without_a_record_are_an_error(self):
        with self.assertRaises(ValueError):
            build_motif_lps_value("1-100-104-A", "0|EUR|XX|4,0||||;1|AFR|XY|4,4||||", None)

    def test_lps_fields_that_differ_from_the_own_motif_cells_are_an_error(self):
        record = ({"A": "4,0 4,4"}, [("A", "A|1|4|4,0 4,4"), ("CT", "CT|0|0|3,. 0,0")])
        with self.assertRaises(ValueError):
            build_motif_lps_value("1-100-104-A", "0|EUR|XX|4,1||||;1|AFR|XY|4,4||||", record)

    def test_own_motif_not_in_the_catalog_motifs_is_an_error(self):
        with self.assertRaises(ValueError):
            build_motif_lps_value("1-100-104-G", "0|EUR|XX|4,0||||", ({"A": "4,0"}, []))


class AddMotifLpsColumnTests(unittest.TestCase):
    def test_output_rows_and_row_index(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_dir = Path(temp_dir)
            data_file_path, vcf_path, strict_lps_table_path = write_inputs(temp_dir)
            output_path = temp_dir / "out.tsv.gz"
            counts = add_motif_lps_column(data_file_path, vcf_path, strict_lps_table_path, output_path, 2)
            rows = read_data_rows(output_path)
            self.assertEqual([row[:9] for row in rows], DATA_ROWS)
            # VC1, for the CA locus: GT (catalog), then the 2 discovered motifs carried with 3+ copies by the most
            # haplotypes (TTC: 2, AAAG: 3, AG: 0), with S1's cells first; the reference CACACAGTGTG has 3 CA and 2 GT
            self.assertEqual(rows[0][9], "GT|1|2|3,0 3,3;AAAG|0|0|4,4 5,0;TTC|0|0|0,0 3,3")
            self.assertEqual(rows[1][9], "CA|1|3|3,0 3,3;AAAG|0|0|4,4 5,0;TTC|0|0|0,0 3,3")
            self.assertEqual(rows[2][9], "CT|0|0|3,. 0,0")
            self.assertEqual(rows[3][9], "")  # no strict-lps row
            self.assertEqual(rows[4][9], "")  # only its own motif
            self.assertEqual(counts["rows_with_motif_lps"], 3)
            with gzip.open(output_path, "rt") as f:
                header_lines = [line for line in f if line.startswith("#")]
            self.assertTrue(header_lines[-1].endswith("\tunique_alleles\tmotif_lps\n"))

            row_index_path = temp_dir / "out.row_offsets.tsv.gz"
            region_lines = subprocess.run(["tabix", str(row_index_path), "1:100-104"], capture_output=True, text=True,
                                          check=True).stdout.splitlines()
            self.assertEqual(len(region_lines), 1)
            *_, offset, length = region_lines[0].split("\t")
            with open(output_path, "rb") as f:
                f.seek(int(offset))
                row = gzip.decompress(f.read(int(length))).decode().rstrip("\n").split("\t")
            self.assertEqual(row[3], "1-100-104-A")

    def test_strict_lps_record_missing_from_the_vcf_stops_the_script(self):
        for data_rows in [DATA_ROWS, DATA_ROWS[:3]]:  # also when the data file ends before the VCF's last chromosome
            with self.subTest(data_row_count=len(data_rows)), tempfile.TemporaryDirectory() as temp_dir:
                temp_dir = Path(temp_dir)
                strict_lps_table_text = STRICT_LPS_TABLE_TEXT.replace("2-50-56-CAG\t", "ZZZ\tA\t1,1\t1,1\n2-50-56-CAG\t")
                data_file_path, vcf_path, strict_lps_table_path = write_inputs(
                    temp_dir, data_rows, strict_lps_table_text)
                with self.assertRaises(ValueError):
                    add_motif_lps_column(data_file_path, vcf_path, strict_lps_table_path, temp_dir / "out.tsv.gz", 30)

    def test_lps_field_mismatch_stops_the_script(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_dir = Path(temp_dir)
            data_rows = [list(row) for row in DATA_ROWS]
            data_rows[4][7] = "0|EUR|XX|2,3||||;1|AFR|XY|2,2||||"
            data_file_path, vcf_path, strict_lps_table_path = write_inputs(temp_dir, data_rows)
            output_path = temp_dir / "out.tsv.gz"
            with self.assertRaises(ValueError):
                add_motif_lps_column(data_file_path, vcf_path, strict_lps_table_path, output_path, 30)
            self.assertFalse(output_path.exists())


if __name__ == "__main__":
    unittest.main()
