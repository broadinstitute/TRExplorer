import gzip
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pysam

from transcripts_spanning_loci_utils import compute_expression_proportion, compute_lower_median, \
    compute_tissue_category_columns, compute_transcript_region_with_upstream_extension, \
    convert_gtex_tissue_name_to_gnomad_style, find_intervals_overlapping_each_locus, format_number_for_tsv, \
    format_tissue_category_columns, get_tissue_expression_column_names, parse_gencode_gtf_transcripts, \
    read_catalog_loci_by_chromosome, read_tissue_to_tissue_category_tsv, round_to_4_significant_digits, \
    write_bgzipped_and_tabix_indexed_row_index, write_gzip_member

TISSUE_TO_TISSUE_CATEGORY_TSV = Path(__file__).parent / "tissue_to_tissue_category.tsv"
CATEGORIES = [{"name": "Brain", "code": "BR"}, {"name": "Nerve", "code": "NE"}, {"name": "Muscle", "code": "MU"}]


class TissueToTissueCategoryFileTests(unittest.TestCase):

    def test_real_file(self):
        categories, tissues_by_source = read_tissue_to_tissue_category_tsv(TISSUE_TO_TISSUE_CATEGORY_TSV)
        self.assertEqual(len(categories), 20)
        self.assertEqual(categories[0], {"name": "Brain", "code": "BR", "color": "#EEEE00"})
        gtex = tissues_by_source["GTExV10"]
        encode = tissues_by_source["ENCODETotalRNA"]
        self.assertEqual(len(gtex), 54)
        self.assertEqual(len(encode), 84)
        self.assertTrue(all(t["color"].startswith("#") and len(t["color"]) == 7 for t in gtex))
        category_names = [c["name"] for c in categories]
        self.assertEqual(len({t["category"] for t in gtex} - {""}), 19)
        self.assertNotIn("Placenta", {t["category"] for t in gtex})
        self.assertEqual({t["category"] for t in encode} - {""},
                         set(category_names) - {"Blood", "Fibroblasts", "Lymphocytes"})

    def test_rejects_bad_code(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "t.tsv"
            path.write_text("source\ttissue\ttissue_display_name\ttissue_category\ttissue_category_code\tdisplay_color\n"
                            "TissueCategory\tBrain\tBrain\tBrain\tBr\t#000000\n")
            with self.assertRaises(ValueError):
                read_tissue_to_tissue_category_tsv(path)


class NameAndMedianTests(unittest.TestCase):

    def test_convert_gtex_tissue_name_to_gnomad_style(self):
        self.assertEqual(convert_gtex_tissue_name_to_gnomad_style("Brain - Anterior cingulate cortex (BA24)"),
                         "Brain_Anteriorcingulatecortex_BA24")
        self.assertEqual(convert_gtex_tissue_name_to_gnomad_style("Brain - Spinal cord (cervical c-1)"),
                         "Brain_Spinalcord_cervicalc_1")
        self.assertEqual(convert_gtex_tissue_name_to_gnomad_style("Cells - EBV-transformed lymphocytes"),
                         "Cells_EBV_transformedlymphocytes")
        self.assertEqual(convert_gtex_tissue_name_to_gnomad_style("Whole Blood"), "WholeBlood")

    def test_compute_lower_median(self):
        self.assertEqual(compute_lower_median([1, 3, 5, 6, 7, 9]), 5)
        self.assertEqual(compute_lower_median([4, 1, 3]), 3)
        np.testing.assert_array_equal(compute_lower_median(np.array([[1, 2], [5, 3]]), axis=1), [1, 3])


class TranscriptModelTests(unittest.TestCase):

    def test_parse_gencode_gtf_transcripts(self):
        attributes = 'gene_id "G1.1"; transcript_id "T1.2"; gene_type "protein_coding"; gene_name "GENE1"; ' \
                     'transcript_type "protein_coding";'
        gtf_lines = [
            "##comment",
            f"chr1\tHAVANA\tgene\t100\t500\t.\t-\t.\t{attributes}",
            f"chr1\tHAVANA\ttranscript\t100\t500\t.\t-\t.\t{attributes}",
            f"chr1\tHAVANA\texon\t400\t500\t.\t-\t.\t{attributes} exon_number 1;",
            f"chr1\tHAVANA\texon\t100\t200\t.\t-\t.\t{attributes} exon_number 2;",
            f"chr1\tHAVANA\tCDS\t150\t200\t.\t-\t0\t{attributes} exon_number 2;",
        ]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.gtf.gz"
            with gzip.open(path, "wt") as f:
                f.write("\n".join(gtf_lines) + "\n")
            transcripts = parse_gencode_gtf_transcripts(path)
        self.assertEqual(transcripts, [{
            "transcript_id": "T1.2", "gene_id": "G1.1", "gene_name": "GENE1", "transcript_type": "protein_coding",
            "chrom": "chr1", "strand": "-", "start_0based": 99, "end": 500, "exons": [(99, 200), (399, 500)],
            "coding_sequence_intervals": [(149, 200)]}])

    def test_upstream_extension(self):
        plus = {"strand": "+", "start_0based": 5000, "end": 6000}
        minus = {"strand": "-", "start_0based": 5000, "end": 6000}
        self.assertEqual(compute_transcript_region_with_upstream_extension(plus, 1000), (4000, 6000))
        self.assertEqual(compute_transcript_region_with_upstream_extension(minus, 1000), (5000, 7000))
        self.assertEqual(compute_transcript_region_with_upstream_extension({**plus, "start_0based": 300}, 1000),
                         (0, 6000))


class OverlapTests(unittest.TestCase):

    def test_find_intervals_overlapping_each_locus(self):
        # Transcript 0 at [100, 200), transcript 1 with two exons [150, 160) and [180, 300), transcript 2 at [500, 600)
        interval_starts = [100, 150, 180, 500]
        interval_ends = [200, 160, 300, 600]
        labels = [0, 1, 1, 2]
        loci = [
            (0, 100),    # ends where transcript 0 starts: no overlap
            (0, 101),    # 1 bp overlap with transcript 0
            (199, 200),  # transcript 0's last base, in transcript 1's second exon
            (155, 156),  # transcripts 0 and 1
            (250, 550),  # transcripts 1 and 2, through several pieces
            (300, 500),  # between transcripts
            (600, 700),  # after the last one
            (170, 175),  # in transcript 1's intron, inside transcript 0
        ]
        result = find_intervals_overlapping_each_locus(
            [s for s, _ in loci], [e for _, e in loci], interval_starts, interval_ends, labels)
        self.assertEqual(result, [(), (0,), (0, 1), (0, 1), (1, 2), (), (), (0,)])

    def test_label_with_touching_intervals(self):
        # One label with two adjacent intervals stays active across the shared breakpoint
        result = find_intervals_overlapping_each_locus([150, 250], [160, 260], [100, 200], [200, 300], ["a", "a"])
        self.assertEqual(result, [("a",), ("a",)])

    def test_no_intervals(self):
        self.assertEqual(find_intervals_overlapping_each_locus([1], [2], [], [], []), [()])


class TissueCategoryColumnTests(unittest.TestCase):

    def test_rounding_before_the_cutoff(self):
        self.assertEqual(round_to_4_significant_digits(0.29996), 0.3)
        self.assertEqual(round_to_4_significant_digits(12345.6), 12350)
        value_by_category, codes, count = compute_tissue_category_columns(
            {"cortex": 0.29996, "nerve": 0.2999}, {"cortex": "Brain", "nerve": "Nerve"}, CATEGORIES, 0.3)
        self.assertEqual(value_by_category, {"Brain": 0.3, "Nerve": 0.2999})
        self.assertEqual((codes, count), ("BR:", 1))

    def test_highest_tissue_list_order_and_no_column_tissues(self):
        value_by_category, codes, count = compute_tissue_category_columns(
            {"muscle": 5.0, "cortex": 0.1, "cerebellum": 2.0, "bladder": 100.0},
            {"muscle": "Muscle", "cortex": "Brain", "cerebellum": "Brain", "bladder": ""}, CATEGORIES, 0.3)
        self.assertEqual(value_by_category, {"Brain": 2.0, "Muscle": 5.0})
        self.assertEqual((codes, count), ("BR:MU:", 2))

    def test_none_expressed(self):
        self.assertEqual(compute_tissue_category_columns({"cortex": 0.0}, {"cortex": "Brain"}, CATEGORIES, 0.3),
                         ({"Brain": 0.0}, "", 0))

    def test_column_names_and_formatting(self):
        names = get_tissue_expression_column_names("GTExV10", ["Brain", "Nerve"])
        self.assertEqual(names, ["GTExV10_ExpressedTissueCategoryCodes", "GTExV10_NumExpressedTissueCategories",
                                 "GTExV10_Brain_TranscriptsSpanningLocusTPM", "GTExV10_Nerve_TranscriptsSpanningLocusTPM"])
        self.assertEqual(format_tissue_category_columns({"Brain": 12.0}, "BR:", 1, ["Brain", "Nerve"]),
                         ["BR:", "1", "12", ""])
        self.assertEqual(format_number_for_tsv(0.3), "0.3")
        self.assertEqual(format_number_for_tsv(0.0), "0")
        self.assertEqual(format_number_for_tsv(1234.5), "1234.5")


class PextTests(unittest.TestCase):

    def test_compute_expression_proportion(self):
        np.testing.assert_array_equal(compute_expression_proportion(np.array([1.0, 0.0]), np.array([2.0, 0.0])),
                                      [0.5, np.nan])


class FileFormatTests(unittest.TestCase):

    def test_gzip_members_and_row_index(self):
        with tempfile.TemporaryDirectory() as d:
            data_path = Path(d) / "table.tsv.gz"
            with open(data_path, "wb") as f:
                header_length = write_gzip_member(f, "#header\n")
                row_length = write_gzip_member(f, "7\tGENE1\t1,2\n")
            with gzip.open(data_path, "rt") as f:
                self.assertEqual(f.read(), "#header\n7\tGENE1\t1,2\n")
            with open(data_path, "rb") as f:
                f.seek(header_length)
                self.assertEqual(gzip.decompress(f.read(row_length)).decode(), "7\tGENE1\t1,2\n")

            index_path = Path(d) / "table.row_offsets.tsv.gz"
            write_bgzipped_and_tabix_indexed_row_index(
                ["1\t100\t110\t1-100-110-CAG\t7", "1\t50\t60\t1-50-60-CAG\t7"], ["#chrom\tstart\tend\tLocusId\tset"],
                index_path)
            with pysam.TabixFile(str(index_path)) as tabix_file:
                self.assertEqual(list(tabix_file.fetch("1", 100, 101)), ["1\t100\t110\t1-100-110-CAG\t7"])
                self.assertEqual(tabix_file.header[0], "#chrom\tstart\tend\tLocusId\tset")

    def test_read_catalog_loci_by_chromosome(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "catalog.bed.gz"
            with gzip.open(path, "wt") as f:
                f.write("chr1\t10\t20\tCAG\t.\nchr2\t5\t9\tA\t.\n")
            loci = read_catalog_loci_by_chromosome(path)
        self.assertEqual(loci["chr1"][0], ["1-10-20-CAG"])
        self.assertEqual(loci["chr2"][1].tolist(), [5])


if __name__ == "__main__":
    unittest.main()
