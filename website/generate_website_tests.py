"""Tests for generate_website.py. Run from the website/ directory with: python3 -m unittest generate_website_tests"""

import csv
import json
import pathlib
import re
import unittest

from generate_website import MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED, TISSUE_TO_TISSUE_CATEGORY_TSV, \
    find_latest_entry_date_in_whats_new

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent

# The date the generated pages show in the header's "What's New (date)" link
HEADER_WHATS_NEW_DATE_REGEX = re.compile(r'id="whats-new-link"[^>]*>What\'s New<span[^>]*>\(([^)]*)\)</span>')

# The tissue expression data that generate_website.py writes into the pages' scripts
TISSUE_CATEGORY_NAME_BY_CODE_REGEX = re.compile(r"const TISSUE_CATEGORY_NAME_BY_CODE = (\{.*\})\n")
GTEX_V10_TISSUES_REGEX = re.compile(r"const GTEX_V10_TISSUE_BY_ID = Object\.fromEntries\((\[.*\])\.map\(")
ENCODE_READ_DEPTH_IGV_TRACKS_NUM_EXPERIMENTS_BY_TISSUE_CATEGORY_REGEX = re.compile(
    r"const ENCODE_READ_DEPTH_IGV_TRACKS_NUM_EXPERIMENTS_BY_TISSUE_CATEGORY = \{([^}]*)\}")
TISSUE_CATEGORIES_WITH_COLORS_REGEX =re.compile(r"const TISSUE_CATEGORIES_WITH_COLORS = (\[.*\])\n")
ENCODE_TOTAL_RNA_TISSUE_CATEGORY_BY_TISSUE_GROUP_REGEX = re.compile(
    r"const ENCODE_TOTAL_RNA_TISSUE_CATEGORY_BY_TISSUE_GROUP = (\{.*\})\n")
MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED_REGEX = re.compile(r"const MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED = (.*)\n")


class FindLatestEntryDateInWhatsNewTests(unittest.TestCase):

    def test_returns_the_newest_date_whatever_the_entry_order(self):
        whats_new_html = """
            <tr><td style="vertical-align: top;"><b>9/30/2026</b></td><td><ul><li>A</li></ul></td></tr>
            <tr><td style="vertical-align: top;"><b>10/5/2026</b></td><td><ul><li>B</li></ul></td></tr>
            <tr><td style="vertical-align: top;"><b>7/10/2025</b></td><td><ul><li>C</li></ul></td></tr>
        """
        self.assertEqual(find_latest_entry_date_in_whats_new(whats_new_html), "10/5/2026")

    def test_ignores_dates_in_the_entry_text(self):
        whats_new_html = '<tr><td><b>10/5/2026</b></td><td><ul><li>Data loaded on <b>12/1/2026</b></li></ul></td></tr>'
        self.assertEqual(find_latest_entry_date_in_whats_new(whats_new_html), "10/5/2026")

    def test_raises_when_there_are_no_entry_dates(self):
        with self.assertRaises(ValueError):
            find_latest_entry_date_in_whats_new("<tr><td>No dates here</td></tr>")


class GeneratedPagesTests(unittest.TestCase):

    def test_header_date_matches_the_newest_whats_new_entry(self):
        """Fails when whats_new.html was edited without rerunning generate_website.py."""
        latest_whats_new_date = find_latest_entry_date_in_whats_new((REPO_ROOT / "whats_new.html").read_text())
        for page_name in ["index.html", "locus.html"]:
            with self.subTest(page_name=page_name):
                self.assertEqual(
                    HEADER_WHATS_NEW_DATE_REGEX.findall((REPO_ROOT / page_name).read_text()),
                    [latest_whats_new_date],
                    f"The header date in {page_name} doesn't match whats_new.html. Rerun generate_website.py.")

    def test_tissue_expression_data_matches_the_tissue_to_tissue_category_file(self):
        """Fails when tissue_to_tissue_category.tsv was edited without rerunning generate_website.py."""
        with open(TISSUE_TO_TISSUE_CATEGORY_TSV) as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        for page_name in ["index.html", "locus.html"]:
            with self.subTest(page_name=page_name):
                self.assertEqual(
                    [json.loads(m) for m in TISSUE_CATEGORY_NAME_BY_CODE_REGEX.findall((REPO_ROOT / page_name).read_text())],
                    [{r["tissue_category_code"]: r["tissue_category"] for r in rows if r["source"] == "TissueCategory"}])
                # Both pages have the IGV track selection dialog, whose ENCODE read depth tracks use the categories
                self.assertEqual(
                    [json.loads(m) for m in TISSUE_CATEGORIES_WITH_COLORS_REGEX.findall((REPO_ROOT / page_name).read_text())],
                    [[{"name": r["tissue_category"], "color": r["display_color"]}
                      for r in rows if r["source"] == "TissueCategory"]])

        locus_page_html = (REPO_ROOT / "locus.html").read_text()
        self.assertEqual([json.loads(m) for m in GTEX_V10_TISSUES_REGEX.findall(locus_page_html)],
                         [[{"tissue": r["tissue"], "display_name": r["tissue_display_name"],
                            "category": r["tissue_category"], "color": r["display_color"]}
                           for r in rows if r["source"] == "GTExV10"]])
        self.assertEqual(
            [json.loads(m) for m in ENCODE_TOTAL_RNA_TISSUE_CATEGORY_BY_TISSUE_GROUP_REGEX.findall(locus_page_html)],
            [{r["tissue"]: r["tissue_category"] for r in rows if r["source"] == "ENCODETotalRNA"}])
        self.assertEqual([json.loads(m) for m in MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED_REGEX.findall(locus_page_html)],
                         [MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED])

    def test_encode_read_depth_igv_tracks_cover_the_categories_with_encode_tissue_groups(self):
        """Fails when a tissue category gains or loses its ENCODE tissue groups in tissue_to_tissue_category.tsv without
        ENCODE_READ_DEPTH_IGV_TRACKS_NUM_EXPERIMENTS_BY_TISSUE_CATEGORY in header_template.html being updated."""
        with open(TISSUE_TO_TISSUE_CATEGORY_TSV) as f:
            categories_with_encode_tissue_groups = {
                r["tissue_category"] for r in csv.DictReader(f, delimiter="\t")
                if r["source"] == "ENCODETotalRNA" and r["tissue_category"]}
        object_text = ENCODE_READ_DEPTH_IGV_TRACKS_NUM_EXPERIMENTS_BY_TISSUE_CATEGORY_REGEX.search(
            (pathlib.Path(__file__).parent / "header_template.html").read_text()).group(1)
        self.assertEqual(set(re.findall(r"(\w+):\s*\d+", object_text)), categories_with_encode_tissue_groups)


if __name__ == "__main__":
    unittest.main()
