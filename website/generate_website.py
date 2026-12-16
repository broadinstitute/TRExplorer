"""Parses JINJA templates and converts them to static HTML pages.

This script processes all *_page_template.html files in its own directory (website/),
renders them using Jinja2, and outputs the final HTML files to the parent directory.
It can be run from any directory.
"""

import csv
import jinja2
import pathlib
import re
import sys

WEBSITE_DIR = pathlib.Path(__file__).resolve().parent

# Add bigquery-proxy directory to path to import global_constants
sys.path.insert(0, str(WEBSITE_DIR.parent / 'bigquery-proxy'))
from global_constants import MAIN_BIGQUERY_TABLE_COLUMNS, GROUP_ROWS_IN_COLUMN_DIALOGS, get_column_descriptions, get_custom_filter_columns, get_exportable_columns, get_plot_columns, find_problems_in_column_descriptions_shown_on_website, MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED, TISSUE_CATEGORIES

# The tissue to tissue category file gives the GTEx tissues' display names and colors, the categories' colors and the
# ENCODE tissue groups' categories, which the locus page's tissue expression plots need
TISSUE_TO_TISSUE_CATEGORY_TSV = WEBSITE_DIR.parent / 'data-prep' / 'tissue_expression' / 'tissue_to_tissue_category.tsv'

# Each What's New entry starts with its date in a bold table cell, e.g. <td style="..."><b>10/15/2026</b></td>
WHATS_NEW_ENTRY_DATE_CELL_REGEX = re.compile(r"<td[^>]*><b>((\d{1,2})/(\d{1,2})/(\d{4}))</b></td>")


def find_latest_entry_date_in_whats_new(whats_new_html):
    """Returns the newest entry date in the What's New page, written the way the page writes it.

    Args:
        whats_new_html (str): contents of whats_new.html.

    Returns:
        str: the newest entry date, e.g. "10/15/2026".

    Raises:
        ValueError: if the page has no entry dates.
    """
    date_cells = list(WHATS_NEW_ENTRY_DATE_CELL_REGEX.finditer(whats_new_html))
    if not date_cells:
        raise ValueError("Found no entry dates like <td><b>10/15/2026</b></td> in whats_new.html")

    latest_date_cell = max(date_cells, key=lambda m: (int(m.group(4)), int(m.group(2)), int(m.group(3))))
    return latest_date_cell.group(1)


def main():
    # The website shows the main table's column descriptions in help text popups, so stop before writing any page if
    # one of them would render wrong there
    column_description_problems = find_problems_in_column_descriptions_shown_on_website(MAIN_BIGQUERY_TABLE_COLUMNS)
    if column_description_problems:
        sys.exit("Fix these column descriptions in bigquery-proxy/global_constants.py:\n  " + "\n  ".join(column_description_problems))

    jinja2_env = jinja2.Environment(loader=jinja2.FileSystemLoader(WEBSITE_DIR))

    # The column lists are written into the pages' scripts with the tojson filter
    column_descriptions = get_column_descriptions()
    custom_filter_columns = get_custom_filter_columns()
    exportable_columns = get_exportable_columns()
    plot_columns = get_plot_columns()

    # The header's "What's New (date)" link shows the newest What's New entry date
    latest_whats_new_date = find_latest_entry_date_in_whats_new((WEBSITE_DIR.parent / "whats_new.html").read_text())

    with open(TISSUE_TO_TISSUE_CATEGORY_TSV) as f:
        tissue_to_tissue_category_rows = list(csv.DictReader(f, delimiter="\t"))
    gtex_v10_tissues = [
        {"tissue": r["tissue"], "display_name": r["tissue_display_name"], "category": r["tissue_category"],
         "color": r["display_color"]}
        for r in tissue_to_tissue_category_rows if r["source"] == "GTExV10"]
    # The tissue categories with their colors, in the TSV's order, which the IGV track dialog's ENCODE dropdown keeps (a
    # list, since tojson sorts dict keys). The ENCODE plots sort them by name instead.
    tissue_categories_with_colors = [
        {"name": r["tissue_category"], "color": r["display_color"]}
        for r in tissue_to_tissue_category_rows if r["source"] == "TissueCategory"]
    # The ENCODE plot pools each tissue group's experiments into its category ("" for a group that feeds no column)
    encode_total_rna_tissue_category_by_tissue_group = {
        r["tissue"]: r["tissue_category"] for r in tissue_to_tissue_category_rows if r["source"] == "ENCODETotalRNA"}

    for template_path in sorted(WEBSITE_DIR.glob("*_page_template.html")):
        print(f"Processing {template_path.name}")
        html_content = jinja2_env.get_template(template_path.name).render(
            column_descriptions=column_descriptions,
            column_group_rows=GROUP_ROWS_IN_COLUMN_DIALOGS,
            custom_filter_columns=custom_filter_columns,
            exportable_columns=exportable_columns,
            plot_columns=plot_columns,
            latest_whats_new_date=latest_whats_new_date,
            tissue_category_name_by_code=dict(TISSUE_CATEGORIES),
            gtex_v10_tissues=gtex_v10_tissues,
            tissue_categories_with_colors=tissue_categories_with_colors,
            encode_total_rna_tissue_category_by_tissue_group=encode_total_rna_tissue_category_by_tissue_group,
            min_tpm_to_call_a_tissue_expressed=MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED,
        )

        output_html_path = WEBSITE_DIR.parent / template_path.name.replace("_page_template", "")
        output_html_path.write_text(html_content)

        print(f"Wrote {output_html_path}")


if __name__ == "__main__":
    main()
