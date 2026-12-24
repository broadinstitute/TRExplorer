"""Tests of the Motif AA and AA Purity columns: their results table values, and their place in the columns dialog
and custom filters.

Run only this file:
    cd website/tests && python3 -m pytest test_motif_amino_acids_column.py -q
"""

import pytest

from test_advanced_search import capture_sql_of_searches, open_index_page_with_custom_filters
from test_locus_page_asm305_allele_sequences import OTHER_RECORDED_LOCUS_ID, open_locus_page


def test_the_columns_show_their_values_and_are_in_the_columns_dialog_and_filters_and_only_motif_aa_is_shown_by_default(page, base_url):
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    assert page.evaluate("""() => ({
        value: $(TABLE_COLUMNS.MotifAminoAcids.getValue({MotifAminoAcids: '(Gln-Ala) x 2'})).text(),
        emptyValue: TABLE_COLUMNS.MotifAminoAcids.getValue({MotifAminoAcids: null}),
        purity: TABLE_COLUMNS.AminoAcidPurity.getValue({AminoAcidPurity: 0.931}),
        emptyPurity: TABLE_COLUMNS.AminoAcidPurity.getValue({AminoAcidPurity: null}),
    })""") == {"value": "(Gln-Ala) x 2", "emptyValue": "", "purity": "93%", "emptyPurity": ""}
    for column in "MotifAminoAcids", "AminoAcidPurity":
        assert page.evaluate("""(column) => ({
            hasHelpText: Boolean(TABLE_COLUMNS[column].helpText),
            inDialog: RESULTS_TABLE_COLUMN_SELECTION_CHECKBOXES_BY_DIALOG_COLUMN.flat().includes(column),
            inCustomFilters: CUSTOM_FILTER_COLUMNS.some(f => f.name === column),
            shownByDefault: DEFAULT_GLOBAL_PAGE_STATE.showColumns.split(',').includes(column),
        })""", column) == {"hasHelpText": True, "inDialog": True, "inCustomFilters": True,
                         "shownByDefault": column == "MotifAminoAcids"}


def test_long_values_are_truncated_and_open_a_popup_with_the_full_value(page, base_url):
    """The popup of a value about 3 times as long as the catalog's longest one fits in a small window."""
    page.set_viewport_size({"width": 1024, "height": 768})
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    value = "-".join(["Gly-Val-Thr-Ser-Ala-Pro-Asp-Thr-Arg-Pro-Ala-Pro-Gly-Ser"] * 23) + " (minor isoform)"
    page.evaluate("""(value) => {
        // In the middle of the window and above the rest of the page
        const div = document.createElement('div')
        div.id = 'amino-acids'
        div.style.cssText = 'position: fixed; top: 50vh; left: 40vw; z-index: 1000; background: white'
        div.innerHTML = TABLE_COLUMNS.MotifAminoAcids.getValue({MotifAminoAcids: value})
        document.body.appendChild(div)
        initShowPopupsWithNestedHelpIcons()
    }""", value)
    link = page.locator("#amino-acids > .show-popup")
    assert link.inner_text() == "Gly-Val-Thr-Ser-Ala-... (minor isoform)"
    link.click()
    popup = page.locator(".ui.popup.visible")
    popup.wait_for(timeout=5000)
    assert popup.inner_text().strip() == value


@pytest.mark.parametrize("value,expected_popup_text", [
    ("Gln", "glutamine"),
    ("Gln-Ala", "glutamine-alanine"),
    ("Glu x 3", "glutamic acid x 3"),
    ("(Gln-Ala) x 2 (minor isoform)", "(glutamine-alanine) x 2 (minor isoform)"),
])
def test_values_that_are_not_truncated_open_a_popup_with_the_amino_acid_names(open_locus_page, value, expected_popup_text):
    page, _ = open_locus_page(
        f"locus.html#locusId={OTHER_RECORDED_LOCUS_ID}",
        change_catalog_row=lambda row: row.update({"MotifAminoAcids": value, "AminoAcidPurity": 1}))
    link = page.locator("#locus-page-row1-box1 tr").filter(has_text="Motif AA:").locator(".show-popup")
    link.wait_for(timeout=30000)
    assert link.inner_text() == value
    link.click()
    popup = page.locator(".ui.popup.visible")
    popup.wait_for(timeout=5000)
    assert popup.inner_text().strip() == expected_popup_text


@pytest.mark.parametrize("scroll_y", [0, 100, 150])
def test_the_locus_page_shows_both_columns_and_their_help_opens_after_scrolling(open_locus_page, scroll_y):
    page, _ = open_locus_page(
        f"locus.html#locusId={OTHER_RECORDED_LOCUS_ID}",
        change_catalog_row=lambda row: row.update({"MotifAminoAcids": "Gln", "AminoAcidPurity": 0.931}))
    page.set_viewport_size({"width": 1024, "height": 768})
    rows = page.locator("#locus-page-row1-box1 tr")
    rows.filter(has_text="Motif AA:").wait_for(timeout=30000)
    assert rows.filter(has_text="Motif AA:").locator("td").nth(1).inner_text() == "Gln"
    assert rows.filter(has_text="AA Purity:").locator("td").nth(1).inner_text() == "93%"
    page.evaluate("(y) => window.scrollTo(0, y)", scroll_y)
    rows.filter(has_text="Motif AA:").locator("i.question").click()
    popup = page.locator(".ui.popup.visible")
    popup.wait_for(timeout=5000)
    assert popup.inner_text().startswith("The amino acid(s) encoded by the repeat motif")


def test_the_locus_page_shows_40_characters_and_the_popup_is_as_wide_as_the_text(open_locus_page):
    value = "Pro-Val-Pro-Pro-Thr-Gly-Asp-Ser-Gly-Ala-Pro"
    page, _ = open_locus_page(
        f"locus.html#locusId={OTHER_RECORDED_LOCUS_ID}",
        change_catalog_row=lambda row: row.update({"MotifAminoAcids": value, "AminoAcidPurity": 1}))
    link = page.locator("#locus-page-row1-box1 tr").filter(has_text="Motif AA:").locator(".show-popup")
    link.wait_for(timeout=30000)
    assert link.inner_text() == value[:40] + "..."
    link.click()
    popup = page.locator(".ui.popup.visible")
    popup.wait_for(timeout=5000)
    assert popup.inner_text().strip() == value
    # The popup's 14px of padding on each side, and the 3 characters that the link doesn't show
    assert popup.bounding_box()["width"] < link.bounding_box()["width"] + 60
