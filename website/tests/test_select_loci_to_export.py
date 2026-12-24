"""Tests selecting loci by clicking on their rows in the search results table, to export only those loci.

No test queries the live site: the page's requests are answered here with made-up loci. test_export_to.py has a test
that exports selected loci from the live site.

Run only this file:
    cd website/tests && python3 -m pytest test_select_loci_to_export.py -q
"""

import json
import re

import pytest

from browser_context_that_answers_requests_locally import open_browser_context_that_answers_requests_locally
from test_basic_search import click_next_page, do_search, select_dropdown_item, wait_for_results_refresh

PAGE_SIZE = 10
NUM_LOCI = 25
DISEASE_ASSOCIATED_ROW = 4

EXPORT_LABEL = ".top-pagination .export-label"
CLEAR_SELECTION_LINK = ".top-pagination .clear-selection-link"

LIGHT_BLUE = "rgb(201, 226, 255)"
NAVY_TINT = "rgb(169, 184, 214)"


def build_locus_id(chrom, i):
    """Returns the LocusId of the i'th made-up locus on the given chromosome."""
    return f"{chrom}-{1000 * (i + 1)}-{1000 * (i + 1) + 30}-CAG"


def build_search_result_row(chrom, i):
    """Returns the search result row of the i'th made-up locus on the given chromosome."""
    return {
        "LocusId": build_locus_id(chrom, i),
        "ReferenceRegion": f"chr{chrom}:{1000 * (i + 1)}-{1000 * (i + 1) + 30}",
        "ReferenceMotif": "CAG",
        "GencodeGeneName": f"GENE{i}",
        "ReferenceRepeatSequence": "CAG" * 10,
        "ReferenceLeftFlank": "ACGTTGCA" * 5,
        "ReferenceRightFlank": "TTGACCTA" * 5,
        "DiseaseInfo": json.dumps({"LocusId": "GENE", "Diseases": [{"Name": "Disease"}]}) if i == DISEASE_ASSOCIATED_ROW else None,
    }


@pytest.fixture
def search_page(browser, base_url):
    """Yields (page, export_requests) for a search page that shows the first page of a search for a region on chr4 with
    NUM_LOCI results. A search for a region on another chromosome finds NUM_LOCI other loci."""
    export_requests = []
    page_errors = []

    def answer_query_db_request(route):
        request = route.request.post_data_json
        if request.get("export_to_file_format"):
            export_requests.append(request)
            route.fulfill(status=200, content_type="application/json", body=json.dumps(
                {"public_urls": ["https://storage.googleapis.com/made_up_export_file.bed.gz"], "total_results": 1}))
            return
        # Any other query, eg. for a gene name's popup, finds nothing
        chrom_match = re.search(r"chrom_index = (\d+)", request["sql"])
        rows = [build_search_result_row(chrom_match.group(1), i) for i in range(NUM_LOCI)] if chrom_match else []
        gene_name_sort_match = re.search(r"ORDER BY GencodeGeneName (ASC|DESC)", request["sql"])
        if gene_name_sort_match:
            rows.sort(key=lambda row: row["GencodeGeneName"], reverse=gene_name_sort_match.group(1) == "DESC")
        route.fulfill(status=200, content_type="application/json", body=json.dumps({
            "rows": rows[request.get("start_index") or 0:][:request.get("page_size")], "total_results": len(rows)}))

    context, _ = open_browser_context_that_answers_requests_locally(
        browser, answer_query_db_request, lambda route: route.fulfill(status=200, body="{}"),
        answer_request_by_host={"storage.googleapis.com": lambda route: route.fulfill(
            status=200, headers={"Content-Disposition": "attachment"}, body="made-up file")},
        viewport={"width": 1400, "height": 1000})
    page = context.new_page()
    page.on("pageerror", lambda error: page_errors.append(str(error)))
    page.goto(f"{base_url}/index.html#searchQuery=chr4:1-100000&showRs=1&pageSize={PAGE_SIZE}"
              "&showColumns=ReferenceRegion,ReferenceMotif,GencodeGeneName,dotPlot")
    page.wait_for_selector("#results-table tbody tr", timeout=30000)
    yield page, export_requests
    assert page_errors == []
    context.close()


def click_row(page, i, modifiers=None):
    """Clicks on the i'th displayed row, at the left edge of its last cell, where there is no link or button."""
    page.locator("#results-table tbody tr").nth(i).locator("td").last.click(position={"x": 3, "y": 3}, modifiers=modifiers)


def get_selected_rows(page):
    """Returns the indices of the displayed rows that are shown as selected."""
    return page.evaluate("""() => [...document.querySelectorAll('#results-table tbody tr')]
        .flatMap((row, i) => row.classList.contains('selected-row') ? [i] : [])""")


def export_as_bed(page):
    """Exports with the BED format of the menu above the table and the export dialog's default options."""
    select_dropdown_item(page.locator(".top-pagination"), ".export-dropdown", "bed")
    page.locator("#export-dialog-download-button").click()
    page.wait_for_selector("#export-progress-banner.positive")


def test_clicking_a_row_selects_it_and_clicking_it_again_unselects_it(search_page):
    page, _ = search_page
    assert page.inner_text(EXPORT_LABEL) == "Export to:"
    assert not page.is_visible(CLEAR_SELECTION_LINK)

    click_row(page, 2)
    assert get_selected_rows(page) == [2]
    for pagination_container in [".top-pagination", ".bottom-pagination"]:
        assert page.inner_text(f"{pagination_container} .export-label") == "Export 1 selected row to:"
        assert page.is_visible(f"{pagination_container} .clear-selection-link")

    # The link is to the right of the (?) icon
    assert page.locator(CLEAR_SELECTION_LINK).bounding_box()["x"] > \
        page.locator(".top-pagination .export-help-icon").bounding_box()["x"]

    # A plain click and a command-click both leave the other selected rows alone
    click_row(page, DISEASE_ASSOCIATED_ROW)
    click_row(page, 6, modifiers=["Meta"])
    assert get_selected_rows(page) == [2, DISEASE_ASSOCIATED_ROW, 6]
    assert page.inner_text(EXPORT_LABEL) == "Export 3 selected rows to:"

    # Selected rows are light blue, except for a disease-associated one, which is a navy tint
    page.mouse.move(5, 5)
    for i, expected_color in [(2, LIGHT_BLUE), (3, "rgb(249, 249, 249)"), (6, LIGHT_BLUE), (DISEASE_ASSOCIATED_ROW, NAVY_TINT)]:
        assert page.locator("#results-table tbody tr").nth(i).evaluate("row => getComputedStyle(row).backgroundColor") == expected_color

    click_row(page, 2)
    click_row(page, 6, modifiers=["Meta"])
    click_row(page, DISEASE_ASSOCIATED_ROW)
    assert get_selected_rows(page) == []
    assert page.inner_text(EXPORT_LABEL) == "Export to:"
    assert not page.is_visible(CLEAR_SELECTION_LINK)


def test_shift_click_selects_or_unselects_a_range_of_rows(search_page):
    page, _ = search_page
    click_row(page, 9)
    click_row(page, 3)
    click_row(page, 6, modifiers=["Shift"])
    assert get_selected_rows(page) == [3, 4, 5, 6, 9]
    assert page.evaluate("() => getSelection().toString()") == ""

    # Another shift-click moves the end of the range, in either direction, and leaves row 9 selected
    click_row(page, 4, modifiers=["Shift"])
    assert get_selected_rows(page) == [3, 4, 9]
    click_row(page, 1, modifiers=["Shift"])
    assert get_selected_rows(page) == [1, 2, 3, 9]

    # After a click that unselects a row, a shift-click unselects the range
    click_row(page, 3)
    click_row(page, 2, modifiers=["Shift"])
    assert get_selected_rows(page) == [1, 9]

    # Without a row to start from, a shift-click is like a click
    page.click(CLEAR_SELECTION_LINK)
    assert get_selected_rows(page) == []
    click_row(page, 5, modifiers=["Shift"])
    assert get_selected_rows(page) == [5]


def test_the_selection_stays_across_pages_sorting_and_searches_until_its_cleared(search_page):
    page, _ = search_page
    click_row(page, 5)
    click_next_page(page)
    assert get_selected_rows(page) == []
    assert page.inner_text(EXPORT_LABEL) == "Export 1 selected row to:"

    # The row clicked on the previous page isn't the start of a range on this one
    click_row(page, 3, modifiers=["Shift"])
    assert get_selected_rows(page) == [3]

    page.click("#results-table th[data-column='GencodeGeneName']")
    wait_for_results_refresh(page)
    # The first page now shows GENE9 to GENE3 and then GENE24 to GENE22, and the second page ends with GENE13
    assert get_selected_rows(page) == [4]
    click_next_page(page)
    assert get_selected_rows(page) == [9]

    do_search(page, "chr5:1-100000")
    wait_for_results_refresh(page)
    assert get_selected_rows(page) == []
    click_row(page, 0)
    assert page.inner_text(EXPORT_LABEL) == "Export 3 selected rows to:"

    page.click(CLEAR_SELECTION_LINK)
    assert get_selected_rows(page) == []
    assert page.inner_text(EXPORT_LABEL) == "Export to:"
    do_search(page, "chr4:1-100000")
    wait_for_results_refresh(page)
    assert get_selected_rows(page) == []


def test_selecting_text_in_a_row_doesnt_select_the_row(search_page):
    page, _ = search_page
    # A short drag selects one letter, and a longer one selects the motif
    for start_x, end_x, expected_text in [(11, 16, "C"), (8, 38, "CAG")]:
        drag_over_motif(page, 1, start_x, end_x)
        assert page.evaluate("() => getSelection().toString()").strip() == expected_text
        assert get_selected_rows(page) == []

    for click_count in [2, 3]:
        page.locator("#results-table tbody tr").nth(1).locator("td").nth(2).click(
            position={"x": 15, "y": 15}, click_count=click_count)
        assert "CAG" in page.evaluate("() => getSelection().toString()")
        assert get_selected_rows(page) == []


@pytest.mark.parametrize("element, what_it_opens", [
    (".gene-info-link", ".gene-info-popup"),
    (".disease-associated-icon", ".ui.popup"),
    (".dotPlot", "#dot-plot-dialog"),
])
def test_clicking_a_link_or_icon_or_dot_plot_in_a_row_doesnt_select_the_row(search_page, element, what_it_opens):
    page, _ = search_page
    page.locator(f"#results-table {element}").first.click()
    page.wait_for_selector(f"{what_it_opens}:visible")
    assert get_selected_rows(page) == []


def drag_over_motif(page, i, start_x, end_x, end_row=None, click_count=1):
    """Drags the mouse from start_x to end_x, relative to the left edge of the motif cell in the i'th displayed row, and
    down to end_row if it's given. With a click_count of 2, the drag starts with the second press of a double-click."""
    get_box = lambda row: page.locator("#results-table tbody tr").nth(row).locator("td").nth(2).bounding_box()
    box, end_box = get_box(i), get_box(i if end_row is None else end_row)
    page.mouse.move(box["x"] + start_x, box["y"] + box["height"] / 2)
    for n in range(1, click_count):
        page.mouse.down(click_count=n)
        page.mouse.up(click_count=n)
    page.mouse.down(click_count=click_count)
    page.mouse.move(end_box["x"] + end_x, end_box["y"] + end_box["height"] / 2, steps=5)
    page.mouse.up(click_count=click_count)


def double_click_motif(page, i):
    """Double-clicks the motif in the i'th displayed row, which selects its text."""
    page.locator("#results-table tbody tr").nth(i).locator("td").nth(2).dblclick(position={"x": 15, "y": 15})
    assert "CAG" in page.evaluate("() => getSelection().toString()")


def test_double_clicking_text_doesnt_change_where_a_shift_click_range_starts(search_page):
    page, _ = search_page
    click_row(page, 3)
    double_click_motif(page, 1)
    assert get_selected_rows(page) == [3]
    click_row(page, 6, modifiers=["Shift"])
    assert get_selected_rows(page) == [3, 4, 5, 6]


@pytest.mark.parametrize("element_that_opens_it, popup", [
    ("#results-table .gene-info-link", ".ui.popup"),
    ("#results-table .disease-associated-icon", ".ui.popup"),
    (".top-pagination .export-help-icon", ".ui.popup"),
    (".top-pagination .export-dropdown", ".top-pagination .export-dropdown .menu"),
    (".top-pagination .page-size-select", ".top-pagination .page-size-select .menu"),
])
def test_clicking_a_row_to_close_a_popup_or_menu_doesnt_select_the_row(search_page, element_that_opens_it, popup):
    page, _ = search_page
    page.locator(element_that_opens_it).first.click()
    # Outside clicks don't close it until it has finished opening
    page.wait_for_selector(f"{popup}.visible:not(.animating)")
    click_row(page, 9)
    page.wait_for_function("(popup) => $(popup).filter(':visible').length === 0", arg=popup)
    assert get_selected_rows(page) == []
    click_row(page, 9)
    assert get_selected_rows(page) == [9]


def test_clicking_a_row_right_after_reading_a_column_headings_help_text_selects_the_row(search_page):
    page, _ = search_page
    page.locator("#results-table .results-table-header-help-icon").first.hover()
    page.wait_for_selector(".results-table-header-help > .ui.popup.visible:not(.animating)")
    # The popup is still closing when this row is clicked
    click_row(page, 9)
    assert get_selected_rows(page) == [9]


def test_double_clicking_and_dragging_to_select_more_text_doesnt_select_the_row(search_page):
    page, _ = search_page
    click_row(page, 3)
    for end_row in [1, 2]:
        drag_over_motif(page, 1, 15, 60, end_row=end_row, click_count=2)
        assert "CAG" in page.evaluate("() => getSelection().toString()")
        assert get_selected_rows(page) == [3]


def test_moving_the_mouse_slightly_during_a_click_still_selects_the_row(search_page):
    page, _ = search_page
    drag_over_motif(page, 1, 100, 103)
    assert page.evaluate("() => getSelection().toString()") == ""
    assert get_selected_rows(page) == [1]


def test_selecting_rows_doesnt_move_the_table(search_page):
    """If the export controls above the table took up more lines when they show a selection, the second click of a
    double-click could be on another row, or on a column header, which sorts the table."""
    page, _ = search_page
    for total_results in [NUM_LOCI, 5660978]:
        page.evaluate("(n) => { window.searchResults.total_results = n; updatePaginationControls() }", total_results)
        for width in range(360, 1601, 20):
            page.set_viewport_size({"width": width, "height": 1000})
            table_tops = page.evaluate("""() => [0, 1, 25, 10000].map(numSelected => {
                selectedLocusIds = new Set(Array.from({length: numSelected}, (_, i) => `1-${i}-${i + 30}-CAG`))
                showSelection()
                return $('#results-table').offset().top
            })""")
            assert len(set(table_tops)) == 1, f"{total_results} results in a {width}px wide window: {table_tops}"


def test_an_export_with_selected_loci_exports_only_them(search_page):
    page, export_requests = search_page
    export_as_bed(page)
    assert "start_0based < 100000" in export_requests[-1]["sql"]

    click_row(page, 1)
    click_next_page(page)
    click_row(page, 3)
    page.evaluate("""() => {
        window.bannerTexts = []
        new MutationObserver(() => bannerTexts.push($('#export-progress-status').text()))
            .observe($('#export-progress-status')[0], {childList: true})
    }""")
    export_as_bed(page)
    assert (f"WHERE ((chrom_index = 4 AND start_0based = 2000 AND LocusId = '{build_locus_id(4, 1)}') OR "
            f"(chrom_index = 4 AND start_0based = 14000 AND LocusId = '{build_locus_id(4, 13)}'))") in export_requests[-1]["sql"]
    assert "start_0based < 100000" not in export_requests[-1]["sql"]
    assert page.evaluate("() => bannerTexts[0]").startswith("Preparing the BED export for the 2 selected loci...")

    page.click(CLEAR_SELECTION_LINK)
    export_as_bed(page)
    assert "start_0based < 100000" in export_requests[-1]["sql"]


def test_exporting_more_selected_loci_than_fit_in_a_query_shows_an_error(search_page):
    page, export_requests = search_page
    page.evaluate("() => { for (let i = 0; i < 20000; i++) selectedLocusIds.add(`4-${i}-${i + 30}-CAG`); performExport('bed') }")
    page.wait_for_selector("#export-progress-banner.negative")
    assert "Too many loci are selected to export at once" in page.inner_text("#export-progress-status")
    assert export_requests == []


@pytest.mark.parametrize("window_width", [700, 3000])
def test_the_margins_to_the_left_and_right_of_the_table_are_the_same_size(search_page, window_width):
    """Also when the table is wider than the window, so that the page scrolls sideways."""
    page, _ = search_page
    page.set_viewport_size({"width": window_width, "height": 1000})
    page.locator("#results-table tbody td").first.evaluate("cell => { cell.style.minWidth = '1500px' }")
    margins = page.evaluate("""() => {
        const table = document.querySelector('#results-table table').getBoundingClientRect()
        const container = document.querySelector('#results-table').getBoundingClientRect()
        return {
            left: table.left + window.scrollX,
            right: document.documentElement.scrollWidth - table.right - window.scrollX,
            isWiderThanWindow: table.width > window.innerWidth,
            isWiderThanItsContainer: table.width > container.width + 1,
        }
    }""")
    assert margins["isWiderThanWindow"] == margins["isWiderThanItsContainer"] == (window_width == 700)
    # The page is 14px wider than the window when the table isn't, because of the negative margins of Semantic UI's grid
    assert margins["right"] == pytest.approx(margins["left"] + (0 if window_width == 700 else 14), abs=1)
