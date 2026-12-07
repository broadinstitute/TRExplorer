"""Page tests of the motif tables: the locus page's Motif Variability section and the search results' "Motifs (Vamos)",
"Motifs (HPRC256)" and "Motifs (Asm305)" columns, which share the code in website/utils_for_motif_frequency.html.

The tests load the generated locus.html and index.html, call the page functions through page.evaluate with hand-built
catalog rows and read the HTML they return. Some tests also click the popups, and one opens a search whose query_db
request is answered with hand-built rows.

Every request to the BigQuery proxy (cloudfunctions.net) and to the HPRC256 locus lookup service (run.app) is answered
locally. Only the page's own files and its CDN libraries are fetched; anything else gets an empty answer, and a request
that reaches the network any other way fails the tests. Nothing reaches the live site, so the tests use none of the
site's BigQuery quota.

Run only this file:
    cd website/tests && python3 -m pytest test_motif_frequency_tables.py -q
"""

import itertools
import json
import re
import urllib.parse

import pytest

from browser_context_that_answers_requests_locally import open_browser_context_that_answers_requests_locally

# A Vamos string with 5 motifs, all short enough to be shown in full, including one with an efficient motif that differs
# from it and two without an efficient motif
VAMOS_STRING_WITH_5_MOTIFS = "CAG:CAG:150,CAA:CAG:30,CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG:CAG:10,CCG::5,CTG:1"

# The table expected for VAMOS_STRING_WITH_5_MOTIFS, on the locus page and in the search results popup
EXPECTED_VAMOS_TABLE_HTML_FOR_5_MOTIFS = (
    "<table style='border-spacing: 20px 3px'><tr><td><b>Frequency</b></td><td><b>Motif</b></td><td><span style='white-space: nowrap'><b>Efficient Motif</b></span></td></tr>"
    "<tr><td style='text-align:right'><i>77%</i></td><td><span style='white-space: nowrap; font-family: monospace'>CAG</span></td><td><span style='white-space: nowrap; font-family: monospace'><i>same as motif</i></span></td></tr>"
    "<tr><td style='text-align:right'><i>15%</i></td><td><span style='white-space: nowrap; font-family: monospace'>CAA</span></td><td><span style='white-space: nowrap; font-family: monospace'>CAG</span></td></tr>"
    "<tr><td style='text-align:right'><i>5%</i></td><td><span style='white-space: nowrap; font-family: monospace'>CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAG</span></td><td><span style='white-space: nowrap; font-family: monospace'>CAG</span></td></tr>"
    "<tr><td style='text-align:right'><i>3%</i></td><td><span style='white-space: nowrap; font-family: monospace'>CCG</span></td><td><i>unavailable</i></td></tr>"
    "<tr style='color:#AAAAAA'><td style='text-align:right'><i>0.5%</i></td><td><span style='white-space: nowrap; font-family: monospace'>CTG</span></td><td><i>unavailable</i></td></tr>"
    "</table>")

# A Vamos string with 25 motifs (AAA, AAC, ... CGA, with counts 100 down to 76), and the percentages and table expected
# in its search results popup, which lists the 20 most common motifs
VAMOS_25_MOTIFS = ["".join(bases) for bases in itertools.product("ACGT", repeat=3)][:25]
VAMOS_STRING_WITH_25_MOTIFS = ",".join(f"{motif}:{motif}:{100 - i}" for i, motif in enumerate(VAMOS_25_MOTIFS))
EXPECTED_VAMOS_SEARCH_POPUP_PERCENTAGES_FOR_25_MOTIFS = [5, 5] + [4] * 18
EXPECTED_VAMOS_SEARCH_POPUP_TABLE_HTML_FOR_25_MOTIFS = (
    "<table style='border-spacing: 20px 3px'><tr><td><b>Frequency</b></td><td><b>Motif</b></td><td><span style='white-space: nowrap'><b>Efficient Motif</b></span></td></tr>"
    + "".join(
        f"<tr><td style='text-align:right'><i>{percentage}%</i></td><td><span style='white-space: nowrap; font-family: monospace'>{motif}</span></td><td><span style='white-space: nowrap; font-family: monospace'><i>same as motif</i></span></td></tr>"
        for motif, percentage in zip(VAMOS_25_MOTIFS, EXPECTED_VAMOS_SEARCH_POPUP_PERCENTAGES_FOR_25_MOTIFS))
    + "<tr><td colspan='3' style='text-align:center; color:#AAAAAA'><i>... 5 more motifs. See locus page ...</i></td></tr></table>")

# Made-up HPRC256 strings with the motifs of two loci, 21-39511106-39511115-TG (1 motif, and "other") and
# 21-14671542-14671569-TATGTATA (6 motifs, and "other"). Their counts are test values, not the loci's current data.
HPRC256_TG_STRING = "TG:1845,other:715"
HPRC256_TATGTATA_STRING = "TATGTATA:100,CATATATA:16,TGTGTATAT:14,ATGTTATAT:2,TATATACAC:2,TGTGTATA:2,other:76"

# A capped HPRC256 string: 100 motif entries (all 8-mers, with counts 1000 down to 901) plus "other", for a locus whose
# HPRC256_NumUniqueMotifs is 150
CAPPED_HPRC256_MOTIFS = ["".join(bases) for bases in itertools.product("ACGT", repeat=8)][:100]
CAPPED_HPRC256_STRING = ",".join(f"{motif}:{1000 - i}" for i, motif in enumerate(CAPPED_HPRC256_MOTIFS)) + ",other:500"

# The locus and variation cluster of the footnote tests (4-93448788-93448861-CCCTT is in chr4:93448783-93448949)
FOOTNOTE_TEST_LOCUS_ROW = {
    "LocusId": "4-93448788-93448861-CCCTT",
    "HPRC256_MotifFrequencies": "CCCTT:400,CCTTT:80,other:32",
    "HPRC256_NumUniqueMotifs": 2,
    "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512,
    "HPRC256_NarrowestInterval": "4:93448783-93448949",
    "VariationCluster": "chr4:93448783-93448949",
    "VariationClusterMotifs": "CCCTT, CCTTT",
}
# The Asm305 columns of three test loci, from fixtures/asm305/ (see write_asm305_lookup_service_fixtures.py): the
# example locus (2 motifs and "other"), a locus with one motif and "other", and a locus with 2 motifs and no "other"
ASM305_COLUMNS_OF_THE_CCCTT_LOCUS = {
    "Asm305_MotifFrequencies": "CCCTT:8815,CCCTTC:500,other:11", "Asm305_NumUniqueMotifs": 2,
    "Asm305_NumHaplotypesCountedInMotifFrequencies": 574}
ASM305_COLUMNS_OF_THE_TG_LOCUS = {
    "Asm305_MotifFrequencies": "TG:2439,other:1", "Asm305_NumUniqueMotifs": 1,
    "Asm305_NumHaplotypesCountedInMotifFrequencies": 610}
ASM305_COLUMNS_OF_THE_AGAATCT_LOCUS = {
    "Asm305_MotifFrequencies": "AGAATCT:936,AGAATCTA:468", "Asm305_NumUniqueMotifs": 2,
    "Asm305_NumHaplotypesCountedInMotifFrequencies": 468}

FOOTNOTE_TEXT_FOR_THE_FOOTNOTE_TEST_LOCUS = (
    "HPRC256 data for this locus comes only from the variation cluster 4:93448783-93448949, which contains adjacent "
    "repeats with CCCTT, CCTTT motifs, so this table may count motifs from neighboring loci.")

# Functions that the tests add to each page: they parse the HTML that the page functions return and describe it
DESCRIBE_HTML_FUNCTIONS_JS = """() => {
    const parseHtml = (html) => {
        const container = document.createElement('div')
        container.innerHTML = html
        return container
    }
    // Each row of a table: its cells' text, column spans and italic text, and whether the row is gray
    const describeTable = (table) => [...table.rows].map(row => ({
        cellTexts: [...row.cells].map(cell => cell.textContent),
        columnSpans: [...row.cells].map(cell => cell.colSpan),
        italicTexts: [...row.cells].map(cell => [...cell.querySelectorAll('i')].map(element => element.textContent).join('')),
        isGray: row.style.color !== '',
    }))
    window.describeMotifVariabilitySectionHtml = (html) => {
        const container = parseHtml(html)
        return [...container.querySelectorAll('[data-motif-frequencies-source]')].map(sourceSection => {
            const table = sourceSection.querySelector('table')
            return {
                source: sourceSection.dataset.motifFrequenciesSource,
                caption: sourceSection.firstElementChild.textContent,
                helpIconPopupHtml: sourceSection.querySelector('.question').getAttribute('data-html'),
                rows: describeTable(table),
                // The caption, then the table's scrolling box, then the footnote if there is one
                footnote: sourceSection.children.length > 2 ? sourceSection.children[2].textContent : null,
            }
        })
    }
    // A search results cell: its text, and if it's a popup link, the popup's HTML (as the popup library reads it from
    // the data-html attribute), caption and table
    window.describeSearchResultsCellHtml = (html) => {
        const container = parseHtml(html)
        const popupLink = container.querySelector('.show-popup')
        if (!popupLink) {
            return {text: container.textContent, popupHtml: null}
        }
        const popupHtml = popupLink.getAttribute('data-html')
        const popup = parseHtml(popupHtml)
        return {
            text: popupLink.textContent,
            popupHtml,
            popupCaption: popup.querySelector('.info-font-size').firstElementChild.textContent,
            popupRows: describeTable(popup.querySelector('table')),
        }
    }
    // A motif as a motif table shows it: its text, and the HTML of the popup that clicking it opens (null if none)
    window.describeMotifHtml = (html) => {
        const container = parseHtml(html)
        const popupLink = container.querySelector('.show-popup')
        return {text: container.textContent, popupHtml: popupLink ? popupLink.getAttribute('data-html') : null}
    }
}"""


def build_test_motif(length):
    """Returns a test motif of the given length (at least 100bp): 50 A's, then C's, then 50 G's, so that its first 50
    bases, middle bases and last 50 bases differ."""
    return "A" * 50 + "C" * (length - 100) + "G" * 50


def build_query_db_response_body(rows):
    """Returns a query_db response with the given rows, all on one page, as the BigQuery proxy returns them."""
    return {"current_page": 1, "current_page_start_index": 0, "next_page_start_index": None, "page_size": 100,
            "rows": rows, "total_pages": 1, "total_results": len(rows)}


@pytest.fixture(scope="module")
def site(browser, base_url):
    """Opens a browser context in which every request is answered as the module docstring describes.

    Yields:
        dict: "open_page" (a function that opens a page of the site, e.g. "locus.html", waits for its scripts and
        returns it; a page can be given its own viewport size), "locus_page" and "index_page" (pages opened once for
        the tests that only call functions), "requests" ({"answered": [urls answered locally], "escaped": [urls that
        reached the network without being allowed to]}), "query_db_sql" (the SQL of each query_db request),
        "query_db_response_body" (the answer to each query_db request, which a test can replace) and "page_errors"
        (the uncaught errors of every page).
    """
    site_state = {"query_db_sql": [], "query_db_response_body": build_query_db_response_body([]), "page_errors": []}

    def answer_query_db_request(route):
        site_state["query_db_sql"].append(json.loads(route.request.post_data or "{}").get("sql", ""))
        route.fulfill(status=200, content_type="application/json",
                      body=json.dumps(site_state["query_db_response_body"]))

    def answer_lookup_service_request(route):
        locus_id = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query).get("locusId", [""])[0]
        route.fulfill(status=200, content_type="application/json", body=json.dumps(
            {"locusId": locus_id, "sampleIdsInCodeOrder": [], "intervals": [], "errors": []}))

    context, site_state["requests"] = open_browser_context_that_answers_requests_locally(
        browser, answer_query_db_request, answer_lookup_service_request, viewport={"width": 1400, "height": 1000})

    def open_page(page_path, viewport_size=None):
        page = context.new_page()
        if viewport_size:
            page.set_viewport_size(viewport_size)
        page.on("pageerror", lambda error: site_state["page_errors"].append(f"{page_path}: {error}"))
        page.goto(f"{base_url}/{page_path}", wait_until="load")
        page.wait_for_function("typeof computeMotifFrequenciesTableHtml === 'function'")
        page.evaluate(DESCRIBE_HTML_FUNCTIONS_JS)
        return page

    site_state["open_page"] = open_page
    site_state["locus_page"] = open_page("locus.html")
    site_state["index_page"] = open_page("index.html")
    yield site_state
    context.close()
    # Checked after the last test that used the site, whichever tests were selected: only the pages' files and their
    # CDN libraries were fetched, every other request was answered locally, and no page had an uncaught error
    assert not site_state["requests"]["escaped"], f"Requests reached the network: {site_state['requests']['escaped']}"
    assert not site_state["page_errors"], f"Page errors: {site_state['page_errors']}"


def generate_motif_variability_section(site, row):
    """Returns (html, description of each source's table) of the locus page's Motif Variability section for a row."""
    html = site["locus_page"].evaluate("(row) => generateMotifVariabilitySectionHtml(row)", row)
    return html, site["locus_page"].evaluate("(html) => describeMotifVariabilitySectionHtml(html)", html)


def compute_search_results_cell(site, row, source_name):
    """Returns the description of the search results cell of a source ("Vamos", "HPRC256" or "Asm305") for a row."""
    return site["index_page"].evaluate(
        "([row, sourceName]) => describeSearchResultsCellHtml("
        "computeMotifFrequenciesSearchResultsCellHtml(row, MOTIF_FREQUENCY_SOURCES[sourceName]))",
        [row, source_name])


def get_cell_texts(rows):
    """Returns the cell texts of each described table row."""
    return [row["cellTexts"] for row in rows]


def add_search_results_motif_cell_to_page(page, row, source_name, cell_top, cell_left):
    """Adds the search results cell of a source ("Vamos" or "HPRC256") for a row to a page, as #motif-test-cell at a
    fixed position in the window (in pixels), and sets up its popups as the search page does after showing results."""
    page.evaluate("""([row, sourceName, cellTop, cellLeft]) => {
        $('body').append(`<div id='motif-test-cell' style='position: fixed; top: ${cellTop}px; left: ${cellLeft}px; z-index: 5000'>${
            computeMotifFrequenciesSearchResultsCellHtml(row, MOTIF_FREQUENCY_SOURCES[sourceName])}</div>`)
        initShowPopupsWithNestedHelpIcons()
    }""", [row, source_name, cell_top, cell_left])


def open_full_sequence_popup_inside_motif_popup(page, motif_popup, truncated_motif_link, full_sequence):
    """Clicks a truncated motif in an open search results motif popup, checks that its full sequence popup opens inside
    the motif popup and shows the full sequence, and returns the full sequence popup."""
    # The motif popup sets up the links inside it once it's fully shown
    page.wait_for_function("$('.ui.popup.visible .show-popup').data('module-popup') !== undefined")
    truncated_motif_link.scroll_into_view_if_needed()
    truncated_motif_link.click()
    full_sequence_popup = motif_popup.locator(".ui.popup.visible")
    full_sequence_popup.wait_for()
    assert full_sequence_popup.inner_text().split() == ["Full", "sequence", f"({len(full_sequence)}bp)", full_sequence]
    return full_sequence_popup


def check_that_using_the_full_sequence_popup_keeps_both_popups_open(page, full_sequence_popup,
                                                                    part_to_scroll_into_view):
    """Scrolls part of a full sequence popup into view in its motif popup's scrolling area, moves the mouse onto the
    full sequence popup and clicks it, and checks that both popups are still open."""
    part_to_scroll_into_view.scroll_into_view_if_needed()
    full_sequence_popup.hover()
    page.wait_for_timeout(500)
    full_sequence_popup.click()
    page.wait_for_timeout(500)
    assert page.locator(".ui.popup.visible").count() == 2


def find_left_and_right_edges_shown_in_scrolling_box(locator, scrolling_box):
    """Returns whether the left and the right edge of an element are in the visible part of a box that scrolls sideways,
    give or take a pixel, since the edges of a table scrolled to its end meet the box's edge at a fraction of a pixel."""
    box = locator.bounding_box()
    scrolling_box_left = scrolling_box.bounding_box()["x"]
    visible_left = scrolling_box_left - 1
    visible_right = scrolling_box_left + scrolling_box.evaluate("element => element.clientWidth") + 1
    return (visible_left <= box["x"] <= visible_right,
            visible_left <= box["x"] + box["width"] <= visible_right)


def test_vamos_table_has_frequency_motif_and_efficient_motif_columns_under_its_source_caption(site):
    """The Vamos table lists Frequency, Motif and Efficient Motif for each motif, most common first, under a "Source:
    Vamos" caption, on the locus page and in the search results popup."""
    row = {"LocusId": "1-100-200-CAG", "VamosMotifFrequencies": VAMOS_STRING_WITH_5_MOTIFS}
    assert site["locus_page"].evaluate(
        "(row) => computeMotifFrequenciesTableHtml(row, MOTIF_FREQUENCY_SOURCES.Vamos)", row) \
        == EXPECTED_VAMOS_TABLE_HTML_FOR_5_MOTIFS

    section_html, source_sections = generate_motif_variability_section(site, row)
    assert EXPECTED_VAMOS_TABLE_HTML_FOR_5_MOTIFS in section_html
    assert "Motif Variability" in section_html
    assert [source_section["source"] for source_section in source_sections] == ["Vamos"]
    assert source_sections[0]["caption"] == "Source: Vamos"
    assert source_sections[0]["footnote"] is None

    cell = compute_search_results_cell(site, row, "Vamos")
    assert cell["text"] == "5 motifs"
    assert cell["popupCaption"] == "Source: Vamos"
    assert EXPECTED_VAMOS_TABLE_HTML_FOR_5_MOTIFS in cell["popupHtml"]
    assert "<b>Details:</b> Motifs detected at this locus by the Vamos v2.1 pipeline" in cell["popupHtml"]


def test_vamos_search_popup_lists_20_motifs_then_how_many_more(site):
    """A Vamos search results popup with 25 motifs lists the 20 most common ones and then "... 5 more motifs"."""
    cell = compute_search_results_cell(site, {"VamosMotifFrequencies": VAMOS_STRING_WITH_25_MOTIFS}, "Vamos")
    assert cell["text"] == "25 motifs"
    assert EXPECTED_VAMOS_SEARCH_POPUP_TABLE_HTML_FOR_25_MOTIFS in cell["popupHtml"]


@pytest.mark.parametrize("vamos_string, expected_cell_texts", [
    ("CAG:CAG:10", [["Frequency", "Motif", "Efficient Motif"], ["100%", "CAG", "same as motif"]]),
    ("A:A:10,C:C:2", [["Frequency", "Motif", "Efficient Motif"], ["83%", "A", "same as motif"],
                      ["17%", "C", "same as motif"]]),
], ids=["one motif", "only single-base motifs"])
def test_locus_page_shows_the_vamos_table_that_the_search_results_leave_blank(site, vamos_string, expected_cell_texts):
    """The locus page shows the Vamos table for one motif and for only single-base motifs, while the search results
    cell stays blank."""
    row = {"LocusId": "1-100-200-CAG", "VamosMotifFrequencies": vamos_string}
    _, source_sections = generate_motif_variability_section(site, row)
    assert [source_section["source"] for source_section in source_sections] == ["Vamos"]
    assert get_cell_texts(source_sections[0]["rows"]) == expected_cell_texts
    assert compute_search_results_cell(site, row, "Vamos") == {"text": "", "popupHtml": None}


def test_hprc256_locus_table_with_one_motif_and_other(site):
    """The HPRC256 table of TG:1845,other:715 has Frequency and Motif columns, the TG row, then the "other" row in
    italics, and the number of haplotypes in its caption."""
    row = {"LocusId": "21-39511106-39511115-TG", "HPRC256_MotifFrequencies": HPRC256_TG_STRING,
           "HPRC256_NumUniqueMotifs": 1, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512,
           "HPRC256_NarrowestInterval": "21:39511106-39511115"}
    _, source_sections = generate_motif_variability_section(site, row)
    assert [source_section["source"] for source_section in source_sections] == ["HPRC256"]
    hprc256_section = source_sections[0]
    assert hprc256_section["caption"] == "Source: HPRC256 (512 haplotypes)"
    assert get_cell_texts(hprc256_section["rows"]) == [["Frequency", "Motif"], ["72%", "TG"], ["28%", "other"]]
    assert hprc256_section["rows"][1]["italicTexts"] == ["72%", ""]
    assert hprc256_section["rows"][2]["italicTexts"] == ["28%", "other"]
    assert hprc256_section["footnote"] is None

    assert compute_search_results_cell(site, row, "HPRC256") == {"text": "", "popupHtml": None}


def test_both_tables_are_shown_with_hprc256_first(site):
    """A locus with Vamos and HPRC256 counts gets both tables, HPRC256 first."""
    row = {"LocusId": "21-14671542-14671569-TATGTATA", "VamosMotifFrequencies": VAMOS_STRING_WITH_5_MOTIFS,
           "HPRC256_MotifFrequencies": HPRC256_TATGTATA_STRING, "HPRC256_NumUniqueMotifs": 6,
           "HPRC256_NumHaplotypesCountedInMotifFrequencies": 140}
    _, source_sections = generate_motif_variability_section(site, row)
    assert [(source_section["source"], source_section["caption"]) for source_section in source_sections] == [
        ("HPRC256", "Source: HPRC256 (140 haplotypes)"), ("Vamos", "Source: Vamos")]


def test_asm305_table_comes_between_hprc256_and_vamos_with_its_number_of_haplotypes(site):
    """A locus with HPRC256, Asm305 and Vamos counts gets the three tables in that order. The Asm305 table, under
    "Source: Asm305 (574 haplotypes)", has Frequency and Motif columns and lists its motifs, then "other" in italics,
    with its own help text."""
    row = {"LocusId": "4-93448788-93448861-CCCTT", "VamosMotifFrequencies": VAMOS_STRING_WITH_5_MOTIFS,
           "HPRC256_MotifFrequencies": "CCCTT:400,CCTTT:80,other:32", "HPRC256_NumUniqueMotifs": 2,
           "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512, **ASM305_COLUMNS_OF_THE_CCCTT_LOCUS}
    _, source_sections = generate_motif_variability_section(site, row)
    assert [(source_section["source"], source_section["caption"]) for source_section in source_sections] == [
        ("HPRC256", "Source: HPRC256 (512 haplotypes)"), ("Asm305", "Source: Asm305 (574 haplotypes)"),
        ("Vamos", "Source: Vamos")]
    asm305_section = source_sections[1]
    assert get_cell_texts(asm305_section["rows"]) == [
        ["Frequency", "Motif"], ["95%", "CCCTT"], ["5%", "CCCTTC"], ["0.1%", "other"]]
    assert asm305_section["rows"][-1]["italicTexts"] == ["0.1%", "other"]
    assert asm305_section["helpIconPopupHtml"] == site["locus_page"].evaluate(
        "() => MOTIF_FREQUENCY_SOURCES.Asm305.helpText")
    assert asm305_section["footnote"] is None


def test_asm305_table_is_shown_for_one_motif_and_has_no_variation_cluster_footnote(site):
    """The Asm305 table is shown for a locus with one motif (whose search results cell stays blank), and never gets the
    HPRC256 table's variation cluster footnote, since its counts always cover the locus's own interval."""
    _, source_sections = generate_motif_variability_section(site, {
        "LocusId": "21-39511106-39511115-TG", **ASM305_COLUMNS_OF_THE_TG_LOCUS})
    assert [(source_section["source"], source_section["caption"]) for source_section in source_sections] == [
        ("Asm305", "Source: Asm305 (610 haplotypes)")]
    assert get_cell_texts(source_sections[0]["rows"]) == [["Frequency", "Motif"], [">99.9%", "TG"], ["<0.1%", "other"]]
    assert compute_search_results_cell(site, ASM305_COLUMNS_OF_THE_TG_LOCUS, "Asm305") == {"text": "", "popupHtml": None}

    _, source_sections = generate_motif_variability_section(site, {
        **FOOTNOTE_TEST_LOCUS_ROW, **ASM305_COLUMNS_OF_THE_CCCTT_LOCUS})
    assert [(source_section["source"], source_section["footnote"]) for source_section in source_sections] == [
        ("HPRC256", FOOTNOTE_TEXT_FOR_THE_FOOTNOTE_TEST_LOCUS), ("Asm305", None)]


def test_asm305_search_cell_counts_the_motifs_and_its_popup_has_the_asm305_caption_and_help_text(site):
    """The Asm305 search results cell of a locus with 2 motifs reads "2 motifs", and its popup has the "Source: Asm305
    (468 haplotypes)" caption, the motif table and the Asm305 help text."""
    cell = compute_search_results_cell(site, ASM305_COLUMNS_OF_THE_AGAATCT_LOCUS, "Asm305")
    assert cell["text"] == "2 motifs"
    assert cell["popupCaption"] == "Source: Asm305 (468 haplotypes)"
    assert get_cell_texts(cell["popupRows"]) == [["Frequency", "Motif"], ["67%", "AGAATCT"], ["33%", "AGAATCTA"]]
    asm305_help_text = site["index_page"].evaluate("() => MOTIF_FREQUENCY_SOURCES.Asm305.helpText")
    assert cell["popupHtml"].endswith(f"<b>Details:</b> {asm305_help_text}</div></div>")


def test_no_motif_variability_section_without_counts(site):
    """A locus with no counts from either source gets no Motif Variability section."""
    html, _ = generate_motif_variability_section(site, {"LocusId": "1-100-200-CAG", "VamosMotifFrequencies": None})
    assert html == ""


@pytest.mark.parametrize("num_haplotypes, expected_caption", [
    (1, "Source: HPRC256 (1 haplotype)"),
    (2, "Source: HPRC256 (2 haplotypes)"),
    (1234, "Source: HPRC256 (1,234 haplotypes)"),
    (None, "Source: HPRC256"),
])
def test_hprc256_caption_gives_the_number_of_haplotypes(site, num_haplotypes, expected_caption):
    """The HPRC256 caption gives the number of haplotypes with a thousands separator, in the singular for 1."""
    row = {"HPRC256_MotifFrequencies": HPRC256_TG_STRING,
           "HPRC256_NumHaplotypesCountedInMotifFrequencies": num_haplotypes}
    assert site["locus_page"].evaluate(
        "(row) => computeMotifFrequenciesTableCaptionText(row, MOTIF_FREQUENCY_SOURCES.HPRC256)", row) \
        == expected_caption


@pytest.mark.parametrize("count, total_count, expected_percentage", [
    (2, 4097, "<0.1%"),
    (4095, 4097, ">99.9%"),
    (199, 200, "99.5%"),
    (9991, 10000, "99.9%"),
    (1, 200, "0.5%"),
    (1, 1000, "0.1%"),
    # Exactly 0.15%, the share at which a motif is still shown, rounds up to 0.2%; just under it shows as 0.1%
    (3, 2000, "0.2%"),
    (22, 12153, "0.2%"),
    (18, 12153, "0.1%"),
    (99, 100, "99%"),
    (10, 10, "100%"),
    (1845, 2560, "72%"),
])
def test_motif_table_percentages_never_round_a_present_motif_to_0_or_a_partial_share_to_100(
        site, count, total_count, expected_percentage):
    """Shares under 1% get one decimal, others a whole number, but a count above 0 is never shown as 0% and a count
    below the total never as 100%."""
    assert site["locus_page"].evaluate(
        "([count, totalCount]) => formatPercentageInMotifTable(count, totalCount)", [count, total_count]) \
        == expected_percentage


def test_hprc256_table_shows_a_dominant_motif_and_a_rare_other_with_inequalities(site):
    """A made-up string GT:4095,AT:2 (the counts of the GT locus 1-2156921-2156937-GT, with its rare motif named) shows
    GT as >99.9%, and AT, which would show as less than 0.2%, in the "other" row as <0.1%. The search results cell is
    blank, since only one motif is shown."""
    row = {"LocusId": "1-2156921-2156937-GT", "HPRC256_MotifFrequencies": "GT:4095,AT:2",
           "HPRC256_NumUniqueMotifs": 2, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512}
    _, source_sections = generate_motif_variability_section(site, row)
    assert get_cell_texts(source_sections[0]["rows"]) == [
        ["Frequency", "Motif"], [">99.9%", "GT"], ["<0.1%", "other"]]
    assert compute_search_results_cell(site, row, "HPRC256") == {"text": "", "popupHtml": None}


@pytest.mark.parametrize("motif_frequencies_string, expected_shown_motifs, expected_other_count", [
    ("TG:1997,CA:3", ["TG", "CA"], None),
    ("TG:1998,CA:3", ["TG"], 3),
    ("TG:1995,CA:2,other:3", ["TG"], 5),
    ("TG:1990,CA:3,other:7", ["TG", "CA"], 7),
], ids=["exactly 0.15% is shown", "just under 0.15% goes into a new other",
        "under 0.15% is added to other", "exactly 0.15% with other is shown"])
def test_motifs_under_0_15_percent_of_the_total_are_counted_as_other(
        site, motif_frequencies_string, expected_shown_motifs, expected_other_count):
    """A motif whose share of the total count (including "other") is under 0.15%, so that it would show as less than
    0.2%, isn't shown, and its count is added to "other"; a share of exactly 0.15% is shown."""
    parsed = site["locus_page"].evaluate(
        "(text) => parseMotifFrequenciesStringAndCountRareMotifsAsOther(text)", motif_frequencies_string)
    assert [entry["motif"] for entry in parsed["motifEntries"]] == expected_shown_motifs
    assert parsed["otherCount"] == expected_other_count
    # Each string lists TG and CA, shown or not
    assert parsed["numMotifsListedInString"] == 2


def test_vamos_table_gets_an_other_row_for_its_hidden_motifs_and_its_label_counts_only_shown_motifs(site):
    """A Vamos string with 5 motifs, 2 of which would show as less than 0.2% (0.1% each), gets a table of the other 3
    and an "other" row with their counts, and its search results cell reads "3 motifs"."""
    row = {"LocusId": "1-100-200-CAG",
           "VamosMotifFrequencies": "CAG:CAG:1980,CAA:CAG:10,CCG:CCG:6,CTG::2,CTT:CTT:2"}
    expected_cell_texts = [["Frequency", "Motif", "Efficient Motif"], ["99%", "CAG", "same as motif"],
                           ["0.5%", "CAA", "CAG"], ["0.3%", "CCG", "same as motif"], ["0.2%", "other", ""]]
    _, source_sections = generate_motif_variability_section(site, row)
    assert get_cell_texts(source_sections[0]["rows"]) == expected_cell_texts
    assert source_sections[0]["rows"][-1]["italicTexts"] == ["0.2%", "other", ""]

    cell = compute_search_results_cell(site, row, "Vamos")
    assert cell["text"] == "3 motifs"
    assert get_cell_texts(cell["popupRows"]) == expected_cell_texts


@pytest.mark.parametrize("motif_frequencies_string, num_unique_motifs", [
    ("CCCTT:9218,CCCTTC:2256,CCTT:76,CCCTC:22,other:581", 4),
    ("CCCTT:9218,CCCTTC:2256,CCTT:76,CCCTC:22,CCCT:18,CCTTT:10,other:553", 4),
], ids=["string with the rare motifs already in other", "string that still lists the rare motifs"])
def test_motifs_below_0_15_percent_are_counted_in_other_whether_or_not_the_string_lists_them(
        site, motif_frequencies_string, num_unique_motifs):
    """A made-up string with the motifs of the CCCTT locus (total count 12,153, not the locus's current data) shows
    CCCTT, CCCTTC, CCTT (0.6%) and CCCTC (22, 0.181%, shown as 0.2%), and counts CCCT (18, 0.148%) and rarer motifs in
    "other", whether or not the string still lists them: the search results cell reads "4 motifs"."""
    row = {"LocusId": "4-93448788-93448861-CCCTT", "HPRC256_MotifFrequencies": motif_frequencies_string,
           "HPRC256_NumUniqueMotifs": num_unique_motifs, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512}
    expected_cell_texts = [["Frequency", "Motif"], ["76%", "CCCTT"], ["19%", "CCCTTC"], ["0.6%", "CCTT"],
                           ["0.2%", "CCCTC"], ["5%", "other"]]
    _, source_sections = generate_motif_variability_section(site, row)
    assert get_cell_texts(source_sections[0]["rows"]) == expected_cell_texts

    cell = compute_search_results_cell(site, row, "HPRC256")
    assert cell["text"] == "4 motifs"
    assert get_cell_texts(cell["popupRows"]) == expected_cell_texts


def test_hprc256_search_cell_counts_the_motifs_and_lists_other_last(site):
    """The HPRC256 search results cell of the TATGTATA string reads "6 motifs", and its popup lists the 6 motifs by
    decreasing count and then the "other" row."""
    cell = compute_search_results_cell(site, {
        "HPRC256_MotifFrequencies": HPRC256_TATGTATA_STRING, "HPRC256_NumUniqueMotifs": 6,
        "HPRC256_NumHaplotypesCountedInMotifFrequencies": 140}, "HPRC256")
    assert cell["text"] == "6 motifs"
    assert cell["popupCaption"] == "Source: HPRC256 (140 haplotypes)"
    assert get_cell_texts(cell["popupRows"]) == [
        ["Frequency", "Motif"], ["47%", "TATGTATA"], ["8%", "CATATATA"], ["7%", "TGTGTATAT"], ["0.9%", "ATGTTATAT"],
        ["0.9%", "TATATACAC"], ["0.9%", "TGTGTATA"], ["36%", "other"]]
    assert [row["isGray"] for row in cell["popupRows"]] == [False, False, False, False, True, True, True, False]
    assert cell["popupRows"][-1]["italicTexts"] == ["36%", "other"]


@pytest.mark.parametrize("row", [
    {"HPRC256_MotifFrequencies": HPRC256_TG_STRING, "HPRC256_NumUniqueMotifs": 1},
    {"HPRC256_MotifFrequencies": "A:500,C:3,G:2,other:10", "HPRC256_NumUniqueMotifs": 3},
], ids=["one motif", "only single-base motifs"])
def test_hprc256_search_cell_is_blank_for_one_motif_or_only_single_base_motifs(site, row):
    """The HPRC256 search results cell is blank for one motif and for only single-base motifs."""
    assert compute_search_results_cell(site, row, "HPRC256") == {"text": "", "popupHtml": None}


def test_capped_hprc256_string_counts_the_unlisted_motifs_in_other(site):
    """For a string capped at 100 motifs at a locus with 150, the search results cell reads "150 motifs", its popup
    lists 20 motifs, then "... 80 more motifs" (the other listed motifs), then the "other" row with the 50 unlisted
    motifs, and the locus page lists all 100 motifs and then that "other" row."""
    row = {"LocusId": "1-100-200-AAAAAAAA", "HPRC256_MotifFrequencies": CAPPED_HPRC256_STRING,
           "HPRC256_NumUniqueMotifs": 150, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512}
    other_row_label = "other (includes 50 less common motifs)"

    cell = compute_search_results_cell(site, row, "HPRC256")
    assert cell["text"] == "150 motifs"
    popup_rows = cell["popupRows"]
    assert len(popup_rows) == 1 + 20 + 1 + 1
    assert [row["cellTexts"][1] for row in popup_rows[1:21]] == CAPPED_HPRC256_MOTIFS[:20]
    assert popup_rows[21]["cellTexts"] == ["... 80 more motifs. See locus page ..."]
    assert popup_rows[21]["columnSpans"] == [2]
    assert popup_rows[22]["cellTexts"][1] == other_row_label
    assert popup_rows[22]["italicTexts"][1] == other_row_label

    _, source_sections = generate_motif_variability_section(site, row)
    table_rows = source_sections[0]["rows"]
    assert len(table_rows) == 1 + 100 + 1
    assert [row["cellTexts"][1] for row in table_rows[1:101]] == CAPPED_HPRC256_MOTIFS
    assert table_rows[101]["cellTexts"][1] == other_row_label
    assert table_rows[101]["italicTexts"][1] == other_row_label


def test_search_popup_has_no_more_motifs_row_when_the_string_lists_20_motifs(site):
    """A string that lists 20 motifs at a locus with 30 gets all 20 rows in the search results popup, no "more motifs"
    row, and then the "other" row with the 10 unlisted motifs."""
    motifs = CAPPED_HPRC256_MOTIFS[:20]
    cell = compute_search_results_cell(site, {
        "HPRC256_MotifFrequencies": ",".join(f"{motif}:{100 - i}" for i, motif in enumerate(motifs)) + ",other:50",
        "HPRC256_NumUniqueMotifs": 30}, "HPRC256")
    assert cell["text"] == "30 motifs"
    assert [row["cellTexts"][1] for row in cell["popupRows"][1:]] == motifs + [
        "other (includes 10 less common motifs)"]


@pytest.mark.parametrize("row_changes, footnote_is_expected", [
    ({}, True),
    ({"VariationClusterMotifs": "CCCTT, CCCTT"}, False),
    ({"VariationClusterMotifs": "CCCTT"}, False),
    ({"VariationClusterMotifs": None}, False),
    ({"HPRC256_NarrowestInterval": "4:93448788-93448861"}, False),
    ({"VariationCluster": "chr4:93448700-93448949"}, False),
    ({"VariationCluster": None}, False),
    ({"LocusId": "1-54712-54817-TTTC", "HPRC256_NarrowestInterval": "1:54712-54817",
      "VariationCluster": "chr1:54712-54817", "VariationClusterMotifs": "TTTC,TTTTC"}, False),
], ids=[
    "narrowest interval is a variation cluster with 2 motifs",
    "cluster lists one motif twice",
    "cluster has one motif",
    "cluster has no motifs",
    "narrowest interval is the locus's own interval",
    "narrowest interval differs from the variation cluster",
    "locus is in no variation cluster",
    "locus's own interval equals its variation cluster",
])
def test_hprc256_footnote_only_for_counts_from_a_variation_cluster_with_different_motifs(
        site, row_changes, footnote_is_expected):
    """The HPRC256 table gets its footnote only when HPRC256_NarrowestInterval differs from the locus's own interval,
    equals its VariationCluster without "chr", and VariationClusterMotifs lists 2 or more different motifs."""
    row = {**FOOTNOTE_TEST_LOCUS_ROW, **row_changes}
    assert site["locus_page"].evaluate(
        "(row) => checkIfHprc256MotifCountsComeFromVariationClusterWithDifferentMotifs(row)", row) \
        == footnote_is_expected
    _, source_sections = generate_motif_variability_section(site, row)
    assert source_sections[0]["source"] == "HPRC256"
    assert source_sections[0]["footnote"] == (
        FOOTNOTE_TEXT_FOR_THE_FOOTNOTE_TEST_LOCUS if footnote_is_expected else None)


@pytest.mark.parametrize("motif, expected_shown_motif", [
    ("A", "A"),
    ("A" * 50 + "G" * 50, "A" * 50 + "G" * 50),
    ("A" * 50 + "C" + "G" * 50, "A" * 50 + "..." + "G" * 50 + " (101bp)"),
    ("A" * 50 + "C" * 690 + "G" * 50, "A" * 50 + "..." + "G" * 50 + " (790bp)"),
], ids=["1bp", "100bp", "101bp", "790bp"])
def test_motifs_over_100bp_are_truncated_in_the_middle_and_link_to_the_full_sequence(
        site, motif, expected_shown_motif):
    """A motif of 100bp or less is shown in full with no popup. A longer one shows its first 50 bases, "...", its last
    50 bases and its length, and links to a popup with the full sequence."""
    shown_motif = site["locus_page"].evaluate(
        "(motif) => describeMotifHtml(computeMotifHtmlTruncatedInTheMiddleIfTooLong(motif))", motif)
    assert shown_motif["text"] == expected_shown_motif
    if len(motif) <= 100:
        assert shown_motif["popupHtml"] is None
        return

    full_sequence_popup = site["locus_page"].evaluate("""(popupHtml) => {
        const container = document.createElement('div')
        container.innerHTML = popupHtml
        return {heading: container.firstElementChild.textContent,
                sequence: container.querySelector("div[style*='monospace']").textContent}
    }""", shown_motif["popupHtml"])
    assert full_sequence_popup == {"heading": f"Full sequence ({len(motif)}bp)", "sequence": motif}


def test_long_motifs_and_efficient_motifs_are_truncated_in_the_tables(site):
    """Motif and efficient motif cells over 100bp are truncated in the locus page tables and in the search popups, and
    a 100bp motif is shown in full."""
    long_motif = build_test_motif(790)
    long_efficient_motif = build_test_motif(101)
    motif_of_100bp = build_test_motif(100)
    row = {"LocusId": "1-100-200-CAG", "VamosMotifFrequencies": f"{long_motif}:{long_efficient_motif}:10,CAG:CAG:5",
           "HPRC256_MotifFrequencies": f"{motif_of_100bp}:10,{long_motif}:5", "HPRC256_NumUniqueMotifs": 2}
    truncated_motif = "A" * 50 + "..." + "G" * 50 + " (790bp)"
    truncated_efficient_motif = "A" * 50 + "..." + "G" * 50 + " (101bp)"

    _, source_sections = generate_motif_variability_section(site, row)
    assert get_cell_texts(source_sections[0]["rows"])[1:] == [["67%", motif_of_100bp], ["33%", truncated_motif]]
    assert get_cell_texts(source_sections[1]["rows"])[1] == ["67%", truncated_motif, truncated_efficient_motif]

    vamos_cell = compute_search_results_cell(site, row, "Vamos")
    assert get_cell_texts(vamos_cell["popupRows"])[1] == ["67%", truncated_motif, truncated_efficient_motif]
    hprc256_cell = compute_search_results_cell(site, row, "HPRC256")
    assert get_cell_texts(hprc256_cell["popupRows"])[2] == ["33%", truncated_motif]


def test_help_texts_with_apostrophes_and_quotes_reach_the_popups_intact(site):
    """The help texts are escaped in the data-html attributes, so the popup library reads them back exactly: the real
    help texts, and a text with apostrophes, both kinds of quotes and HTML."""
    hprc256_help_text = site["locus_page"].evaluate("() => MOTIF_FREQUENCY_SOURCES.HPRC256.helpText")

    _, source_sections = generate_motif_variability_section(site, {
        "LocusId": "21-39511106-39511115-TG", "VamosMotifFrequencies": "TG:TG:10",
        "HPRC256_MotifFrequencies": HPRC256_TG_STRING})
    assert [source_section["helpIconPopupHtml"] for source_section in source_sections] == [
        hprc256_help_text, site["locus_page"].evaluate("() => MOTIF_FREQUENCY_SOURCES.Vamos.helpText")]

    cell = compute_search_results_cell(site, {
        "HPRC256_MotifFrequencies": HPRC256_TATGTATA_STRING, "HPRC256_NumUniqueMotifs": 6}, "HPRC256")
    assert cell["popupHtml"].endswith(f"<b>Details:</b> {hprc256_help_text}</div></div>")

    help_text_with_quotes_and_html = """It's a "quoted" <i>text</i> & more's"""
    cell_html = site["index_page"].evaluate("""(helpText) => computeMotifFrequenciesSearchResultsCellHtml(
        {HPRC256_MotifFrequencies: 'TG:5,CA:3', HPRC256_NumUniqueMotifs: 2},
        {...MOTIF_FREQUENCY_SOURCES.HPRC256, helpText})""", help_text_with_quotes_and_html)
    assert "It's" not in cell_html
    assert site["index_page"].evaluate("(html) => describeSearchResultsCellHtml(html)", cell_html)[
        "popupHtml"].endswith(f"<b>Details:</b> {help_text_with_quotes_and_html}</div></div>")


def test_locus_page_help_icon_and_truncated_motif_open_their_popups(site):
    """On the locus page, the HPRC256 help icon opens its help text intact, and a truncated motif opens a popup with
    its full sequence."""
    page = site["open_page"]("locus.html")
    long_motif = build_test_motif(790)
    page.evaluate("""(row) => {
        $('#locus-page-efficient-motifs').html(generateMotifVariabilitySectionHtml(row))
        // The same popup setup as the locus page's displaySearchResults
        $('.question').popup({ on: 'click' })
        initShowPopupsWithNestedHelpIcons()
    }""", {"LocusId": "1-100-200-CAG", "HPRC256_MotifFrequencies": f"CAG:10,{long_motif}:5",
           "HPRC256_NumUniqueMotifs": 2, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512})

    # The help text as the browser shows it: its HTML tags rendered, its apostrophes and quotes as they are
    hprc256_help_text_shown = page.evaluate(
        "() => $('<div>').html(MOTIF_FREQUENCY_SOURCES.HPRC256.helpText).text()")
    page.click("#locus-page-efficient-motifs [data-motif-frequencies-source='HPRC256'] .question")
    help_popup = page.locator(".ui.popup.visible", has_text=hprc256_help_text_shown[:40])
    help_popup.wait_for()
    assert help_popup.inner_text().split() == hprc256_help_text_shown.split()

    page.click("#locus-page-efficient-motifs .show-popup")
    full_sequence_popup = page.locator(".ui.popup.visible", has_text="Full sequence")
    full_sequence_popup.wait_for()
    assert full_sequence_popup.inner_text().split() == ["Full", "sequence", "(790bp)", long_motif]
    page.close()


@pytest.mark.parametrize("window_width, expected_table_rows, expected_num_visible_separators", [
    (1728, [["HPRC256", "Asm305", "Vamos"]], 2),
    (1400, [["HPRC256", "Asm305"], ["Vamos"]], 1),
])
def test_locus_page_shows_the_tables_side_by_side_with_dashed_lines_between_them(
        site, window_width, expected_table_rows, expected_num_visible_separators):
    """On the locus page the HPRC256, Asm305 and Vamos tables of the CCCTT locus (with its HPRC256 variation cluster
    footnote) are side by side, left to right in that order, each with its caption on one line and none of its columns
    hidden. In a 1728px window all 3 fit on one line, spread across the section from its left edge to its right edge;
    in a 1400px window the Vamos table moves to the next line. Each line of tables starts at the left edge. A dashed
    line is in the middle between each two tables of a line, and the dashed line that wrapping leaves at the end of the
    first line of tables is cut off."""
    page = site["open_page"]("locus.html", viewport_size={"width": window_width, "height": 900})
    page.evaluate("(row) => $('#locus-page-efficient-motifs').html(generateMotifVariabilitySectionHtml(row))", {
        **FOOTNOTE_TEST_LOCUS_ROW, **ASM305_COLUMNS_OF_THE_CCCTT_LOCUS,
        "VamosMotifFrequencies": "CCCTT:CCCTT:94,CCCTTC:CCCTT:6,CCCTC:CCCTT:0.2"})
    layout = page.evaluate("""() => {
        const sections = [...document.querySelectorAll('#locus-page-efficient-motifs [data-motif-frequencies-source]')]
        // The box that cuts off what reaches past the section
        const visibleBox = sections[0].parentElement.parentElement.getBoundingClientRect()
        return {
            visibleBox: {left: visibleBox.left, right: visibleBox.right},
            // The caption spans the content of its table's column
            tables: sections.map(section => {
                const caption = section.firstElementChild
                const captionTextRange = document.createRange()
                captionTextRange.selectNodeContents(caption.firstChild)
                const scrollingBox = section.querySelector('table').parentElement
                return {
                    source: section.dataset.motifFrequenciesSource,
                    top: Math.round(caption.getBoundingClientRect().top),
                    left: caption.getBoundingClientRect().left,
                    right: caption.getBoundingClientRect().right,
                    numCaptionLines: new Set([...captionTextRange.getClientRects()].map(rect => Math.round(rect.top))).size,
                    hiddenTableWidth: scrollingBox.scrollWidth - scrollingBox.clientWidth,
                }
            }),
            separatorLefts: [...document.querySelectorAll('#locus-page-efficient-motifs .motif-tables-separator')]
                .map(separator => separator.getBoundingClientRect().left),
        }
    }""")
    visible_box = layout["visibleBox"]
    table_rows = {}
    for table in layout["tables"]:
        table_rows.setdefault(table["top"], []).append(table)
    assert [[table["source"] for table in table_row] for _, table_row in sorted(table_rows.items())] == expected_table_rows
    visible_separator_lefts = [left for left in layout["separatorLefts"]
                               if visible_box["left"] <= left < visible_box["right"]]
    assert len(visible_separator_lefts) == expected_num_visible_separators
    if len(table_rows) == 1:
        assert abs(layout["tables"][-1]["right"] - visible_box["right"]) < 1
    for table_row in table_rows.values():
        assert abs(table_row[0]["left"] - visible_box["left"]) < 1
        for left_table, right_table in zip(table_row, table_row[1:]):
            middle = (left_table["right"] + right_table["left"]) / 2
            assert any(abs(separator_left - middle) < 1.5 for separator_left in visible_separator_lefts)
    for table in layout["tables"]:
        assert table["numCaptionLines"] == 1
        assert table["hiddenTableWidth"] == 0


@pytest.mark.parametrize("window_width", [1000, 1400])
def test_locus_page_tables_wider_than_the_page_column_scroll_sideways(site, window_width):
    """Locus page tables wider than their page column (here a Vamos table with 38 motifs, one of them 104bp with a
    different 104bp efficient motif, like the one at chr1:611792-612198, and an HPRC256 table with a 790bp motif) stay
    inside the page: each starts at the left edge of its scrolling box, can be scrolled to its right end, and its
    truncated motifs still open their full sequence popups."""
    page = site["open_page"]("locus.html", viewport_size={"width": window_width, "height": 900})
    long_vamos_motif = build_test_motif(104)
    long_vamos_efficient_motif = "T" * 50 + "C" * 4 + "A" * 50
    short_vamos_motifs = ["".join(bases) for bases in itertools.product("ACGT", repeat=3)][:37]
    long_hprc256_motif = build_test_motif(790)
    page.evaluate("""(row) => {
        $('#locus-page-efficient-motifs').html(generateMotifVariabilitySectionHtml(row))
        // The same popup setup as the locus page's displaySearchResults
        $('.question').popup({ on: 'click' })
        initShowPopupsWithNestedHelpIcons()
    }""", {
        "LocusId": "1-611792-612198-TTTCATTTCATTTCA",
        "VamosMotifFrequencies": ",".join([f"{long_vamos_motif}:{long_vamos_efficient_motif}:200"] + [
            f"{motif}:{motif}:{100 - i}" for i, motif in enumerate(short_vamos_motifs)]),
        "HPRC256_MotifFrequencies": f"TG:100,{long_hprc256_motif}:5,other:2", "HPRC256_NumUniqueMotifs": 2,
        "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512})

    section_box = page.locator("#locus-page-efficient-motifs").bounding_box()
    assert 0 <= section_box["x"] and section_box["x"] + section_box["width"] <= window_width

    for source_name, full_sequences_of_truncated_motifs in [
            ("Vamos", [long_vamos_motif, long_vamos_efficient_motif]), ("HPRC256", [long_hprc256_motif])]:
        source_section = page.locator(f"#locus-page-efficient-motifs [data-motif-frequencies-source='{source_name}']")
        table = source_section.locator("table")
        scrolling_box = table.locator("xpath=..")
        scrolling_box_box = scrolling_box.bounding_box()
        assert 0 <= scrolling_box_box["x"] and scrolling_box_box["x"] + scrolling_box_box["width"] <= window_width
        assert scrolling_box.evaluate("element => element.scrollWidth > element.clientWidth")

        assert find_left_and_right_edges_shown_in_scrolling_box(table, scrolling_box) == (True, False)
        scrolling_box.evaluate("element => { element.scrollLeft = element.scrollWidth }")
        assert find_left_and_right_edges_shown_in_scrolling_box(table, scrolling_box) == (False, True)
        scrolling_box.evaluate("element => { element.scrollLeft = 0 }")

        truncated_motif_links = source_section.locator(".show-popup")
        assert truncated_motif_links.count() == len(full_sequences_of_truncated_motifs)
        for link_index, full_sequence in enumerate(full_sequences_of_truncated_motifs):
            truncated_motif_links.nth(link_index).click()
            full_sequence_popup = page.locator(".ui.popup.visible", has_text=full_sequence)
            full_sequence_popup.wait_for()
            assert full_sequence_popup.inner_text().split() == [
                "Full", "sequence", f"({len(full_sequence)}bp)", full_sequence]
            page.mouse.click(5, 5)
            full_sequence_popup.wait_for(state="detached")
    page.close()


def test_truncated_motif_in_a_search_results_popup_opens_a_popup_inside_it(site):
    """In the search results, a truncated motif in the motif popup opens its full sequence in a popup placed inside the
    motif popup, under the motif. Both stay open while the mouse is on the full sequence popup and when it's clicked;
    moving the mouse back onto the motif popup closes only the full sequence popup, and a click outside closes the
    motif popup."""
    page = site["open_page"]("index.html")
    long_motif = build_test_motif(790)
    add_search_results_motif_cell_to_page(page, {
        "HPRC256_MotifFrequencies": f"TG:100,{long_motif}:5,CA:3,other:2", "HPRC256_NumUniqueMotifs": 3,
        "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512}, "HPRC256", cell_top=100, cell_left=100)
    visible_popups = page.locator(".ui.popup.visible")

    page.click("#motif-test-cell .show-popup")
    motif_popup = visible_popups.first
    motif_popup.wait_for()
    truncated_motif_link = motif_popup.locator(".show-popup")
    full_sequence_popup = open_full_sequence_popup_inside_motif_popup(
        page, motif_popup, truncated_motif_link, long_motif)
    link_box = truncated_motif_link.bounding_box()
    full_sequence_popup_box = full_sequence_popup.bounding_box()
    assert link_box["y"] + link_box["height"] <= full_sequence_popup_box["y"] <= link_box["y"] + link_box["height"] + 30
    assert abs(full_sequence_popup_box["x"] - link_box["x"]) <= 30

    # The full sequence popup is in the motif popup's scrolling area, which scrolls to show it
    check_that_using_the_full_sequence_popup_keeps_both_popups_open(page, full_sequence_popup, full_sequence_popup)

    motif_popup_box = motif_popup.bounding_box()
    page.mouse.move(motif_popup_box["x"] + 10, motif_popup_box["y"] + 10)
    full_sequence_popup.wait_for(state="detached")
    assert visible_popups.count() == 1

    page.mouse.click(1300, 950)
    motif_popup.wait_for(state="detached")
    page.close()


def test_search_results_popup_with_100_motifs_scrolls_in_a_short_window(site):
    """In a 400px-high window, the popup of a 100-motif HPRC256 cell is shown inside the window (Semantic UI shows no
    popup that doesn't fit), its last row ("other ...") can be scrolled into view, and a truncated motif in it still
    opens its full sequence popup, which can be scrolled into view and used."""
    window_height = 400
    page = site["open_page"]("index.html", viewport_size={"width": 1400, "height": window_height})
    long_motif = build_test_motif(790)
    motifs = [CAPPED_HPRC256_MOTIFS[0], long_motif] + CAPPED_HPRC256_MOTIFS[2:]
    add_search_results_motif_cell_to_page(page, {
        "HPRC256_MotifFrequencies": ",".join(f"{motif}:{1000 - i}" for i, motif in enumerate(motifs)) + ",other:500",
        "HPRC256_NumUniqueMotifs": 150, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512},
        "HPRC256", cell_top=190, cell_left=100)
    visible_popups = page.locator(".ui.popup.visible")

    page.click("#motif-test-cell .show-popup")
    motif_popup = visible_popups.first
    motif_popup.wait_for()
    motif_popup_box = motif_popup.bounding_box()
    assert 0 <= motif_popup_box["y"] and motif_popup_box["y"] + motif_popup_box["height"] <= window_height

    def is_shown_inside_the_motif_popup(locator):
        locator_box = locator.bounding_box()
        return motif_popup_box["y"] <= locator_box["y"] \
            and locator_box["y"] + locator_box["height"] <= motif_popup_box["y"] + motif_popup_box["height"]

    last_row = motif_popup.locator("table tr").last
    assert last_row.inner_text().split("\t")[-1].strip() == "other (includes 50 less common motifs)"
    assert not is_shown_inside_the_motif_popup(last_row)
    last_row.scroll_into_view_if_needed()
    assert is_shown_inside_the_motif_popup(last_row)

    full_sequence_popup = open_full_sequence_popup_inside_motif_popup(
        page, motif_popup, motif_popup.locator(".show-popup"), long_motif)
    check_that_using_the_full_sequence_popup_keeps_both_popups_open(
        page, full_sequence_popup, full_sequence_popup.locator("b", has_text="Full sequence"))
    page.close()


@pytest.mark.parametrize("window_width", [800, 1400])
@pytest.mark.parametrize("source_name, row", [
    ("Vamos", {"VamosMotifFrequencies": f"{build_test_motif(790)}:{build_test_motif(101)}:10,CAG:CAG:5"}),
    ("HPRC256", {"HPRC256_MotifFrequencies": f"TG:100,{build_test_motif(790)}:5,CA:3,other:2",
                 "HPRC256_NumUniqueMotifs": 3, "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512}),
], ids=["Vamos 790bp motif and 101bp efficient motif", "HPRC256 790bp motif"])
@pytest.mark.parametrize("link_left", [100, "right edge"])
def test_search_results_popup_with_a_truncated_motif_fits_in_the_window_and_scrolls_sideways(
        site, window_width, source_name, row, link_left):
    """A search results popup whose table is wider than the window (a truncated motif is over 100 characters wide) is
    shown inside the window, wherever its link is. Its table can be scrolled sideways from the Frequency column to the
    right end of the truncated motif, and the truncated motif opens its full sequence popup inside the motif popup."""
    window_height = 900
    page = site["open_page"]("index.html", viewport_size={"width": window_width, "height": window_height})
    add_search_results_motif_cell_to_page(page, row, source_name, cell_top=450,
                                          cell_left=link_left if link_left != "right edge" else window_width - 150)
    visible_popups = page.locator(".ui.popup.visible")

    page.click("#motif-test-cell .show-popup")
    motif_popup = visible_popups.first
    motif_popup.wait_for()
    motif_popup_box = motif_popup.bounding_box()
    assert 0 <= motif_popup_box["x"] and motif_popup_box["x"] + motif_popup_box["width"] <= window_width
    assert 0 <= motif_popup_box["y"] and motif_popup_box["y"] + motif_popup_box["height"] <= window_height

    # The left end of the table and of the truncated motif are shown first, and its right end once scrolled sideways
    scrolling_area = motif_popup.locator("div").first
    truncated_motif_link = motif_popup.locator(".show-popup").first

    assert find_left_and_right_edges_shown_in_scrolling_box(
        motif_popup.locator("td", has_text="Frequency"), scrolling_area) == (True, True)
    assert find_left_and_right_edges_shown_in_scrolling_box(truncated_motif_link, scrolling_area) == (True, False)
    scrolling_area.evaluate("element => { element.scrollLeft = element.scrollWidth }")
    assert find_left_and_right_edges_shown_in_scrolling_box(motif_popup.locator("table"), scrolling_area) == (False, True)
    if source_name == "HPRC256":
        assert find_left_and_right_edges_shown_in_scrolling_box(truncated_motif_link, scrolling_area) == (False, True)
    scrolling_area.evaluate("element => { element.scrollLeft = 0 }")

    full_sequence_popup = open_full_sequence_popup_inside_motif_popup(
        page, motif_popup, truncated_motif_link, build_test_motif(790))
    check_that_using_the_full_sequence_popup_keeps_both_popups_open(page, full_sequence_popup, full_sequence_popup)
    page.close()


@pytest.mark.parametrize("window_width, expected_scrolling_area_width", [(1400, 500), (800, 360)])
def test_search_results_popup_is_500px_wide_unless_the_window_is_narrower_than_1080px(
        site, window_width, expected_scrolling_area_width):
    """The search results motif popup of a locus with a narrow table is 500px wide inside (about twice Semantic UI's
    usual popup width), or half the window minus 40px in a window narrower than 1080px, and fits in the window."""
    page = site["open_page"]("index.html", viewport_size={"width": window_width, "height": 900})
    add_search_results_motif_cell_to_page(page, {
        "HPRC256_MotifFrequencies": "CCCTT:9218,CCCTTC:2256,CCTT:76,CCCTC:22,other:581", "HPRC256_NumUniqueMotifs": 4,
        "HPRC256_NumHaplotypesCountedInMotifFrequencies": 512}, "HPRC256", cell_top=600, cell_left=150)
    page.click("#motif-test-cell .show-popup")
    motif_popup = page.locator(".ui.popup.visible")
    motif_popup.wait_for()
    assert abs(motif_popup.locator("div").first.bounding_box()["width"] - expected_scrolling_area_width) <= 1
    motif_popup_box = motif_popup.bounding_box()
    assert 0 <= motif_popup_box["x"] and motif_popup_box["x"] + motif_popup_box["width"] <= window_width
    page.close()


def test_help_icons_in_a_standard_deviation_popup_open_on_hover(site):
    """The help icons (.nested-help-icon) inside a search results standard deviation popup, which
    initShowPopupsWithNestedHelpIcons also sets up, open their help text when hovered."""
    page = site["open_page"]("index.html")
    page.evaluate("""() => {
        const row = {HPRC256_Stdev: 0.5, HPRC256_StdevRankByMotif: 3, HPRC256_StdevRankTotalNumberByMotif: 100,
                     HPRC256_StdevRankPercentile: 0.97}
        $('body').append(`<div id='stdev-test-cell' style='position: fixed; top: 450px; left: 300px; z-index: 5000'>${
            TABLE_COLUMNS.HPRC256_Stdev.getValue(row)}</div>`)
        initShowPopupsWithNestedHelpIcons()
    }""")
    page.click("#stdev-test-cell .show-popup")
    stdev_popup = page.locator(".ui.popup.visible", has_text="Standard Deviation:")
    stdev_popup.wait_for()
    page.wait_for_function("$('.ui.popup.visible .nested-help-icon').data('module-popup') !== undefined")
    stdev_popup.locator(".nested-help-icon").first.hover()
    page.locator(".ui.popup.visible", has_text="The standard deviation of allele lengths (in repeat units)").wait_for()
    assert stdev_popup.is_visible()
    page.close()


def test_search_columns_are_defined_and_listed_after_each_other(site):
    """The Vamos column is now "Motifs (Vamos)" under its old key, and the "Motifs (HPRC256)" column follows it in the
    column list and in the column chooser."""
    columns = site["index_page"].evaluate("""() => ({
        vamos: {displayName: TABLE_COLUMNS.VamosMotifFrequencies.displayName,
                sortColumns: TABLE_COLUMNS.VamosMotifFrequencies.getSortColumns(),
                requiredColumns: TABLE_COLUMNS.VamosMotifFrequencies.getRequiredColumns()},
        hprc256: {displayName: TABLE_COLUMNS.HPRC256_MotifFrequencies.displayName,
                  defaultSortDirection: TABLE_COLUMNS.HPRC256_MotifFrequencies.defaultSortDirection,
                  helpTextIsTheSourceHelpText:
                      TABLE_COLUMNS.HPRC256_MotifFrequencies.helpText === MOTIF_FREQUENCY_SOURCES.HPRC256.helpText,
                  sortColumns: TABLE_COLUMNS.HPRC256_MotifFrequencies.getSortColumns(),
                  requiredColumns: TABLE_COLUMNS.HPRC256_MotifFrequencies.getRequiredColumns()},
        columnLists: [
            RESULTS_TABLE_COLUMN_NAMES,
            RESULTS_TABLE_COLUMN_SELECTION_CHECKBOXES_BY_DIALOG_COLUMN.find(
                columnNames => columnNames.includes('VamosMotifFrequencies')),
        ],
    })""")
    assert columns["vamos"] == {
        "displayName": "Motifs (Vamos)", "sortColumns": ["VamosNumUniqueMotifs", "VamosMotifFrequencies"],
        "requiredColumns": ["VamosNumUniqueMotifs", "VamosMotifFrequencies"]}
    assert columns["hprc256"] == {
        "displayName": "Motifs (HPRC256)", "defaultSortDirection": "DESC", "helpTextIsTheSourceHelpText": True,
        "sortColumns": ["HPRC256_NumUniqueMotifs", "HPRC256_MotifFrequencies"],
        "requiredColumns": ["HPRC256_NumUniqueMotifs", "HPRC256_MotifFrequencies",
                            "HPRC256_NumHaplotypesCountedInMotifFrequencies"]}
    for column_names in columns["columnLists"]:
        vamos_column_index = column_names.index("VamosMotifFrequencies")
        assert column_names[vamos_column_index + 1] == "HPRC256_MotifFrequencies"


def test_asm305_search_column_follows_the_hprc256_column_in_the_column_lists_and_is_the_one_shown_by_default(site):
    """The "Motifs (Asm305)" column is defined like "Motifs (HPRC256)" and follows it in the column list and in the
    column chooser. Of the two, it is the one shown by default, right after "Motifs (Vamos)"."""
    columns = site["index_page"].evaluate("""() => ({
        asm305: {displayName: TABLE_COLUMNS.Asm305_MotifFrequencies.displayName,
                 defaultSortDirection: TABLE_COLUMNS.Asm305_MotifFrequencies.defaultSortDirection,
                 helpTextIsTheSourceHelpText:
                     TABLE_COLUMNS.Asm305_MotifFrequencies.helpText === MOTIF_FREQUENCY_SOURCES.Asm305.helpText,
                 sortColumns: TABLE_COLUMNS.Asm305_MotifFrequencies.getSortColumns(),
                 requiredColumns: TABLE_COLUMNS.Asm305_MotifFrequencies.getRequiredColumns()},
        columnList: RESULTS_TABLE_COLUMN_NAMES,
        columnChooserColumn: RESULTS_TABLE_COLUMN_SELECTION_CHECKBOXES_BY_DIALOG_COLUMN.find(
            columnNames => columnNames.includes('Asm305_MotifFrequencies')),
        columnsShownByDefault: DEFAULT_GLOBAL_PAGE_STATE['showColumns'].split(SHOW_COLUMNS_VALUE_DELIMITER),
    })""")
    assert columns["asm305"] == {
        "displayName": "Motifs (Asm305)", "defaultSortDirection": "DESC", "helpTextIsTheSourceHelpText": True,
        "sortColumns": ["Asm305_NumUniqueMotifs", "Asm305_MotifFrequencies"],
        "requiredColumns": ["Asm305_NumUniqueMotifs", "Asm305_MotifFrequencies",
                            "Asm305_NumHaplotypesCountedInMotifFrequencies"]}
    for column_names in [columns["columnList"], columns["columnChooserColumn"]]:
        hprc256_column_index = column_names.index("HPRC256_MotifFrequencies")
        assert column_names[hprc256_column_index + 1] == "Asm305_MotifFrequencies"
    assert "HPRC256_MotifFrequencies" not in columns["columnsShownByDefault"]
    vamos_column_index = columns["columnsShownByDefault"].index("VamosMotifFrequencies")
    assert columns["columnsShownByDefault"][vamos_column_index + 1] == "Asm305_MotifFrequencies"


def open_search_page_and_read_its_motif_columns(site, show_columns, num_cells_to_read, column_of_the_search_query):
    """Opens the search page from a link with the given showColumns, with one result, a locus with Vamos, HPRC256 and
    Asm305 motif counts, and returns what the page shows and what it asks the catalog for.

    Args:
        site: the site fixture.
        show_columns: the link's showColumns value.
        num_cells_to_read: how many of the result row's cells to read, after its first cell.
        column_of_the_search_query: a column that the search query selects, by which it's found among the page's
            queries.

    Returns:
        dict: "headers" (the sortable column headers), "cellTexts" (the texts of the cells read), "pageStateShowColumns"
            (the page state's showColumns) and "selectedColumns" (the columns that the search query selects).
    """
    site["query_db_response_body"] = build_query_db_response_body([{
        "LocusId": "21-14671542-14671569-TATGTATA", "ReferenceRegion": "chr21:14671542-14671569", "DiseaseInfo": None,
        "chrom_index": 21, "start_0based": 14671542, "end_1based": 14671569,
        "VamosNumUniqueMotifs": 5, "VamosMotifFrequencies": VAMOS_STRING_WITH_5_MOTIFS,
        "HPRC256_NumUniqueMotifs": 6, "HPRC256_MotifFrequencies": HPRC256_TATGTATA_STRING,
        "HPRC256_NumHaplotypesCountedInMotifFrequencies": 140, **ASM305_COLUMNS_OF_THE_AGAATCT_LOCUS,
    }])
    num_query_db_requests_before = len(site["query_db_sql"])
    page = site["open_page"](f"index.html#showRs=1&showColumns={urllib.parse.quote(show_columns)}")
    try:
        page.locator("#results-table tbody tr").first.wait_for()
        search_page = {
            "headers": [text.strip() for text in page.locator(
                "#results-table thead th.results-table-sortable-header").all_inner_texts()],
            "cellTexts": [text.strip() for text in page.locator("#results-table tbody tr").first.locator(
                "td").all_inner_texts()[1:1 + num_cells_to_read]],
            "pageStateShowColumns": page.evaluate("() => GLOBAL_PAGE_STATE['showColumns']"),
        }
    finally:
        page.close()
        site["query_db_response_body"] = build_query_db_response_body([])

    search_sql = [sql for sql in site["query_db_sql"][num_query_db_requests_before:]
                  if column_of_the_search_query in sql]
    assert search_sql, "The search page sent no query for the motif columns"
    search_page["selectedColumns"] = re.match(r"SELECT (.*?) FROM ", search_sql[0]).group(1).split(", ")
    return search_page


@pytest.mark.parametrize("show_columns, expected_headers, expected_cell_texts", [
    ("ReferenceRegion,HPRC256_MotifFrequencies", ["Interval (hg38)", "Motifs (HPRC256)"],
     ["21:14671542-14671569", "6 motifs"]),
    ("ReferenceRegion,HPRC256_MotifFrequencies,Asm305_MotifFrequencies",
     ["Interval (hg38)", "Motifs (HPRC256)", "Motifs (Asm305)"], ["21:14671542-14671569", "6 motifs", "2 motifs"]),
], ids=["link without the Asm305 column", "link naming the Asm305 column"])
def test_search_page_shows_the_asm305_column_and_asks_for_its_columns_only_when_chosen(
        site, show_columns, expected_headers, expected_cell_texts):
    """The search page shows the "Motifs (Asm305)" column, and asks the catalog for its three columns, only when the
    chosen columns include it."""
    search_page = open_search_page_and_read_its_motif_columns(
        site, show_columns, len(expected_cell_texts), "HPRC256_MotifFrequencies")
    assert search_page["headers"] == expected_headers
    assert search_page["cellTexts"] == expected_cell_texts
    assert search_page["pageStateShowColumns"] == show_columns
    asm305_columns = ["Asm305_NumUniqueMotifs", "Asm305_MotifFrequencies", "Asm305_NumHaplotypesCountedInMotifFrequencies"]
    assert [column in search_page["selectedColumns"] for column in asm305_columns] == [
        "Asm305_MotifFrequencies" in show_columns] * len(asm305_columns)


@pytest.mark.parametrize("show_columns, expected_headers, expected_cell_texts", [
    ("ReferenceRegion,VamosMotifFrequencies", ["Interval (hg38)", "Motifs (Vamos)"],
     ["21:14671542-14671569", "5 motifs"]),
    ("ReferenceRegion,VamosMotifFrequencies,HPRC256_MotifFrequencies",
     ["Interval (hg38)", "Motifs (Vamos)", "Motifs (HPRC256)"], ["21:14671542-14671569", "5 motifs", "6 motifs"]),
], ids=["link naming only the Vamos motif column", "link with both motif columns"])
def test_search_page_link_naming_the_vamos_column_still_shows_it(site, show_columns, expected_headers,
                                                                   expected_cell_texts):
    """A search page link that names VamosMotifFrequencies shows the "Motifs (Vamos)" column, and the HPRC256 column
    asks the catalog for its three columns."""
    search_page = open_search_page_and_read_its_motif_columns(
        site, show_columns, len(expected_cell_texts), "VamosMotifFrequencies")
    assert search_page["headers"] == expected_headers
    assert search_page["cellTexts"] == expected_cell_texts
    assert search_page["pageStateShowColumns"] == show_columns
    hprc256_columns = ["HPRC256_NumUniqueMotifs", "HPRC256_MotifFrequencies",
                       "HPRC256_NumHaplotypesCountedInMotifFrequencies"]
    if "HPRC256_MotifFrequencies" in show_columns:
        assert all(column in search_page["selectedColumns"] for column in hprc256_columns)
    else:
        assert not any(column in search_page["selectedColumns"] for column in hprc256_columns)
