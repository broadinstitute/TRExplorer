"""Page tests of the locus page's "Links" row: the last row of the right-hand table at the top of the page, which links to
other websites' pages about the locus (LINKS_TO_OTHER_WEBSITES_FOR_LOCUS_PAGE in locus_page_template.html). Its first
link is to the gnomAD long-read (gnomAD-LR) browser, from the GnomADLocusId column.

The function tests load the generated locus.html without a locus and call generateLinksToOtherWebsitesHtml with
hand-built rows. The page tests open the locus page of a recorded locus (see test_locus_page_asm305_allele_sequences.py)
with GnomADLocusId set in the replayed catalog row. No request reaches the live site, so the tests use none of the
site's BigQuery quota.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_links_to_other_websites.py -q
"""

import json

import pytest

from browser_context_that_answers_requests_locally import open_browser_context_that_answers_requests_locally
from record_hprc256_locus_page_fixtures import EXAMPLE_LOCUS_ID
# open_locus_page is a pytest fixture, which pytest finds here because it's imported
from test_locus_page_asm305_allele_sequences import open_locus_page  # noqa: F401
from test_locus_page_hprc256_sample_selection import (
    assert_no_unexpected_requests_and_no_errors, fail_with_unanswered_requests_when_waiting_times_out)

STANDALONE_GNOMAD_LOCUS_ID = "6-16391161-16391184-A"
# A locus that gnomAD-LR genotyped together with its neighbors, whose page id joins their ids with +
COMPOUND_GNOMAD_LOCUS_ID = ("10-35986018-35986028-GT+10-35986045-35986055-GT+10-35986086-35986103-GT+"
                            "10-35986104-35986113-GT+10-35986138-35986147-GTG+10-35986201-35986213-TATT")
GNOMAD_LR_URL_TEMPLATE = (
    "https://long-read-beta.gnomad.broadinstitute.org/tandem-repeat/{}?dataset=gnomad_r4_lr&lr_cohort=aou")
GNOMAD_LR_TOOLTIP = "This locus in the gnomAD long-read browser (All of Us cohort)"

# Describes the links in the HTML that generateLinksToOtherWebsitesHtml returns
DESCRIBE_LINKS_JS = """(html) => {
    const container = document.createElement('div')
    container.innerHTML = html
    return {
        text: container.textContent,
        links: [...container.querySelectorAll('a')].map(a => ({
            text: a.textContent, href: a.getAttribute('href'), target: a.getAttribute('target'),
            tooltip: a.getAttribute('title')})),
    }
}"""

# What the right-hand table at the top of the locus page shows: each row's label, and the links of its last row
READ_RIGHT_HAND_TABLE_JS = """() => {
    const rows = [...document.querySelectorAll('#locus-page-row1-box2 table.locus-info-table tr')]
    if (rows.length === 0) return null
    return {
        labels: rows.map(row => row.cells[0].textContent),
        lastRowLinks: [...rows[rows.length - 1].querySelectorAll('a')].map(a => ({
            text: a.textContent, href: a.getAttribute('href')})),
    }
}"""


@pytest.fixture(scope="module")
def locus_page_without_a_locus(browser, base_url):
    """Yields the generated locus.html opened without a locus, with every request to the BigQuery proxy and the lookup
    service answered locally with no data."""
    empty_query_db_response = {"current_page": 1, "current_page_start_index": 0, "next_page_start_index": None,
                               "page_size": 100, "rows": [], "total_pages": 1, "total_results": 0}
    context, requests = open_browser_context_that_answers_requests_locally(
        browser,
        lambda route: route.fulfill(status=200, content_type="application/json",
                                    body=json.dumps(empty_query_db_response)),
        lambda route: route.fulfill(status=200, content_type="application/json",
                                    body=json.dumps({"sampleIdsInCodeOrder": [], "intervals": [], "errors": []})))
    page = context.new_page()
    page.goto(f"{base_url}/locus.html", wait_until="load")
    page.wait_for_function("typeof generateLinksToOtherWebsitesHtml === 'function'")
    yield page
    context.close()
    assert not requests["escaped"], f"Requests reached the network: {requests['escaped']}"


def describe_links_to_other_websites(page, row):
    """Returns the text and links of the Links row's value for a row."""
    return page.evaluate(DESCRIBE_LINKS_JS, page.evaluate("(row) => generateLinksToOtherWebsitesHtml(row)", row))


def test_a_locus_with_a_gnomad_locus_id_links_to_its_gnomad_lr_page(locus_page_without_a_locus):
    assert describe_links_to_other_websites(locus_page_without_a_locus, {"GnomADLocusId": STANDALONE_GNOMAD_LOCUS_ID}) == {
        "text": "gnomAD-LR",
        "links": [{"text": "gnomAD-LR", "href": GNOMAD_LR_URL_TEMPLATE.format(STANDALONE_GNOMAD_LOCUS_ID),
                   "target": "_blank", "tooltip": GNOMAD_LR_TOOLTIP}],
    }


def test_the_link_to_a_compound_gnomad_lr_locus_keeps_the_plus_signs(locus_page_without_a_locus):
    """The gnomAD-LR browser reads a compound locus's id only with its + signs left as they are (not as %2B)."""
    links = describe_links_to_other_websites(
        locus_page_without_a_locus, {"GnomADLocusId": COMPOUND_GNOMAD_LOCUS_ID})["links"]
    assert [link["href"] for link in links] == [GNOMAD_LR_URL_TEMPLATE.format(COMPOUND_GNOMAD_LOCUS_ID)]


@pytest.mark.parametrize("row", [{"GnomADLocusId": None}, {"GnomADLocusId": ""}, {}],
                         ids=["NULL", "empty", "no column"])
def test_a_locus_without_a_gnomad_locus_id_has_no_links(locus_page_without_a_locus, row):
    assert locus_page_without_a_locus.evaluate("(row) => generateLinksToOtherWebsitesHtml(row)", row) == ""


def test_the_locus_page_asks_for_the_columns_of_every_link(locus_page_without_a_locus):
    assert locus_page_without_a_locus.evaluate("""() => LINKS_TO_OTHER_WEBSITES_FOR_LOCUS_PAGE
        .flatMap(link => link.requiredColumns)
        .filter(column => !REQUIRED_DATA_COLUMNS_FOR_LOCUS_PAGE.includes(column))""") == []


def open_locus_page_and_read_its_right_hand_table(open_locus_page, gnomad_locus_id):
    """Opens the example locus's page with GnomADLocusId set to gnomad_locus_id in its catalog row, and returns what
    its right-hand table shows (see READ_RIGHT_HAND_TABLE_JS)."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}",
                                   change_catalog_row=lambda row: row.update(GnomADLocusId=gnomad_locus_id))
    fail_with_unanswered_requests_when_waiting_times_out(
        events, lambda: page.wait_for_function(f"({READ_RIGHT_HAND_TABLE_JS})() !== null", timeout=30000))
    right_hand_table = page.evaluate(READ_RIGHT_HAND_TABLE_JS)
    assert_no_unexpected_requests_and_no_errors(events)
    return right_hand_table


def test_the_links_row_is_the_last_row_of_the_right_hand_table(open_locus_page):
    right_hand_table = open_locus_page_and_read_its_right_hand_table(open_locus_page, STANDALONE_GNOMAD_LOCUS_ID)
    assert right_hand_table["labels"][-2:] == ["Vollger 2022 SegDups:", "Links:"]
    assert right_hand_table["lastRowLinks"] == [
        {"text": "gnomAD-LR", "href": GNOMAD_LR_URL_TEMPLATE.format(STANDALONE_GNOMAD_LOCUS_ID)}]


def test_a_locus_without_a_gnomad_locus_id_has_no_links_row(open_locus_page):
    right_hand_table = open_locus_page_and_read_its_right_hand_table(open_locus_page, None)
    assert "Links:" not in right_hand_table["labels"]
    assert right_hand_table["labels"][-1] == "Vollger 2022 SegDups:"
