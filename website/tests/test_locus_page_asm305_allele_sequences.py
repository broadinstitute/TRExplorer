"""Page tests of the locus page's Allele Sequences source: HPRC256 (the default) or Asm305, the allele sequences of the
haplotype-resolved assemblies of 305 genomes, chosen with the section's Source radio buttons and kept in the URL as
alleleSource=asm305.

The tests open the generated locus.html in a browser context from browser_context_that_answers_requests_locally.py, so
that no request reaches the live site: only the page's own files (served locally) and its CDN libraries are fetched,
which needs network access. Every query_db request to the BigQuery proxy is answered from the recordings in
fixtures/hprc256/main_catalog_responses/ (matched on their SQL as in test_locus_page_hprc256_sample_selection.py),
every lookup service request without a source parameter from the HPRC256 per-locus fixtures in fixtures/hprc256/, and
every lookup service request with source=asm305 from the Asm305 fixtures in fixtures/asm305/ (written from the local
Asm305 files by write_asm305_lookup_service_fixtures.py). Any other request to those two services is aborted and fails
the test.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_asm305_allele_sequences.py -q
"""

import json
import urllib.parse

import pytest

from browser_context_that_answers_requests_locally import open_browser_context_that_answers_requests_locally
from record_hprc256_locus_page_fixtures import EXAMPLE_LOCUS_ID
from test_locus_page_hprc256_sample_selection import (
    ASM305_FIXTURES_BY_LOCUS_ID, EXAMPLE_LOCUS_SAMPLE_WITH_THE_85_REPEAT_ALLELE, LOCUS_FIXTURES_BY_LOCUS_ID,
    MAX_COUNT_OF_A_SELECTABLE_BIN, PAGE_TEST_HELPERS_JS, answer_query_db_request_from_recordings,
    assert_no_unexpected_requests_and_no_errors, click_allele_sequences_row, click_data_point,
    fail_with_unanswered_requests_when_waiting_times_out, find_expected_highlighted_allele_sequence_row_ids,
    find_service_interval_data, find_service_intervals, read_allele_sequences_table, read_highlighted_data_points,
    read_selection, select_interval_above_the_charts, wait_for_locus_page_sample_selection)

# The values of the Source radio buttons, which are those of the page state's allele_sequences_source
HPRC256_SOURCE = ""
ASM305_SOURCE = "asm305"

# A locus page with a recorded catalog response whose locus has Asm305 allele sequences, other than the example locus
OTHER_RECORDED_LOCUS_ID = "X-7702585-7702594-CT"

# The number of rows the Allele Sequences table shows before "Load more" (DECOMPOSED_ALLELES_PAGE_SIZE in
# header_template.html)
DECOMPOSED_ALLELES_PAGE_SIZE = 100

# The lookup service's response for a locus that its table has no rows for
EMPTY_LOOKUP_SERVICE_RESPONSE = {"sampleIdsInCodeOrder": [], "intervals": [], "errors": []}

# Functions the tests call in the page, added before the page's own scripts run (along with PAGE_TEST_HELPERS_JS)
ASM305_PAGE_TEST_HELPERS_JS = """
window.asm305PageTestHelpers = {
    // What the Allele Sequences section shows, or null when it shows no allele sequences (e.g. while they load)
    readAlleleSequencesSection: () => {
        const sectionEl = document.querySelector('#locus-page-allele-sequences > [data-allele-sequences-source]')
        if (!sectionEl) return null
        const igvLink = sectionEl.querySelector('.decomposed-alleles-igv-link')
        const intervalSelect = sectionEl.querySelector('.hprc256-interval-select-decomp')
        const sortedHeader = sectionEl.querySelector('th.sorted')
        const rows = [...sectionEl.querySelectorAll('#decomposed-alleles-table-container tbody tr[data-allele-sequence-row-id]')]
        return {
            shownSource: sectionEl.dataset.alleleSequencesSource,
            locusId: sectionEl.dataset.locusId,
            heading: sectionEl.querySelector('h3').textContent.trim(),
            intervalLine: igvLink.parentElement.textContent.trim(),
            igvLocus: igvLink.dataset.locus,
            controlLabels: [...sectionEl.querySelectorAll('label > b')].map(label => label.textContent),
            sourceChoiceLabel: sectionEl.querySelector('.decomposed-alleles-source-choice > b').textContent,
            isSourceChoiceAboveHeading: Boolean(sectionEl.querySelector('.decomposed-alleles-source-choice')
                .compareDocumentPosition(sectionEl.querySelector('h3')) & Node.DOCUMENT_POSITION_FOLLOWING),
            sourceOptions: [...sectionEl.querySelectorAll('input[name="decomposed-alleles-source"]')].map(input => ({
                value: input.value, text: input.parentElement.textContent.trim(), isDisabled: input.disabled,
                isSelected: input.checked})),
            intervalSelectorValue: intervalSelect ? intervalSelect.value : null,
            displayStyle: sectionEl.querySelector('#decomposed-alleles-sequence-mode').value,
            displayStyleOptions: [...sectionEl.querySelector('#decomposed-alleles-sequence-mode').options]
                .map(option => option.textContent),
            sortColumn: sortedHeader ? sortedHeader.dataset.column : null,
            sortIconClass: sortedHeader ? sortedHeader.querySelector('i').className : null,
            uniqueAllelesSentence: sectionEl.querySelector('h3').parentElement.lastElementChild.textContent.replace(/\\s+/g, ' ').trim(),
            rowIds: rows.map(tr => Number(tr.dataset.alleleSequenceRowId)),
            rowLengths: rows.map(tr => parseInt(tr.children[1].innerText.replace(/,/g, ''), 10)),
            rowFractions: rows.map(tr => tr.children[3].innerText.trim()),
        }
    },
}
"""


@pytest.fixture
def open_locus_page(browser, base_url):
    """Yields a function that opens a page of the generated site with its requests answered as the module docstring
    describes.

    The function takes the page's path (e.g. "locus.html#locusId=..."), and optionally:
        change_catalog_row: a function that changes the catalog row of every replayed query_db response
        lookup_service_response_overrides: {(LocusId, source parameter, '' for none): the response to send instead of
            the fixture's}
        asm305_locus_ids_whose_responses_wait: LocusIds whose source=asm305 requests get no response until the test
            sends it with send_waiting_asm305_response

    It returns (page, events), where events is {"unexpectedRequests", "lookupServiceRequests" (each as [LocusId, source
    parameter]), "consoleErrors", "waitingAsm305Responses" ({LocusId: (route, response)}), "networkRequests"
    ({"answered", "escaped"}, see open_browser_context_that_answers_requests_locally)}.
    """
    contexts = []

    def open_page(page_path, change_catalog_row=None, lookup_service_response_overrides=None,
                  asm305_locus_ids_whose_responses_wait=()):
        events = {"unexpectedRequests": [], "lookupServiceRequests": [], "consoleErrors": [], "waitingAsm305Responses": {}}

        def answer_lookup_service_request(route):
            query_parameters = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query)
            locus_id = query_parameters.get("locusId", [""])[0]
            source_values = query_parameters.get("source", [])
            source = source_values[0] if len(source_values) == 1 else ""
            events["lookupServiceRequests"].append([locus_id, source])
            fixtures_by_locus_id = {HPRC256_SOURCE: LOCUS_FIXTURES_BY_LOCUS_ID,
                                    ASM305_SOURCE: ASM305_FIXTURES_BY_LOCUS_ID}.get(source, {})
            response = (lookup_service_response_overrides or {}).get(
                (locus_id, source), fixtures_by_locus_id.get(locus_id, {}).get("serviceResponse"))
            if response is None or len(source_values) > 1:
                events["unexpectedRequests"].append(route.request.url)
                route.abort()
                return
            if source == ASM305_SOURCE and locus_id in asm305_locus_ids_whose_responses_wait:
                events["waitingAsm305Responses"][locus_id] = (route, response)
                return
            route.fulfill(status=200, content_type="application/json", body=json.dumps(response))

        def record_console_error(message):
            if message.type == "error":
                events["consoleErrors"].append(message.text)

        context, events["networkRequests"] = open_browser_context_that_answers_requests_locally(
            browser, lambda route: answer_query_db_request_from_recordings(route, events, change_catalog_row),
            answer_lookup_service_request, viewport={"width": 1400, "height": 1000})
        contexts.append(context)
        context.add_init_script(PAGE_TEST_HELPERS_JS + ASM305_PAGE_TEST_HELPERS_JS)
        page = context.new_page()
        page.on("console", record_console_error)
        page.on("pageerror", lambda error: events["consoleErrors"].append(f"page error: {error}"))
        page.goto(f"{base_url}/{page_path}")
        return page, events

    yield open_page
    for context in contexts:
        context.close()


def assert_no_unexpected_or_escaped_requests_and_no_errors(events):
    """Fails if the page sent a request that no fixture answers, a request other than those of the page's own files and
    CDN libraries reached the network, or the page logged an error."""
    assert_no_unexpected_requests_and_no_errors(events)
    assert not events["networkRequests"]["escaped"], f"Requests reached the network: {events['networkRequests']['escaped']}"


def read_allele_sequences_section(page):
    """Returns what the Allele Sequences section shows (see readAlleleSequencesSection in ASM305_PAGE_TEST_HELPERS_JS)."""
    return page.evaluate("() => asm305PageTestHelpers.readAlleleSequencesSection()")


def wait_for_allele_sequences_section(page, events, shown_source, locus_id):
    """Waits until the Allele Sequences section shows a source's allele sequences of a locus, and returns what it
    shows."""
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_function(
        """([shownSource, locusId]) => {
            const section = asm305PageTestHelpers.readAlleleSequencesSection()
            return section && section.shownSource === shownSource && section.locusId === locusId && section.rowIds.length > 0
        }""", arg=[shown_source, locus_id], timeout=30000))
    return read_allele_sequences_section(page)


def choose_allele_sequences_source(page, source):
    """Chooses a source with the Allele Sequences section's Source radio buttons."""
    page.locator(f'input[name="decomposed-alleles-source"][value="{source}"]').check()


def read_url_hash(page):
    """Returns the page's URL hash, decoded."""
    return page.evaluate("() => decodeURIComponent(window.location.hash)")


def count_lookup_service_requests(events, locus_id, source):
    """Returns how many requests the page sent to the lookup service for a LocusId and source parameter."""
    return events["lookupServiceRequests"].count([locus_id, source])


def parse_allele_records_of_asm305_fixture(locus_id):
    """Returns the Asm305 allele records of a LocusId, each as "sequence|composition|count|isRef[|skipReason]"."""
    return ASM305_FIXTURES_BY_LOCUS_ID[locus_id]["serviceResponse"]["intervals"][0]["uniqueAlleles"].split(";")


def wait_for_waiting_asm305_request(page, events, locus_id):
    """Waits until the page has sent the source=asm305 request of a LocusId whose response waits."""
    for _ in range(100):
        if locus_id in events["waitingAsm305Responses"]:
            return
        page.wait_for_timeout(100)
    pytest.fail(f"The page sent no source=asm305 request for {locus_id}")


def send_waiting_asm305_response(events, locus_id):
    """Sends the response to the waiting source=asm305 request of a LocusId."""
    route, response = events["waitingAsm305Responses"].pop(locus_id)
    route.fulfill(status=200, content_type="application/json", body=json.dumps(response))


def check_example_locus_asm305_section(section):
    """Checks that the section shows the example locus's Asm305 allele sequences as the Asm305 fixture holds them."""
    allele_records = parse_allele_records_of_asm305_fixture(EXAMPLE_LOCUS_ID)
    allele_counts = [int(record.split("|")[2]) for record in allele_records]
    total_count = sum(allele_counts)
    assert section["heading"] == "Asm305 Allele Sequences"
    assert section["intervalLine"] == "Catalog locus: 4:93448788-93448861"
    # IGV reads the start as 1-based
    assert section["igvLocus"] == "4:93448789-93448861"
    assert section["controlLabels"] == ["Sequence display style:"]
    assert section["intervalSelectorValue"] is None
    assert section["uniqueAllelesSentence"].startswith(
        f"The Asm305 assemblies have {len(allele_records)} unique alleles at this locus; TRViz")
    # All of them fit on the table's first page
    assert len(allele_records) <= DECOMPOSED_ALLELES_PAGE_SIZE
    assert sorted(section["rowIds"]) == list(range(len(allele_records)))
    # Each row's fraction is its count out of the sum of the counts of all Asm305 alleles
    assert section["rowFractions"] == [f"{allele_counts[row_id]}/{total_count}" for row_id in section["rowIds"]]


@pytest.mark.parametrize("locus_id", [EXAMPLE_LOCUS_ID, OTHER_RECORDED_LOCUS_ID])
def test_the_motif_variability_section_shows_the_asm305_table_of_the_catalog_row_after_hprc256(open_locus_page, locus_id):
    """The locus page asks the catalog for the Asm305 columns and shows their table in the Motif Variability section
    between the HPRC256 and Vamos tables, under "Source: Asm305 (N haplotypes)"."""
    page, events = open_locus_page(f"locus.html#locusId={locus_id}")
    asm305_table_selector = "#locus-page-efficient-motifs [data-motif-frequencies-source='Asm305']"
    fail_with_unanswered_requests_when_waiting_times_out(
        events, lambda: page.wait_for_selector(asm305_table_selector, timeout=30000))
    num_haplotypes = ASM305_FIXTURES_BY_LOCUS_ID[locus_id]["catalogColumns"]["Asm305_NumHaplotypesCountedInMotifFrequencies"]
    assert page.locator(asm305_table_selector).locator("div").first.inner_text().strip() == \
        f"Source: Asm305 ({num_haplotypes} haplotypes)"
    assert page.evaluate("""() => [...document.querySelectorAll('#locus-page-efficient-motifs [data-motif-frequencies-source]')]
        .map(sourceSection => sourceSection.dataset.motifFrequenciesSource)""") == ["HPRC256", "Asm305", "Vamos"]
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_switching_the_source_to_asm305_and_back(open_locus_page):
    """Choosing Asm305 shows the example locus's Asm305 allele sequences, under an "Asm305 Allele Sequences" heading,
    with a "Catalog locus" line instead of the TRGT interval line and no interval selector, and adds alleleSource=asm305
    to the URL. Choosing HPRC256 again shows the HPRC256 allele sequences of the same interval as before and removes it.
    The Asm305 data is fetched once, when the page opens, for the Asm305 charts, and the section reuses it."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: wait_for_locus_page_sample_selection(page))
    standalone_interval = find_service_intervals(EXAMPLE_LOCUS_ID)[0]
    section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert section["heading"] == "HPRC256 Allele Sequences"
    assert section["intervalLine"] == f"TRGT genotyped interval: {standalone_interval}"
    assert section["controlLabels"] == ["Sequence display style:", "Genotyped interval:"]
    # The Source radio buttons are above the section's title
    assert section["sourceChoiceLabel"] == "Source:"
    assert section["isSourceChoiceAboveHeading"]
    assert section["sourceOptions"] == [
        {"value": HPRC256_SOURCE, "text": "HPRC256", "isDisabled": False, "isSelected": True},
        {"value": ASM305_SOURCE, "text": "Asm305", "isDisabled": False, "isSelected": False}]
    assert section["displayStyleOptions"] == [
        "Repeat boxes", "Collapsed boxes (5x CAG  1x CAT)", "Dotted text (CAG·CAG·CAT)"]
    assert section["intervalSelectorValue"] == standalone_interval
    assert section["uniqueAllelesSentence"].startswith("TRGT reported ")
    assert "alleleSource" not in read_url_hash(page)
    # The Asm305 charts' Population and Sex views and genome selection need the Asm305 data
    assert count_lookup_service_requests(events, EXAMPLE_LOCUS_ID, ASM305_SOURCE) == 1

    choose_allele_sequences_source(page, ASM305_SOURCE)
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    check_example_locus_asm305_section(section)
    assert [option["isSelected"] for option in section["sourceOptions"]] == [False, True]
    assert "alleleSource=asm305" in read_url_hash(page)
    assert page.evaluate("() => GLOBAL_PAGE_STATE['allele_sequences_source']") == ASM305_SOURCE

    choose_allele_sequences_source(page, HPRC256_SOURCE)
    section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert section["heading"] == "HPRC256 Allele Sequences"
    assert section["intervalSelectorValue"] == standalone_interval
    num_hprc256_records = len(find_service_interval_data(EXAMPLE_LOCUS_ID, standalone_interval)["uniqueAlleles"].split(";"))
    assert len(section["rowIds"]) == min(num_hprc256_records, DECOMPOSED_ALLELES_PAGE_SIZE)
    assert "alleleSource" not in read_url_hash(page)

    choose_allele_sequences_source(page, ASM305_SOURCE)
    wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    assert count_lookup_service_requests(events, EXAMPLE_LOCUS_ID, ASM305_SOURCE) == 1
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_an_old_link_without_alleleSource_opens_on_hprc256_and_both_sources_share_the_display_style_and_sort(
        open_locus_page):
    """A link from before the Asm305 choice, which has no alleleSource but sets the display style and sort with the
    hprc256dam, hprc256dasc and hprc256dasd parameters, opens on HPRC256 with them. Asm305 keeps them, and a display
    style chosen while Asm305 is shown is kept when switching back to HPRC256."""
    page, events = open_locus_page(
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}&hprc256dam=dotted&hprc256dasc=size&hprc256dasd=DESC")
    section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert (section["displayStyle"], section["sortColumn"], section["sortIconClass"]) == ("dotted", "size", "sort down icon")
    assert section["rowLengths"] == sorted(section["rowLengths"], reverse=True)

    choose_allele_sequences_source(page, ASM305_SOURCE)
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    assert (section["displayStyle"], section["sortColumn"], section["sortIconClass"]) == ("dotted", "size", "sort down icon")
    assert section["rowLengths"] == sorted(section["rowLengths"], reverse=True)
    url_hash = read_url_hash(page)
    for parameter in ["alleleSource=asm305", "hprc256dam=dotted", "hprc256dasc=size", "hprc256dasd=DESC"]:
        assert parameter in url_hash

    page.locator("#decomposed-alleles-sequence-mode").select_option("collapsed")
    choose_allele_sequences_source(page, HPRC256_SOURCE)
    section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert (section["displayStyle"], section["sortColumn"]) == ("collapsed", "size")
    assert "hprc256dam=collapsed" in read_url_hash(page)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_a_link_with_alleleSource_asm305_opens_on_asm305_and_reload_back_and_forward_keep_the_source(open_locus_page):
    """A link with alleleSource=asm305 opens on Asm305, and so does a reload. After switching to HPRC256, Back returns
    to Asm305 and Forward to HPRC256, each with its URL."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}&alleleSource=asm305")
    check_example_locus_asm305_section(wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID))
    assert page.evaluate("() => GLOBAL_PAGE_STATE['allele_sequences_source']") == ASM305_SOURCE

    page.reload()
    check_example_locus_asm305_section(wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID))
    assert "alleleSource=asm305" in read_url_hash(page)

    choose_allele_sequences_source(page, HPRC256_SOURCE)
    wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert "alleleSource" not in read_url_hash(page)

    page.go_back()
    check_example_locus_asm305_section(wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID))
    assert "alleleSource=asm305" in read_url_hash(page)

    page.go_forward()
    wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert "alleleSource" not in read_url_hash(page)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def remove_hprc256_values(catalog_row):
    """Empties every HPRC256 column of a catalog row, as for a locus that HPRC256 didn't genotype."""
    for column in catalog_row:
        if column.startswith("HPRC256"):
            catalog_row[column] = None


def test_a_locus_with_no_hprc256_allele_sequences_opens_on_asm305(open_locus_page):
    """A locus with no HPRC256 data (here the example locus with its HPRC256 columns emptied, and no rows in the HPRC256
    lookup service) opens on Asm305, whose HPRC256 choice says it has no data and can't be chosen. The URL doesn't get
    alleleSource, since HPRC256 is still the source asked for."""
    page, events = open_locus_page(
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}", change_catalog_row=remove_hprc256_values,
        lookup_service_response_overrides={
            (EXAMPLE_LOCUS_ID, HPRC256_SOURCE): {"locusId": EXAMPLE_LOCUS_ID, **EMPTY_LOOKUP_SERVICE_RESPONSE}})
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    check_example_locus_asm305_section(section)
    assert section["sourceOptions"] == [
        {"value": HPRC256_SOURCE, "text": "HPRC256 (no data for this locus)", "isDisabled": True, "isSelected": False},
        {"value": ASM305_SOURCE, "text": "Asm305", "isDisabled": False, "isSelected": True}]
    assert "alleleSource" not in read_url_hash(page)
    assert page.evaluate("() => GLOBAL_PAGE_STATE['allele_sequences_source']") == HPRC256_SOURCE
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_a_link_with_alleleSource_asm305_to_a_locus_with_no_hprc256_data_says_hprc256_has_no_data(open_locus_page):
    """A link with alleleSource=asm305 to a locus with no HPRC256 data shows Asm305 without trying HPRC256 first, and its
    HPRC256 choice still says it has no data and can't be chosen."""
    page, events = open_locus_page(
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}&alleleSource=asm305", change_catalog_row=remove_hprc256_values,
        lookup_service_response_overrides={
            (EXAMPLE_LOCUS_ID, HPRC256_SOURCE): {"locusId": EXAMPLE_LOCUS_ID, **EMPTY_LOOKUP_SERVICE_RESPONSE}})
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    check_example_locus_asm305_section(section)
    assert section["sourceOptions"] == [
        {"value": HPRC256_SOURCE, "text": "HPRC256 (no data for this locus)", "isDisabled": True, "isSelected": False},
        {"value": ASM305_SOURCE, "text": "Asm305", "isDisabled": False, "isSelected": True}]
    assert "alleleSource=asm305" in read_url_hash(page)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_asm305_chosen_at_a_locus_with_no_asm305_allele_sequences_shows_hprc256(open_locus_page):
    """When Asm305 is chosen at a locus with no Asm305 allele sequences (here the example locus, whose Asm305 lookup is
    answered with no rows), the HPRC256 allele sequences are shown, with their interval selector, and the Asm305 choice
    says it has no data and can't be chosen."""
    page, events = open_locus_page(
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}&alleleSource=asm305",
        lookup_service_response_overrides={
            (EXAMPLE_LOCUS_ID, ASM305_SOURCE): {"locusId": EXAMPLE_LOCUS_ID, **EMPTY_LOOKUP_SERVICE_RESPONSE}})
    section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert section["heading"] == "HPRC256 Allele Sequences"
    assert section["intervalSelectorValue"] == find_service_intervals(EXAMPLE_LOCUS_ID)[0]
    assert section["sourceOptions"] == [
        {"value": HPRC256_SOURCE, "text": "HPRC256", "isDisabled": False, "isSelected": True},
        {"value": ASM305_SOURCE, "text": "Asm305 (no data for this locus)", "isDisabled": True, "isSelected": False}]
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


@pytest.mark.parametrize("display_style", ["boxes", "dotted"])
def test_an_asm305_allele_sequence_is_drawn_once_its_row_scrolls_into_view(open_locus_page, display_style):
    """An Asm305 allele's repeat units, as colored boxes (one per repeat unit, the default display style) or as dotted
    text, are drawn once its row scrolls into view."""
    page, events = open_locus_page(
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}&alleleSource=asm305&hprc256dam={display_style}")
    first_row_id = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)["rowIds"][0]
    sequence_cell = page.locator(
        f"#decomposed-alleles-table-container tbody tr[data-allele-sequence-row-id='{first_row_id}'] td").first
    sequence_cell.scroll_into_view_if_needed()
    sequence_cell.locator(".allele-composition-placeholder").wait_for(state="detached", timeout=10000)
    allele_record = parse_allele_records_of_asm305_fixture(EXAMPLE_LOCUS_ID)[first_row_id].split("|")
    motif_units = allele_record[1].split(",")
    # Not the reference allele, whose cell also has a "reference allele" badge
    assert allele_record[3] == "0"
    if display_style == "boxes":
        assert sequence_cell.locator(".allele-motif-box").count() == len(motif_units)
    else:
        assert sequence_cell.inner_text().strip() == "·".join(motif_units)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_the_asm305_unique_allele_count_leaves_out_a_reference_allele_that_no_assembly_has(open_locus_page):
    """The Asm305 data lists the reference allele even when no assembly has it, with a count of 0. The table shows its
    row, but the sentence above the legend doesn't count it among the assemblies' unique alleles."""
    service_response = ASM305_FIXTURES_BY_LOCUS_ID[OTHER_RECORDED_LOCUS_ID]["serviceResponse"]
    [allele_record] = parse_allele_records_of_asm305_fixture(OTHER_RECORDED_LOCUS_ID)
    sequence, composition, count, _ = allele_record.split("|")
    # The locus's one Asm305 allele, here not the reference allele, and a reference allele one CT longer that no
    # assembly has
    unique_alleles = f"{sequence}|{composition}|{count}|0;CT{sequence}|CT,{composition}|0|1"
    page, events = open_locus_page(
        f"locus.html#locusId={OTHER_RECORDED_LOCUS_ID}&alleleSource=asm305",
        lookup_service_response_overrides={(OTHER_RECORDED_LOCUS_ID, ASM305_SOURCE): {
            **service_response, "intervals": [{**service_response["intervals"][0], "uniqueAlleles": unique_alleles}]}})
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, OTHER_RECORDED_LOCUS_ID)
    assert section["uniqueAllelesSentence"].startswith("The Asm305 assemblies have 1 unique allele at this locus; TRViz")
    assert sorted(section["rowIds"]) == [0, 1]
    assert sorted(section["rowFractions"]) == sorted([f"{count}/{count}", f"0/{count}"])
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_the_charts_interval_selector_leaves_the_asm305_allele_sequences_and_sets_the_hprc256_interval(open_locus_page):
    """While Asm305 is shown, the section has no interval selector, and choosing the variation cluster in the charts'
    interval selector leaves the Asm305 allele sequences as they are (not drawn again or fetched again). Switching back
    to HPRC256 then shows the variation cluster's allele sequences."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}&alleleSource=asm305")
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: wait_for_locus_page_sample_selection(page))
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    assert section["intervalSelectorValue"] is None
    page.evaluate("() => { document.querySelector('#decomposed-alleles-table-container table').dataset.drawnBeforeTheIntervalChange = 'yes' }")
    standalone_interval, variation_cluster_interval = find_service_intervals(EXAMPLE_LOCUS_ID)

    select_interval_above_the_charts(page, variation_cluster_interval)
    page.wait_for_function(
        "(interval) => GLOBAL_PAGE_STATE['hprc256_interval'] === interval && window.__HPRC256_DECOMP_INTERVAL === interval",
        arg=variation_cluster_interval, timeout=10000)
    page.wait_for_timeout(1000)
    assert read_allele_sequences_section(page) == section
    assert page.evaluate(
        "() => document.querySelector('#decomposed-alleles-table-container table').dataset.drawnBeforeTheIntervalChange") == "yes"
    assert count_lookup_service_requests(events, EXAMPLE_LOCUS_ID, ASM305_SOURCE) == 1

    choose_allele_sequences_source(page, HPRC256_SOURCE)
    section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert section["intervalLine"] == f"TRGT genotyped interval: {variation_cluster_interval}"
    assert section["intervalSelectorValue"] == variation_cluster_interval
    assert standalone_interval != variation_cluster_interval
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def find_sample_with_a_highlighted_allele_sequence_row_on_the_first_page(locus_id, interval, sample_ids_to_skip):
    """Returns the id of the first sample of an interval (in code order), other than the given ones, that has an allele
    sequence row that the selection highlights among the first DECOMPOSED_ALLELES_PAGE_SIZE rows of the table's default
    order (the rows' input order), which the table shows whatever rows past them it shows."""
    return next(
        sample_id for sample_id in LOCUS_FIXTURES_BY_LOCUS_ID[locus_id]["serviceResponse"]["sampleIdsInCodeOrder"]
        if sample_id not in sample_ids_to_skip and any(
            row_id < DECOMPOSED_ALLELES_PAGE_SIZE
            for row_id in find_expected_highlighted_allele_sequence_row_ids(locus_id, interval, [sample_id])))


def test_selected_hprc256_samples_never_highlight_asm305_rows(open_locus_page):
    """While Asm305 is shown, the selected HPRC256 samples stay selected, in the panel and highlighted in the charts, and
    the charts still select samples, but no Asm305 row is highlighted, since the rows hold Asm305 genomes, and there is
    no selection note above the table. The Asm305 rows with a count from 1 to 5 can be clicked to select their genomes,
    and a click on any other Asm305 row selects nothing. Switching back to HPRC256 highlights the same HPRC256 rows as
    before."""
    standalone_interval = find_service_intervals(EXAMPLE_LOCUS_ID)[0]
    # The sample with the 85-repeat LPS allele, whose bar holds only it, and a sample with a highlighted row on the
    # table's first page
    sample_ids = [EXAMPLE_LOCUS_SAMPLE_WITH_THE_85_REPEAT_ALLELE]
    sample_ids.append(find_sample_with_a_highlighted_allele_sequence_row_on_the_first_page(
        EXAMPLE_LOCUS_ID, standalone_interval, sample_ids))
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}&hprc256ssi={','.join(sample_ids)}")
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: wait_for_locus_page_sample_selection(page))
    assert page.evaluate("() => DECOMPOSED_ALLELES_PAGE_SIZE") == DECOMPOSED_ALLELES_PAGE_SIZE
    highlighted_hprc256_row_ids = sorted(read_allele_sequences_table(page)["highlightedRowIds"])
    assert {row_id for row_id in find_expected_highlighted_allele_sequence_row_ids(
        EXAMPLE_LOCUS_ID, standalone_interval, sample_ids) if row_id < DECOMPOSED_ALLELES_PAGE_SIZE} \
        <= set(highlighted_hprc256_row_ids)
    assert highlighted_hprc256_row_ids

    choose_allele_sequences_source(page, ASM305_SOURCE)
    section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    table = read_allele_sequences_table(page)
    asm305_allele_counts = [int(record.split("|")[2]) for record in parse_allele_records_of_asm305_fixture(EXAMPLE_LOCUS_ID)]
    assert table["selectableRowIds"] == [
        row_id for row_id in section["rowIds"] if 1 <= asm305_allele_counts[row_id] <= MAX_COUNT_OF_A_SELECTABLE_BIN]
    assert table["selectableRowIds"]
    assert (table["highlightedRowIds"], table["note"]) == ([], "")
    selection = read_selection(page)
    assert sorted(selection["selectedSampleIds"]) == sorted(sample_ids)
    assert sorted(row[0] for row in selection["panelRows"]) == sorted(sample_ids)
    assert (85, 1) in read_highlighted_data_points(page, "allele")

    # The most common Asm305 allele, which isn't selectable
    assert asm305_allele_counts[section["rowIds"][0]] > MAX_COUNT_OF_A_SELECTABLE_BIN
    click_allele_sequences_row(page, section["rowIds"][0])
    assert sorted(read_selection(page)["selectedSampleIds"]) == sorted(sample_ids)
    assert page.evaluate("() => ASM305_SAMPLE_SELECTION_STATE.selectedSampleCodes.size") == 0

    choose_allele_sequences_source(page, HPRC256_SOURCE)
    wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)
    assert sorted(read_allele_sequences_table(page)["highlightedRowIds"]) == highlighted_hprc256_row_ids

    # The charts still select samples while Asm305 is shown: the 85-repeat bar selects its one sample, and a second
    # click, now that its sample is exactly the selection, clears it
    choose_allele_sequences_source(page, ASM305_SOURCE)
    wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    click_data_point(page, "allele", 85)
    assert read_selection(page)["selectedSampleIds"] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_85_REPEAT_ALLELE]
    assert read_allele_sequences_table(page)["highlightedRowIds"] == []
    click_data_point(page, "allele", 85)
    assert read_selection(page)["selectedSampleIds"] == []
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_a_slow_asm305_response_for_a_source_no_longer_chosen_does_not_replace_the_section(open_locus_page):
    """When Asm305 is chosen and its response is slow, and Back returns to HPRC256 before it arrives, the response
    doesn't replace the HPRC256 allele sequences."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}",
                                   asm305_locus_ids_whose_responses_wait=[EXAMPLE_LOCUS_ID])
    hprc256_section = wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID)

    choose_allele_sequences_source(page, ASM305_SOURCE)
    wait_for_waiting_asm305_request(page, events, EXAMPLE_LOCUS_ID)
    assert page.locator("#locus-page-allele-sequences h3").inner_text() == "Asm305 Allele Sequences"
    assert page.locator("#locus-page-allele-sequences .loading-indicator").count() == 1

    page.go_back()
    assert wait_for_allele_sequences_section(page, events, HPRC256_SOURCE, EXAMPLE_LOCUS_ID) == hprc256_section
    send_waiting_asm305_response(events, EXAMPLE_LOCUS_ID)
    page.wait_for_timeout(1000)
    assert read_allele_sequences_section(page) == hprc256_section
    assert "alleleSource" not in read_url_hash(page)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_a_slow_asm305_response_for_a_locus_no_longer_shown_does_not_replace_the_section(open_locus_page):
    """When the page moves from one locus to another while the first locus's Asm305 response is slow, and back to the
    other locus before it arrives, the response doesn't replace the other locus's Asm305 allele sequences."""
    page, events = open_locus_page(f"locus.html#locusId={OTHER_RECORDED_LOCUS_ID}&alleleSource=asm305",
                                   asm305_locus_ids_whose_responses_wait=[EXAMPLE_LOCUS_ID])
    other_locus_section = wait_for_allele_sequences_section(page, events, ASM305_SOURCE, OTHER_RECORDED_LOCUS_ID)
    assert other_locus_section["intervalLine"] == "Catalog locus: X:7702585-7702594"

    page.evaluate("(locusId) => { window.location.hash = `#locusId=${locusId}&alleleSource=asm305` }", EXAMPLE_LOCUS_ID)
    wait_for_waiting_asm305_request(page, events, EXAMPLE_LOCUS_ID)

    page.go_back()
    assert wait_for_allele_sequences_section(page, events, ASM305_SOURCE, OTHER_RECORDED_LOCUS_ID) == other_locus_section
    send_waiting_asm305_response(events, EXAMPLE_LOCUS_ID)
    page.wait_for_timeout(1000)
    assert read_allele_sequences_section(page) == other_locus_section
    assert f"locusId={OTHER_RECORDED_LOCUS_ID}" in read_url_hash(page)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)
