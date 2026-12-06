"""Records the BigQuery proxy's answers that the HPRC256 sample selection page tests replay.

test_locus_page_hprc256_sample_selection.py opens locus pages and the search page's polymorphism dialog with every
request to the BigQuery proxy answered from recordings, so that the tests never query the live site. This script makes
those recordings: it opens each page once in a headless browser, lets its query_db requests through to the live proxy,
and saves each request body with the proxy's response to fixtures/hprc256/main_catalog_responses/. The HPRC256 locus
lookup service is answered from the per-locus fixtures in fixtures/hprc256/ (requests without a source parameter) and
fixtures/asm305/ (requests with source=asm305), any other request to it is aborted, and the site's analytics get an
empty answer.

Each page load runs one catalog query, which counts toward the site's daily BigQuery quota (about 1 GiB for a locus
page). A page whose recording already exists is skipped, so a rerun after a failure records only the missing pages. To
record a page again, delete its file first.

The recordings are in a subfolder because the parity tests read every JSON file in fixtures/hprc256/ as a locus fixture.

Run:
    python3 website/tests/record_hprc256_locus_page_fixtures.py
"""

import datetime
import http.server
import json
import re
import subprocess
import sys
import threading
import urllib.parse
from pathlib import Path

from playwright.sync_api import sync_playwright

# The BigQuery proxy and the lookup service are handled separately, and every host not in
# HOSTS_ALLOWED_TO_REACH_THE_NETWORK (the site's analytics) gets an empty answer
from browser_context_that_answers_requests_locally import HOSTS_ALLOWED_TO_REACH_THE_NETWORK, get_host

TESTS_DIR = Path(__file__).resolve().parent
WEBSITE_TEMPLATES_DIR = TESTS_DIR.parent
GENERATED_WEBSITE_DIR = WEBSITE_TEMPLATES_DIR.parent
HPRC256_FIXTURES_DIR = TESTS_DIR / "fixtures" / "hprc256"
ASM305_FIXTURES_DIR = TESTS_DIR / "fixtures" / "asm305"
RECORDED_RESPONSES_DIR = HPRC256_FIXTURES_DIR / "main_catalog_responses"

EXAMPLE_LOCUS_ID = "4-93448788-93448861-CCCTT"

# The locus pages to record: the example locus (a standalone interval and a variation cluster), a chrX locus with
# hemizygous calls at both of its intervals, and a locus whose variation cluster has more than one motif, so that its
# purity and methylation charts have no data there
LOCUS_IDS_OF_RECORDED_LOCUS_PAGES = [EXAMPLE_LOCUS_ID, "X-104461944-104461953-T", "X-7702585-7702594-CT"]

# The statistics that a main catalog column of an All of Us dataset may hold: the page reads only these aggregate
# values of All of Us data (per-locus summary statistics, and the rank of the locus's standard deviation among loci with
# its motif), never sample-level data
ALL_OF_US_COLUMN_SUFFIXES_OF_AGGREGATE_STATISTICS = (
    "MinAllele", "ModeAllele", "Stdev", "Median", "99thPercentile", "MaxAllele", "NumCalledAlleles",
    "VariationClusterSpan", "OE_Length", "OE_LengthPercentile", "Min", "Mode", "Max",
    "StdevRankByMotif", "StdevRankPercentile", "StdevRankTotalNumberByMotif")

# A sample ID of the HPRC or 1000 Genomes samples, which no catalog value should hold
SAMPLE_ID_PATTERN = re.compile(r"\b(?:HG|NA)\d{5}\b")


class QuietHTTPHandler(http.server.SimpleHTTPRequestHandler):
    """HTTP handler that doesn't log requests."""

    def log_message(self, format, *args):
        pass


def build_locus_page_recording_path(locus_id):
    """Returns the path of the recording of a locus page."""
    return RECORDED_RESPONSES_DIR / f"locus_page__{locus_id}.json"


def build_search_page_recording_path(locus_id):
    """Returns the path of the recording of a search for a LocusId on the search page."""
    return RECORDED_RESPONSES_DIR / f"search_page__{locus_id}.json"


def read_lookup_service_responses():
    """Returns the lookup service's response for each LocusId of the per-locus fixtures, by (LocusId, the request's
    source parameter): '' (none) for the HPRC256 fixtures, and 'asm305' for the Asm305 fixtures."""
    return {
        (fixture["locusId"], source): fixture["serviceResponse"]
        for source, fixtures_dir in [("", HPRC256_FIXTURES_DIR), ("asm305", ASM305_FIXTURES_DIR)]
        for fixture in (json.loads(path.read_text()) for path in sorted(fixtures_dir.glob("*.json")))
    }


def find_values_that_must_not_be_saved(response_body):
    """Returns a description of each value of a proxy response that must not go into a fixture: an All of Us column
    that isn't an aggregate statistic, or a value that holds a sample ID."""
    problems = []
    for row in response_body.get("rows") or []:
        for column, value in row.items():
            if column.startswith("AoU") and not column.endswith(ALL_OF_US_COLUMN_SUFFIXES_OF_AGGREGATE_STATISTICS):
                problems.append(f"the All of Us column {column} isn't an aggregate statistic")
            if isinstance(value, str) and SAMPLE_ID_PATTERN.search(value):
                problems.append(f"{column} holds a sample ID: {value[:200]}")
    return problems


def record_page(browser, page_url, perform_page_actions, lookup_service_responses):
    """Opens a page, lets its query_db requests through to the live proxy, and returns what they sent and received.

    Args:
        browser: the Playwright browser
        page_url: the URL of the page to open
        perform_page_actions: (page) -> None, what to do on the page once it has loaded
        lookup_service_responses: the lookup service's response for each (LocusId, source parameter) it may be asked
            about (see read_lookup_service_responses)

    Returns:
        dict: {"queryDbExchanges": [{"requestBody", "status", "responseBody"}], "problems": [descriptions of requests
        that were aborted, failed queries and page errors]}
    """
    exchanges = []
    problems = []

    def answer_request(route):
        request = route.request
        host = get_host(request.url)
        if host in HOSTS_ALLOWED_TO_REACH_THE_NETWORK:
            route.continue_()
        elif host.endswith("run.app"):
            query_parameters = urllib.parse.parse_qs(urllib.parse.urlparse(request.url).query)
            key = (query_parameters.get("locusId", [""])[0], query_parameters.get("source", [""])[0])
            if key in lookup_service_responses:
                route.fulfill(status=200, content_type="application/json", body=json.dumps(lookup_service_responses[key]))
            else:
                problems.append(f"aborted a lookup service request with no fixture: {request.url}")
                route.abort()
        elif host.endswith("cloudfunctions.net"):
            if request.method != "POST" or urllib.parse.urlparse(request.url).path != "/query_db":
                problems.append(f"aborted a request to another Cloud Function: {request.method} {request.url}")
                route.abort()
                return
            response = route.fetch(timeout=180000)
            exchanges.append({
                "requestBody": request.post_data_json,
                "status": response.status,
                "responseBody": response.json() if response.status == 200 else response.text(),
            })
            route.fulfill(response=response)
        else:
            route.fulfill(status=200, body="")

    context = browser.new_context(viewport={"width": 1400, "height": 1000})
    context.route("**/*", answer_request)
    page = context.new_page()
    page.on("pageerror", lambda error: problems.append(f"page error: {error}"))
    page.on("console", lambda message: problems.append(f"console error: {message.text}")
            if message.type == "error" else None)
    page.goto(page_url)
    try:
        perform_page_actions(page)
    except Exception as error:
        problems.append(f"the page actions failed: {error}")
    # Gives the requests that the page actions started time to finish
    page.wait_for_timeout(2000)
    context.close()
    problems += [f"query_db returned HTTP {exchange['status']}" for exchange in exchanges if exchange["status"] != 200]
    return {"queryDbExchanges": exchanges, "problems": problems}


def wait_for_locus_page_to_finish_loading(page):
    """Waits until the locus page has shown its catalog row, its charts and its HPRC256 sample selection."""
    page.wait_for_function("() => window.searchResults && window.searchResults.rows", timeout=180000)
    page.wait_for_function("() => HPRC256_SAMPLE_SELECTION_STATE.isInitialized", timeout=60000)


def open_polymorphism_dialog_of_search_result(page, locus_id):
    """Searches for a LocusId on the search page, opens its polymorphism dialog and picks another population in its
    HPRC256 allele chart."""
    page.wait_for_selector("#search-query", timeout=60000)
    page.fill("#search-query", locus_id)
    page.click("#search-button")
    page.wait_for_selector("#results-table tbody tr .cell-in-polymorphism-column", timeout=180000)
    page.locator("#results-table tbody tr .cell-in-polymorphism-column").first.click()
    page.wait_for_selector('#polymorphism-dialog-content .hprc256-stratum-controls[data-chart-kind="allele"]',
                           timeout=30000)
    page.locator('#polymorphism-dialog-content .hprc256-stratum-controls[data-chart-kind="allele"] .hprc256-pop-select'
                 ).select_option("AFR")
    page.wait_for_timeout(2000)


def save_recording(path, page_url, description, recording):
    """Writes a page's recording to a fixture file."""
    path.write_text(json.dumps({
        "description": description,
        "pageUrl": page_url,
        "recordedAt": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "queryDbExchanges": recording["queryDbExchanges"],
    }, indent=1) + "\n")
    print(f"Wrote {path}")


def main():
    subprocess.run([sys.executable, "generate_website.py"], cwd=WEBSITE_TEMPLATES_DIR, check=True)
    RECORDED_RESPONSES_DIR.mkdir(exist_ok=True)
    lookup_service_responses = read_lookup_service_responses()
    missing_locus_ids = [locus_id for locus_id in LOCUS_IDS_OF_RECORDED_LOCUS_PAGES
                         if (locus_id, "") not in lookup_service_responses]
    if missing_locus_ids:
        sys.exit(f"No lookup service fixture in {HPRC256_FIXTURES_DIR} for {missing_locus_ids}")

    pages_to_record = [
        (build_locus_page_recording_path(locus_id), f"locus.html#locusId={locus_id}",
         f"The locus page of {locus_id}", wait_for_locus_page_to_finish_loading)
        for locus_id in LOCUS_IDS_OF_RECORDED_LOCUS_PAGES
    ] + [
        (build_search_page_recording_path(EXAMPLE_LOCUS_ID), "index.html",
         f"A search for {EXAMPLE_LOCUS_ID} on the search page, followed by its polymorphism dialog",
         lambda page: open_polymorphism_dialog_of_search_result(page, EXAMPLE_LOCUS_ID)),
    ]

    server = http.server.HTTPServer(
        ("127.0.0.1", 0), lambda *args, **kwargs: QuietHTTPHandler(*args, directory=str(GENERATED_WEBSITE_DIR), **kwargs))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base_url = f"http://127.0.0.1:{server.server_address[1]}"
    try:
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch()
            for path, page_path, description, perform_page_actions in pages_to_record:
                if path.exists():
                    print(f"Skipped {path}, which exists")
                    continue
                print(f"Recording {description}")
                recording = record_page(browser, f"{base_url}/{page_path}", perform_page_actions,
                                        lookup_service_responses)
                for problem in recording["problems"]:
                    print(f"  WARNING: {problem}")
                exchanges = recording["queryDbExchanges"]
                # A failed query would fail again, and each one costs quota, so the remaining pages aren't recorded
                if not exchanges or any(exchange["status"] != 200 for exchange in exchanges):
                    sys.exit(f"Stopped: the page sent no query_db request, or one failed: {exchanges}")
                values_that_must_not_be_saved = [
                    problem for exchange in exchanges for problem in find_values_that_must_not_be_saved(
                        exchange["responseBody"])]
                if values_that_must_not_be_saved:
                    sys.exit(f"Stopped without saving {path}: {values_that_must_not_be_saved}")
                save_recording(path, page_path, description, recording)
            browser.close()
    finally:
        server.shutdown()


if __name__ == "__main__":
    main()
