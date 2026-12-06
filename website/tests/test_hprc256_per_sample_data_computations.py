"""Parity tests of the HPRC256 per-sample data module (website/utils_for_hprc256_per_sample_data.html).

Each fixture in fixtures/hprc256/, written by data-prep/hprc-lps/write_HPRC256_page_test_fixtures.py, holds a LocusId's
response from the HPRC256 locus lookup service and its expected rows of each table, in the form the BigQuery proxy
returned the rows of the former HPRC256 tables: those of the LPS, total length, purity and methylation tables come from
reference TSVs, and those of the decomposed alleles table from the TRViz parquet shards (see that script). The tests
load the generated locus.html once, answer the lookup service from the fixtures, and compare field by field the
module's row for every chart kind at every interval (and with no interval, which means the narrowest interval that has
a row) with the table's expected row, and the module's allele sequences row with the decomposed alleles table's
expected row. A table that has no row for an interval must get null from the module.

Not compared: the module's TRID field, which the tables lack, and the tables' ShortAllele* and HemiAllele* columns,
which the module leaves out because the page reads those statistics from the main catalog row. For text fields, null
and "" count as equal: the page treats them alike, and an empty text value may reach it as either.

Every request to the BigQuery proxy (cloudfunctions.net) and to the lookup service (run.app) is answered from the
fixtures or with an empty result. Only the page's own files and its CDN libraries are fetched; anything else gets an
empty answer, and a request that reaches the network any other way fails the tests. Nothing reaches the live site.

Run only this file:
    cd website/tests && python3 -m pytest test_hprc256_per_sample_data_computations.py -q
"""

import json
import urllib.parse
from pathlib import Path

import pytest

from browser_context_that_answers_requests_locally import get_host, open_browser_context_that_answers_requests_locally

FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures" / "hprc256"
FIXTURES = [json.loads(path.read_text()) for path in sorted(FIXTURES_DIR.glob("*.json"))]

# The stratified-chart kinds (keys of HPRC256_STRATIFIED_CHARTS) whose expected rows come from each table
CHART_KINDS_BY_TABLE = {
    "lps": ["allele", "biallelic"],
    "total_length": ["totalLengthAllele", "totalLengthBiallelic"],
    "purity": ["purity"],
    "methylation": ["methylation"],
}

# Each table's interval column
INTERVAL_COLUMNS = {"lps": "Interval", "total_length": "Interval", "purity": "interval", "methylation": "interval"}

# The module's fields that the tables lack
MODULE_FIELDS_NOT_IN_THE_TABLES = {"TRID"}

# The tables' columns that the module leaves out
TABLE_COLUMN_PREFIXES_NOT_IN_THE_MODULE = ("ShortAllele", "HemiAllele")

# The decomposed alleles table's columns that the locus page reads
DECOMPOSED_ALLELES_COLUMNS = ["chrom", "vcf_start_0based", "vcf_end_1based", "total_allele_number", "allele_data"]

# Builds the module's rows of a locus for the given chart kinds and intervals
BUILD_MODULE_ROWS_JS = """
async ({locusId, chartKinds, intervals}) => {
    const locusData = await fetchHprc256LocusDataFromLookupService(locusId)
    const rowsByChartKind = {}
    for (const chartKind of chartKinds) {
        rowsByChartKind[chartKind] = {
            withNoInterval: buildHprc256StratifiedRowFromLocusData(chartKind, locusData, null),
            byInterval: Object.fromEntries(intervals.map(
                interval => [interval, buildHprc256StratifiedRowFromLocusData(chartKind, locusData, interval)])),
        }
    }
    return {
        serviceIntervals: locusData ? locusData.intervals.map(intervalData => intervalData.interval) : [],
        rowsByChartKind,
        decomposedAllelesRowByInterval: Object.fromEntries(intervals.map(
            interval => [interval, buildHprc256DecomposedAllelesRowFromLocusData(locusData, interval)])),
    }
}
"""


@pytest.fixture(scope="module")
def page_and_requests(browser, base_url):
    """Opens the generated locus.html once, with every request answered as the module docstring describes.

    Yields:
        tuple: (page, requests), where requests is {"answered": [urls answered locally], "escaped": [urls that reached
        the network without being allowed to]}.
    """
    service_responses = {fixture["locusId"]: fixture["serviceResponse"] for fixture in FIXTURES}

    def answer_lookup_service_request(route):
        locus_id = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query).get("locusId", [""])[0]
        body = service_responses.get(locus_id, {
            "locusId": locus_id, "sampleIdsInCodeOrder": [], "intervals": [], "errors": []})
        route.fulfill(status=200, content_type="application/json", body=json.dumps(body))

    def answer_query_db_request(route):
        route.fulfill(status=200, content_type="application/json", body=json.dumps({"rows": []}))

    context, requests = open_browser_context_that_answers_requests_locally(
        browser, answer_query_db_request, answer_lookup_service_request)
    page = context.new_page()
    page.goto(f"{base_url}/locus.html", wait_until="load")
    page.wait_for_function("typeof buildHprc256StratifiedRowFromLocusData === 'function'")
    yield page, requests
    context.close()


def values_are_equal(module_value, table_value):
    """Returns True if a module row's value equals the table's: text with null and "" equal, numbers exactly."""
    if isinstance(table_value, (int, float)) and not isinstance(table_value, bool):
        return isinstance(module_value, (int, float)) and not isinstance(module_value, bool) \
            and module_value == table_value
    if table_value is None or isinstance(table_value, str):
        return (module_value is None or isinstance(module_value, str)) and (module_value or "") == (table_value or "")
    return False


def find_differences(label, module_row, table_row):
    """Returns a description of each difference between a module row and the table's row (None when the table has no
    row)."""
    if table_row is None or module_row is None:
        if table_row is None and module_row is None:
            return []
        return [f"{label}: the module gives {'no row' if module_row is None else 'a row'}, the table has "
                f"{'no row' if table_row is None else 'a row'}"]
    differences = []
    compared_module_fields = [field for field in module_row if field not in MODULE_FIELDS_NOT_IN_THE_TABLES]
    for field in compared_module_fields:
        if field not in table_row:
            differences.append(f"{label}: the table has no {field} column")
        elif not values_are_equal(module_row[field], table_row[field]):
            differences.append(f"{label} {field}: module {json.dumps(module_row[field])[:300]}, "
                               f"table {json.dumps(table_row[field])[:300]}")
    for column in table_row:
        if column not in module_row and not column.startswith(TABLE_COLUMN_PREFIXES_NOT_IN_THE_MODULE):
            differences.append(f"{label}: the module row has no {column} field")
    return differences


@pytest.mark.parametrize("fixture", FIXTURES, ids=[fixture["locusId"] for fixture in FIXTURES])
def test_module_rows_equal_the_expected_table_rows(page_and_requests, fixture):
    """The module's rows of a fixture LocusId equal the fixture's expected rows of each table, at every interval and
    with no interval."""
    page, requests = page_and_requests
    expected_rows_by_table = fixture["expectedRowsByTable"]
    service_intervals = [interval_data["interval"] for interval_data in fixture["serviceResponse"]["intervals"]]
    table_rows_by_table_and_interval = {
        table: {row[INTERVAL_COLUMNS[table]]: row for row in expected_rows_by_table[table]}
        for table in CHART_KINDS_BY_TABLE}
    decomposed_alleles_rows_by_interval = {row["interval"]: row for row in expected_rows_by_table["decomposed_alleles"]}
    intervals = list(dict.fromkeys(
        service_intervals
        + [interval for rows in table_rows_by_table_and_interval.values() for interval in rows]
        + list(decomposed_alleles_rows_by_interval)))

    module_rows = page.evaluate(BUILD_MODULE_ROWS_JS, {
        "locusId": fixture["locusId"],
        "chartKinds": [chart_kind for chart_kinds in CHART_KINDS_BY_TABLE.values() for chart_kind in chart_kinds],
        "intervals": intervals,
    })
    assert module_rows["serviceIntervals"] == service_intervals

    differences = []
    for table, chart_kinds in CHART_KINDS_BY_TABLE.items():
        table_rows_by_interval = table_rows_by_table_and_interval[table]
        narrowest_table_row = next(
            (table_rows_by_interval[interval] for interval in service_intervals if interval in table_rows_by_interval),
            None)
        for chart_kind in chart_kinds:
            for interval in intervals:
                differences += find_differences(
                    f"{chart_kind} at {interval}", module_rows["rowsByChartKind"][chart_kind]["byInterval"][interval],
                    table_rows_by_interval.get(interval))
            differences += find_differences(
                f"{chart_kind} with no interval", module_rows["rowsByChartKind"][chart_kind]["withNoInterval"],
                narrowest_table_row)

    for interval in intervals:
        table_row = decomposed_alleles_rows_by_interval.get(interval)
        differences += find_differences(
            f"decomposed alleles at {interval}", module_rows["decomposedAllelesRowByInterval"][interval],
            {column: table_row[column] for column in DECOMPOSED_ALLELES_COLUMNS} if table_row else None)

    assert not differences, f"{len(differences)} differences:\n" + "\n".join(differences[:50])
    assert any(get_host(url).endswith("run.app")
               and urllib.parse.parse_qs(urllib.parse.urlparse(url).query).get("locusId") == [fixture["locusId"]]
               for url in requests["answered"]), \
        f"The module didn't ask the lookup service for {fixture['locusId']}, so the rows didn't come from the fixture"
    assert not requests["escaped"], f"Requests reached the network: {requests['escaped']}"


def test_no_request_reached_the_network_except_the_page_and_its_libraries(page_and_requests):
    """Only the page's files and its CDN libraries were fetched; every other request was answered locally."""
    _, requests = page_and_requests
    assert not requests["escaped"], f"Requests reached the network: {requests['escaped']}"
