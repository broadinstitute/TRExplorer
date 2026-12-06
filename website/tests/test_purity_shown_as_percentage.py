"""Tests that the website shows repeat purity, which the catalog table and the downloads store as a fraction from 0 to
1, as a percentage: in the search results table and its help text, in the custom filters (whose value box takes a
percentage while links and queries keep the fraction), in the search results plots, and on the locus page in the HPRC256
allele purity heatmap.

No test queries the live site: the search page's queries are aborted (see capture_sql_of_searches), and the locus page's
requests are answered from recordings (see the open_locus_page fixture of test_locus_page_asm305_allele_sequences.py).

Run only this file:
    cd website/tests && python3 -m pytest test_purity_shown_as_percentage.py -q
"""

from record_hprc256_locus_page_fixtures import EXAMPLE_LOCUS_ID
from test_advanced_search import capture_sql_of_searches, open_index_page_with_custom_filters
from test_basic_search import select_dropdown_item
from test_locus_page_asm305_allele_sequences import (  # noqa: F401 (open_locus_page is a fixture)
    assert_no_unexpected_requests_and_no_errors, open_locus_page)
from test_locus_page_hprc256_sample_selection import fail_with_unanswered_requests_when_waiting_times_out


def test_the_results_table_shows_purity_as_a_whole_percentage_with_its_help_text_in_percent(page, base_url):
    """The Purity column (also the locus page's Repeat Purity line) shows 0.894 as 89%, 1 as 100% and 0 as a gray 0%,
    and its help text gives the range in percent."""
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    shown_values = page.evaluate("""() => [0.894, 1, 0, null].map(
        value => TABLE_COLUMNS.ReferenceRepeatPurity.getValue({ReferenceRepeatPurity: value}))""")
    assert shown_values[:2] == ["89%", "100%"]
    assert ">0%</span>" in shown_values[2]
    assert shown_values[3] == ""
    assert "<b>Range:</b> 0% to 100%" in page.evaluate("() => RESULTS_TABLE_COLUMN_HELP_TEXTS.ReferenceRepeatPurity")


def test_the_purity_custom_filter_box_shows_and_takes_a_percentage_while_links_and_queries_keep_the_fraction(
        page, base_url):
    """A link with the purity filter "≥ 0.5" shows 50 in the value box, whose placeholder asks for a percentage, and its
    help text gives the range in percent. Typing 85% (or 85) searches for purity ≥ 0.85 and writes 0.85 in the link."""
    sql_sent = capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url, "ReferenceRepeatPurity|>=|0.5|AND")
    value_box = page.locator("#custom-filter-rows .custom-filter-value")
    assert value_box.input_value() == "50"
    assert value_box.get_attribute("placeholder") == "e.g., 90%"
    assert "0% to 100%" in page.locator("#custom-filter-rows .custom-filter-help-icon").get_attribute("data-html")

    for typed_value in ["85%", "85"]:
        value_box.fill(typed_value)
        with page.expect_request("**/query_db"):
            page.click("#search-button")
        assert "ReferenceRepeatPurity >= 0.85" in sql_sent[-1]
        # What the link gets once a search succeeds (this test aborts the searches)
        assert page.evaluate("() => serializeCustomFilterGroups(customFilterGroups)") == "ReferenceRepeatPurity|>=|0.85|AND"

    num_searches = len(sql_sent)
    value_box.fill("high")
    page.click("#search-button")
    assert "The value 'high' is not a valid number" in page.inner_text("#form-error-message")
    assert len(sql_sent) == num_searches


def test_the_purity_custom_filter_box_rejects_a_typed_number_that_isnt_whole_but_not_a_fraction_from_a_link(
        page, base_url):
    """The purity value box rejects a typed 0.9 (a fraction typed the old way, which would mean 0.9%) and 89.5%, with an
    error that asks for a whole-number percentage, and sends no search. A filter from a link (or a plot click, which
    goes through the link) can hold any fraction, e.g. a histogram bin's edge, which it shows as 61.23 and searches."""
    sql_sent = capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url, "ReferenceRepeatPurity|>=|0.6123|AND")
    value_box = page.locator("#custom-filter-rows .custom-filter-value")
    assert value_box.input_value() == "61.23"
    with page.expect_request("**/query_db"):
        page.click("#search-button")
    assert "ReferenceRepeatPurity >= 0.6123" in sql_sent[-1]

    num_searches = len(sql_sent)
    for typed_value in ["0.9", "89.5%"]:
        value_box.fill(typed_value)
        page.click("#search-button")
        assert (f"The value '{typed_value.rstrip('%')}' is not a whole-number percentage for the Repeat Purity filter. "
                f"Enter, for example, 90 for 90%") in page.inner_text("#form-error-message")
    assert len(sql_sent) == num_searches


def test_changing_a_filters_column_to_purity_checks_the_text_left_in_its_value_box(page, base_url):
    """A filter from a link on another column ("AoU1:LPS Stdev ≥ 0.2"), whose column is changed to Repeat Purity, reads
    the 0.2 left in its value box as a percentage, which isn't a whole number, so the search is rejected. The filter
    objects hold only what the link holds."""
    sql_sent = capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url, "AoU1_Stdev|>=|0.2|AND")
    select_dropdown_item(page.locator("#custom-filter-rows .custom-filter-row"), ".custom-filter-field",
                         "ReferenceRepeatPurity")
    select_dropdown_item(page.locator("#custom-filter-rows .custom-filter-row"), ".custom-filter-op", ">=")
    assert page.evaluate("() => customFilterGroups") == [{"conjunction": "AND", "filters": [
        {"column": "ReferenceRepeatPurity", "operator": ">=", "value": "0.002", "enabled": True}]}]
    page.click("#search-button")
    assert "The value '0.2' is not a whole-number percentage for the Repeat Purity filter" in page.inner_text(
        "#form-error-message")
    assert sql_sent == []


def test_the_search_results_plots_show_purity_as_percentages(page, base_url):
    """The plots label a purity axis (linear or log), its histogram bins and their filters' descriptions with
    percentages, and leave other columns' numbers as they are."""
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    shown = page.evaluate("""() => {
        const purityColumn = SEARCH_RESULTS_PLOT_COLUMNS_BY_NAME.ReferenceRepeatPurity
        const motifSizeColumn = SEARCH_RESULTS_PLOT_COLUMNS_BY_NAME.MotifSize
        const settings = {...DEFAULT_SEARCH_RESULTS_PLOT_SETTINGS, x: 'ReferenceRepeatPurity', xScale: 'linear', bins: 10,
            filters: 'ReferenceRepeatPurity|>=|0.9|AND'}
        return {
            value: formatPlotColumnValue(0.25, purityColumn),
            otherColumnValue: formatPlotColumnValue(0.25, motifSizeColumn),
            linearAxisTick: buildNumericAxisOptions('linear', 'Repeat Purity', {}, purityColumn).ticks.callback(0.3),
            logAxisTick: buildNumericAxisOptions('log', 'Repeat Purity', {}, purityColumn).ticks.callback(0.5),
            otherColumnLinearAxisTicks: buildNumericAxisOptions('linear', 'Motif Size', {}, motifSizeColumn).ticks ?? null,
            firstBinLabel: getHistogramBins(settings, [{bin_range_lo: 0, bin_range_hi: 1, bin_width: 0.1}])[0].displayLabel,
            lociDescription: describeSearchResultsPlotLoci(settings),
        }
    }""")
    assert shown == {
        "value": "25%", "otherColumnValue": "0.25", "linearAxisTick": "30%", "logAxisTick": "50%",
        "otherColumnLinearAxisTicks": None, "firstBinLabel": "0%-10%",
        "lociDescription": "the search results where Repeat Purity ≥ 90%",
    }


def test_the_locus_page_purity_heatmap_is_labeled_with_percentages_and_the_methylation_heatmap_is_not(open_locus_page):
    """The example locus page's HPRC256 allele purity heatmap labels its y-axis 0% to 100%, while the methylation
    heatmap keeps 0.0 to 1.0."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    read_y_axis_labels_js = """(column) => {
        const chart = Chart.getChart(document.querySelector(`canvas.size-and-value-dist-chart[data-frequencies-column='${column}']`))
        return chart ? chart.scales.y.ticks.map(tick => tick.label).filter(Boolean) : null
    }"""
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_function(
        f"() => ({read_y_axis_labels_js})('HPRC256_AlleleSizeAndMethylationDistribution')", timeout=30000))
    purity_labels = page.evaluate(read_y_axis_labels_js, "HPRC256_AlleleSizeAndPurityDistribution")
    assert purity_labels[0] == "0%" and purity_labels[5] == "50%" and purity_labels[-1] == "100%"
    methylation_labels = page.evaluate(read_y_axis_labels_js, "HPRC256_AlleleSizeAndMethylationDistribution")
    assert methylation_labels[0] == "0.0" and methylation_labels[-1] == "1.0"
    assert_no_unexpected_requests_and_no_errors(events)
