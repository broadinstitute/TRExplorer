"""Tests for the search results plots ("Add plot..." below the results table).

Tests that search or open a URL with plots query BigQuery through the live query proxy, like the other tests here. The
others only call the plot code's functions in the page.
"""

import re

from test_advanced_search import add_custom_filters_with_dialog, open_custom_filter_column_dialog
from test_basic_search import MULTI_PAGE_REGION_QUERY, assert_no_errors, click_next_page, select_dropdown_item, do_search


# The JavaScript expression for the Chart.js chart of the first plot on the page
FIRST_PLOT_CHART = "Chart.getChart(document.querySelector('.search-results-plot canvas'))"


def evaluate_with_settings(page, expression, settings):
    """Evaluates expression with `s` set to DEFAULT_SEARCH_RESULTS_PLOT_SETTINGS overridden by settings."""
    return page.evaluate(f"(c) => {{ const s = {{...DEFAULT_SEARCH_RESULTS_PLOT_SETTINGS, ...c}}; return {expression} }}", settings)


def find_problem_with_plot_settings(page, settings):
    """Returns what findProblemWithSearchResultsPlotSettings says is wrong with the settings, or "" if nothing is."""
    return evaluate_with_settings(page, "findProblemWithSearchResultsPlotSettings(s)", settings)


def assert_plot_settings_survive_the_url_round_trip(page, settings):
    assert evaluate_with_settings(
        page, "JSON.stringify(parseSearchResultsPlotSettingsList(serializeSearchResultsPlotSettingsList([s]))[0]) === JSON.stringify(s)",
        settings)


def wait_for_plots_to_finish_loading(page, num_plots):
    page.wait_for_function(
        f"document.querySelectorAll('.search-results-plot').length === {num_plots} && "
        "[...document.querySelectorAll('.search-results-plot-loading')].every(e => e.style.display === 'none')",
        timeout=90000)


def test_plot_settings_survive_the_url_round_trip(index_page):
    settings = {"type": "box", "x": "GencodeGeneRegion", "y": "HPRC256_Stdev", "yScale": "symlog", "color": "Source",
                "topN": 5, "sort": "MotifSize", "dir": "asc", "missing": 1}
    serialized = evaluate_with_settings(index_page, "serializeSearchResultsPlotSettingsList([s])", settings)
    assert serialized == "t:box,x:GencodeGeneRegion,y:HPRC256_Stdev,c:Source,ys:symlog,n:5,m:1,s:MotifSize,d:asc"
    assert_plot_settings_survive_the_url_round_trip(index_page, settings)


def test_plots_from_the_url_that_cant_be_plotted_are_dropped(index_page):
    parsed = index_page.evaluate("parseSearchResultsPlotSettingsList('t:bar,x:NoSuchColumn;t:scatter,x:GencodeGeneRegion,y:HPRC256_Stdev;t:bar,x:Source')")
    assert [p["x"] for p in parsed] == ["Source"]


def test_problems_with_plot_settings(index_page):
    assert find_problem_with_plot_settings(index_page, {}) == "Select an X-axis column."
    assert find_problem_with_plot_settings(index_page, {"type": "box", "x": "Source"}) == "Select a Y-axis column."
    assert "isn't numeric" in find_problem_with_plot_settings(index_page, {"type": "bar", "x": "Source", "y": "GencodeGeneRegion"})
    assert find_problem_with_plot_settings(index_page, {"type": "bar", "x": "Source"}) == ""


# Two filter groups: Motif Size >= 3 (with a disabled Source filter), and chromosome 1 or 2
PLOT_FILTERS = "MotifSize|>=|3|AND;!Source|LIKE|%25Illumina%25|AND;AND;chrom|=|chr1|OR;chrom|=|chr2|OR"


def test_plot_filters_survive_the_url_round_trip(index_page):
    assert_plot_settings_survive_the_url_round_trip(index_page, {"type": "bar", "x": "GencodeGeneRegion", "filters": PLOT_FILTERS})


def test_plot_filters_narrow_the_plot_queries_and_are_named_in_the_caption(index_page):
    settings = {"type": "bar", "x": "GencodeGeneRegion", "filters": PLOT_FILTERS}
    where_clause = evaluate_with_settings(
        index_page, "(window.lastSearchConditions = [\"(UPPER(GencodeGeneName) = 'ATXN1')\"], getSearchResultsPlotWhereClause(s))", settings)
    # The disabled Source filter doesn't apply
    assert where_clause == "WHERE (UPPER(GencodeGeneName) = 'ATXN1') AND MotifSize >= 3 AND (chrom = 'chr1' OR chrom = 'chr2')"
    assert evaluate_with_settings(index_page, "describeSearchResultsPlotLoci(s)", settings) == (
        "the search results where Motif Size ≥ 3 AND (Chromosome = chr1 OR Chromosome = chr2)")


def test_problems_with_plot_filters(index_page):
    assert find_problem_with_plot_settings(index_page, {"type": "bar", "x": "Source", "filters": "MotifSize|>=||AND"}) == (
        "Please enter a value for the Motif Size custom filter")
    # Disabled filters don't apply, so they aren't checked
    assert find_problem_with_plot_settings(index_page, {"type": "bar", "x": "Source", "filters": "!MotifSize|>=||AND"}) == ""


def test_coordinates_can_only_be_scatter_plot_y_axes(index_page):
    for plot_type in ["bar", "box"]:
        assert find_problem_with_plot_settings(index_page, {"type": plot_type, "x": "Source", "y": "start_0based"}) == (
            "Start (0-based) can only be a scatter plot Y-axis.")
    assert find_problem_with_plot_settings(index_page, {"type": "scatter", "x": "MotifSize", "y": "start_0based"}) == ""

    index_page.evaluate("showSearchResultsPlotDialog('Add Plot', {...DEFAULT_SEARCH_RESULTS_PLOT_SETTINGS}, null)")
    index_page.wait_for_selector("#search-results-plot-dialog", state="visible")
    y_menu_offers_start_and_end = """() => ['start_0based', 'end_1based'].map(
        name => !!document.querySelector(`#plot-y-column-dropdown .menu .item[data-value="${name}"]`))"""
    for plot_type, offered in [("bar", False), ("box", False), ("scatter", True)]:
        index_page.click(f"#search-results-plot-dialog .ui.radio.checkbox:has(input[value='{plot_type}'])")
        assert index_page.evaluate(y_menu_offers_start_and_end) == [offered, offered], plot_type


def test_plot_queries_use_the_search_where_clause(index_page):
    where_clause = "WHERE (UPPER(GencodeGeneName) = 'ATXN1')"
    for settings in [
        {"type": "bar", "x": "GencodeGeneRegion", "color": "Source"},
        {"type": "bar", "x": "MotifSize", "xMode": "bins", "xScale": "log"},
        {"type": "scatter", "x": "MotifSize", "y": "HPRC256_Stdev"},
        {"type": "box", "x": "GencodeGeneRegion", "y": "HPRC256_Stdev", "sort": "MotifSize"},
    ]:
        sql = index_page.evaluate(
            "([c, w]) => buildSearchResultsPlotQuery({...DEFAULT_SEARCH_RESULTS_PLOT_SETTINGS, ...c}, COMPLETE_TABLE_ID, w)",
            [settings, where_clause])
        assert where_clause in sql
        assert sql.startswith("WITH base AS (SELECT ")


def test_symlog_axis_labels_prefer_powers_of_ten_and_dont_crowd(index_page):
    assert index_page.evaluate("computeAxisTickValuesForScale(0, 100, 'symlog')") == [0, 1, 2, 5, 10, 20, 50, 100]
    assert index_page.evaluate("computeAxisTickValuesForScale(-10, 10, 'symlog')") == [-10, -5, -2, -1, 0, 1, 2, 5, 10]
    ticks = index_page.evaluate("computeAxisTickValuesForScale(0, 80, 'symlog')")
    assert 1 in ticks and 10 in ticks


def test_log_axis_labels_cover_small_values(index_page):
    assert index_page.evaluate("computeAxisTickValuesForScale(1e-10, 1, 'log')") == [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]


def test_plot_numbers_keep_integers_exact_and_small_values_nonzero(index_page):
    assert index_page.evaluate("[formatPlotNumber(94418421), formatPlotNumber(1e-180), formatPlotNumber(0.000123), formatPlotNumber(1234.567)]") == [
        "94,418,421", "1.00e-180", "0.000123", "1,230"]


def test_sorting_text_categories_by_value_puts_9_before_10(index_page):
    sorted_labels = evaluate_with_settings(
        index_page, "sortPlotCategories(s, ['10', '9', 'X', '2'], {}, {})", {"type": "bar", "x": "chrom", "sort": "value", "dir": "asc"})
    assert sorted_labels == ["2", "9", "10", "X"]


def test_add_plot_link_appears_for_any_number_of_results(index_page):
    do_search(index_page, "chr4:3074876-3074933")
    assert 0 < index_page.evaluate("window.searchResults.total_results") < 5
    index_page.wait_for_selector("#add-search-results-plot-link", state="visible", timeout=10000)
    # The first 10 kb of chr1 are all N's, so no TR loci are there
    index_page.fill("#search-query", "chr1:1-5000")
    index_page.click("#search-button")
    index_page.wait_for_function("window.searchResults.total_results === 0", timeout=30000)
    assert not index_page.is_visible("#add-search-results-plot-link")


def test_a_bad_value_in_a_hidden_field_does_not_block_ok(index_page):
    do_search(index_page, MULTI_PAGE_REGION_QUERY)
    index_page.click("#add-search-results-plot-link")
    index_page.wait_for_selector("#search-results-plot-dialog", state="visible")
    select_dropdown_item(index_page, "#plot-x-column-dropdown", "Source")
    index_page.fill("#plot-top-n-input", "200")
    # A numerical-only x column makes the bar plot a histogram, which hides the number of categories
    select_dropdown_item(index_page, "#plot-x-column-dropdown", "start_0based")
    assert not index_page.is_visible("#plot-top-n-field")
    index_page.click("#search-results-plot-dialog-ok-button")
    wait_for_plots_to_finish_loading(index_page, 1)
    assert index_page.inner_text(".search-results-plot-title") == "Distribution of Start (0-based)"


def click_plot_bar(page, dataset_index, bar_index):
    """Clicks the center of a bar (or box) in the first plot's chart and returns the value it shows."""
    bar = page.evaluate(f"""() => {{
        const chart = {FIRST_PLOT_CHART}
        const element = chart.getDatasetMeta({dataset_index}).data[{bar_index}]
        const {{x, y, base}} = element.getProps(['x', 'y', 'base'], true)
        return {{x, y: (y + base) / 2, value: chart.data.datasets[{dataset_index}].rawValues?.[{bar_index}]}}
    }}""")
    page.locator(".search-results-plot canvas").first.click(position={"x": bar["x"], "y": bar["y"]})
    return bar["value"]


def wait_for_total_search_results(page, num_results):
    """Waits for a search to show num_results results in total."""
    page.wait_for_function(f"window.searchResults && window.searchResults.total_results === {num_results}", timeout=60000)


def click_plot_bar_and_wait_for_its_loci(page, dataset_index, bar_index):
    """Clicks a bar of the first plot (see click_plot_bar), and waits for the search it runs to show exactly the bar's
    loci."""
    wait_for_total_search_results(page, click_plot_bar(page, dataset_index, bar_index))


def get_custom_filters(page):
    return page.evaluate("customFilterGroups.flatMap(g => g.filters.map(f => [f.column, f.operator, f.value]))")


def load_url_as_fresh_page_and_wait_for_plots(page, url, num_plots):
    """Loads url as a fresh page, and waits for its num_plots plots to be drawn."""
    # Going through a blank page makes this a fresh page load, rather than a hash change on the current page
    page.goto("about:blank")
    page.goto(url)
    wait_for_plots_to_finish_loading(page, num_plots)


def open_search_with_plots(page, query, serialized_plots):
    """Loads the page for a search with the given plots in its URL, and waits for the plots to be drawn."""
    url = f"{page.url.split('#')[0]}#showRs=1&q={query}&plots={serialized_plots.replace(':', '%3A').replace(',', '%2C')}"
    load_url_as_fresh_page_and_wait_for_plots(page, url, len(serialized_plots.split(';')))


def test_clicking_a_stacked_bar_segment_filters_to_its_loci(index_page, console_errors):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:bar,x:GencodeGeneRegion,c:MotifSize,n:5")
    # The tallest bar is intron, and the first color is motif size 1
    click_plot_bar_and_wait_for_its_loci(index_page, 0, 0)
    assert get_custom_filters(index_page) == [["GencodeGeneRegion", "=", "intron"], ["MotifSize", "=", "1"]]
    assert index_page.evaluate("GLOBAL_PAGE_STATE.showAdvFilters") == 1
    assert "cf=" in index_page.url
    assert_no_errors(index_page, console_errors, "plots")


def test_clicking_a_histogram_bin_filters_to_its_range(index_page):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:bar,x:MotifSize,xm:bins,b:10")
    click_plot_bar_and_wait_for_its_loci(index_page, 0, 1)
    filters = get_custom_filters(index_page)
    assert [f[:2] for f in filters] == [["MotifSize", ">="], ["MotifSize", "<="]]


def get_plot_bar_index(page, display_label):
    return page.evaluate(f"{FIRST_PLOT_CHART}.data.labels.indexOf({display_label!r})")


def test_clicking_a_bar_whose_label_has_a_quote_filters_to_its_loci(index_page, console_errors):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:bar,x:GencodeGeneRegion")
    click_plot_bar_and_wait_for_its_loci(index_page, 0, get_plot_bar_index(index_page, "3' UTR"))
    assert get_custom_filters(index_page) == [["GencodeGeneRegion", "=", "3' UTR"]]
    assert_no_errors(index_page, console_errors, "plots")


def test_captions_name_only_the_drawn_bars_that_cant_be_clicked(index_page):
    plots_and_unclickable_bars_sentences = [
        ("t:bar,x:GencodeGeneRegion", None),
        # The Missing bars of numeric columns can be clicked
        ("t:bar,x:HPRC256_Stdev,xm:bins,m:1", None),
        ("t:bar,x:GencodeGeneRegion,c:MotifSize,n:4,o:1", 'This works for any bar except for the "Other" bars, since no single filter selects their loci.'),
        ("t:bar,x:KnownDiseaseAssociatedLocus,m:1",
         'This works for any bar except for the "Missing" bars (which also include empty values), since no single filter selects their loci.'),
        ("t:bar,x:KnownDiseaseAssociatedLocus,c:MotifSize,n:4,o:1,m:1",
         'This works for any bar except for the "Other" and "Missing" bars (which also include empty values), since no single filter selects their loci.'),
        ("t:box,x:GencodeGeneRegion,y:MotifSize,n:2,o:1", 'This works for any box except for the "Other" boxes, since no single filter selects their loci.'),
        ("t:bar,x:RepeatMaskerIntervals",
         'This works for any bar except for the "Empty" bars (which include both missing and empty values), since no single filter selects their loci.'),
        ("t:bar,x:KnownDiseaseAssociatedLocus,c:RepeatMaskerIntervals,m:1",
         'This works for any bar except for the "Missing" and "Empty" bars (which include both missing and empty values), since no single filter selects their loci.'),
    ]
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, ";".join(plot for plot, _ in plots_and_unclickable_bars_sentences))
    captions = index_page.locator(".search-results-plot-caption").all_inner_texts()
    for (plot, unclickable_bars_sentence), caption in zip(plots_and_unclickable_bars_sentences, captions):
        shape = "box" if plot.startswith("t:box") else "bar"
        assert f"Click a {shape} to filter the main search results table to only the loci in this {shape} (this adds a custom filter)." in caption, plot
        if unclickable_bars_sentence:
            assert caption.endswith(f"(this adds a custom filter). {unclickable_bars_sentence}"), plot
        else:
            assert "This works for any" not in caption, plot


def test_clicking_a_bar_resets_settings_left_in_the_hidden_advanced_search_panel(index_page):
    # keepCodingLoci is set but doesn't apply, since the advanced search panel is hidden
    url = f"{index_page.url.split('#')[0]}#showRs=1&q={MULTI_PAGE_REGION_QUERY}&keepCodingLoci=1&plots=t%3Abar%2Cx%3AGencodeGeneRegion"
    load_url_as_fresh_page_and_wait_for_plots(index_page, url, 1)
    click_plot_bar_and_wait_for_its_loci(index_page, 0, get_plot_bar_index(index_page, "intron"))
    assert index_page.evaluate("[GLOBAL_PAGE_STATE.showAdvFilters, GLOBAL_PAGE_STATE.keepCodingLoci]") == [1, 0]
    assert not index_page.is_checked("input[name='keepCodingLoci']")


def test_clicking_a_bar_ignores_unsubmitted_edits_and_back_hides_the_panel_again(index_page):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:bar,x:GencodeGeneRegion")
    # An edit to the search box that wasn't searched for doesn't change what the click selects
    index_page.fill("#search-query", "HTT")
    index_page.locator("#search-query").blur()
    click_plot_bar_and_wait_for_its_loci(index_page, 0, get_plot_bar_index(index_page, "intron"))
    assert index_page.input_value("#search-query") == MULTI_PAGE_REGION_QUERY
    assert index_page.is_visible("#advanced-search-form")
    # Back returns to the search before the click, whose advanced search panel was hidden
    index_page.go_back()
    index_page.wait_for_function("GLOBAL_PAGE_STATE.showAdvFilters === 0")
    index_page.wait_for_selector("#advanced-search-form", state="hidden")
    assert index_page.input_value("#search-query") == MULTI_PAGE_REGION_QUERY


def test_add_edit_and_click_a_plot_with_a_filter(index_page, console_errors):
    do_search(index_page, MULTI_PAGE_REGION_QUERY)
    total_results = index_page.evaluate("window.searchResults.total_results")
    index_page.click("#add-search-results-plot-link")
    index_page.wait_for_selector("#search-results-plot-dialog", state="visible")
    select_dropdown_item(index_page, "#plot-x-column-dropdown", "GencodeGeneRegion")

    # "Add filter..." opens the column dialog over the plot dialog, and Escape closes only the column dialog
    open_custom_filter_column_dialog(index_page, "#add-plot-filter-link")
    index_page.keyboard.press("Escape")
    index_page.wait_for_selector("#custom-filter-column-dialog", state="hidden")
    assert index_page.is_visible("#search-results-plot-dialog")

    add_custom_filters_with_dialog(index_page, "#add-plot-filter-link", ["MotifSize"])
    assert index_page.is_visible("#search-results-plot-dialog")

    # OK with an incomplete filter keeps the dialog open and says why
    index_page.click("#search-results-plot-dialog-ok-button")
    assert index_page.inner_text("#search-results-plot-dialog-error") == "Please select an operator for the Motif Size custom filter"
    row = index_page.locator("#plot-filter-rows .custom-filter-row").first
    select_dropdown_item(row, ".custom-filter-op", ">=")
    row.locator(".custom-filter-value").fill("3")
    index_page.click("#search-results-plot-dialog-ok-button")
    wait_for_plots_to_finish_loading(index_page, 1)
    caption_match = re.match(r"Based on ([\d,]+) loci in the search results where Motif Size ≥ 3\.", index_page.inner_text(".search-results-plot-caption"))
    assert caption_match
    assert 0 < int(caption_match.group(1).replace(",", "")) < total_results
    # The filter applies only to the plot
    assert index_page.evaluate("window.searchResults.total_results") == total_results
    assert "f%3AMotifSize" in index_page.url

    # After a reload, the edit dialog starts out with the plot's filter
    load_url_as_fresh_page_and_wait_for_plots(index_page, index_page.url, 1)
    index_page.click(".edit-search-results-plot-link")
    index_page.wait_for_selector("#search-results-plot-dialog.active", state="visible")
    assert index_page.eval_on_selector("#plot-filter-rows .custom-filter-row", """row => [
        $(row).find('.custom-filter-field').dropdown('get value'), $(row).find('.custom-filter-op').dropdown('get value'),
        $(row).find('.custom-filter-value').val()]""") == ["MotifSize", ">=", "3"]
    # The help popups work in the first opening of the dialog after the page loads
    assert index_page.evaluate("""[...document.querySelectorAll('#plot-filter-rows .custom-filter-help-icon, #add-plot-filter-link-container .question')]
        .every(icon => $(icon).data('module-popup'))""")
    # After the column dialog closes, Escape still closes the plot dialog
    open_custom_filter_column_dialog(index_page, "#add-plot-filter-group-link")
    index_page.keyboard.press("Escape")
    index_page.wait_for_selector("#custom-filter-column-dialog", state="hidden")
    index_page.keyboard.press("Escape")
    index_page.wait_for_selector("#search-results-plot-dialog", state="hidden")

    # Clicking a bar keeps the loci that pass both the plot's filter and the bar's filter
    click_plot_bar_and_wait_for_its_loci(index_page, 0, get_plot_bar_index(index_page, "intron"))
    assert get_custom_filters(index_page) == [["MotifSize", ">=", "3"], ["GencodeGeneRegion", "=", "intron"]]
    # Another click on the plot adds the plot's filter again, but the search already has it, so it isn't duplicated
    index_page.evaluate("addCustomFilterGroupsAndSearch([{conjunction: 'AND', filters: [{column: 'MotifSize', operator: '>=', value: '3', enabled: true}]}])")
    assert get_custom_filters(index_page) == [["MotifSize", ">=", "3"], ["GencodeGeneRegion", "=", "intron"]]
    assert_no_errors(index_page, console_errors, "plots")


def test_clicking_a_fractional_histogram_bin_filters_to_exactly_its_loci(index_page):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:bar,x:ReferenceRepeatPurity")
    click_plot_bar_and_wait_for_its_loci(index_page, 0, 9)


def test_clicking_a_box_keeps_only_loci_with_a_y_value(index_page):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:box,x:GencodeGeneRegion,y:HPRC256_Stdev")
    index_page.wait_for_function(FIRST_PLOT_CHART)
    num_loci_in_box = index_page.evaluate(f"{FIRST_PLOT_CHART}.data.datasets[0].boxRows[0].n_y")
    click_plot_bar(index_page, 0, 0)
    wait_for_total_search_results(index_page, num_loci_in_box)
    assert get_custom_filters(index_page)[-1] == ["HPRC256_Stdev", "IS NOT NULL", ""]


def test_a_box_with_no_height_can_be_clicked(index_page):
    # Most intron loci have a purity of 1, so the intron box's 25th and 75th percentiles are both 1
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:box,x:GencodeGeneRegion,y:ReferenceRepeatPurity")
    intron_index = get_plot_bar_index(index_page, "intron")
    assert index_page.evaluate(
        f"(() => {{ const row = {FIRST_PLOT_CHART}.data.datasets[0].boxRows[{intron_index}]; return row.q1 === row.q3 }})()")
    click_plot_bar(index_page, 0, intron_index)
    index_page.wait_for_function("customFilterGroups.length === 1", timeout=60000)


def test_log_histogram_click_filters_of_an_integer_column_use_whole_numbers(index_page):
    # Bin 15 of 30 log bins over 1..25 starts at log10(5), whose inverse rounds to 5.000000000000001
    bins = evaluate_with_settings(
        index_page, "getHistogramBins(s, [{bin_range_lo: 0, bin_range_hi: Math.log10(25), bin_width: Math.log10(25) / 30}])",
        {"type": "bar", "x": "MotifSize", "xMode": "bins", "xScale": "log"})
    assert bins[15]["rawStart"] == 5
    assert all(isinstance(b["rawStart"], int) for b in bins)


def test_symlog_histogram_click_filter_edges_match_the_query(index_page):
    # Bin 15 of 30 symlog bins over 0..63 starts at log10(8) = symlog(7), so 7 belongs to bin 15
    bins = evaluate_with_settings(
        index_page, "getHistogramBins(s, [{bin_range_lo: 0, bin_range_hi: symlogTransform(63), bin_width: symlogTransform(63) / 30}])",
        {"type": "bar", "x": "NsInFlanks", "xMode": "bins", "xScale": "symlog"})
    assert bins[15]["rawStart"] == 7
    # The JavaScript transform matches the query's LOG10(1 + ABS(x)) exactly, and tiny values aren't rounded to 0
    assert index_page.evaluate("symlogTransform(7) === Math.log10(8) && symlogTransform(1e-180) > 0")
    # A non-integer column's edge at symlog(9) is 9, not the 9.000000000000002 that the inverse gives
    assert index_page.evaluate("roundedValueAtOrAfterPlottedEdge(1, 'symlog')") == 9


def test_percent_stacks_end_at_100(index_page):
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:bar,x:GencodeGeneRegion,c:MotifSize,p:1,n:4,o:1")
    assert index_page.evaluate(f"{FIRST_PLOT_CHART}.scales.y.max") == 100


def test_last_integer_histogram_bin_label_stops_at_the_largest_value(index_page):
    bins = evaluate_with_settings(
        index_page, "getHistogramBins(s, [{bin_range_lo: 1, bin_range_hi: 200, bin_width: 7}])", {"type": "bar", "x": "MotifSize", "xMode": "bins"})
    assert bins[-1]["displayLabel"] == "197-200"


def test_other_and_missing_categories_have_no_click_filter(index_page):
    settings = {"type": "bar", "x": "GencodeGeneRegion", "color": "Source"}
    for x_label, color_label in [("__other__", "TRExplorerV2:HipSTRCatalog"), ("intron", "__missing__")]:
        assert evaluate_with_settings(
            index_page, f"getCustomFiltersForClickedPlotElement(s, {{xLabel: '{x_label}'}}, '{color_label}')", settings) is None
    # The Missing category of a numeric column is exactly the loci with no value
    numeric_missing = evaluate_with_settings(
        index_page, "getCustomFiltersForClickedPlotElement(s, {xLabel: 'intron'}, '__missing__')", {"type": "bar", "x": "GencodeGeneRegion", "color": "MotifSize"})
    assert [[f["column"], f["operator"]] for f in numeric_missing] == [["GencodeGeneRegion", "="], ["MotifSize", "IS NULL"]]
    # The first bin of a log histogram keeps only positive values, and has no lower bound otherwise
    first_log_bin = evaluate_with_settings(
        index_page,
        "getCustomFiltersForClickedPlotElement(s, {xLabel: '0', rawStart: 0.04, rawEnd: 0.050200000000000001, isFirstBin: true, isLastBin: false, isIntegerBins: false}, '')",
        {"type": "bar", "x": "HPRC256_Stdev", "xScale": "log"})
    assert [[f["operator"], f["value"]] for f in first_log_bin] == [[">", "0"], ["<", "0.0502"]]


def test_empty_or_not_columns_are_two_categories_and_only_not_empty_can_be_clicked(index_page):
    """A list column such as PfamDomains is plotted as Empty (missing or blank) or Not empty. A click on Not empty adds a
    filter for values of at least one character; no single filter selects the Empty loci. Such a column can't be a
    numerical axis."""
    settings = {"type": "bar", "x": "PfamDomains", "color": "MobiDBLiteDisorderedRegions"}
    assert index_page.evaluate("plotCategoryExpression(SEARCH_RESULTS_PLOT_COLUMNS_BY_NAME.PfamDomains)") == \
        "IF(IFNULL(PfamDomains, '') = '', 'Empty', 'Not empty')"
    not_empty = evaluate_with_settings(
        index_page, "getCustomFiltersForClickedPlotElement(s, {xLabel: 'Not empty'}, 'Not empty')", settings)
    assert [[f["column"], f["operator"], f["value"]] for f in not_empty] == [
        ["PfamDomains", "LIKE", "_%"], ["MobiDBLiteDisorderedRegions", "LIKE", "_%"]]
    assert evaluate_with_settings(
        index_page, "getCustomFiltersForClickedPlotElement(s, {xLabel: 'Empty'}, 'Not empty')", settings) is None
    assert index_page.evaluate("""() => [
        canColumnBeCategoricalPlotAxis(SEARCH_RESULTS_PLOT_COLUMNS_BY_NAME.PfamDomains),
        canColumnBeNumericalPlotAxis(SEARCH_RESULTS_PLOT_COLUMNS_BY_NAME.PfamDomains),
        isHistogramPlot({type: 'bar', x: 'PfamDomains', xMode: 'bins'})]""") == [True, False, False]


def test_small_scatter_plot_is_drawn_as_points(index_page):
    # The heatmap query runs first, and finds few enough loci for the plot to show each one
    open_search_with_plots(index_page, MULTI_PAGE_REGION_QUERY, "t:scatter,x:MotifSize,y:HPRC256_Stdev")
    assert index_page.evaluate(f"{FIRST_PLOT_CHART}.config.type") == "scatter"
    assert "Based on" in index_page.inner_text(".search-results-plot-caption")


def test_large_scatter_plot_is_drawn_as_a_heatmap(index_page):
    open_search_with_plots(index_page, "chr21:1-46700000", "t:scatter,x:HPRC256_Stdev,y:AoU1_Stdev,xs:symlog,ys:symlog")
    assert index_page.evaluate(f"{FIRST_PLOT_CHART}.config.type") == "matrix"
    assert "Each cell's color shows how many" in index_page.inner_text(".search-results-plot-caption")


def test_add_reload_edit_and_remove_plots(index_page, console_errors):
    do_search(index_page, MULTI_PAGE_REGION_QUERY)
    index_page.click("#add-search-results-plot-link")
    index_page.wait_for_selector("#search-results-plot-dialog", state="visible")

    # Clicking OK without an x-axis column keeps the dialog open and says why
    index_page.click("#search-results-plot-dialog-ok-button")
    index_page.wait_for_selector("#search-results-plot-dialog-error", state="visible")
    assert index_page.is_visible("#search-results-plot-dialog")

    select_dropdown_item(index_page, "#plot-x-column-dropdown", "GencodeGeneRegion")
    select_dropdown_item(index_page, "#plot-color-column-dropdown", "MotifSize")
    index_page.fill("#plot-top-n-input", "5")
    index_page.click("#search-results-plot-dialog-ok-button")
    wait_for_plots_to_finish_loading(index_page, 1)
    assert index_page.is_visible(".search-results-plot canvas")
    assert "plots=t%3Abar%2Cx%3AGencodeGeneRegion%2Cc%3AMotifSize%2Cn%3A5" in index_page.url
    assert re.match(r"Based on [\d,]+ loci in the search results", index_page.inner_text(".search-results-plot-caption"))

    # Reloading the page shows the same plot
    load_url_as_fresh_page_and_wait_for_plots(index_page, index_page.url, 1)
    assert index_page.inner_text(".search-results-plot-title") == "Number of loci by Gencode Gene Region, colored by Motif Size"

    # The edit dialog starts out with the plot's settings
    index_page.click(".edit-search-results-plot-link")
    index_page.wait_for_selector("#search-results-plot-dialog", state="visible")
    assert index_page.eval_on_selector("#plot-x-column-dropdown", "e => $(e).dropdown('get value')") == "GencodeGeneRegion"
    assert index_page.eval_on_selector("#plot-color-column-dropdown", "e => $(e).dropdown('get value')") == "MotifSize"
    assert index_page.input_value("#plot-top-n-input") == "5"
    index_page.check("#plot-percent-checkbox", force=True)
    index_page.click("#search-results-plot-dialog-ok-button")
    wait_for_plots_to_finish_loading(index_page, 1)
    assert "p%3A1" in index_page.url

    # The duplicate dialog starts out with the plot's settings, and adds a new plot without changing the first one
    index_page.click(".duplicate-search-results-plot-link")
    index_page.wait_for_selector("#search-results-plot-dialog", state="visible")
    assert index_page.inner_text("#search-results-plot-dialog-title") == "Duplicate Plot"
    assert index_page.eval_on_selector("#plot-color-column-dropdown", "e => $(e).dropdown('get value')") == "MotifSize"
    assert index_page.input_value("#plot-top-n-input") == "5"
    index_page.fill("#plot-top-n-input", "3")
    index_page.click("#search-results-plot-dialog-ok-button")
    wait_for_plots_to_finish_loading(index_page, 2)
    assert [settings["topN"] for settings in index_page.evaluate("getSearchResultsPlotSettingsList()")] == [5, 3]
    index_page.locator(".remove-search-results-plot-link").nth(1).click()
    assert index_page.locator(".search-results-plot").count() == 1

    # Going to the next results page doesn't rerun the plot query: the only query sent is the results table's
    queries_sent = []
    record_query = lambda request: queries_sent.append(request.url) if "query_db" in request.url else None
    index_page.on("request", record_query)
    click_next_page(index_page)
    # A plot that reran its query would still be loading
    wait_for_plots_to_finish_loading(index_page, 1)
    index_page.remove_listener("request", record_query)
    assert index_page.evaluate("GLOBAL_PAGE_STATE.currentPage") == 2
    assert len(queries_sent) == 1

    index_page.click(".remove-search-results-plot-link")
    assert index_page.locator(".search-results-plot").count() == 0
    assert "plots=" not in index_page.url
    assert index_page.is_visible("#add-search-results-plot-link")

    assert_no_errors(index_page, console_errors, "plots")
