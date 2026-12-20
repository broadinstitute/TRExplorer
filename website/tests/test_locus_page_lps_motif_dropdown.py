"""Page tests of the Motif dropdown of the locus page's HPRC256 and Asm305 LPS charts (allele histogram and genotype
heatmap), which shows the LPS of a motif of the interval's TRGT record other than the catalog motif.

The lookup service's answers are those of the example locus's per-locus fixtures (fixtures/hprc256/ and
fixtures/asm305/), with a motifLps field added to each interval from the hand-written values below
(OTHER_MOTIFS_BY_HPRC256_INTERVAL and OTHER_ASM305_MOTIFS). The catalog motif's values (each entry's lps field) are left
as they are, so the catalog rows still match the per-sample data. Every request is answered locally as in
test_locus_page_asm305_allele_sequences.py; nothing reaches the live site.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_lps_motif_dropdown.py -q
"""

import copy

import pytest

from record_hprc256_locus_page_fixtures import EXAMPLE_LOCUS_ID, build_locus_page_recording_path
from test_locus_page_asm305_allele_sequences import ASM305_SOURCE, open_locus_page  # noqa: F401 (open_locus_page is a fixture)
from test_locus_page_asm305_charts import (
    ASM305_POPULATION_AND_SEX_FILTERS, count_histogram_by_hand, open_locus_page_and_wait_for_both_selections,
    parse_asm305_genomes)
from test_locus_page_hprc256_sample_selection import (
    ASM305_FIXTURES_BY_LOCUS_ID, LOCUS_FIXTURES_BY_LOCUS_ID, LOCUS_PAGE_CHARTS, POPULATION_AND_SEX_FILTERS,
    assert_no_unexpected_requests_and_no_errors, build_genotype_cell_labeler, click_data_point,
    find_differences_between_chart_and_expected_value,
    find_expected_chart_value, find_service_interval_data, find_service_intervals, list_lps_alleles_in_panel_order,
    parse_allele_sizes, parse_samples_of_interval, read_chart, read_highlighted_data_points, read_recorded_row, read_selection, select_interval_above_the_charts,
    wait_for_chart_to_show_expected_value)

# The example locus's two HPRC256 intervals, narrowest (the default) first
STANDALONE_INTERVAL, VARIATION_CLUSTER_INTERVAL = find_service_intervals(EXAMPLE_LOCUS_ID)

# The other motifs of each HPRC256 interval and of the Asm305 interval, in the order motifLps lists them, each (motif,
# is_catalog, ref_lps, the seed of its LPS values in build_lps_cells_of_other_motif). The variation cluster has another
# catalog locus's motif. CT is at both HPRC256 intervals, CCCTCT only at the standalone one.
OTHER_MOTIFS_BY_HPRC256_INTERVAL = {
    STANDALONE_INTERVAL: [("CT", 0, 2, 3), ("CCCTCT", 0, 1, 5)],
    VARIATION_CLUSTER_INTERVAL: [("AAAG", 1, 4, 7), ("CT", 0, 3, 11)],
}
OTHER_ASM305_MOTIFS = [("TC", 0, 2, 13), ("CCCCT", 0, 1, 17)]

# The Motif dropdown options of each HPRC256 interval and of the Asm305 interval, as (value, label)
EXPECTED_HPRC256_MOTIF_OPTIONS_BY_INTERVAL = {
    STANDALONE_INTERVAL: [("", "CCCTT (5bp, catalog)"), ("CT", "CT (2bp)"), ("CCCTCT", "CCCTCT (6bp)")],
    VARIATION_CLUSTER_INTERVAL: [("", "CCCTT (5bp, catalog)"), ("AAAG", "AAAG (4bp, catalog, other locus)"),
                                 ("CT", "CT (2bp)")],
}
EXPECTED_ASM305_MOTIF_OPTIONS = [("", "CCCTT (5bp, catalog)"), ("TC", "TC (2bp)"), ("CCCCT", "CCCCT (5bp)")]

# The chart kinds of each dataset's LPS charts, which share its Motif dropdown, and what each draws
HPRC256_LPS_CHART_TYPE_BY_CHART_KIND = {"allele": "bars", "biallelic": "genotypeCells"}
ASM305_LPS_CHART_TYPE_BY_CHART_KIND = {"asm305Allele": "bars", "asm305Biallelic": "genotypeCells"}

# Functions the tests call in the page, added with add_script_tag after the page has loaded
LPS_MOTIF_TEST_HELPERS_JS = """
window.lpsMotifTestHelpers = {
    findControls: (chartKind) => document.querySelector(
        `#locus-page-polymorphism-data .hprc256-stratum-controls[data-chart-kind="${chartKind}"]`),

    // The Motif dropdown in a chart's Population/Sex row: {value, options: [[value, label]]}, or null when it has none
    readMotifDropdown: (chartKind) => {
        const select = lpsMotifTestHelpers.findControls(chartKind).querySelector('.lps-motif-select')
        return select ? {value: select.value, options: [...select.options].map(option => [option.value, option.text])} : null
    },

    // The bar of an allele histogram colored as the reference allele (its allele size, or null) and its legend text
    readReferenceAlleleMarker: (chartKind) => {
        const chart = Chart.getChart(lpsMotifTestHelpers.findControls(chartKind).parentElement.querySelector('canvas'))
        const index = chart.data.datasets[0].backgroundColor.indexOf('rgba(255, 165, 0, 0.7)')
        return {
            barAlleleSize: index >= 0 ? chart.data.labels[index] : null,
            legendText: chart.config.options.plugins.legend.display
                ? chart.config.options.plugins.legend.labels.generateLabels(chart)[0].text : null,
        }
    },

    // The [r, g, b] color drawn in the middle of an allele histogram's bar for an allele size, just above the x-axis
    readColorAtBottomOfBar: (chartKind, alleleSize) => {
        const canvas = lpsMotifTestHelpers.findControls(chartKind).parentElement.querySelector('canvas')
        const chart = Chart.getChart(canvas)
        const bar = chart.getDatasetMeta(0).data[chart.data.labels.indexOf(alleleSize)]
        const {x, base} = bar.getProps(['x', 'base'], true)
        const pixel = canvas.getContext('2d').getImageData(
            Math.round(x * chart.currentDevicePixelRatio), Math.round((base - 2) * chart.currentDevicePixelRatio), 1, 1).data
        return [pixel[0], pixel[1], pixel[2]]
    },

    readSubtitle: (chartKind) =>
        lpsMotifTestHelpers.findControls(chartKind).parentElement.querySelector('.chart-subtitle').textContent,
}
"""


def build_lps_cells_of_other_motif(num_samples, seed):
    """Returns made-up LPS values of another motif, one per sample in code order: diploid values from 0 to 5, some not
    called (".,."), some with no value ("."), some partially called ("2,."), and one sample (the one whose code is the
    seed) with a unique allele of 40 + seed, whose bar has a count of 1."""
    cells = []
    for sample_index in range(num_samples):
        if sample_index == seed:
            cells.append(f"{40 + seed},{seed % 4}")
        elif sample_index % 17 == 5:
            cells.append(".,.")
        elif sample_index % 19 == 8:
            cells.append(".")
        elif sample_index % 23 == 7:
            cells.append(f"{sample_index * seed % 3},.")
        else:
            cells.append(f"{sample_index * seed % 4},{(sample_index + seed) % 6}")
    return cells


def build_motif_lps(other_motifs, num_samples):
    """Returns the motifLps field of an interval with the given other motifs (see OTHER_MOTIFS_BY_HPRC256_INTERVAL)."""
    return ";".join(f"{motif}|{is_catalog}|{ref_lps}|{' '.join(build_lps_cells_of_other_motif(num_samples, seed))}"
                    for motif, is_catalog, ref_lps, seed in other_motifs)


def build_hprc256_response_with_other_motifs():
    """Returns the example locus's HPRC256 lookup service answer with each interval's motifLps added."""
    response = copy.deepcopy(LOCUS_FIXTURES_BY_LOCUS_ID[EXAMPLE_LOCUS_ID]["serviceResponse"])
    for interval_data in response["intervals"]:
        interval_data["motifLps"] = build_motif_lps(
            OTHER_MOTIFS_BY_HPRC256_INTERVAL[interval_data["interval"]], len(response["sampleIdsInCodeOrder"]))
    return response


def build_asm305_response_with_other_motifs():
    """Returns the example locus's Asm305 lookup service answer with its interval's motifLps added."""
    response = copy.deepcopy(ASM305_FIXTURES_BY_LOCUS_ID[EXAMPLE_LOCUS_ID]["serviceResponse"])
    [interval_data] = response["intervals"]
    interval_data["motifLps"] = build_motif_lps(OTHER_ASM305_MOTIFS, len(response["sampleIdsInCodeOrder"]))
    return response


def build_hprc256_response_without_other_motifs():
    """Returns the example locus's HPRC256 lookup service answer with an empty motifLps at each interval, as the lookup
    service sends for a record with only the catalog motif."""
    response = copy.deepcopy(LOCUS_FIXTURES_BY_LOCUS_ID[EXAMPLE_LOCUS_ID]["serviceResponse"])
    for interval_data in response["intervals"]:
        interval_data["motifLps"] = ""
    return response


def find_seed_of_other_motif(other_motifs, motif):
    """Returns the seed of a motif's made-up LPS values among other motifs (see OTHER_MOTIFS_BY_HPRC256_INTERVAL)."""
    return next(seed for other_motif, _, _, seed in other_motifs if other_motif == motif)


def count_expected_lps_histogram(samples, seed, chart_type, population, sex):
    """Returns the histogram an LPS chart showing a motif's made-up values should show for a Population and Sex filter,
    counted here from the values and the samples' populations and sexes (see count_histogram_by_hand)."""
    cells = build_lps_cells_of_other_motif(len(samples), seed)
    return count_histogram_by_hand(
        [{**sample, "lps": parse_allele_sizes(cell)} for sample, cell in zip(samples, cells)],
        "lps", chart_type, population, sex)


def open_example_locus_page(open_locus_page, extra_url_parameters="", hprc256_response=None, asm305_response=None,
                            **open_locus_page_options):
    """Opens the example locus page with the given lookup service answers (by default those with other motifs) and waits
    for both sample selections. Returns (page, events)."""
    page, events = open_locus_page_and_wait_for_both_selections(
        open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}{extra_url_parameters}",
        lookup_service_response_overrides={
            (EXAMPLE_LOCUS_ID, ""): hprc256_response or build_hprc256_response_with_other_motifs(),
            (EXAMPLE_LOCUS_ID, ASM305_SOURCE): asm305_response or build_asm305_response_with_other_motifs(),
        }, **open_locus_page_options)
    page.add_script_tag(content=LPS_MOTIF_TEST_HELPERS_JS)
    return page, events


def read_motif_dropdown(page, chart_kind):
    """Returns the Motif dropdown of a chart (see readMotifDropdown in LPS_MOTIF_TEST_HELPERS_JS), with its options as
    (value, label)."""
    dropdown = page.evaluate("(kind) => lpsMotifTestHelpers.readMotifDropdown(kind)", chart_kind)
    return dropdown and {"value": dropdown["value"], "options": [tuple(option) for option in dropdown["options"]]}


def read_reference_allele_marker(page, chart_kind):
    """Returns the allele size of an allele histogram's reference allele bar and its legend text."""
    return page.evaluate("(kind) => lpsMotifTestHelpers.readReferenceAlleleMarker(kind)", chart_kind)


def pick_motif(page, chart_kind, motif):
    """Picks a motif ('' for the catalog motif) in the Motif dropdown of a chart's Population/Sex row."""
    page.locator(f'#locus-page-polymorphism-data .hprc256-stratum-controls[data-chart-kind="{chart_kind}"] '
                 '.lps-motif-select').select_option(motif)


def read_url_hash(page):
    return page.evaluate("() => decodeURIComponent(window.location.hash)")


def wait_for_lps_charts_to_show(page, chart_type_by_chart_kind, expected_value_by_chart_kind):
    """Waits until each LPS chart of a dataset shows its expected histogram."""
    for chart_kind, chart_type in chart_type_by_chart_kind.items():
        wait_for_chart_to_show_expected_value(
            page, LOCUS_PAGE_CHARTS, chart_kind, chart_type, expected_value_by_chart_kind[chart_kind])


def wait_for_hprc256_lps_charts_to_show_other_motif(page, samples, seed):
    """Waits until both HPRC256 LPS charts show, for all samples, the histogram counted here from the samples' LPS
    values of the other motif built from seed (see build_lps_cells_of_other_motif)."""
    wait_for_lps_charts_to_show(page, HPRC256_LPS_CHART_TYPE_BY_CHART_KIND, {
        chart_kind: count_expected_lps_histogram(samples, seed, chart_type, "", "")
        for chart_kind, chart_type in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND.items()})


def find_differences_between_every_population_and_sex_view_and_hand_count(
        page, chart_type_by_chart_kind, population_and_sex_filters, samples, seed):
    """Returns the differences between each Population and Sex view of a dataset's LPS charts and the histogram counted
    here from the samples' LPS values of the other motif built from seed (see build_lps_cells_of_other_motif)."""
    differences = []
    for chart_kind, chart_type in chart_type_by_chart_kind.items():
        for population, sex in population_and_sex_filters:
            reading = page.evaluate(
                "([container, kind, population, sex]) => hprc256PageTestHelpers.setFilterAndReadChart(container, kind, population, sex)",
                [LOCUS_PAGE_CHARTS, chart_kind, population, sex])
            differences += find_differences_between_chart_and_expected_value(
                f"{chart_kind} {population} {sex}", reading, chart_type,
                count_expected_lps_histogram(samples, seed, chart_type, population, sex))
    return differences


def test_the_dropdown_is_shown_with_the_catalog_motif_selected_and_the_charts_show_the_catalog_values(open_locus_page):
    """Both datasets' LPS charts get a Motif dropdown listing the catalog motif (selected) and the interval's other
    motifs in their order, with the catalog motifs labeled as such and the discovered motifs shown without a label. The
    charts, their reference allele and their subtitles stay
    those of the catalog motif, and no other chart gets a dropdown."""
    page, events = open_example_locus_page(open_locus_page)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    for chart_kind, chart_type in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND.items():
        assert read_motif_dropdown(page, chart_kind) == {
            "value": "", "options": EXPECTED_HPRC256_MOTIF_OPTIONS_BY_INTERVAL[STANDALONE_INTERVAL]}
        assert not find_differences_between_chart_and_expected_value(chart_kind, read_chart(page, chart_kind), chart_type,
            find_expected_chart_value(EXAMPLE_LOCUS_ID, chart_kind, STANDALONE_INTERVAL, "", ""))
    for chart_kind in ASM305_LPS_CHART_TYPE_BY_CHART_KIND:
        assert read_motif_dropdown(page, chart_kind) == {"value": "", "options": EXPECTED_ASM305_MOTIF_OPTIONS}
    for chart_kind in ["totalLengthAllele", "totalLengthBiallelic", "purity", "methylation", "asm305TotalLengthAllele",
                       "asm305TotalLengthBiallelic"]:
        if page.evaluate("(kind) => !!lpsMotifTestHelpers.findControls(kind)", chart_kind):
            assert read_motif_dropdown(page, chart_kind) is None, chart_kind
    assert read_reference_allele_marker(page, "allele")["barAlleleSize"] == catalog_row["HPRC256_ReferenceLPSRepeatCount"]
    assert "longest pure stretch" not in page.evaluate("() => lpsMotifTestHelpers.readSubtitle('allele')")
    assert "longest pure stretch of the catalog motif" in page.evaluate(
        "() => lpsMotifTestHelpers.readSubtitle('asm305Allele')")
    assert "lpsmotif" not in read_url_hash(page)
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_dropdown_is_not_shown_without_other_motifs(open_locus_page):
    """An interval whose motifLps is empty (HPRC256 here), or whose lookup service answer has no motifLps field at all
    (Asm305 here), gets no Motif dropdown."""
    asm305_response_without_motif_lps = copy.deepcopy(ASM305_FIXTURES_BY_LOCUS_ID[EXAMPLE_LOCUS_ID]["serviceResponse"])
    for interval_data in asm305_response_without_motif_lps["intervals"]:
        interval_data.pop("motifLps", None)
    page, events = open_example_locus_page(
        open_locus_page, hprc256_response=build_hprc256_response_without_other_motifs(),
        asm305_response=asm305_response_without_motif_lps)
    assert page.locator(".lps-motif-select").count() == 0
    assert_no_unexpected_requests_and_no_errors(events)


def test_picking_a_motif_draws_both_charts_of_its_dataset_with_its_values_reference_allele_and_subtitle(
        open_locus_page):
    """Picking a discovered motif in one of the HPRC256 LPS charts' dropdowns sets the other copy, draws the allele
    histogram and the genotype heatmap from that motif's values with its reference LPS marked, names it in their
    subtitles, keeps it in the URL, and leaves the Asm305 charts alone. Picking the catalog motif again goes back to the
    catalog values."""
    page, events = open_example_locus_page(open_locus_page)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL)
    seed = find_seed_of_other_motif(OTHER_MOTIFS_BY_HPRC256_INTERVAL[STANDALONE_INTERVAL], "CT")

    pick_motif(page, "biallelic", "CT")
    wait_for_hprc256_lps_charts_to_show_other_motif(page, samples, seed)
    assert read_motif_dropdown(page, "allele")["value"] == "CT"
    assert read_reference_allele_marker(page, "allele") == {"barAlleleSize": 2, "legendText": "Ref. Allele: 2 repeats"}
    for chart_kind in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND:
        assert page.evaluate("(kind) => lpsMotifTestHelpers.readSubtitle(kind)", chart_kind).endswith(
            "each allele's LPS is the longest pure stretch of CT, a motif that strict-lps discovered in these alleles, "
            "counting only copies outside every copy of a catalog motif.")
    assert "hprc256lpsmotif=CT" in read_url_hash(page)
    assert read_motif_dropdown(page, "asm305Allele")["value"] == ""
    assert not find_differences_between_chart_and_expected_value(
        "asm305Allele", read_chart(page, "asm305Allele"), "bars", catalog_row["Asm305_AlleleHistogram"])

    pick_motif(page, "allele", "")
    wait_for_lps_charts_to_show(page, HPRC256_LPS_CHART_TYPE_BY_CHART_KIND, {
        chart_kind: find_expected_chart_value(EXAMPLE_LOCUS_ID, chart_kind, STANDALONE_INTERVAL, "", "")
        for chart_kind in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND})
    assert read_reference_allele_marker(page, "allele")["barAlleleSize"] == catalog_row["HPRC256_ReferenceLPSRepeatCount"]
    assert "longest pure stretch" not in page.evaluate("() => lpsMotifTestHelpers.readSubtitle('allele')")
    assert "hprc256lpsmotif" not in read_url_hash(page)
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_reference_lps_outside_the_samples_range_is_still_marked(open_locus_page):
    """A picked motif whose reference LPS (60) is larger than every sample's (the largest is 40 + seed) gets an allele
    histogram axis that reaches it, and its empty reference bar gets a visible orange mark. The genotype heatmap keeps
    the samples' range, which its color scale was computed for."""
    response = build_hprc256_response_with_other_motifs()
    num_samples = len(response["sampleIdsInCodeOrder"])
    for interval_data in response["intervals"]:
        if interval_data["interval"] == STANDALONE_INTERVAL:
            interval_data["motifLps"] = build_motif_lps([("CT", 0, 60, 3)], num_samples)
    page, events = open_example_locus_page(open_locus_page, "&hprc256lpsmotif=CT", hprc256_response=response)
    assert read_reference_allele_marker(page, "allele") == {"barAlleleSize": 60, "legendText": "Ref. Allele: 60 repeats"}
    assert page.evaluate("() => lpsMotifTestHelpers.readColorAtBottomOfBar('allele', 60)") == [255, 165, 0]
    # The heatmap's labels are sizes or, when it bins them, ranges such as "45-48"
    assert max(int(str(label).split("-")[-1]) for label in read_chart(page, "biallelic")["xLabels"]) < 60
    assert_no_unexpected_requests_and_no_errors(events)


def test_allele_histograms_widen_their_axis_to_include_the_reference_allele(open_locus_page):
    """Every allele histogram (the shared buildAlleleSizeHistogramBars, also used by the catalog motif's charts and the
    results table's small charts) widens its axis to include a reference allele size outside the samples' range, and
    keeps one empty size on each side of the samples' range otherwise."""
    page, events = open_example_locus_page(open_locus_page)
    read_axis = "([ref]) => { const {xLabels} = buildAlleleSizeHistogramBars([{size: 5, count: 2}, {size: 7, count: 1}], ref, 5, 7); return [xLabels[0], xLabels[xLabels.length - 1]] }"
    assert page.evaluate(read_axis, [20]) == [4, 20]
    assert page.evaluate(read_axis, [1]) == [1, 8]
    assert page.evaluate(read_axis, [6]) == [4, 8]
    assert page.evaluate(read_axis, [None]) == [4, 8]
    assert_no_unexpected_requests_and_no_errors(events)


@pytest.mark.parametrize("motif", ["CT", "CCCTCT"])
def test_every_population_and_sex_view_of_an_hprc256_motif_equals_a_hand_count(open_locus_page, motif):
    """With another motif picked, every Population and Sex view of both HPRC256 LPS charts shows that motif's values
    of the samples in the view."""
    page, events = open_example_locus_page(open_locus_page, f"&hprc256lpsmotif={motif}")
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL)
    seed = find_seed_of_other_motif(OTHER_MOTIFS_BY_HPRC256_INTERVAL[STANDALONE_INTERVAL], motif)
    assert not find_differences_between_every_population_and_sex_view_and_hand_count(
        page, HPRC256_LPS_CHART_TYPE_BY_CHART_KIND, POPULATION_AND_SEX_FILTERS, samples, seed)
    assert_no_unexpected_requests_and_no_errors(events)


def test_every_population_and_sex_view_of_an_asm305_motif_equals_a_hand_count(open_locus_page):
    """The Asm305 LPS charts' Motif dropdown works like the HPRC256 one: with a discovered motif picked (and kept in the
    URL), every Population and Sex view shows its values and its reference LPS is marked."""
    page, events = open_example_locus_page(open_locus_page, "&asm305lpsmotif=TC")
    genomes = parse_asm305_genomes(EXAMPLE_LOCUS_ID)
    seed = find_seed_of_other_motif(OTHER_ASM305_MOTIFS, "TC")
    assert read_motif_dropdown(page, "asm305Biallelic")["value"] == "TC"
    assert read_reference_allele_marker(page, "asm305Allele") == {
        "barAlleleSize": 2, "legendText": "Ref. Allele: 2 repeats"}
    assert "longest pure stretch of TC, a motif that strict-lps discovered" in page.evaluate(
        "() => lpsMotifTestHelpers.readSubtitle('asm305Allele')")
    assert not find_differences_between_every_population_and_sex_view_and_hand_count(
        page, ASM305_LPS_CHART_TYPE_BY_CHART_KIND, ASM305_POPULATION_AND_SEX_FILTERS, genomes, seed)
    assert "asm305lpsmotif=TC" in read_url_hash(page)
    assert_no_unexpected_requests_and_no_errors(events)


def test_sample_selection_and_the_panel_follow_the_picked_motif(open_locus_page):
    """With another motif picked, clicking the bar of a sample's unique allele of that motif selects the sample,
    highlights the bar, and the panel's LPS column (named with the motif) lists the sample's values of that motif.
    Picking the catalog motif again keeps the selection and shows its catalog LPS values."""
    page, events = open_example_locus_page(open_locus_page, "&hprc256lpsmotif=CT")
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL)
    seed = find_seed_of_other_motif(OTHER_MOTIFS_BY_HPRC256_INTERVAL[STANDALONE_INTERVAL], "CT")
    sample_id = samples[seed]["sampleId"]
    cell = build_lps_cells_of_other_motif(len(samples), seed)[seed]

    assert click_data_point(page, "allele", 40 + seed) == 1
    page.wait_for_function("(sampleId) => hprc256PageTestHelpers.readSelection().selectedSampleIds.join() === sampleId",
                           arg=sample_id, timeout=5000)
    assert (40 + seed, 1) in read_highlighted_data_points(page, "allele")
    # The sample's genotype cell of the motif: its unique allele (40 + seed) and its other allele (seed % 4)
    find_label = build_genotype_cell_labeler(read_chart(page, "biallelic")["xLabels"])
    assert read_highlighted_data_points(page, "biallelic") == [(find_label(40 + seed), find_label(seed % 4), 1)]
    selection = read_selection(page)
    lps_column = next(index for index, header in enumerate(selection["panelHeaders"]) if header.startswith("LPS alleles"))
    assert selection["panelHeaders"][lps_column].startswith("LPS alleles (CT)")
    # The panel lists the motif's values in the order of the sample's allele sequences: by length, then by the catalog
    # motif's LPS, as the allele sequences table orders them
    sample = samples[seed]
    sequence_lengths = [len(record.split("|")[0]) for record in find_service_interval_data(
        EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL)["uniqueAlleles"].split(";")]
    alleles = zip([sequence_lengths[row_id] for row_id in sample["alleleSequenceRowIds"]], sample["lps"][0],
                  [int(value) for value in cell.split(",")])
    assert [int(value) for value in selection["panelRows"][0][lps_column].split(", ")] == [
        motif_lps for _, _, motif_lps in sorted(alleles, key=lambda allele: allele[:2])]

    pick_motif(page, "allele", "")
    page.wait_for_function(
        "(lpsColumn) => document.querySelectorAll('#hprc256-selected-samples-table th')[lpsColumn]?.innerText"
        ".split('\\n')[0] === 'LPS alleles'", arg=lps_column, timeout=5000)
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == [sample_id]
    assert [int(value) for value in selection["panelRows"][0][lps_column].split(", ")] == list_lps_alleles_in_panel_order(
        EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL, sample)
    assert_no_unexpected_requests_and_no_errors(events)


def test_an_asm305_genome_selected_in_the_url_is_highlighted_in_the_picked_motifs_bar(open_locus_page):
    """A genome selected through asm305ssi, with an Asm305 motif picked through asm305lpsmotif, is highlighted in the bar
    of its unique allele of that motif, and the Asm305 panel's LPS column is named with the motif."""
    genomes = parse_asm305_genomes(EXAMPLE_LOCUS_ID)
    seed = find_seed_of_other_motif(OTHER_ASM305_MOTIFS, "CCCCT")
    genome_id = genomes[seed]["sampleId"]
    page, events = open_example_locus_page(open_locus_page, f"&asm305lpsmotif=CCCCT&asm305ssi={genome_id}")
    assert (40 + seed, 1) in read_highlighted_data_points(page, "asm305Allele")
    selection = page.evaluate("() => hprc256PageTestHelpers.readSelection(ASM305_PER_SAMPLE_DATASET)")
    assert selection["selectedSampleIds"] == [genome_id]
    assert "LPS alleles (CCCCT)" in selection["panelHeaders"]
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_picked_motifs_are_restored_from_the_url_on_reload(open_locus_page):
    """Both datasets' picked motifs are kept in the URL and restored when the page is reloaded."""
    page, events = open_example_locus_page(open_locus_page)
    pick_motif(page, "allele", "CCCTCT")
    pick_motif(page, "asm305Allele", "CCCCT")
    page.wait_for_function("() => decodeURIComponent(window.location.hash).includes('hprc256lpsmotif=CCCTCT') "
                           "&& decodeURIComponent(window.location.hash).includes('asm305lpsmotif=CCCCT')", timeout=5000)
    page.reload()
    page.wait_for_function("() => typeof ASM305_SAMPLE_SELECTION_STATE !== 'undefined' "
                           "&& ASM305_SAMPLE_SELECTION_STATE.isInitialized && HPRC256_SAMPLE_SELECTION_STATE.isInitialized",
                           timeout=30000)
    page.add_script_tag(content=LPS_MOTIF_TEST_HELPERS_JS)
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL)
    seed = find_seed_of_other_motif(OTHER_MOTIFS_BY_HPRC256_INTERVAL[STANDALONE_INTERVAL], "CCCTCT")
    wait_for_hprc256_lps_charts_to_show_other_motif(page, samples, seed)
    for chart_kind in [*HPRC256_LPS_CHART_TYPE_BY_CHART_KIND, *ASM305_LPS_CHART_TYPE_BY_CHART_KIND]:
        assert read_motif_dropdown(page, chart_kind)["value"] == (
            "CCCTCT" if chart_kind in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND else "CCCCT"), chart_kind
    assert_no_unexpected_requests_and_no_errors(events)


def test_changing_the_interval_lists_its_motifs_and_resets_a_motif_it_does_not_have(open_locus_page):
    """Switching the charts to the variation cluster lists its motifs (with another catalog locus's motif) and sets a
    motif that only the standalone interval has back to the catalog motif. A motif both intervals have stays picked
    across a switch, and each interval's values and reference LPS of it are shown."""
    page, events = open_example_locus_page(open_locus_page, "&hprc256lpsmotif=CCCTCT")
    select_interval_above_the_charts(page, VARIATION_CLUSTER_INTERVAL)
    wait_for_lps_charts_to_show(page, HPRC256_LPS_CHART_TYPE_BY_CHART_KIND, {
        chart_kind: find_expected_chart_value(EXAMPLE_LOCUS_ID, chart_kind, VARIATION_CLUSTER_INTERVAL, "", "")
        for chart_kind in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND})
    for chart_kind in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND:
        assert read_motif_dropdown(page, chart_kind) == {
            "value": "", "options": EXPECTED_HPRC256_MOTIF_OPTIONS_BY_INTERVAL[VARIATION_CLUSTER_INTERVAL]}
    assert "hprc256lpsmotif" not in read_url_hash(page)

    pick_motif(page, "allele", "AAAG")
    vc_samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, VARIATION_CLUSTER_INTERVAL)
    wait_for_hprc256_lps_charts_to_show_other_motif(page, vc_samples, 7)
    assert read_reference_allele_marker(page, "allele")["barAlleleSize"] == 4
    assert page.evaluate("() => lpsMotifTestHelpers.readSubtitle('allele')").endswith(
        "longest pure stretch of AAAG, the motif of another catalog locus in this variation cluster.")

    pick_motif(page, "allele", "CT")
    wait_for_hprc256_lps_charts_to_show_other_motif(page, vc_samples, 11)
    assert read_reference_allele_marker(page, "allele")["barAlleleSize"] == 3
    select_interval_above_the_charts(page, STANDALONE_INTERVAL)
    standalone_samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, STANDALONE_INTERVAL)
    wait_for_hprc256_lps_charts_to_show_other_motif(page, standalone_samples, 3)
    assert read_motif_dropdown(page, "biallelic") == {
        "value": "CT", "options": EXPECTED_HPRC256_MOTIF_OPTIONS_BY_INTERVAL[STANDALONE_INTERVAL]}
    assert read_reference_allele_marker(page, "allele")["barAlleleSize"] == 2
    assert "hprc256lpsmotif=CT" in read_url_hash(page)
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_dropdown_is_not_shown_when_the_catalog_values_differ_from_the_per_sample_data(open_locus_page):
    """When the safety check turns off the HPRC256 allele chart (its catalog histogram differs from the per-sample
    data), neither HPRC256 LPS chart gets a Motif dropdown and a motif from the URL is set back to the catalog motif,
    while the Asm305 charts keep theirs."""
    def change_first_allele_count(catalog_row):
        first_item, *other_items = catalog_row["HPRC256_AlleleHistogram"].split(",")
        allele_size, count = first_item.split(":")
        catalog_row["HPRC256_AlleleHistogram"] = ",".join([f"{allele_size}:{int(count) + 1}", *other_items])

    page, events = open_example_locus_page(open_locus_page, "&hprc256lpsmotif=CT",
                                           change_catalog_row=change_first_allele_count)
    assert read_selection(page)["chartKindsTurnedOff"] == ["allele"]
    for chart_kind in HPRC256_LPS_CHART_TYPE_BY_CHART_KIND:
        assert read_motif_dropdown(page, chart_kind) is None, chart_kind
    assert not find_differences_between_chart_and_expected_value("biallelic", read_chart(page, "biallelic"),
        "genotypeCells", find_expected_chart_value(EXAMPLE_LOCUS_ID, "biallelic", STANDALONE_INTERVAL, "", ""))
    assert page.evaluate("() => GLOBAL_PAGE_STATE['hprc256_lps_motif']") == ""
    assert "hprc256lpsmotif" not in read_url_hash(page)
    assert read_motif_dropdown(page, "asm305Allele")["options"] == EXPECTED_ASM305_MOTIF_OPTIONS
    assert_no_unexpected_requests_and_no_errors(events)
