"""Page tests of the Asm305 charts (the haplotype-resolved assemblies of 305 genomes) on locus pages, their Population
and Sex views and genome selection, the Selected Asm305 Genomes panel, the Asm305 summary statistics rows, the σAsm305
search columns, and the removal of the 78-assembly T2T chart and σT2T.

The locus pages are opened with the open_locus_page fixture of test_locus_page_asm305_allele_sequences.py: every
query_db request is answered from the recordings in fixtures/hprc256/main_catalog_responses/, every lookup service
request without a source parameter from fixtures/hprc256/, and every one with source=asm305 from fixtures/asm305/
(written from the local Asm305 files by write_asm305_lookup_service_fixtures.py). The search page tests answer every
query_db request with a hand-built response. Only the page's own files and its CDN libraries are fetched, and a test
fails if any other request reaches the network. Nothing reaches the live site.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_asm305_charts.py -q
"""

import json
import re
import sys
import urllib.parse
from collections import Counter
from pathlib import Path

import pytest

from browser_context_that_answers_requests_locally import open_browser_context_that_answers_requests_locally
from record_hprc256_locus_page_fixtures import (
    EXAMPLE_LOCUS_ID, build_locus_page_recording_path, build_search_page_recording_path)
from test_locus_page_asm305_allele_sequences import (  # noqa: F401 (open_locus_page is a fixture)
    ASM305_SOURCE, assert_no_unexpected_requests_and_no_errors, open_locus_page,
    wait_for_allele_sequences_section)
from test_locus_page_hprc256_sample_selection import (
    ASM305_FIXTURES_BY_LOCUS_ID, CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS, EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE,
    LOCUS_PAGE_CHARTS, MAX_COUNT_OF_A_SELECTABLE_BIN, build_genotype_cell_labeler, click_allele_sequences_row,
    click_data_point, fail_with_unanswered_requests_when_waiting_times_out, find_differences_between_chart_and_expected_value,
    find_expected_highlighted_allele_sequence_row_ids, find_sample, find_service_intervals, parse_samples_of_interval,
    read_allele_sequences_table, read_chart, read_highlighted_data_points, read_recorded_row, read_selection,
    read_tooltip_lines_of_data_point, wait_for_locus_page_sample_selection)

# The strict LPS count that the Asm305 LPS values use, to check the page's copy of it
sys.path.append(str(Path(__file__).resolve().parents[2] / "bigquery-proxy"))
from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count  # noqa: E402


ASM305_POPULATIONS = ["AFR", "AMR", "EAS", "EUR", "SAS", "MID"]
ASM305_POPULATION_AND_SEX_FILTERS = [(population, sex) for population in [""] + ASM305_POPULATIONS
                                     for sex in ["", "female", "male"]]

# For each Asm305 stratified-chart kind (a key of HPRC256_STRATIFIED_CHARTS): its catalog column, the per-genome field
# its values come from, and what the chart draws
ASM305_CHART_KIND_PROPERTIES = {
    "asm305Allele": ("Asm305_AlleleHistogram", "lps", "bars"),
    "asm305Biallelic": ("Asm305_BiallelicHistogram", "lps", "genotypeCells"),
    "asm305TotalLengthAllele": ("Asm305TotalLength_AlleleHistogram", "totalLength", "bars"),
    "asm305TotalLengthBiallelic": ("Asm305TotalLength_BiallelicHistogram", "totalLength", "genotypeCells"),
}

# The example locus's genome with the one 93-repeat Asm305 LPS allele, and the chrX locus's male genome with the one
# 8-repeat Asm305 LPS allele (a hemizygous call)
EXAMPLE_LOCUS_GENOME_WITH_THE_93_REPEAT_ALLELE = "HG03688"
CHRX_LOCUS_MALE_GENOME_WITH_THE_8_REPEAT_ALLELE = "HG02055"

# Functions the tests call in the page, added with add_script_tag after the page has loaded (the helpers of the other
# locus page test files are added earlier, with add_init_script, before the page's own scripts run)
ASM305_CHARTS_TEST_HELPERS_JS = """
window.asm305ChartsTestHelpers = {
    // The charts of the locus page in page order, each {column, title, refAlleleSize}
    readChartsInPageOrder: () => [...document.querySelectorAll('#locus-page-polymorphism-data canvas')].map(canvas => ({
        column: canvas.dataset.frequenciesColumn,
        title: canvas.parentElement.querySelector('b').textContent,
        subtitle: canvas.parentElement.querySelector('span').textContent,
        refAlleleSize: canvas.dataset.refAlleleSize,
    })),

    // The Population dropdown's options of a chart kind
    readPopulationOptions: (chartKind) => [...document.querySelector(
        `#locus-page-polymorphism-data .hprc256-stratum-controls[data-chart-kind="${chartKind}"] .hprc256-pop-select`).options]
        .map(option => option.value),

    // The summary statistics sections, each {title, tables: [{alleleGroup, rows: [{name, description, cells}]}]}
    readSummaryStatisticsSections: () => [...document.querySelectorAll('#locus-page-summary-stats > div')].map(section => ({
        title: section.querySelector('span').textContent,
        tables: [...section.querySelectorAll('[data-allele-group]')].map(table => ({
            alleleGroup: table.dataset.alleleGroup,
            rows: [...table.querySelectorAll('tbody tr')].filter(tr => tr.children.length > 1).map(tr => ({
                name: tr.querySelector('td b').innerText.trim(),
                description: tr.querySelector('td span').innerText.trim(),
                cells: [...tr.children].slice(1).map(td => td.innerText.trim()),
            })),
        })),
    })),
}
"""


def find_asm305_interval(locus_id):
    """Returns the one interval of a locus's Asm305 lookup service answer, the locus itself."""
    [interval] = find_service_intervals(locus_id, ASM305_FIXTURES_BY_LOCUS_ID)
    return interval


def parse_asm305_genomes(locus_id):
    """Returns the genomes of a locus's Asm305 lookup service answer, in code order, each {sampleId, population, sex,
    lps, totalLength, alleleSequenceRowIds, ...} (see parse_samples_of_interval), where lps and totalLength are (allele
    sizes, whether one allele is ".")."""
    return parse_samples_of_interval(locus_id, find_asm305_interval(locus_id), ASM305_FIXTURES_BY_LOCUS_ID)


def count_histogram_by_hand(genomes, field, chart_type, population, sex):
    """Returns the histogram an Asm305 chart should show for a Population and Sex filter, counted here from the genomes'
    entries: "9x:3,15x:1" (each allele of each genome) for an allele histogram, or "9/9:1,9/15:1" (each fully called
    genome by its shorter and longer allele, a single allele counting as both) for a genotype heatmap."""
    counts = Counter()
    for genome in genomes:
        if population not in ("", genome["population"]) or sex not in ("", genome["sex"]):
            continue
        sizes, is_partially_called = genome[field]
        if chart_type == "bars":
            counts.update(sizes)
        elif sizes and not is_partially_called and len(sizes) <= 2:
            counts[(min(sizes), max(sizes))] += 1
    if chart_type == "bars":
        return ",".join(f"{size}x:{count}" for size, count in sorted(counts.items()))
    return ",".join(f"{short}/{long}:{count}" for (short, long), count in sorted(counts.items()))


def wait_for_asm305_sample_selection(page, events):
    """Waits until the locus page has set up its Asm305 genome selection and drawn each Asm305 chart again with it."""
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_function(
        """() => typeof ASM305_SAMPLE_SELECTION_STATE !== 'undefined' && ASM305_SAMPLE_SELECTION_STATE.isInitialized
            && listStratumControlsOfLocusPage(ASM305_PER_SAMPLE_DATASET).every(controlsEl => {
                const chart = Chart.getChart(controlsEl.parentElement.querySelector('canvas'))
                return !controlsEl.parentElement.querySelector('.hprc256-spinner-overlay') && chart
                    && chart.config.options.onClick
            })""", timeout=30000))


def open_locus_page_and_wait_for_both_selections(open_locus_page, page_path, **open_locus_page_options):
    """Opens a locus page and waits until both its HPRC256 and its Asm305 selections are set up. Returns (page,
    events)."""
    page, events = open_locus_page(page_path, **open_locus_page_options)
    page.add_script_tag(content=ASM305_CHARTS_TEST_HELPERS_JS)
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: wait_for_locus_page_sample_selection(page))
    wait_for_asm305_sample_selection(page, events)
    return page, events


def read_charts_in_page_order(page):
    """Returns the locus page's charts in page order (see readChartsInPageOrder in ASM305_CHARTS_TEST_HELPERS_JS)."""
    return page.evaluate("() => asm305ChartsTestHelpers.readChartsInPageOrder()")


def read_asm305_selection(page):
    """Returns the Asm305 selection and its panel (see readSelection in the PAGE_TEST_HELPERS_JS of
    test_locus_page_hprc256_sample_selection.py)."""
    return page.evaluate("() => hprc256PageTestHelpers.readSelection(ASM305_PER_SAMPLE_DATASET)")


def interrupt_the_reference_sequence_in_its_middle(catalog_row):
    """Changes the base in the middle of a catalog row's ReferenceRepeatSequence, so that the sequence's LPS is shorter
    than its length in whole repeats (NumRepeatsInReference, which is left as it is)."""
    sequence = catalog_row["ReferenceRepeatSequence"]
    middle = len(sequence) // 2
    catalog_row["ReferenceRepeatSequence"] = sequence[:middle] + ("A" if sequence[middle] != "A" else "G") + sequence[middle + 1:]


def test_the_four_asm305_charts_follow_the_matching_hprc256_charts_and_show_the_catalog_values(open_locus_page):
    """The locus page draws the Asm305 LPS and total length allele histograms and genotype heatmaps, each right after
    the HPRC256 chart that measures alleles the same way, with the catalog row's all-genomes values, the reference
    allele's size as the Asm305 sizes measure it (which the allele histograms mark, and which sets the genotype
    heatmaps' axis range when they have no data), and Population dropdowns that add MID to HPRC256's populations.
    The catalog row's reference sequence is interrupted in its middle, so that the reference allele's LPS (given to the
    LPS charts) differs from its length in whole repeats (given to the total length charts)."""
    page, events = open_locus_page_and_wait_for_both_selections(
        open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}",
        change_catalog_row=interrupt_the_reference_sequence_in_its_middle)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    interrupt_the_reference_sequence_in_its_middle(catalog_row)
    charts = read_charts_in_page_order(page)
    assert [chart["column"] for chart in charts] == [
        "HPRC256_AlleleHistogram", "Asm305_AlleleHistogram", "HPRC256TotalLength_AlleleHistogram",
        "Asm305TotalLength_AlleleHistogram", "TenK10K_AlleleHistogram",
        "HPRC256_BiallelicHistogram", "Asm305_BiallelicHistogram", "HPRC256TotalLength_BiallelicHistogram",
        "Asm305TotalLength_BiallelicHistogram", "TenK10K_BiallelicHistogram",
        "HPRC256_AlleleSizeAndPurityDistribution", "HPRC256_AlleleSizeAndMethylationDistribution"]
    chart_by_column = {chart["column"]: chart for chart in charts}
    assert [chart_by_column[column]["title"] for column, _, _ in ASM305_CHART_KIND_PROPERTIES.values()] == [
        "Allele Frequencies (LPS) from 305 diploid haplotype-resolved assemblies (Asm305)",
        "Genotype Heatmap (LPS) from 305 diploid haplotype-resolved assemblies (Asm305)",
        "Allele Frequencies (total length) from 305 diploid haplotype-resolved assemblies (Asm305)",
        "Genotype Heatmap (total length) from 305 diploid haplotype-resolved assemblies (Asm305)"]
    assert "longest pure stretch of the catalog motif" in chart_by_column["Asm305_AlleleHistogram"]["subtitle"]
    assert "Middle Eastern" not in chart_by_column["Asm305_AlleleHistogram"]["subtitle"]

    # The reference allele is the hg38 sequence of the locus: its strict LPS for the LPS charts, and its length in whole
    # repeats for the total length charts
    reference_lps = compute_longest_pure_segment_repeat_count(catalog_row["ReferenceRepeatSequence"],
                                                              catalog_row["ReferenceMotif"])
    assert reference_lps != catalog_row["NumRepeatsInReference"]
    for column, field, _ in ASM305_CHART_KIND_PROPERTIES.values():
        expected = reference_lps if field == "lps" else catalog_row["NumRepeatsInReference"]
        assert chart_by_column[column]["refAlleleSize"] == str(expected), column

    differences = []
    for chart_kind, (column, _, chart_type) in ASM305_CHART_KIND_PROPERTIES.items():
        reading = read_chart(page, chart_kind)
        differences += find_differences_between_chart_and_expected_value(chart_kind, reading, chart_type, catalog_row[column])
        assert not reading["areDropdownsDisabled"], chart_kind
        assert page.evaluate("(kind) => asm305ChartsTestHelpers.readPopulationOptions(kind)", chart_kind) == \
            [""] + ASM305_POPULATIONS
    assert not differences, differences
    assert page.evaluate("() => asm305ChartsTestHelpers.readPopulationOptions('allele')") == [""] + ASM305_POPULATIONS[:-1]
    assert read_asm305_selection(page)["panelTitleAndInstructions"] == [
        "Selected Asm305 Genomes",
        f"Click a bar, cell or allele sequence with a count of {MAX_COUNT_OF_A_SELECTABLE_BIN} or less to select its genomes."]
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_asm305_lps_charts_mark_no_reference_allele_when_the_row_has_no_reference_sequence(open_search_page):
    """A search result of a locus over 10 kb comes without its reference sequence. Its Asm305 LPS charts then mark no
    reference allele, in the results table cell and in the polymorphism dialog, rather than the reference's total
    repeat count. With the sequence, they mark its strict LPS. The HPRC256 total length chart still marks the total
    repeat count."""
    page, state = open_search_page("")
    page.wait_for_function("() => typeof generatePolymorphismDialogContent === 'function'")
    charts = page.evaluate("""() => {
        const row = {LocusId: '1-100-112-CAG', ReferenceRegion: 'chr1:100-112', ReferenceMotif: 'CAG',
                     NumRepeatsInReference: 441, ReferenceRepeatSequence: null,
                     Asm305_AlleleHistogram: '2x:10,3x:600', Asm305_BiallelicHistogram: '2/3:5,3/3:300',
                     HPRC256TotalLength_AlleleHistogram: '440x:10,441x:500'}
        const readReferenceAlleleSizes = (row) => {
            const dialogEl = document.createElement('div')
            dialogEl.innerHTML = generatePolymorphismDialogContent(row)
            const cellEl = document.createElement('div')
            cellEl.innerHTML = TABLE_COLUMNS.Asm305_AlleleHistogram.getValue(row)
            return {
                dialog: Object.fromEntries([...dialogEl.querySelectorAll('canvas')].map(
                    canvas => [canvas.dataset.frequenciesColumn, $(canvas).data('ref-allele-size')])),
                resultsTableCell: $(cellEl.querySelector('canvas')).data('ref-allele-size'),
            }
        }
        return {withoutSequence: readReferenceAlleleSizes(row),
                withSequence: readReferenceAlleleSizes({...row, ReferenceRepeatSequence: 'CAGCAGCAACAG'})}
    }""")
    assert charts["withoutSequence"] == {
        "dialog": {"Asm305_AlleleHistogram": None, "Asm305_BiallelicHistogram": None,
                   "HPRC256TotalLength_AlleleHistogram": 441},
        "resultsTableCell": None}
    assert charts["withSequence"] == {
        "dialog": {"Asm305_AlleleHistogram": 2, "Asm305_BiallelicHistogram": 2,
                   "HPRC256TotalLength_AlleleHistogram": 441},
        "resultsTableCell": 2}
    assert not state["pageErrors"], state["pageErrors"]
    assert not state["networkRequests"]["escaped"], state["networkRequests"]["escaped"]


def test_the_page_copy_of_the_strict_lps_count_matches_the_python_one(open_locus_page):
    """computeLongestPureSegmentRepeatCount, which gives the Asm305 LPS charts' reference allele, counts the same
    consecutive exact motif copies as bigquery-proxy/longest_pure_segment_utils.py, including runs that start mid-motif,
    lowercase repeats and overlapping copies."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    page.wait_for_function("typeof computeLongestPureSegmentRepeatCount === 'function'")
    cases = [("CCCTTCCCTTCCCTACCCTTCCCTTCCCTT", "CCCTT"), ("TCCCTTCCCTTCC", "CCCTT"), ("cagcagCAGcaa", "CAG"),
             ("AAAAA", "AA"), ("GATGGTGATGGAGATGGTGATGGTGATGGT", "GATGGT"), ("ACGT", "TTT"), ("", "CAG")]
    assert page.evaluate("(cases) => cases.map(([sequence, motif]) => computeLongestPureSegmentRepeatCount(sequence, motif))",
                         cases) == [compute_longest_pure_segment_repeat_count(sequence, motif) for sequence, motif in cases]
    assert_no_unexpected_requests_and_no_errors(events)


@pytest.mark.parametrize("locus_id", [EXAMPLE_LOCUS_ID, CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS])
def test_every_population_and_sex_view_equals_a_hand_count_of_the_per_genome_entries(open_locus_page, locus_id):
    """Each Asm305 chart, with each Population and Sex filter (MID included), shows the histogram counted here from the
    lookup service's per-genome entries. The all-genomes count also equals the catalog's value, which the chart shows
    before any filter is chosen."""
    page, events = open_locus_page_and_wait_for_both_selections(open_locus_page, f"locus.html#locusId={locus_id}")
    catalog_row = read_recorded_row(build_locus_page_recording_path(locus_id))
    genomes = parse_asm305_genomes(locus_id)
    assert len(genomes) == 305
    # One stratum counted out loud: the European women's LPS alleles
    european_women_lps_alleles = Counter(size for genome in genomes if genome["population"] == "EUR"
                                         and genome["sex"] == "female" for size in genome["lps"][0])
    assert count_histogram_by_hand(genomes, "lps", "bars", "EUR", "female") == ",".join(
        f"{size}x:{count}" for size, count in sorted(european_women_lps_alleles.items()))
    differences = []
    for chart_kind, (column, field, chart_type) in ASM305_CHART_KIND_PROPERTIES.items():
        assert count_histogram_by_hand(genomes, field, chart_type, "", "") == catalog_row[column], chart_kind
        for population, sex in ASM305_POPULATION_AND_SEX_FILTERS:
            reading = page.evaluate(
                "([container, kind, population, sex]) => hprc256PageTestHelpers.setFilterAndReadChart(container, kind, population, sex)",
                [LOCUS_PAGE_CHARTS, chart_kind, population, sex])
            differences += find_differences_between_chart_and_expected_value(
                f"{chart_kind} for {population or 'All'} {sex or 'All'}", reading, chart_type,
                count_histogram_by_hand(genomes, field, chart_type, population, sex))
    assert not differences, f"{len(differences)} differences:\n" + "\n".join(differences[:20])
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_asm305_dropdowns_are_kept_in_the_url(open_locus_page):
    """A link with asm305ap=MID&asm305bs=male opens the Asm305 LPS allele histogram on the MID genomes and its genotype
    heatmap on the male genomes, and choosing another population changes the URL."""
    page, events = open_locus_page_and_wait_for_both_selections(
        open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}&asm305ap=MID&asm305bs=male")
    genomes = parse_asm305_genomes(EXAMPLE_LOCUS_ID)
    allele_chart = read_chart(page, "asm305Allele")
    assert (allele_chart["population"], allele_chart["sex"]) == ("MID", "")
    assert not find_differences_between_chart_and_expected_value(
        "asm305Allele", allele_chart, "bars", count_histogram_by_hand(genomes, "lps", "bars", "MID", ""))
    genotype_chart = read_chart(page, "asm305Biallelic")
    assert (genotype_chart["population"], genotype_chart["sex"]) == ("", "male")
    assert not find_differences_between_chart_and_expected_value(
        "asm305Biallelic", genotype_chart, "genotypeCells",
        count_histogram_by_hand(genomes, "lps", "genotypeCells", "", "male"))

    controls = page.locator(f'{LOCUS_PAGE_CHARTS} .hprc256-stratum-controls[data-chart-kind="asm305TotalLengthAllele"]')
    controls.locator(".hprc256-pop-select").select_option("AFR")
    page.wait_for_function("() => decodeURIComponent(window.location.hash).includes('asm305totallengthap=AFR')")
    url_hash = page.evaluate("() => decodeURIComponent(window.location.hash)")
    assert "asm305ap=MID" in url_hash and "asm305bs=male" in url_hash
    assert_no_unexpected_requests_and_no_errors(events)


def test_clicking_an_asm305_bar_selects_its_genome_and_the_panel_and_url_keep_it(open_locus_page):
    """The example locus's 93-repeat Asm305 LPS bar holds one genome, which its tooltip names. Clicking it selects that
    genome as an Asm305 genome only: the Selected Asm305 Genomes panel lists it with its values and allele sequences,
    asm305ssi keeps it in the URL, and the HPRC256 selection stays empty. Reloading restores it, and the panel's Clear
    Selection button clears it."""
    page, events = open_locus_page_and_wait_for_both_selections(open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    genome = find_sample(EXAMPLE_LOCUS_ID, find_asm305_interval(EXAMPLE_LOCUS_ID),
                         EXAMPLE_LOCUS_GENOME_WITH_THE_93_REPEAT_ALLELE, ASM305_FIXTURES_BY_LOCUS_ID)
    assert [g["sampleId"] for g in parse_asm305_genomes(EXAMPLE_LOCUS_ID) if 93 in g["lps"][0]] == [genome["sampleId"]]
    assert read_tooltip_lines_of_data_point(page, "asm305Allele", 93) == [f"{genome['sampleId']} (SAS, XY)"]

    assert click_data_point(page, "asm305Allele", 93) == 1
    selection = read_asm305_selection(page)
    assert selection["selectedSampleIds"] == [genome["sampleId"]]
    assert selection["pageStateValue"] == genome["sampleId"]
    assert f"asm305ssi={genome['sampleId']}" in selection["urlHash"]
    assert "hprc256ssi" not in selection["urlHash"]
    assert read_selection(page)["selectedSampleIds"] == []
    assert selection["panelHeaders"] == ["Genome ID", "Population", "Sex", "LPS alleles", "Total length alleles",
                                         "Allele lengths (bp)"]
    # Its LPS and total length values are stored longer allele first ("93,15"), and the panel lists them shorter allele
    # first, like its allele sequences' lengths
    allele_lengths = sorted(len(ASM305_FIXTURES_BY_LOCUS_ID[EXAMPLE_LOCUS_ID]["serviceResponse"]["intervals"][0][
        "uniqueAlleles"].split(";")[row_id].split("|")[0]) for row_id in genome["alleleSequenceRowIds"])
    assert selection["panelRows"] == [[genome["sampleId"], "SAS", "XY", "15, 93", "15, 93",
                                       ", ".join(str(length) for length in allele_lengths)]]
    assert selection["alleleSequencesPanelHeaders"][:3] == ["Genome ID", "Allele Sequence", "Length"]
    assert [(row[0], row[2]) for row in selection["alleleSequencesPanelRows"]] == [
        (genome["sampleId"], f"{length} bp") for length in allele_lengths]
    assert read_highlighted_data_points(page, "asm305Allele") == [(93, 1)]
    assert read_highlighted_data_points(page, "allele") == []
    find_label = build_genotype_cell_labeler(read_chart(page, "asm305Biallelic")["xLabels"])
    assert read_highlighted_data_points(page, "asm305Biallelic") == [(find_label(93), find_label(15), 1)]

    page.reload()
    wait_for_asm305_sample_selection(page, events)
    assert read_asm305_selection(page)["selectedSampleIds"] == [genome["sampleId"]]
    assert read_highlighted_data_points(page, "asm305Allele") == [(93, 1)]

    page.click("#asm305-clear-selected-samples-button")
    selection = read_asm305_selection(page)
    assert (selection["selectedSampleIds"], selection["pageStateValue"], selection["panelRows"]) == ([], "", [])
    assert "asm305ssi" not in selection["urlHash"]
    assert read_highlighted_data_points(page, "asm305Allele") == []
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_hemizygous_asm305_genome_is_on_the_diagonal_of_the_genotype_heatmap(open_locus_page):
    """On chrX, a male genome with one Asm305 allele counts as that allele twice in the genotype heatmap: a link with its
    id in lowercase in asm305ssi selects it, and its diagonal cell and its allele's bar are highlighted."""
    genome = find_sample(CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS, find_asm305_interval(CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS),
                         CHRX_LOCUS_MALE_GENOME_WITH_THE_8_REPEAT_ALLELE, ASM305_FIXTURES_BY_LOCUS_ID)
    assert (genome["sex"], genome["lps"]) == ("male", ([8], False))
    page, events = open_locus_page_and_wait_for_both_selections(
        open_locus_page,
        f"locus.html#locusId={CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS}&asm305ssi={genome['sampleId'].lower()},NOT_A_GENOME")
    assert read_asm305_selection(page)["selectedSampleIds"] == [genome["sampleId"]]
    assert read_highlighted_data_points(page, "asm305Allele") == [(8, 1)]
    assert read_highlighted_data_points(page, "asm305Biallelic") == [(8, 8, 1)]
    assert read_asm305_selection(page)["panelRows"][0][:5] == [genome["sampleId"], "AFR", "XY", "8", "10"]
    assert_no_unexpected_requests_and_no_errors(events)


def test_asm305_allele_rows_holding_a_selected_genome_are_highlighted_and_select_genomes(open_locus_page):
    """While the Allele Sequences section shows Asm305, the rows (with a count of 5 or less) that hold a selected Asm305
    genome are highlighted. Clicking a selectable Asm305 row selects the genomes that have that allele sequence, as
    Asm305 genomes, and leaves the HPRC256 selection alone."""
    genome_id = EXAMPLE_LOCUS_GENOME_WITH_THE_93_REPEAT_ALLELE
    page, events = open_locus_page_and_wait_for_both_selections(
        open_locus_page,
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}&alleleSource=asm305&asm305ssi={genome_id}"
        f"&hprc256ssi={EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE}")
    wait_for_allele_sequences_section(page, events, ASM305_SOURCE, EXAMPLE_LOCUS_ID)
    page.wait_for_function("() => document.querySelectorAll('#decomposed-alleles-table-container tr.hprc256-highlighted-allele-row').length > 0")
    table = read_allele_sequences_table(page)
    asm305_interval = find_asm305_interval(EXAMPLE_LOCUS_ID)
    expected_row_ids = find_expected_highlighted_allele_sequence_row_ids(
        EXAMPLE_LOCUS_ID, asm305_interval, [genome_id], ASM305_FIXTURES_BY_LOCUS_ID)
    assert expected_row_ids
    assert sorted(table["highlightedRowIds"]) == expected_row_ids
    assert table["note"] == ""

    # A selectable row that another genome alone holds
    genomes = parse_asm305_genomes(EXAMPLE_LOCUS_ID)
    row_id, holder = next(
        (row_id, holders[0]) for row_id in table["selectableRowIds"]
        for holders in [[genome["sampleId"] for genome in genomes if row_id in genome["alleleSequenceRowIds"]]]
        if holders != [genome_id] and len(holders) == 1)
    click_allele_sequences_row(page, row_id)
    assert read_asm305_selection(page)["selectedSampleIds"] == [holder]
    assert read_allele_sequences_table(page)["highlightedRowIds"] == find_expected_highlighted_allele_sequence_row_ids(
        EXAMPLE_LOCUS_ID, asm305_interval, [holder], ASM305_FIXTURES_BY_LOCUS_ID)
    assert read_selection(page)["selectedSampleIds"] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]
    url_hash = read_asm305_selection(page)["urlHash"]
    assert f"asm305ssi={holder}" in url_hash and f"hprc256ssi={EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE}" in url_hash
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_hprc256_and_asm305_selections_are_separate(open_locus_page):
    """Selecting HPRC256 samples and Asm305 genomes keeps two separate selections, panels and URL parameters: the HPRC256
    70-repeat bar selects and clears only the HPRC256 sample, the HPRC256 Allele Sequences rows are highlighted only for
    HPRC256 samples, and each panel's Clear Selection button clears only its own selection."""
    genome_id = EXAMPLE_LOCUS_GENOME_WITH_THE_93_REPEAT_ALLELE
    page, events = open_locus_page_and_wait_for_both_selections(
        open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}&asm305ssi={genome_id}")
    hprc256_rows_highlighted_without_an_hprc256_selection = read_allele_sequences_table(page)["highlightedRowIds"]
    assert hprc256_rows_highlighted_without_an_hprc256_selection == []

    assert click_data_point(page, "allele", 70) == 1
    assert read_selection(page)["selectedSampleIds"] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]
    assert read_asm305_selection(page)["selectedSampleIds"] == [genome_id]
    assert read_highlighted_data_points(page, "allele") == [(70, 1)]
    assert read_highlighted_data_points(page, "asm305Allele") == [(93, 1)]
    assert [row[0] for row in read_selection(page)["panelRows"]] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]
    assert [row[0] for row in read_asm305_selection(page)["panelRows"]] == [genome_id]

    # A second click on the bar, whose one sample is now exactly the HPRC256 selection, clears only that selection,
    # and a third selects the sample again
    click_data_point(page, "allele", 70)
    assert read_selection(page)["selectedSampleIds"] == []
    assert read_asm305_selection(page)["selectedSampleIds"] == [genome_id]
    assert read_highlighted_data_points(page, "asm305Allele") == [(93, 1)]
    click_data_point(page, "allele", 70)
    assert read_selection(page)["selectedSampleIds"] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]

    page.click("#asm305-clear-selected-samples-button")
    assert read_asm305_selection(page)["selectedSampleIds"] == []
    assert read_selection(page)["selectedSampleIds"] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]
    url_hash = read_asm305_selection(page)["urlHash"]
    assert "asm305ssi" not in url_hash and "hprc256ssi" in url_hash

    click_data_point(page, "asm305Allele", 93)
    page.click("#hprc256-clear-selected-samples-button")
    assert read_selection(page)["selectedSampleIds"] == []
    assert read_asm305_selection(page)["selectedSampleIds"] == [genome_id]
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_entry_parser_takes_its_code_width_from_the_number_of_samples_and_its_populations_from_the_dataset(
        open_locus_page):
    """parseHprc256PerSampleEntries reads the 305 Asm305 genomes' 3-digit codes (000 to 130) and their MID population,
    and rejects a 2-digit code among 305 genomes and a MID population among the HPRC256 populations."""
    page, events = open_locus_page(f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    page.wait_for_function("typeof parseHprc256PerSampleEntries === 'function'")
    service_response = ASM305_FIXTURES_BY_LOCUS_ID[EXAMPLE_LOCUS_ID]["serviceResponse"]
    parsed = page.evaluate("""([entries, sampleIds]) => {
        const samples = parseHprc256PerSampleEntries(entries, sampleIds, ASM305_POPULATIONS)
        const parseError = (entriesString, ids, populations) => {
            try { parseHprc256PerSampleEntries(entriesString, ids, populations); return null } catch (e) { return e.message }
        }
        return {
            numSamples: samples.length,
            firstAndLastCodes: [samples[0].code, samples[samples.length - 1].code],
            numMidSamples: samples.filter(sample => sample.population === 'MID').length,
            twoDigitCodeError: parseError(entries.replace(/^000\\|/, '00|'), sampleIds, ASM305_POPULATIONS),
            midAmongHprc256PopulationsError: parseError('0|MID|XX|9,9|9,9|0,0||', ['A'], HPRC256_POPULATIONS),
            oneHprc256Sample: parseHprc256PerSampleEntries('0|EUR|XY|9|9|0||', ['A'], HPRC256_POPULATIONS)[0].sex,
        }
    }""", [service_response["intervals"][0]["perSampleEntries"], service_response["sampleIdsInCodeOrder"]])
    assert parsed["numSamples"] == 305
    assert parsed["firstAndLastCodes"] == ["000", "130"]
    assert parsed["numMidSamples"] == sum(1 for genome in parse_asm305_genomes(EXAMPLE_LOCUS_ID)
                                          if genome["population"] == "MID") == 52
    assert parsed["twoDigitCodeError"] == 'Per-sample entry #0 has the code "00"'
    assert "Unexpected population or sex" in parsed["midAmongHprc256PopulationsError"]
    assert parsed["oneHprc256Sample"] == "male"
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_summary_tables_have_asm305_rows_after_the_hprc256_rows(open_locus_page):
    """The summary statistics tables list Asm305:Length right after HPRC256:Length in the Total Allele Length section and
    Asm305:LPS right after HPRC256:LPS in the LPS section, with the catalog's values, and each has a shorter-allele row,
    and on chrX a males-only row, from its ShortAllele* and HemiAllele* columns. In a table where another row is named
    with a variation cluster, the Asm305 row is named with the locus's own interval, e.g. "Asm305:LPS — Standalone TR
    4:93448788-93448861", and otherwise with the dataset name alone."""
    for locus_id in [EXAMPLE_LOCUS_ID, CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS]:
        page, events = open_locus_page(f"locus.html#locusId={locus_id}")
        page.add_script_tag(content=ASM305_CHARTS_TEST_HELPERS_JS)
        fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_selector(
            "#locus-page-summary-stats table", timeout=30000))
        catalog_row = read_recorded_row(build_locus_page_recording_path(locus_id))
        sections = page.evaluate("() => asm305ChartsTestHelpers.readSummaryStatisticsSections()")
        assert [section["title"] for section in sections] == [
            "Allele Frequency Distribution Summary Statistics: Total Allele Length",
            "Allele Frequency Distribution Summary Statistics: Longest Pure Segment (LPS)"]
        for section, prefix, name, hprc256_name in [(sections[0], "Asm305TotalLength_", "Asm305:Length", "HPRC256:Length"),
                                                    (sections[1], "Asm305_", "Asm305:LPS", "HPRC256:LPS")]:
            tables = {table["alleleGroup"]: table["rows"] for table in section["tables"]}
            expected_groups = ["allAlleles", "shorterAllele"] + (
                ["maleAlleleOnChrXOrY"] if catalog_row[f"{prefix}HemiAlleleStdev"] is not None else [])
            for allele_group in expected_groups:
                names = [row["name"] for row in tables[allele_group]]
                chrom, start_0based, end_1based = locus_id.split("-")[:3]
                has_variation_cluster_rows = any(" — Variation cluster " in row_name for row_name in names)
                asm305_row_index = names.index(f"{name} — Standalone TR {chrom}:{start_0based}-{end_1based}"
                                               if has_variation_cluster_rows else name)
                assert names[asm305_row_index - 1].startswith(hprc256_name), (locus_id, allele_group, names)
                statistic_column_by_suffix = {"allAlleles": "", "shorterAllele": "ShortAllele", "maleAlleleOnChrXOrY": "HemiAllele"}
                infix = statistic_column_by_suffix[allele_group]
                expected_values = {
                    "MinAllele": catalog_row[f"{prefix}{infix}Min" if infix else f"{prefix}MinAllele"],
                    "Median": catalog_row[f"{prefix}{infix}Median"],
                    "99thPercentile": catalog_row[f"{prefix}{infix}99thPercentile"],
                    "MaxAllele": catalog_row[f"{prefix}{infix}Max" if infix else f"{prefix}MaxAllele"],
                    "ModeAllele": catalog_row[f"{prefix}{infix}Mode" if infix else f"{prefix}ModeAllele"],
                    "Stdev": catalog_row[f"{prefix}{infix}Stdev"],
                    "NumCalledAlleles": catalog_row[f"{prefix}{infix}NumCalledAlleles"],
                }
                expected_cells = page.evaluate("(rowsJson) => hprc256PageTestHelpers.formatSummaryTableCells(rowsJson)",
                                               json.dumps([expected_values]))[0]
                assert tables[allele_group][asm305_row_index]["cells"] == expected_cells, (locus_id, allele_group)
        # By dataset name, without the interval after " — "
        lps_descriptions = {row["name"].split(" — ")[0]: row["description"] for row in sections[1]["tables"][0]["rows"]}
        assert lps_descriptions["Asm305:LPS"] == ("305 diploid haplotype-resolved assemblies; LPS = longest pure stretch "
                                                  "of the catalog motif")
        shorter_allele_descriptions = {row["name"].split(" — ")[0]: row["description"]
                                       for row in sections[1]["tables"][1]["rows"]}
        assert shorter_allele_descriptions["Asm305:LPS"] == "The longest pure segment of the shorter allele of each genome"
        assert_no_unexpected_requests_and_no_errors(events)


def test_the_t2t_chart_is_gone_from_the_locus_page_and_its_columns_from_the_page_code(open_locus_page):
    """The locus page no longer asks for or draws the 78-assembly T2T allele histogram, and the column lists that the
    locus and search pages share (the σ columns, the table columns and the polymorphism dialog's columns) no longer
    include the T2T histogram or σT2T. The search page's own column lists and filter choices are checked in
    test_the_sigma_asm305_search_columns_show_rank_coloring_and_ask_for_their_ranks."""
    page, events = open_locus_page_and_wait_for_both_selections(open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    assert all("T2T" not in chart["column"] and "T2T" not in chart["title"] for chart in read_charts_in_page_order(page))
    assert page.evaluate("""() => [
        ...REQUIRED_DATA_COLUMNS_FOR_LOCUS_PAGE, ...ALL_STDEV_COLUMNS, ...Object.keys(TABLE_COLUMNS),
        ...Object.keys(STDEV_SIGMA_SUBSCRIPTS), ...REQUIRED_DATA_COLUMNS_FOR_POLYMORPHISM_COLUMN,
    ].filter(name => name.includes('T2T'))""") == []
    assert_no_unexpected_requests_and_no_errors(events)


# The row of the hand-built search response: the example locus with made-up σAsm305 ranks, one in the top 1% of the
# loci with its motif and one in no tier
SEARCH_RESPONSE_ROW = {
    "LocusId": EXAMPLE_LOCUS_ID, "ReferenceRegion": "chr4:93448788-93448861", "DiseaseInfo": None, "chrom_index": 4,
    "start_0based": 93448788, "end_1based": 93448861,
    "Asm305_Stdev": 7.37, "Asm305_StdevRankByMotif": 12, "Asm305_StdevRankTotalNumberByMotif": 4700,
    "Asm305_StdevRankPercentile": 0.9975,
    "Asm305TotalLength_Stdev": 8.84, "Asm305TotalLength_StdevRankByMotif": 2400,
    "Asm305TotalLength_StdevRankTotalNumberByMotif": 4700, "Asm305TotalLength_StdevRankPercentile": 0.49,
}

# The columns of the filter links' searches, whose values SEARCH_RESPONSE_ROW has (the default columns need others)
SHOWN_COLUMNS_OF_THE_FILTER_LINKS = urllib.parse.quote("ReferenceRegion,Asm305_Stdev")


@pytest.fixture
def open_search_page(browser, base_url):
    """Yields a function that opens the search page at a URL hash, with every query_db request answered with
    SEARCH_RESPONSE_ROW and every lookup service request with an empty answer. It returns (page, state), where state is
    {"querySql": [the SQL of each query_db request], "pageErrors", "networkRequests"}."""
    contexts = []

    def open_page(url_hash):
        state = {"querySql": [], "pageErrors": []}

        def answer_query_db_request(route):
            state["querySql"].append(json.loads(route.request.post_data or "{}").get("sql", ""))
            route.fulfill(status=200, content_type="application/json", body=json.dumps({
                "current_page": 1, "current_page_start_index": 0, "next_page_start_index": None, "page_size": 100,
                "rows": [SEARCH_RESPONSE_ROW], "total_pages": 1, "total_results": 1}))

        def answer_lookup_service_request(route):
            locus_id = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query).get("locusId", [""])[0]
            route.fulfill(status=200, content_type="application/json", body=json.dumps(
                {"locusId": locus_id, "sampleIdsInCodeOrder": [], "intervals": [], "errors": []}))

        context, state["networkRequests"] = open_browser_context_that_answers_requests_locally(
            browser, answer_query_db_request, answer_lookup_service_request, viewport={"width": 1400, "height": 1000})
        contexts.append(context)
        page = context.new_page()
        page.on("pageerror", lambda error: state["pageErrors"].append(str(error)))
        page.goto(f"{base_url}/index.html#{url_hash}")
        return page, state

    yield open_page
    for context in contexts:
        context.close()


@pytest.mark.parametrize("direction, stdev_direction", [("ASC", "DESC"), ("DESC", "ASC")])
def test_sorting_by_a_sigma_column_sorts_by_rank_tier_then_by_sigma(open_search_page, direction, stdev_direction):
    """Sorting by σAsm305:LPS sorts by the rank tier shown in the cells and then by σ. Loci whose σ is 0 have a NULL
    tier, so they come last in both directions."""
    page, state = open_search_page(
        f"showRs=1&showColumns={SHOWN_COLUMNS_OF_THE_FILTER_LINKS}&sc=Asm305_Stdev&sd={direction}")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    assert state["querySql"][-1].split(" ORDER BY ")[1] == (
        "CASE WHEN Asm305_Stdev IS NULL OR Asm305_Stdev = 0 THEN NULL "
        "WHEN Asm305_Stdev < 0.2 OR Asm305_StdevRankTotalNumberByMotif <= 1 THEN 4 "
        "WHEN Asm305_StdevRankPercentile >= 0.999 THEN 0 WHEN Asm305_StdevRankPercentile >= 0.99 THEN 1 "
        "WHEN Asm305_StdevRankPercentile >= 0.95 THEN 2 WHEN Asm305_StdevRankPercentile >= 0.9 THEN 3 "
        f"ELSE 4 END {direction} NULLS LAST, Asm305_Stdev {stdev_direction} NULLS LAST, id ASC")
    assert state["pageErrors"] == []


def test_each_search_column_heading_has_an_icon_that_shows_the_columns_help_text_on_hover(open_search_page):
    """Every search results column has a help text, and its heading has an (i) icon to the right of the sort arrows.
    Hovering over the icon opens a popup with the help text, which stays open while the mouse is on it. Clicking the
    icon or the popup doesn't sort the table."""
    page, state = open_search_page(f"showRs=1&showColumns={SHOWN_COLUMNS_OF_THE_FILTER_LINKS}")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    assert page.evaluate("() => RESULTS_TABLE_COLUMN_NAMES.filter(name => !TABLE_COLUMNS[name].helpText)") == []

    num_searches = len(state["querySql"])
    popup = page.locator(".ui.popup.visible")
    for column_name, start_of_help_text in [("ReferenceRegion", "Genomic coordinates of the TR locus"),
                                            ("Asm305_Stdev", "This is the standard deviation of the allele frequency")]:
        heading = page.locator(f"#results-table th[data-column='{column_name}']")
        icon = heading.locator(".results-table-header-help-icon")
        assert icon.bounding_box()["x"] > heading.locator("i.sort.icon").bounding_box()["x"]
        icon.hover()
        popup.wait_for()
        assert popup.inner_text().strip().startswith(start_of_help_text)
        icon.click()
        popup.click(position={"x": 3, "y": 3})  # its padding, rather than a link
        page.wait_for_timeout(500)
        assert popup.is_visible()
        page.mouse.move(5, 5)
        popup.wait_for(state="hidden")

    assert len(state["querySql"]) == num_searches
    assert state["pageErrors"] == []


def test_the_heading_icons_popups_are_next_to_their_icons_when_the_page_is_wider_than_the_window(open_search_page):
    """In a window narrower than the page, each popup is next to its icon, also when it extends to the left of the icon,
    and the popup of a column that's past the window's right edge until the page is scrolled sideways is as wide as the
    popup of a column that isn't."""
    page, state = open_search_page("showRs=1&showColumns=" + urllib.parse.quote(
        "Asm305_Stdev,Asm305TotalLength_Stdev,AoU1_Stdev,AoU2Mid_Stdev,AoU2High_Stdev"))
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    popup = page.locator(".ui.popup.visible")
    popup_widths = []
    # The icon of AoU2High_Stdev is about 780px from the page's left edge. Below 768px, Semantic UI stacks the table's cells.
    for window_width, column_name, scroll_x, position in [
            (800, "Asm305_Stdev", 0, "top center"), (800, "AoU2High_Stdev", 10000, "top center"),
            (850, "AoU2High_Stdev", 0, "top right"), (800, "AoU2High_Stdev", 0, "left center")]:
        page.set_viewport_size({"width": window_width, "height": 1000})
        page.evaluate("scrollX => window.scrollTo(scrollX, 0)", scroll_x)
        icon = page.locator(f"#results-table th[data-column='{column_name}'] .results-table-header-help-icon")
        icon.hover()
        popup.wait_for()
        page.wait_for_timeout(300)
        assert set(position.split()) <= set(popup.get_attribute("class").split())
        icon_box, popup_box = icon.bounding_box(), popup.bounding_box()
        for axis, size in [("x", "width"), ("y", "height")]:
            assert popup_box[axis] - (icon_box[axis] + icon_box[size]) < 15
            assert icon_box[axis] - (popup_box[axis] + popup_box[size]) < 15
        popup_widths.append(round(popup_box["width"]))
        page.mouse.move(5, 5)
        popup.wait_for(state="hidden")
    assert min(popup_widths) == max(popup_widths) > 300
    assert state["pageErrors"] == []


def test_a_heading_icons_popup_fits_in_the_window_when_its_help_text_is_longer_than_the_window(open_search_page):
    """The help text of the ENCODE tissues column, which lists all tissue categories, scrolls inside its popup, so that
    all of it can be read, also in a narrow window, where its long list of tissue codes is broken into several lines."""
    page, state = open_search_page("showRs=1&showColumns=encodeTotalRnaExpressedTissueCategories")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    popup = page.locator(".ui.popup.visible")
    for window_width, window_height in [(1280, 720), (400, 700)]:
        page.set_viewport_size({"width": window_width, "height": window_height})
        page.locator("#results-table th .results-table-header-help-icon").hover()
        popup.wait_for()
        page.wait_for_timeout(300)
        popup_box = popup.bounding_box()
        assert popup_box["x"] >= 0 and popup_box["x"] + popup_box["width"] <= window_width
        assert popup_box["y"] >= 0 and popup_box["y"] + popup_box["height"] <= window_height
        assert popup.locator(".results-table-header-help-text").evaluate("element => element.scrollHeight") > window_height
        popup.hover()
        page.mouse.wheel(0, 3000)
        page.wait_for_function("""() => {
            const element = document.querySelector('.ui.popup.visible .results-table-header-help-text')
            return element.scrollTop + element.clientHeight >= element.scrollHeight - 1
        }""")
        page.mouse.move(5, 5)
        popup.wait_for(state="hidden")
    assert state["pageErrors"] == []


def test_a_heading_icons_popup_stays_next_to_its_icon_and_in_the_window_when_the_page_is_scrolled(open_search_page):
    """The table's headings stay at the top of the window while its rows are scrolled, and an open popup stays with them.
    The popup of an icon at the window's left or right edge extends away from that edge."""
    page, state = open_search_page("showRs=1&showColumns=" + urllib.parse.quote(
        "Asm305_Stdev,Asm305TotalLength_Stdev,AoU1_Stdev,AoU2Mid_Stdev,AoU2High_Stdev"))
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    page.set_viewport_size({"width": 800, "height": 720})
    popup = page.locator(".ui.popup.visible")
    page.evaluate("""() => {
        window.searchResults.rows = Array(100).fill(window.searchResults.rows[0])
        displaySearchResults()
    }""")
    for column_name, distance_from_left_edge in [("Asm305_Stdev", 5), ("AoU2Mid_Stdev", 430), ("AoU2High_Stdev", 778)]:
        icon = page.locator(f"#results-table th[data-column='{column_name}'] .results-table-header-help-icon")
        page.evaluate("scrollX => window.scrollTo(scrollX, 1000)",
                      page.evaluate("() => window.scrollX") + icon.bounding_box()["x"] - distance_from_left_edge)
        icon.hover()
        popup.wait_for()
        page.wait_for_timeout(300)
        icon_box, popup_box = icon.bounding_box(), popup.bounding_box()
        assert abs(icon_box["x"] - distance_from_left_edge) < 2
        assert 0 <= popup_box["y"] - (icon_box["y"] + icon_box["height"]) < 15
        # The popup's padding is 14px, so its text is in the window
        assert popup_box["x"] > -14 and popup_box["x"] + popup_box["width"] < 800 + 14
        page.mouse.wheel(0, 400)
        page.wait_for_function("() => window.scrollY === 1400")
        assert [icon.bounding_box(), popup.bounding_box()] == [icon_box, popup_box]
        page.mouse.move(400, 700)
        popup.wait_for(state="hidden")
    assert state["pageErrors"] == []


def test_the_sigma_asm305_search_columns_show_rank_coloring_and_ask_for_their_ranks(open_search_page):
    """The σAsm305:LPS and σAsm305:Length search columns show each standard deviation with its rank tier, colored like
    the other σ columns, and the search asks for their rank columns. They're in the column chooser and the polymorphism
    filter choices, and σAsm305:LPS (but not σAsm305:Length) is among the columns shown by default. The search columns,
    the column chooser and the filter choices no longer include the T2T histogram or σT2T."""
    page, state = open_search_page(f"showRs=1&showColumns={urllib.parse.quote('ReferenceRegion,Asm305_Stdev,Asm305TotalLength_Stdev')}")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    headers = [text.strip() for text in page.locator("#results-table thead th.results-table-sortable-header").all_inner_texts()]
    assert headers == ["Interval (hg38)", "σAsm305:LPS", "σAsm305:Length"]
    cells = page.evaluate("""() => [...document.querySelectorAll('#results-table tbody tr:first-child td')].slice(2, 4)
        .map(td => ({text: td.innerText.replace(/\\s+/g, ' ').trim(), backgroundColor: td.style.backgroundColor}))""")
    assert cells == [{"text": "7.37 (top 1%)", "backgroundColor": "rgb(255, 204, 204)"},
                     {"text": "8.84 (rank)", "backgroundColor": ""}]
    selected_columns = re.match(r"SELECT (.*?) FROM ", state["querySql"][-1]).group(1).split(", ")
    for column in ["Asm305_Stdev", "Asm305TotalLength_Stdev"]:
        for suffix in ["", "RankByMotif", "RankTotalNumberByMotif", "RankPercentile"]:
            assert f"{column}{suffix}" in selected_columns
    column_lists = page.evaluate("""() => ({
        searchColumns: RESULTS_TABLE_COLUMN_NAMES,
        columnChooser: RESULTS_TABLE_COLUMN_SELECTION_CHECKBOXES_BY_DIALOG_COLUMN.flat(),
        shownByDefault: DEFAULT_GLOBAL_PAGE_STATE['showColumns'].split(SHOW_COLUMNS_VALUE_DELIMITER),
        filterChoices: POLYMORPHISM_FILTER_CHOICES.map(choice => [choice.value, choice.column]),
        helpText: TABLE_COLUMNS.Asm305_Stdev.helpText,
    })""")
    assert {"Asm305_Stdev", "Asm305TotalLength_Stdev"} <= set(column_lists["columnChooser"])
    assert {"Asm305_Stdev", "Asm305_AlleleHistogram"} <= set(column_lists["shownByDefault"])
    assert not {"Asm305TotalLength_Stdev", "HPRC256_Stdev", "HPRC256_AlleleHistogram"} & set(column_lists["shownByDefault"])
    for choice in [["sigma_Asm305", "Asm305_Stdev"], ["sigma_Asm305TotalLength", "Asm305TotalLength_Stdev"],
                   ["pctile_Asm305", "Asm305_StdevRankPercentile"],
                   ["pctile_Asm305TotalLength", "Asm305TotalLength_StdevRankPercentile"]]:
        assert choice in column_lists["filterChoices"]
    assert [name for name in column_lists["searchColumns"] + column_lists["columnChooser"]
            + [value for choice in column_lists["filterChoices"] for value in choice] if "T2T" in name] == []
    assert "longest pure stretch of the catalog motif" in column_lists["helpText"]
    assert not state["pageErrors"], state["pageErrors"]
    assert not state["networkRequests"]["escaped"], state["networkRequests"]["escaped"]


def test_a_sigma_asm305_filter_in_a_link_searches_on_the_asm305_stdev(open_search_page):
    """A link whose polymorphism filter is σAsm305:LPS ≥ 2 searches for loci whose Asm305_Stdev is at least 2."""
    page, state = open_search_page(
        f"showRs=1&showColumns={SHOWN_COLUMNS_OF_THE_FILTER_LINKS}&showAdvFilters=1&pFilter=1&pFilterType=sigma_Asm305&pThreshold=2")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    assert "Asm305_Stdev >= 2" in state["querySql"][-1]
    assert page.evaluate("() => $('#polymorphism-filter-dropdown').dropdown('get value')") == "sigma_Asm305"
    assert not state["pageErrors"], state["pageErrors"]
    assert not state["networkRequests"]["escaped"], state["networkRequests"]["escaped"]


# The note the search page shows when it removes a link's filters on σT2T
REMOVED_SIGMA_T2T_FILTER_NOTE = "This link's σT2T filter was removed, since the 78-assembly T2T data is no longer on the site."


def test_an_old_link_with_sigma_t2t_filters_drops_them_and_shows_a_note(open_search_page):
    """A link from before σT2T was removed, whose main polymorphism filter and one extra filter row use σT2T, opens with
    those filters removed (the other extra row kept) and a one-line note, runs its search without them, and writes the
    URL without them. A link without σT2T shows no note."""
    extra_filters = "OR|sigma_T2T|1;OR|sigma_HPRC256|2"
    page, state = open_search_page(
        f"showRs=1&showColumns={SHOWN_COLUMNS_OF_THE_FILTER_LINKS}&showAdvFilters=1&pFilter=1&pFilterType=sigma_T2T"
        f"&pThreshold=0.5&epf={urllib.parse.quote(extra_filters)}")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    note = page.locator("#removed-standard-deviation-filter-message")
    assert note.is_visible()
    assert note.inner_text().strip() == REMOVED_SIGMA_T2T_FILTER_NOTE
    assert "StdevFromT2TAssemblies" not in state["querySql"][-1]
    assert "HPRC256_Stdev >= 2" in state["querySql"][-1]
    url_hash = page.evaluate("() => decodeURIComponent(window.location.hash)")
    assert "sigma_T2T" not in url_hash and "sigma_HPRC256" in url_hash
    assert page.evaluate("() => $('input[name=\"polymorphismFilter\"]').prop('checked')") is False
    assert not state["pageErrors"], state["pageErrors"]

    page2, state2 = open_search_page(
        f"showRs=1&showColumns={SHOWN_COLUMNS_OF_THE_FILTER_LINKS}&showAdvFilters=1&pFilter=1&pFilterType=sigma_HPRC256"
        "&pThreshold=0.5")
    page2.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    assert not page2.locator("#removed-standard-deviation-filter-message").is_visible()
    assert not state2["pageErrors"], state2["pageErrors"]
    assert not state["networkRequests"]["escaped"] and not state2["networkRequests"]["escaped"]


def test_an_old_link_with_sigma_t2t_custom_filters_drops_them_and_shows_a_note(open_search_page):
    """A link from before σT2T was removed, with custom filters on StdevFromT2TAssemblies in two filter groups, opens
    with those filters removed, along with the group they leave empty (the other group's HPRC256_Stdev filter kept), and
    the same note, runs its search without them, and writes the URL without them."""
    custom_filters = "StdevFromT2TAssemblies|>|0.5|AND;HPRC256_Stdev|>=|2|AND;AND;StdevFromT2TAssemblies|<|3|OR"
    page, state = open_search_page(
        f"showRs=1&showColumns={SHOWN_COLUMNS_OF_THE_FILTER_LINKS}&showAdvFilters=1&cf={urllib.parse.quote(custom_filters)}")
    page.locator("#results-table tbody tr").first.wait_for(timeout=30000)
    note = page.locator("#removed-standard-deviation-filter-message")
    assert note.is_visible()
    assert note.inner_text().strip() == REMOVED_SIGMA_T2T_FILTER_NOTE
    assert page.evaluate("() => customFilterGroups") == [
        {"conjunction": "AND", "filters": [{"column": "HPRC256_Stdev", "operator": ">=", "value": "2", "enabled": True}]}]
    assert "StdevFromT2TAssemblies" not in state["querySql"][-1]
    assert "HPRC256_Stdev >= 2" in state["querySql"][-1]
    url_hash = page.evaluate("() => decodeURIComponent(window.location.hash)")
    assert "StdevFromT2TAssemblies" not in url_hash and "HPRC256_Stdev|>=|2" in url_hash
    assert not state["pageErrors"], state["pageErrors"]
    assert not state["networkRequests"]["escaped"], state["networkRequests"]["escaped"]


def read_columns_checked_in_the_export_dialog(page):
    """Opens the search page's TSV Export dialog and returns the columns it checks."""
    return page.evaluate("""() => {
        showExportOptionsDialog('tsv', {showColumns: true})
        return [...document.querySelectorAll('#export-column-checkboxes input[type="checkbox"]:checked')]
            .map(checkbox => checkbox.dataset.columnName)
    }""")


def test_the_export_dialog_checks_an_asm305_column_only_for_a_shown_asm305_column(open_search_page):
    """For a visitor with no saved export selection, the Export dialog checks the columns that the shown table columns
    need. With the default columns, which show the Asm305 Allele Distribution column, those include the Asm305 columns
    that column needs. With an HPRC256 Allele Distribution column and no Asm305 column shown, it checks no Asm305
    column, although that column needs the Asm305 standard deviations and LPS histograms for its popups. With the
    σAsm305:LPS column shown too, it checks Asm305_Stdev, and still not Asm305TotalLength_Stdev, which only the Allele
    Distribution column needs."""
    page, state = open_search_page("")
    page.wait_for_function("() => typeof showExportOptionsDialog === 'function' && !!GLOBAL_PAGE_STATE['showColumns']")
    assert page.evaluate("() => localStorage.getItem('exportColumnSelections')") is None
    checked_columns = read_columns_checked_in_the_export_dialog(page)
    assert {"Asm305_Stdev", "Asm305_AlleleHistogram"} <= set(checked_columns)

    page1, state1 = open_search_page(f"showColumns={urllib.parse.quote('ReferenceRegion,HPRC256_AlleleHistogram')}")
    page1.wait_for_function("() => typeof showExportOptionsDialog === 'function' && !!GLOBAL_PAGE_STATE['showColumns']")
    checked_columns = read_columns_checked_in_the_export_dialog(page1)
    assert {"HPRC256_Stdev", "HPRC256_AlleleHistogram"} <= set(checked_columns)
    assert [column for column in checked_columns if column.startswith("Asm305")] == []
    assert not state1["pageErrors"], state1["pageErrors"]
    assert not state1["networkRequests"]["escaped"]

    page2, state2 = open_search_page(
        f"showColumns={urllib.parse.quote('ReferenceRegion,HPRC256_AlleleHistogram,Asm305_Stdev')}")
    page2.wait_for_function("() => typeof showExportOptionsDialog === 'function' && !!GLOBAL_PAGE_STATE['showColumns']")
    checked_columns = read_columns_checked_in_the_export_dialog(page2)
    assert "Asm305_Stdev" in checked_columns and "HPRC256_Stdev" in checked_columns
    assert "Asm305TotalLength_Stdev" not in checked_columns
    assert not state["pageErrors"] and not state2["pageErrors"], state["pageErrors"] + state2["pageErrors"]
    assert not state["networkRequests"]["escaped"] and not state2["networkRequests"]["escaped"]


def test_the_search_page_polymorphism_dialog_lists_the_asm305_sigmas_and_draws_only_the_asm305_lps_charts(open_search_page):
    """The search asks for the Asm305 standard deviations and the Asm305 LPS histograms, but not the Asm305 total
    length histograms, so the polymorphism dialog of the example locus's recorded search row lists σAsm305:LPS and
    σAsm305:Length and draws the HPRC256 charts and the two Asm305 LPS charts, each right after the HPRC256 LPS chart
    of its kind, but no Asm305 total length chart."""
    page, state = open_search_page("")
    page.wait_for_function("() => typeof generatePolymorphismDialogContent === 'function'")
    search_row = read_recorded_row(build_search_page_recording_path(EXAMPLE_LOCUS_ID))
    assert search_row["Asm305_Stdev"] is not None and search_row["Asm305_AlleleHistogram"]
    assert search_row["Asm305_BiallelicHistogram"] and "Asm305TotalLength_AlleleHistogram" not in search_row
    dialog = page.evaluate("""(row) => {
        const dialogEl = document.createElement('div')
        dialogEl.innerHTML = generatePolymorphismDialogContent(row)
        return {
            requiredAsm305Columns: REQUIRED_DATA_COLUMNS_FOR_POLYMORPHISM_COLUMN.filter(column => column.startsWith('Asm305')),
            chartColumns: [...dialogEl.querySelectorAll('canvas')].map(canvas => canvas.dataset.frequenciesColumn),
            boldTexts: [...dialogEl.querySelectorAll('b')].map(b => b.textContent),
            sigmaSubscripts: [...dialogEl.querySelectorAll('table sub')].map(sub => sub.textContent),
        }
    }""", search_row)
    assert dialog["requiredAsm305Columns"] == ["Asm305_Stdev", "Asm305TotalLength_Stdev", "Asm305_AlleleHistogram",
                                               "Asm305_BiallelicHistogram"]
    assert [column for column in dialog["chartColumns"] if column.startswith("Asm305")] == [
        "Asm305_AlleleHistogram", "Asm305_BiallelicHistogram"]
    for hprc256_column, asm305_column in [("HPRC256_AlleleHistogram", "Asm305_AlleleHistogram"),
                                          ("HPRC256_BiallelicHistogram", "Asm305_BiallelicHistogram")]:
        assert dialog["chartColumns"][dialog["chartColumns"].index(hprc256_column) + 1] == asm305_column
    assert [text for text in dialog["boldTexts"] if "Asm305" in text] == [
        "Allele Frequencies (LPS) from 305 diploid haplotype-resolved assemblies (Asm305)",
        "Genotype Heatmap (LPS) from 305 diploid haplotype-resolved assemblies (Asm305)"]
    assert {"Asm305:LPS", "Asm305:Length"} <= set(dialog["sigmaSubscripts"])
    assert not state["pageErrors"], state["pageErrors"]
    assert not state["networkRequests"]["escaped"], state["networkRequests"]["escaped"]
