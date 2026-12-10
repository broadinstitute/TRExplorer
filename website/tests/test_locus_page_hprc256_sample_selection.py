"""Page tests of the HPRC256 charts and sample selection on locus pages and in the search page's polymorphism dialog.

The tests open the generated locus.html and index.html. Every query_db request to the BigQuery proxy is answered from
the recordings in fixtures/hprc256/main_catalog_responses/ (written once by record_hprc256_locus_page_fixtures.py),
matched on the request's SQL with whitespace collapsed and with any main catalog table's timestamp ignored (see
build_replay_key_of_sql), and every request to the HPRC256 locus lookup service from the per-locus fixtures in
fixtures/hprc256/ (or, for the requests with source=asm305 that the locus page sends for its Asm305 charts, from the
fixtures in fixtures/asm305/). Any other request to cloudfunctions.net or run.app is aborted and fails the test. The
page's own files and its CDN libraries and fonts are fetched; the site's analytics get an empty answer. Nothing reaches
the live site.

The expected chart values come from the per-locus fixtures' expectedRowsByTable: each interval's reference TSV rows, in
the form of the former HPRC256 tables' rows (see data-prep/hprc-lps/write_HPRC256_page_test_fixtures.py), with one
column per population and sex filter.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_hprc256_sample_selection.py -q
"""

import copy
import json
import re
import urllib.parse

import pytest
from playwright.sync_api import TimeoutError as PlaywrightTimeoutError

from browser_context_that_answers_requests_locally import open_browser_context_that_answers_requests_locally
from record_hprc256_locus_page_fixtures import (
    EXAMPLE_LOCUS_ID, HPRC256_FIXTURES_DIR, LOCUS_IDS_OF_RECORDED_LOCUS_PAGES, RECORDED_RESPONSES_DIR,
    build_locus_page_recording_path, build_search_page_recording_path)

# The name of a main catalog table, whose timestamp changes with every catalog reload: the loader writes a new table
# catalog_<yyyymmdd>_<hhmmss> and the page is pointed at it
MAIN_CATALOG_TABLE_NAME_PATTERN = re.compile(r"\bcatalog_\d{8}_\d{6}\b")

# Added to the failure message of a test whose page sent a query_db request that no recording answers
HOW_TO_RECORD_THE_CATALOG_RESPONSES_AGAIN = (
    "If the page's catalog query changed (e.g. it now selects other columns), delete the outdated files in "
    f"{RECORDED_RESPONSES_DIR} and run python3 website/tests/record_hprc256_locus_page_fixtures.py from the "
    "repository root, which records the missing files again. Each recorded page load sends one query to the live "
    "BigQuery proxy, about 1 GiB of the site's daily quota.")


def build_replay_key_of_sql(sql):
    """Returns the key that matches a query_db request with its recording: the request's SQL with whitespace collapsed
    and the timestamp of any main catalog table name replaced by a fixed token. The recordings then still answer the
    page after a catalog reload points it at a newer table, while everything else in the SQL (project, dataset, columns,
    conditions) has to match exactly."""
    return MAIN_CATALOG_TABLE_NAME_PATTERN.sub("catalog_TIMESTAMP", " ".join(sql.split()))


LOCUS_FIXTURES_BY_LOCUS_ID = {
    fixture["locusId"]: fixture
    for fixture in (json.loads(path.read_text()) for path in sorted(HPRC256_FIXTURES_DIR.glob("*.json")))
}

# The lookup service's answers with source=asm305 (written by write_asm305_lookup_service_fixtures.py), which the locus
# page asks for to draw its Asm305 charts' Population and Sex views and select their genomes
ASM305_FIXTURES_DIR = HPRC256_FIXTURES_DIR.parent / "asm305"
ASM305_FIXTURES_BY_LOCUS_ID = {
    fixture["locusId"]: fixture
    for fixture in (json.loads(path.read_text()) for path in sorted(ASM305_FIXTURES_DIR.glob("*.json")))
}

RECORDED_RESPONSE_BODY_BY_REPLAY_KEY = {
    build_replay_key_of_sql(exchange["requestBody"]["sql"]): exchange["responseBody"]
    for path in sorted(RECORDED_RESPONSES_DIR.glob("*.json"))
    for exchange in json.loads(path.read_text())["queryDbExchanges"]
}

# A chrX locus outside the pseudoautosomal regions, whose male samples have one allele each
CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS = "X-104461944-104461953-T"

# The example locus's sample with the one 70-repeat LPS allele, and the sample that is alone in the total length
# genotype heatmap's 87-92 x 87-92 cell
EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE = "HG00133"
EXAMPLE_LOCUS_SAMPLE_IN_THE_87_92_TOTAL_LENGTH_CELL = "HG01969"

POPULATIONS = ["AFR", "AMR", "EAS", "EUR", "SAS"]

# Every Population and Sex dropdown setting, as (population, sex), with '' for All
POPULATION_AND_SEX_FILTERS = [(population, sex) for population in [""] + POPULATIONS for sex in ["", "female", "male"]]

# For each stratified-chart kind (a key of HPRC256_STRATIFIED_CHARTS): the expectedRowsByTable table its values come
# from, the column that holds the all-samples value (each filter's column is this name followed by "__" and the
# stratum), and what the chart draws
CHART_KIND_PROPERTIES = {
    "allele": ("lps", "AlleleSizeHistogram", "bars"),
    "biallelic": ("lps", "BiallelicHistogram", "genotypeCells"),
    "totalLengthAllele": ("total_length", "AlleleSizeHistogram", "bars"),
    "totalLengthBiallelic": ("total_length", "BiallelicHistogram", "genotypeCells"),
    "purity": ("purity", "AlleleSizeAndPurityDistribution", "sizeAndValueCells"),
    "methylation": ("methylation", "AlleleSizeAndMethylationDistribution", "sizeAndValueCells"),
}

# The chart kinds that follow the locus page's interval selector (the total length charts have one interval per locus)
CHART_KINDS_THAT_FOLLOW_THE_INTERVAL_SELECTOR = ["allele", "biallelic", "purity", "methylation"]

INTERVAL_COLUMN_BY_TABLE = {"lps": "Interval", "total_length": "Interval", "purity": "interval", "methylation": "interval"}

# The containers of the HPRC256 charts: the locus page's section and the search page's polymorphism dialog
LOCUS_PAGE_CHARTS = "#locus-page-polymorphism-data"
SEARCH_PAGE_DIALOG_CHARTS = "#polymorphism-dialog-content"

# A bar, cell or allele sequence row with a count from 1 to this number can be selected and highlighted
MAX_COUNT_OF_A_SELECTABLE_BIN = 5

# The summary statistics table's columns (SUMMARY_STATS_COLUMNS suffixes) and the LPS row fields they show
LPS_ROW_FIELD_BY_SUMMARY_TABLE_COLUMN_SUFFIX = {
    "MinAllele": "Min", "Median": "Median", "99thPercentile": "99thPercentile", "MaxAllele": "Max",
    "NumCalledAlleles": "NumCalledAlleles", "ModeAllele": "Mode", "Stdev": "Stdev",
}

# Functions the tests call in the page, added before the page's own scripts run
PAGE_TEST_HELPERS_JS = """
window.hprc256PageTestHelpers = {
    // The Population/Sex controls of a chart kind among the charts in chartsContainer
    findControls: (chartsContainer, chartKind) =>
        document.querySelector(`${chartsContainer} .hprc256-stratum-controls[data-chart-kind="${chartKind}"]`),

    // The chart drawn above a chart's controls, or undefined
    getChart: (controlsEl) => Chart.getChart(controlsEl.parentElement.querySelector('canvas')),

    // What a chart shows: its dropdowns, its notes, whether clicks select samples, and its bars or cells. null when the
    // page has no such chart.
    readChart: (chartsContainer, chartKind) => {
        const helpers = window.hprc256PageTestHelpers
        const controlsEl = helpers.findControls(chartsContainer, chartKind)
        if (!controlsEl) return null
        const chart = helpers.getChart(controlsEl)
        const popSelect = controlsEl.querySelector('.hprc256-pop-select')
        const sexSelect = controlsEl.querySelector('.hprc256-sex-select')
        const isShown = (element) => element.style.display !== 'none'
        const selectionNoteEl = controlsEl.querySelector('.hprc256-selection-note')
        const reading = {
            population: popSelect.value,
            sex: sexSelect.value,
            areDropdownsDisabled: popSelect.disabled && sexSelect.disabled,
            dropdownTitle: popSelect.title,
            isEmptyNoteShown: isShown(controlsEl.querySelector('.hprc256-stratum-empty-note')),
            isErrorNoteShown: isShown(controlsEl.querySelector('.hprc256-stratum-error-note')),
            selectionNote: isShown(selectionNoteEl) ? selectionNoteEl.textContent : '',
            hasClickHandler: !!(chart && chart.config.options.onClick),
            type: chart ? chart.config.type : null,
        }
        if (chart && chart.config.type === 'bar') {
            reading.labels = chart.data.labels
            reading.counts = chart.data.datasets[0].data
        } else if (chart) {
            reading.xLabels = chart.config.options.scales.x.labels
            reading.cells = chart.data.datasets[0].data.map(cell => [cell.x, cell.y, cell.v])
        }
        return reading
    },

    // Sets a chart's Population and Sex dropdowns, runs their change handler to the end, and reads the chart
    setFilterAndReadChart: async (chartsContainer, chartKind, population, sex) => {
        const helpers = window.hprc256PageTestHelpers
        const controlsEl = helpers.findControls(chartsContainer, chartKind)
        controlsEl.querySelector('.hprc256-pop-select').value = population
        controlsEl.querySelector('.hprc256-sex-select').value = sex
        await handleHprc256DropdownChange(controlsEl, window.searchResults.rows[0])
        return helpers.readChart(chartsContainer, chartKind)
    },

    // The highlighted bars of a bar chart as [allele size, count], read from the outlines the chart draws, or the
    // highlighted cells of a heatmap as [x, y, count], read from their borders
    readHighlightedDataPoints: (chartsContainer, chartKind) => {
        const helpers = window.hprc256PageTestHelpers
        const chart = helpers.getChart(helpers.findControls(chartsContainer, chartKind))
        if (!chart) return []
        if (chart.config.type === 'bar') {
            const colorNormalizer = document.createElement('canvas').getContext('2d')
            colorNormalizer.strokeStyle = HIGHLIGHTED_DATA_POINT_BORDER_COLOR
            const highlightColor = colorNormalizer.strokeStyle
            const outlineCenters = []
            const ctx = chart.ctx
            ctx.strokeRect = function(x, y, width, height) {
                if (this.strokeStyle === highlightColor) outlineCenters.push(x + width / 2)
                return CanvasRenderingContext2D.prototype.strokeRect.call(this, x, y, width, height)
            }
            try {
                chart.draw()
            } finally {
                delete ctx.strokeRect
            }
            const bars = chart.getDatasetMeta(0).data
            return outlineCenters.map(center => {
                let nearestIndex = 0
                bars.forEach((bar, index) => {
                    if (Math.abs(bar.x - center) < Math.abs(bars[nearestIndex].x - center)) nearestIndex = index
                })
                return [chart.data.labels[nearestIndex], chart.data.datasets[0].data[nearestIndex]]
            })
        }
        return chart.getDatasetMeta(0).data
            .map((cell, index) => [cell, chart.data.datasets[0].data[index]])
            .filter(([cell]) => cell.options.borderColor === HIGHLIGHTED_DATA_POINT_BORDER_COLOR)
            .map(([, dataPoint]) => [dataPoint.x, dataPoint.y, dataPoint.v])
    },

    // The point to click or hover for a bar (by allele size) or a heatmap cell (by its x and y labels), after
    // scrolling its chart into view, with the count it shows. null when the chart has no such bar or cell.
    findDataPointPosition: (chartsContainer, chartKind, xLabel, yLabel) => {
        const helpers = window.hprc256PageTestHelpers
        const chart = helpers.getChart(helpers.findControls(chartsContainer, chartKind))
        chart.canvas.scrollIntoView({block: 'center'})
        const rect = chart.canvas.getBoundingClientRect()
        if (chart.config.type === 'bar') {
            const index = chart.data.labels.indexOf(xLabel)
            if (index < 0) return null
            // A click anywhere in a bar's column counts as one on the bar
            return {x: rect.left + chart.getDatasetMeta(0).data[index].x,
                    y: rect.top + (chart.chartArea.top + chart.chartArea.bottom) / 2,
                    count: chart.data.datasets[0].data[index]}
        }
        const index = chart.data.datasets[0].data.findIndex(cell => cell.x === xLabel && cell.y === yLabel)
        if (index < 0) return null
        const center = chart.getDatasetMeta(0).data[index].getCenterPoint()
        return {x: rect.left + center.x, y: rect.top + center.y, count: chart.data.datasets[0].data[index].v}
    },

    // The extra tooltip lines of the chart's active tooltip
    readTooltipLines: (chartsContainer, chartKind) => {
        const helpers = window.hprc256PageTestHelpers
        const chart = helpers.getChart(helpers.findControls(chartsContainer, chartKind))
        return chart.tooltip.opacity > 0 ? chart.tooltip.afterBody : []
    },

    // The selection of a dataset (one of PER_SAMPLE_DATASETS, HPRC256 by default): its state, the page state and URL
    // that keep it, and its selected samples panel
    readSelection: (dataset = HPRC256_PER_SAMPLE_DATASET) => {
        const state = dataset.selectionState
        const samples = state.locusData ? state.locusData.intervals[0].samples : []
        const idPrefix = dataset.elementIdPrefix
        const panelTitle = document.querySelector(`#locus-page-${idPrefix}-selected-samples b`)
        return {
            selectedSampleIds: samples.filter(sample => state.selectedSampleCodes.has(sample.code)).map(sample => sample.sampleId),
            chartKindsTurnedOff: [...state.chartKindsTurnedOff],
            pageStateValue: GLOBAL_PAGE_STATE[dataset.selectedSampleIdsPageStateKey],
            urlHash: decodeURIComponent(window.location.hash),
            panelTitleAndInstructions: panelTitle ? panelTitle.parentElement.innerText.trim().split('\\n') : [],
            panelHeaders: [...document.querySelectorAll(`#${idPrefix}-selected-samples-table thead th`)].map(th => th.innerText.trim()),
            panelRows: [...document.querySelectorAll(`#${idPrefix}-selected-samples-table tbody tr`)].map(
                tr => [...tr.children].map(td => td.innerText.trim())),
            alleleSequencesPanelHeaders: [...document.querySelectorAll(`#${idPrefix}-selected-samples-allele-sequences-table thead th`)]
                .map(th => th.innerText.trim()),
            alleleSequencesPanelRows: [...document.querySelectorAll(`#${idPrefix}-selected-samples-allele-sequences-table tbody tr`)].map(
                tr => [...tr.children].map(td => td.innerText.trim())),
        }
    },

    // Where the selected samples panel is and what it holds: its place among the locus page's sections, the last
    // chart above it, its title and instructions, its buttons and text boxes, and the positions (in page coordinates)
    // of the panel, the last chart, the title and instructions, and the Clear Selection button
    readSelectionPanelLayout: () => {
        const panel = document.querySelector('#locus-page-hprc256-selected-samples')
        const charts = document.querySelector('#locus-page-polymorphism-data')
        const literatureReview = document.querySelector('#locus-page-literature-review')
        const isAfter = (element, otherElement) =>
            !!(otherElement.compareDocumentPosition(element) & Node.DOCUMENT_POSITION_FOLLOWING)
        const readPagePosition = (element) => {
            const rect = element.getBoundingClientRect()
            return {top: rect.top + window.scrollY, bottom: rect.bottom + window.scrollY, left: rect.left, right: rect.right}
        }
        const lastChartCanvas = [...charts.querySelectorAll('canvas')].pop()
        const title = [...panel.querySelectorAll('b')].find(b => b.textContent === 'Selected HPRC256 Samples')
        const clearButton = panel.querySelector('#hprc256-clear-selected-samples-button')
        return {
            isAfterTheCharts: isAfter(panel, charts),
            isBeforeTheLiteratureReview: isAfter(literatureReview, panel),
            lastChartColumn: lastChartCanvas.dataset.frequenciesColumn,
            lastChartTitle: lastChartCanvas.parentElement.querySelector('b').textContent,
            titleAndInstructions: title ? title.parentElement.innerText.trim().split('\\n') : [],
            buttonLabels: [...panel.querySelectorAll('button')].map(button => button.innerText.trim()),
            numTextBoxes: panel.querySelectorAll('input, textarea').length,
            panelPosition: readPagePosition(panel),
            lastChartPosition: readPagePosition(lastChartCanvas),
            titleAndInstructionsPosition: title ? readPagePosition(title.parentElement) : null,
            clearButtonPosition: clearButton ? readPagePosition(clearButton) : null,
        }
    },

    // The Allele Sequences table rows, by allele sequence row id: those it shows, those the selection marks as
    // selectable and as highlighted, and the selection note above the table
    readAlleleSequencesTable: () => {
        const rows = [...document.querySelectorAll('#decomposed-alleles-table-container tbody tr[data-allele-sequence-row-id]')]
        const rowIds = (filteredRows) => filteredRows.map(tr => Number(tr.dataset.alleleSequenceRowId))
        const noteEl = document.querySelector('#locus-page-allele-sequences .hprc256-selection-note')
        return {
            shownRowIds: rowIds(rows),
            selectableRowIds: rowIds(rows.filter(tr => tr.classList.contains('hprc256-selectable-allele-row'))),
            highlightedRowIds: rowIds(rows.filter(tr => tr.classList.contains('hprc256-highlighted-allele-row'))),
            note: noteEl && noteEl.style.display !== 'none' ? noteEl.textContent : '',
        }
    },

    // The summary statistics tables' rows, each {alleleGroup, name, cells}, where alleleGroup names the table the row
    // is in (allAlleles, shorterAllele or maleAlleleOnChrXOrY)
    readSummaryTable: () => [...document.querySelectorAll('#locus-page-summary-stats table tbody tr')]
        .filter(tr => tr.children.length > 1)
        .map(tr => ({
            alleleGroup: tr.closest('[data-allele-group]')?.dataset.alleleGroup ?? '',
            name: tr.querySelector('td b')?.innerText.trim() ?? '',
            cells: [...tr.children].slice(1).map(td => td.innerText.trim()),
        })),

    // The summary statistics table cells that rows of values (by SUMMARY_STATS_COLUMNS suffix) would have. The rows
    // come as JSON text, since Playwright passes every zero float as -0, which toLocaleString writes as "-0".
    formatSummaryTableCells: (rowsOfValuesByColumnSuffixJson) => JSON.parse(rowsOfValuesByColumnSuffixJson).map(
        valuesByColumnSuffix => SUMMARY_STATS_COLUMNS.map(column => column.format(valuesByColumnSuffix[column.suffix] ?? null))),
}
"""


def build_stratum_label(population, sex):
    """Returns the stratum of a Population and Sex dropdown setting, e.g. "AFR_female", "AFR", "male", or "" for All."""
    return "_".join(value for value in (population, sex) if value)


# The helpers below read the lookup service's HPRC256 answers by default. Given fixtures_by_locus_id=
# ASM305_FIXTURES_BY_LOCUS_ID, they read its Asm305 answers instead, whose one interval is the locus itself.

def find_service_intervals(locus_id, fixtures_by_locus_id=LOCUS_FIXTURES_BY_LOCUS_ID):
    """Returns the intervals the lookup service sends for a LocusId, narrowest first."""
    return [interval_data["interval"] for interval_data in
            fixtures_by_locus_id[locus_id]["serviceResponse"]["intervals"]]


def find_service_interval_data(locus_id, interval, fixtures_by_locus_id=LOCUS_FIXTURES_BY_LOCUS_ID):
    """Returns the lookup service's data for one interval of a LocusId."""
    return next(interval_data for interval_data in fixtures_by_locus_id[locus_id]["serviceResponse"]["intervals"]
                if interval_data["interval"] == interval)


def parse_allele_sizes(value):
    """Parses a sample's allele sizes, e.g. "9,15", "85" or "15,.", into (sizes, whether one allele is ".")."""
    if not value or value == ".":
        return [], False
    parts = value.split(",")
    return [int(part) for part in parts if part != "."], "." in parts


def parse_size_and_value_cells(value):
    """Parses a sample's purity or methylation cells, e.g. "9/0.96,86/1.0", into [(repeat count, value)]."""
    return [(int(cell.split("/")[0]), round(float(cell.split("/")[1]), 2)) for cell in value.split(",") if cell]


def parse_samples_of_interval(locus_id, interval, fixtures_by_locus_id=LOCUS_FIXTURES_BY_LOCUS_ID):
    """Returns the samples of one interval of a LocusId, in code order, from the lookup service's response."""
    service_response = fixtures_by_locus_id[locus_id]["serviceResponse"]
    samples = []
    for sample_id, entry in zip(
            service_response["sampleIdsInCodeOrder"],
            find_service_interval_data(locus_id, interval, fixtures_by_locus_id)["perSampleEntries"].split(";")):
        _, population, karyotype, lps, total_length, row_ids, purity, methylation = entry.split("|")
        samples.append({
            "sampleId": sample_id, "population": population,
            "sex": "female" if karyotype == "XX" else "male",
            "lps": parse_allele_sizes(lps), "totalLength": parse_allele_sizes(total_length),
            "alleleSequenceRowIds": [int(row_id) for row_id in row_ids.split(",") if row_id not in ("", ".")],
            "purity": parse_size_and_value_cells(purity), "methylation": parse_size_and_value_cells(methylation),
        })
    return samples


def find_sample(locus_id, interval, sample_id, fixtures_by_locus_id=LOCUS_FIXTURES_BY_LOCUS_ID):
    """Returns one sample of one interval of a LocusId."""
    return next(sample for sample in parse_samples_of_interval(locus_id, interval, fixtures_by_locus_id)
                if sample["sampleId"] == sample_id)


def list_lps_alleles_in_panel_order(locus_id, interval, sample):
    """Returns a sample's LPS alleles in the order the selected samples panel lists them: by the length of their allele
    sequences, shortest first, then by LPS (for a sample whose alleles are all called)."""
    sequence_lengths = [len(record.split("|")[0])
                        for record in find_service_interval_data(locus_id, interval)["uniqueAlleles"].split(";")]
    return [lps for _, lps in sorted(
        zip([sequence_lengths[row_id] for row_id in sample["alleleSequenceRowIds"]], sample["lps"][0]))]


def parse_allele_sequence_counts(locus_id, interval, fixtures_by_locus_id=LOCUS_FIXTURES_BY_LOCUS_ID):
    """Returns the count of each allele sequence record of an interval, by allele sequence row id."""
    return [int(record.split("|")[2]) for record in
            find_service_interval_data(locus_id, interval, fixtures_by_locus_id)["uniqueAlleles"].split(";")]


def read_recorded_row(recording_path):
    """Returns the catalog row of a recorded page's query."""
    return json.loads(recording_path.read_text())["queryDbExchanges"][0]["responseBody"]["rows"][0]


def find_interval_shown_by_chart(catalog_row, chart_kind, selected_interval):
    """Returns the interval a chart shows: the total length charts always show their catalog interval, and the others
    show the interval selected on the page, or by default the one their catalog column describes.

    Args:
        catalog_row: the locus's catalog row
        chart_kind: a key of CHART_KIND_PROPERTIES
        selected_interval: the interval selected on the page, or None for the default (narrowest) one
    """
    if chart_kind not in CHART_KINDS_THAT_FOLLOW_THE_INTERVAL_SELECTOR:
        return catalog_row["HPRC256TotalLength_Interval"]
    if selected_interval:
        return selected_interval
    if chart_kind == "methylation":
        return catalog_row["HPRC256_MethylationInterval"] or catalog_row["HPRC256_NarrowestInterval"]
    return catalog_row["HPRC256_NarrowestInterval"]


def find_expected_chart_value(locus_id, chart_kind, interval, population, sex):
    """Returns the value a chart should show for an interval and a filter, from the expected rows, or "" when the table
    has none."""
    table, column, _ = CHART_KIND_PROPERTIES[chart_kind]
    row = next((row for row in LOCUS_FIXTURES_BY_LOCUS_ID[locus_id]["expectedRowsByTable"][table]
                if row[INTERVAL_COLUMN_BY_TABLE[table]] == interval), None)
    stratum = build_stratum_label(population, sex)
    return (row or {}).get(f"{column}__{stratum}" if stratum else column) or ""


def build_genotype_cell_labeler(x_labels):
    """Returns a function that gives the label of the genotype heatmap bin holding an allele size, from the heatmap's
    axis labels: "start-end" labels for binned sizes, or the sizes themselves."""
    if isinstance(x_labels[0], str) and "-" in x_labels[0]:
        first_bin_start, first_bin_end = (int(number) for number in x_labels[0].split("-"))
        bin_size = first_bin_end - first_bin_start

        def find_bin_label(allele_size):
            bin_start = first_bin_start + (allele_size - first_bin_start) // bin_size * bin_size
            return f"{bin_start}-{bin_start + bin_size}"
        return find_bin_label
    return lambda allele_size: allele_size


def count_values_shown_in_chart(reading):
    """Returns the nonzero counts a chart shows, by bar label or by (x, y) cell labels."""
    if reading["type"] == "bar":
        return {label: count for label, count in zip(reading["labels"], reading["counts"]) if count}
    return {(x, round(y, 2) if isinstance(y, float) else y): count for x, y, count in reading["cells"] if count}


def count_expected_values(chart_type, value, reading):
    """Returns the counts a chart should show for a histogram or distribution value, keyed like
    count_values_shown_in_chart, using the chart's own binning of genotypes."""
    counts = {}
    for item in value.split(","):
        key, count = item.rsplit(":", 1)
        if chart_type == "bars":
            label = int(key.rstrip("x"))
        elif chart_type == "genotypeCells":
            find_label = build_genotype_cell_labeler(reading["xLabels"])
            short_allele, long_allele = sorted(int(allele) for allele in key.split("/"))
            label = (find_label(long_allele), find_label(short_allele))
        else:
            repeat_count, cell_value = key.split("/")
            label = (int(repeat_count), round(round(float(cell_value) / 0.02) * 0.02, 2))
        counts[label] = counts.get(label, 0) + int(count)
    return counts


def find_differences_between_chart_and_expected_value(label, reading, chart_type, expected_value):
    """Returns a description of each way a chart differs from what an expected value says it should show."""
    if reading is None:
        return [f"{label}: the page has no such chart, expected {expected_value[:200]!r}"] if expected_value else []
    if not expected_value:
        if reading["type"] is not None or not reading["isEmptyNoteShown"]:
            return [f"{label}: expected no data, the page shows a {reading['type']} chart "
                    f"(empty note shown: {reading['isEmptyNoteShown']})"]
        return []
    if reading["type"] is None:
        return [f"{label}: the page shows no chart (error note: {reading['isErrorNoteShown']}), "
                f"expected {expected_value[:200]!r}"]
    shown = count_values_shown_in_chart(reading)
    expected = count_expected_values(chart_type, expected_value, reading)
    differences = []
    differing_keys = sorted((key for key in shown.keys() | expected.keys() if shown.get(key) != expected.get(key)),
                            key=str)
    if differing_keys:
        differences.append(f"{label}: {len(differing_keys)} bars or cells differ, as (bar or cell, shown count, "
                           f"expected count): {[(key, shown.get(key), expected.get(key)) for key in differing_keys][:10]}")
    if chart_type == "sizeAndValueCells":
        outside_the_axis = sorted({repeat_count for repeat_count, _ in expected} - set(reading["xLabels"]))
        if outside_the_axis:
            differences.append(f"{label}: repeat counts {outside_the_axis} are outside the x axis")
    return differences


def find_differences_between_charts_and_expected_rows(page, charts_container, locus_id, catalog_row, selected_interval):
    """Shows every chart with every Population and Sex filter, and returns a description of each difference from the
    expected rows.

    Args:
        page: the page
        charts_container: LOCUS_PAGE_CHARTS or SEARCH_PAGE_DIALOG_CHARTS
        locus_id: the LocusId
        catalog_row: the locus's catalog row
        selected_interval: the interval selected on the page, or None for the default one
    """
    differences = []
    for chart_kind, (_, _, chart_type) in CHART_KIND_PROPERTIES.items():
        interval = find_interval_shown_by_chart(catalog_row, chart_kind, selected_interval)
        if page.evaluate("([container, kind]) => hprc256PageTestHelpers.findControls(container, kind) === null",
                         [charts_container, chart_kind]):
            differences += find_differences_between_chart_and_expected_value(
                f"{chart_kind} at {interval}", None, chart_type,
                find_expected_chart_value(locus_id, chart_kind, interval, "", ""))
            continue
        for population, sex in POPULATION_AND_SEX_FILTERS:
            reading = page.evaluate(
                "([container, kind, population, sex]) => hprc256PageTestHelpers.setFilterAndReadChart(container, kind, population, sex)",
                [charts_container, chart_kind, population, sex])
            differences += find_differences_between_chart_and_expected_value(
                f"{chart_kind} at {interval} for {build_stratum_label(population, sex) or 'All'}", reading, chart_type,
                find_expected_chart_value(locus_id, chart_kind, interval, population, sex))
    return differences


def read_chart(page, chart_kind, charts_container=LOCUS_PAGE_CHARTS):
    """Returns what a chart shows (see readChart in PAGE_TEST_HELPERS_JS)."""
    return page.evaluate("([container, kind]) => hprc256PageTestHelpers.readChart(container, kind)",
                         [charts_container, chart_kind])


def read_highlighted_data_points(page, chart_kind, charts_container=LOCUS_PAGE_CHARTS):
    """Returns a chart's highlighted bars as (allele size, count) or cells as (x, y, count), sorted."""
    return sorted(
        tuple(round(value, 2) if isinstance(value, float) else value for value in data_point)
        for data_point in page.evaluate(
            "([container, kind]) => hprc256PageTestHelpers.readHighlightedDataPoints(container, kind)",
            [charts_container, chart_kind]))


def read_selection(page):
    """Returns the selection, the page state and URL that keep it, and the selected samples panel."""
    return page.evaluate("() => hprc256PageTestHelpers.readSelection()")


def read_allele_sequences_table(page):
    """Returns the Allele Sequences table rows the selection marks, and the selection note above the table."""
    return page.evaluate("() => hprc256PageTestHelpers.readAlleleSequencesTable()")


def find_sample_values_in_chart(sample, chart_type, chart_kind):
    """Returns a sample's values in a chart: its allele sizes, its genotype (a single allele counted twice, None when
    it isn't fully called), or its purity or methylation cells."""
    if chart_type == "sizeAndValueCells":
        return sample[chart_kind]
    allele_sizes, is_partially_called = sample["lps" if chart_kind in ("allele", "biallelic") else "totalLength"]
    if chart_type == "bars":
        return allele_sizes
    if is_partially_called or not 1 <= len(allele_sizes) <= 2:
        return None
    return (min(allele_sizes), max(allele_sizes))


def find_expected_highlighted_data_points(reading, chart_type, chart_kind, expected_value,
                                          selected_samples_in_the_filter):
    """Returns the bars or cells a chart with sample selection should highlight, as read_highlighted_data_points gives
    them: those that hold a selected sample shown by the chart's filter and whose count in the expected value is from 1
    to MAX_COUNT_OF_A_SELECTABLE_BIN.

    Args:
        reading: what the chart shows (see read_chart), whose axis labels give the binning of genotypes
        chart_type: the chart's type in CHART_KIND_PROPERTIES
        chart_kind: a key of CHART_KIND_PROPERTIES
        expected_value: the histogram or distribution the chart should show (see find_expected_chart_value)
        selected_samples_in_the_filter: the selected samples that the chart's filter shows
    """
    expected_counts = count_expected_values(chart_type, expected_value, reading)
    labels_of_selected_samples = set()
    for sample in selected_samples_in_the_filter:
        values = find_sample_values_in_chart(sample, chart_type, chart_kind)
        if chart_type == "bars":
            labels_of_selected_samples.update(values)
        elif chart_type == "genotypeCells" and values:
            find_label = build_genotype_cell_labeler(reading["xLabels"])
            labels_of_selected_samples.add((find_label(values[1]), find_label(values[0])))
        elif chart_type == "sizeAndValueCells":
            labels_of_selected_samples.update(values)
    return sorted(
        (label, expected_counts[label]) if chart_type == "bars" else (*label, expected_counts[label])
        for label in labels_of_selected_samples
        if 1 <= expected_counts.get(label, 0) <= MAX_COUNT_OF_A_SELECTABLE_BIN)


def find_highlighting_differences(page, locus_id, catalog_row, selected_sample_ids, selected_interval=None,
                                  chart_kinds_turned_off=()):
    """Returns a description of each way the locus page's charts differ in their sample selection from what the
    fixtures say: a chart supports selection (has a click handler) when it has data, the lookup service has the
    interval it shows, and its kind isn't turned off; such a chart highlights exactly the bars or cells that hold a
    selected sample shown by its filter and whose expected count is from 1 to MAX_COUNT_OF_A_SELECTABLE_BIN; any other
    chart highlights nothing.

    Args:
        page: the page
        locus_id: the LocusId
        catalog_row: the locus's catalog row
        selected_sample_ids: the ids of the selected samples
        selected_interval: the interval selected on the page, or None for the default one
        chart_kinds_turned_off: the chart kinds whose selection the test expects to be turned off
    """
    differences = []
    for chart_kind, (_, _, chart_type) in CHART_KIND_PROPERTIES.items():
        reading = read_chart(page, chart_kind)
        if reading is None:
            continue
        interval = find_interval_shown_by_chart(catalog_row, chart_kind, selected_interval)
        expected_value = find_expected_chart_value(locus_id, chart_kind, interval, reading["population"], reading["sex"])
        should_support_selection = bool(expected_value) and chart_kind not in chart_kinds_turned_off \
            and interval in find_service_intervals(locus_id)
        if reading["hasClickHandler"] != should_support_selection:
            differences.append(f"{chart_kind} at {interval}: has a click handler: {reading['hasClickHandler']}, "
                               f"expected: {should_support_selection}")
        selected_samples_in_the_filter = [
            sample for sample in parse_samples_of_interval(locus_id, interval)
            if sample["sampleId"] in selected_sample_ids
            and reading["population"] in ("", sample["population"]) and reading["sex"] in ("", sample["sex"])]
        expected = find_expected_highlighted_data_points(
            reading, chart_type, chart_kind, expected_value, selected_samples_in_the_filter) \
            if should_support_selection and reading["type"] is not None else []
        highlighted = read_highlighted_data_points(page, chart_kind)
        if highlighted != expected:
            differences.append(f"{chart_kind} at {interval}: highlighted {highlighted}, expected {expected}")
    return differences


def find_expected_highlighted_allele_sequence_row_ids(locus_id, interval, selected_sample_ids,
                                                     fixtures_by_locus_id=LOCUS_FIXTURES_BY_LOCUS_ID):
    """Returns the Allele Sequences table rows that hold a selected sample and show a count from 1 to
    MAX_COUNT_OF_A_SELECTABLE_BIN, sorted."""
    counts = parse_allele_sequence_counts(locus_id, interval, fixtures_by_locus_id)
    return sorted({row_id for sample in parse_samples_of_interval(locus_id, interval, fixtures_by_locus_id)
                   if sample["sampleId"] in selected_sample_ids for row_id in sample["alleleSequenceRowIds"]
                   if 1 <= counts[row_id] <= MAX_COUNT_OF_A_SELECTABLE_BIN})


def keep_allele_sequence_rows_shown_in_table(row_ids, allele_sequences_table):
    """Returns the row ids that the Allele Sequences table (read by read_allele_sequences_table) shows, sorted. The
    selection outlines only those, since the table shows only its first rows of the sort order; the selected samples'
    allele sequences are all listed in the table under the selected samples table."""
    return sorted(row_id for row_id in row_ids if row_id in allele_sequences_table["shownRowIds"])


def assert_no_unexpected_requests_and_no_errors(events):
    """Fails if the page sent a request that no fixture answers (saying how to record the catalog responses again when
    one is a query_db request), a request other than those of the page's own files and CDN libraries reached the
    network, or the page logged an error."""
    sent_an_unanswered_query = any("/query_db" in request for request in events["unexpectedRequests"])
    assert not events["unexpectedRequests"], f"Requests no fixture answers: {events['unexpectedRequests']}" + (
        f"\n{HOW_TO_RECORD_THE_CATALOG_RESPONSES_AGAIN}" if sent_an_unanswered_query else "")
    assert not events["networkRequests"]["escaped"], f"Requests reached the network: {events['networkRequests']['escaped']}"
    assert not events["consoleErrors"], f"Errors: {events['consoleErrors']}"


def fail_with_unanswered_requests_when_waiting_times_out(events, wait_for_page):
    """Runs wait_for_page(). When it times out, first runs assert_no_unexpected_requests_and_no_errors, which fails with
    any request that no fixture answers (e.g. a catalog query that no recording matches), any request that reached the
    network, or any console error, since these explain the timeout; otherwise the timeout is raised as it is."""
    try:
        wait_for_page()
    except PlaywrightTimeoutError:
        assert_no_unexpected_requests_and_no_errors(events)
        raise


def answer_query_db_request_from_recordings(route, events, change_catalog_row=None):
    """Answers a request to the BigQuery proxy with the recorded response whose SQL matches that of its query_db
    request, after change_catalog_row(row), if given, changes the response's catalog row. A request that no recording
    answers is aborted and added to events["unexpectedRequests"]."""
    request = route.request
    response_body = None
    if request.method == "POST" and urllib.parse.urlparse(request.url).path == "/query_db":
        response_body = RECORDED_RESPONSE_BODY_BY_REPLAY_KEY.get(
            build_replay_key_of_sql((request.post_data_json or {}).get("sql", "")))
    if response_body is None:
        events["unexpectedRequests"].append(f"{request.method} {request.url} {request.post_data}")
        route.abort()
        return
    if change_catalog_row:
        response_body = copy.deepcopy(response_body)
        change_catalog_row(response_body["rows"][0])
    route.fulfill(status=200, content_type="application/json", body=json.dumps(response_body))


def find_lookup_service_response_in_fixtures(route, events, response_overrides=None):
    """Returns (LocusId, source parameter, response) for a request to the HPRC256 locus lookup service, and adds
    [LocusId, source parameter] to events["lookupServiceRequests"]. The response is the one in response_overrides
    ({(LocusId, source parameter, '' for none): response}) if it has one, and otherwise the per-locus fixture's:
    LOCUS_FIXTURES_BY_LOCUS_ID's for a request without a source parameter, and ASM305_FIXTURES_BY_LOCUS_ID's for one
    with source=asm305. A source=tissue_expression request gets an answer with none of the section's parts, as when
    the service has none of its tables. A request with no response (or with more than one source parameter) is aborted
    and added to events["unexpectedRequests"], and None is returned."""
    query_parameters = urllib.parse.parse_qs(urllib.parse.urlparse(route.request.url).query)
    locus_id = query_parameters.get("locusId", [""])[0]
    source_values = query_parameters.get("source", [])
    source = source_values[0] if len(source_values) == 1 else ""
    events["lookupServiceRequests"].append([locus_id, source])
    fixtures_by_locus_id = {"": LOCUS_FIXTURES_BY_LOCUS_ID, "asm305": ASM305_FIXTURES_BY_LOCUS_ID}.get(source, {})
    default_response = ({"locusId": locus_id, "errors": []} if source == "tissue_expression"
                        else fixtures_by_locus_id.get(locus_id, {}).get("serviceResponse"))
    response = (response_overrides or {}).get((locus_id, source), default_response)
    if response is None or len(source_values) > 1:
        events["unexpectedRequests"].append(route.request.url)
        route.abort()
        return None
    return locus_id, source, response


def fulfill_lookup_service_request(route, response):
    """Answers a request to the HPRC256 locus lookup service with a response."""
    route.fulfill(status=200, content_type="application/json", body=json.dumps(response))


@pytest.fixture
def open_site_page(browser, base_url):
    """Yields a function that opens a page of the generated site with its requests answered as the module docstring
    describes.

    The function takes the page's path (e.g. "locus.html#locusId=...") and an optional change_catalog_row(row), which
    changes the catalog row of every replayed query_db response before the page gets it. It returns (page, events),
    where events is {"unexpectedRequests", "lookupServiceRequests" (each as [LocusId, source parameter]),
    "consoleErrors", "consoleWarnings", "networkRequests" (see open_browser_context_that_answers_requests_locally)}.
    """
    contexts = []

    def open_page(page_path, change_catalog_row=None):
        events = {"unexpectedRequests": [], "lookupServiceRequests": [], "consoleErrors": [], "consoleWarnings": []}

        def answer_lookup_service_request(route):
            found = find_lookup_service_response_in_fixtures(route, events)
            if found:
                fulfill_lookup_service_request(route, found[2])

        def record_console_message(message):
            if message.type == "error":
                events["consoleErrors"].append(message.text)
            elif message.type == "warning":
                events["consoleWarnings"].append(message.text)

        context, events["networkRequests"] = open_browser_context_that_answers_requests_locally(
            browser, lambda route: answer_query_db_request_from_recordings(route, events, change_catalog_row),
            answer_lookup_service_request, viewport={"width": 1400, "height": 1000})
        contexts.append(context)
        context.add_init_script(PAGE_TEST_HELPERS_JS)
        page = context.new_page()
        page.on("console", record_console_message)
        page.on("pageerror", lambda error: events["consoleErrors"].append(f"page error: {error}"))
        page.goto(f"{base_url}/{page_path}")
        return page, events

    yield open_page
    for context in contexts:
        context.close()


def wait_for_locus_page_sample_selection(page):
    """Waits until the locus page has set up its sample selection, drawn every chart again with it, and shown its
    Allele Sequences table."""
    page.wait_for_function("() => typeof HPRC256_SAMPLE_SELECTION_STATE !== 'undefined' "
                           "&& HPRC256_SAMPLE_SELECTION_STATE.isInitialized", timeout=60000)
    page.wait_for_function("""() => [...document.querySelectorAll('#locus-page-polymorphism-data .hprc256-stratum-controls')]
        .every(controlsEl => {
            const chart = hprc256PageTestHelpers.getChart(controlsEl)
            return !controlsEl.parentElement.querySelector('.hprc256-spinner-overlay')
                && (!chart || chart.config.options.onClick
                    || HPRC256_SAMPLE_SELECTION_STATE.chartKindsTurnedOff.has(controlsEl.dataset.chartKind))
        })""", timeout=30000)
    page.wait_for_function(
        "() => document.querySelectorAll('#decomposed-alleles-table-container tbody tr[data-allele-sequence-row-id]').length > 0",
        timeout=30000)


def open_locus_page(open_site_page, locus_id, extra_url_parameters="", change_catalog_row=None):
    """Opens a locus page and waits for its sample selection. Returns (page, events) as open_site_page does."""
    page, events = open_site_page(f"locus.html#locusId={locus_id}{extra_url_parameters}", change_catalog_row)
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: wait_for_locus_page_sample_selection(page))
    assert [locus_id, ""] in events["lookupServiceRequests"]
    return page, events


def wait_for_chart_to_show_expected_value(page, charts_container, chart_kind, chart_type, expected_value):
    """Waits until a chart shows what an expected value says (after a change the page makes without waiting for it),
    and fails with the last difference if it doesn't within 10 seconds."""
    differences = []
    for _ in range(100):
        differences = find_differences_between_chart_and_expected_value(
            chart_kind, read_chart(page, chart_kind, charts_container), chart_type, expected_value)
        if not differences:
            return
        page.wait_for_timeout(100)
    pytest.fail(f"The {chart_kind} chart doesn't show the expected value: {differences}")


def read_tooltip_lines_of_data_point(page, chart_kind, x_label, y_label=None):
    """Moves the mouse over a bar (by allele size) or a heatmap cell (by its labels) of a locus page chart and returns
    its tooltip's extra lines."""
    position = page.evaluate(
        "([container, kind, x, y]) => hprc256PageTestHelpers.findDataPointPosition(container, kind, x, y)",
        [LOCUS_PAGE_CHARTS, chart_kind, x_label, y_label])
    page.mouse.move(position["x"], position["y"])
    page.wait_for_function("([container, kind]) => hprc256PageTestHelpers.readTooltipLines(container, kind).length > 0",
                           arg=[LOCUS_PAGE_CHARTS, chart_kind], timeout=5000)
    lines = page.evaluate("([container, kind]) => hprc256PageTestHelpers.readTooltipLines(container, kind)",
                          [LOCUS_PAGE_CHARTS, chart_kind])
    page.mouse.move(1, 1)
    return lines


def click_data_point(page, chart_kind, x_label, y_label=None):
    """Clicks a bar (by allele size) or a heatmap cell (by its labels) of a locus page chart, and returns the count it
    shows."""
    position = page.evaluate(
        "([container, kind, x, y]) => hprc256PageTestHelpers.findDataPointPosition(container, kind, x, y)",
        [LOCUS_PAGE_CHARTS, chart_kind, x_label, y_label])
    assert position, f"The {chart_kind} chart has no data point at {x_label}, {y_label}"
    page.mouse.click(position["x"], position["y"])
    # Off the chart, so that its tooltip and hover colors go away
    page.mouse.move(1, 1)
    return position["count"]


def click_allele_sequences_row(page, row_id):
    """Clicks the length cell of an Allele Sequences table row, by allele sequence row id."""
    page.locator(f'#decomposed-alleles-table-container tbody tr[data-allele-sequence-row-id="{row_id}"] td').nth(1).click()


def assert_selection_is_cleared(page):
    """Fails unless nothing is selected: no selected samples in the state, the page state or the URL, no rows in the
    panel's tables, and no highlights or selection notes in the charts and the Allele Sequences table."""
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == []
    assert selection["pageStateValue"] == ""
    assert "hprc256ssi" not in selection["urlHash"]
    assert selection["panelRows"] == [] and selection["alleleSequencesPanelRows"] == []
    for chart_kind in CHART_KIND_PROPERTIES:
        reading = read_chart(page, chart_kind)
        if reading:
            assert read_highlighted_data_points(page, chart_kind) == [], chart_kind
            assert reading["selectionNote"] == "", chart_kind
    table = read_allele_sequences_table(page)
    assert table["highlightedRowIds"] == [] and table["note"] == ""


def select_interval_above_the_charts(page, interval):
    """Picks an interval in the interval selector of the charts' Population/Sex rows."""
    page.locator(".hprc256-interval-select-above").first.select_option(interval)


def wait_for_allele_sequences_table_interval(page, interval):
    """Waits until the Allele Sequences table shows an interval's rows."""
    page.wait_for_function(
        """(interval) => document.querySelector('.decomposed-alleles-igv-link')?.textContent === interval
            && document.querySelectorAll('#decomposed-alleles-table-container tbody tr[data-allele-sequence-row-id]').length > 0""",
        arg=interval, timeout=30000)


def find_differences_in_summary_table(page, locus_id, catalog_row):
    """Returns a description of each difference between the summary statistics tables' HPRC256:LPS rows and what they
    should be: in the all-alleles table, one row per interval with an expected LPS row, widest first, holding that
    row's statistics; in the shorter-allele and chrX/Y male tables, the catalog's shorter-allele and hemizygous rows,
    named like the row of HPRC256_NarrowestInterval."""
    lps_rows_by_interval = {row["Interval"]: row for row in LOCUS_FIXTURES_BY_LOCUS_ID[locus_id]["expectedRowsByTable"]["lps"]}
    # The service lists the intervals narrowest first
    intervals_with_lps_rows = [interval for interval in reversed(find_service_intervals(locus_id))
                               if interval in lps_rows_by_interval]
    table_rows = [row for row in page.evaluate("() => hprc256PageTestHelpers.readSummaryTable()")
                  if row["name"].startswith("HPRC256:LPS")]
    interval_rows = [row for row in table_rows if row["alleleGroup"] == "allAlleles"]
    shorter_allele_and_male_rows = [row for row in table_rows if row["alleleGroup"] != "allAlleles"]
    differences = []
    if len(interval_rows) != len(intervals_with_lps_rows):
        return [f"summary table: {len(interval_rows)} HPRC256:LPS interval rows, expected {len(intervals_with_lps_rows)}"]
    expected_cells = page.evaluate("(rowsJson) => hprc256PageTestHelpers.formatSummaryTableCells(rowsJson)", json.dumps([
        {suffix: lps_rows_by_interval[interval][field] for suffix, field in LPS_ROW_FIELD_BY_SUMMARY_TABLE_COLUMN_SUFFIX.items()}
        for interval in intervals_with_lps_rows]))
    for interval, table_row, cells in zip(intervals_with_lps_rows, interval_rows, expected_cells):
        is_variation_cluster = bool(lps_rows_by_interval[interval]["VC"])
        if len(intervals_with_lps_rows) > 1 and (not table_row["name"].endswith(f" {interval}")
                                                 or ("Variation cluster" in table_row["name"]) != is_variation_cluster):
            differences.append(f"summary table: the row of {interval} is named {table_row['name']!r}")
        if table_row["cells"] != cells:
            differences.append(f"summary table at {interval}: {table_row['cells']}, expected {cells}")
    narrowest_row_name = next(
        (row["name"] for row in interval_rows
         if row["name"].endswith(f" {catalog_row['HPRC256_NarrowestInterval']}") or len(intervals_with_lps_rows) == 1),
        None)
    if any(row["name"] != narrowest_row_name for row in shorter_allele_and_male_rows):
        differences.append(f"summary table: the shorter-allele and hemizygous rows aren't named like the row of "
                           f"{catalog_row['HPRC256_NarrowestInterval']}: {[row['name'] for row in table_rows]}")
    has_hemizygous_values = catalog_row.get("HPRC256_HemiAlleleStdev") is not None
    if has_hemizygous_values != any(row["alleleGroup"] == "maleAlleleOnChrXOrY" for row in table_rows):
        differences.append(f"summary table: hemizygous row expected: {has_hemizygous_values}, "
                           f"rows: {[row['name'] for row in table_rows]}")
    return differences


@pytest.mark.parametrize("locus_id", LOCUS_IDS_OF_RECORDED_LOCUS_PAGES)
def test_every_chart_for_every_population_and_sex_and_the_summary_table_equal_the_expected_rows(
        open_site_page, locus_id):
    """At each of the locus's intervals, every HPRC256 chart with every Population and Sex filter shows what the
    expected rows hold, and the summary table's HPRC256:LPS rows hold their statistics."""
    page, events = open_locus_page(open_site_page, locus_id)
    catalog_row = read_recorded_row(build_locus_page_recording_path(locus_id))
    service_intervals = find_service_intervals(locus_id)
    assert service_intervals[0] == catalog_row["HPRC256_NarrowestInterval"]
    if len(service_intervals) > 1:
        assert page.evaluate(
            "() => $('.hprc256-interval-select-above').first().find('option').get().map(option => option.value)"
        ) == service_intervals

    differences = find_differences_in_summary_table(page, locus_id, catalog_row)
    for interval in service_intervals:
        selected_interval = None if interval == service_intervals[0] else interval
        if selected_interval:
            select_interval_above_the_charts(page, interval)
        differences += find_differences_between_charts_and_expected_rows(
            page, LOCUS_PAGE_CHARTS, locus_id, catalog_row, selected_interval)
    assert not differences, f"{len(differences)} differences:\n" + "\n".join(differences[:40])
    assert not read_selection(page)["chartKindsTurnedOff"]
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_70_repeat_bar_selects_its_sample_and_highlights_its_cells_and_lists_its_allele_sequences(open_site_page):
    """Clicking the example locus's 70-repeat LPS bar (count 1) selects its one sample, keeps it in the URL, highlights
    that bar and the cells that hold the sample, and lists its allele sequences under the selected samples table."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    interval = catalog_row["HPRC256_NarrowestInterval"]
    holders = [sample["sampleId"] for sample in parse_samples_of_interval(EXAMPLE_LOCUS_ID, interval)
               if 70 in sample["lps"][0]]
    assert holders == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]

    assert click_data_point(page, "allele", 70) == 1
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == holders
    assert selection["pageStateValue"] == holders[0]
    assert f"hprc256ssi={holders[0]}" in selection["urlHash"]
    assert [row[0] for row in selection["panelRows"]] == holders
    # The sample's LPS alleles and allele sequences are stored longer allele first ("70,9" and 431 bp, 47 bp); the panel
    # lists them shorter allele first, with each LPS value at the position of its own allele's length. Its total length
    # comes from the variation cluster interval
    assert selection["panelRows"][0][3:6] == ["9, 70", "28, 104", "47, 431"]
    assert read_highlighted_data_points(page, "allele") == [(70, 1)]
    assert read_highlighted_data_points(page, "biallelic"), "the sample's LPS genotype cell isn't highlighted"
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, holders)

    table = read_allele_sequences_table(page)
    expected_row_ids = find_expected_highlighted_allele_sequence_row_ids(EXAMPLE_LOCUS_ID, interval, holders)
    assert expected_row_ids
    assert sorted(table["highlightedRowIds"]) == keep_allele_sequence_rows_shown_in_table(expected_row_ids, table)
    # The selection adds no rows past the Allele Sequences table's first page, which leaves out the sample's 431 bp
    # allele sequence. The table under the selected samples table lists both of the sample's allele sequences, shorter
    # allele first.
    assert len(table["shownRowIds"]) == page.evaluate("() => DECOMPOSED_ALLELES_PAGE_SIZE")
    assert not set(expected_row_ids) & set(table["shownRowIds"])
    assert table["note"] == ("Selected samples not highlighted: 1 whose rows with a count of 5 or less are further "
                             "down this table (listed under Selected HPRC256 Samples)")
    # The Allele Sequence header also names the interval, since the locus has several
    assert selection["alleleSequencesPanelHeaders"][:3] == ["Sample ID", f"Allele Sequence\n{interval}", "Length"]
    assert [(row[0], row[2]) for row in selection["alleleSequencesPanelRows"]] == [
        (holders[0], "47 bp"), (holders[0], "431 bp")]
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_87_92_total_length_cell_selects_its_sample_and_lists_its_449_and_458_bp_allele_sequences(open_site_page):
    """Clicking the example locus's total length genotype cell 87-92 x 87-92 (count 1) replaces the selection (here the
    sample of the 70-repeat LPS bar) with the cell's one sample, whose 449 and 458 bp allele sequences are listed under
    the selected samples table once the Allele Sequences table shows the variation cluster."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    total_length_interval = catalog_row["HPRC256TotalLength_Interval"]
    sample = find_sample(EXAMPLE_LOCUS_ID, total_length_interval, EXAMPLE_LOCUS_SAMPLE_IN_THE_87_92_TOTAL_LENGTH_CELL)
    find_label = build_genotype_cell_labeler(read_chart(page, "totalLengthBiallelic")["xLabels"])
    short_allele, long_allele = sorted(sample["totalLength"][0])
    assert (find_label(long_allele), find_label(short_allele)) == ("87-92", "87-92")

    assert click_data_point(page, "allele", 70) == 1
    assert read_selection(page)["selectedSampleIds"] == [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE]

    assert click_data_point(page, "totalLengthBiallelic", "87-92", "87-92") == 1
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == [sample["sampleId"]]
    assert selection["pageStateValue"] == sample["sampleId"]
    assert [row[0] for row in selection["panelRows"]] == [sample["sampleId"]]
    assert f"hprc256ssi={sample['sampleId']}" in selection["urlHash"]
    assert EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE not in selection["urlHash"]
    assert read_highlighted_data_points(page, "totalLengthBiallelic") == [("87-92", "87-92", 1)]
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, [sample["sampleId"]])

    # The Allele Sequences table's own interval selector changes only the table
    page.locator(".hprc256-interval-select-decomp").select_option(total_length_interval)
    wait_for_allele_sequences_table_interval(page, total_length_interval)
    table = read_allele_sequences_table(page)
    assert sorted(table["highlightedRowIds"]) == keep_allele_sequence_rows_shown_in_table(
        find_expected_highlighted_allele_sequence_row_ids(EXAMPLE_LOCUS_ID, total_length_interval, [sample["sampleId"]]),
        table)
    assert [(row[0], row[2]) for row in read_selection(page)["alleleSequencesPanelRows"]] == [
        (sample["sampleId"], "449 bp"), (sample["sampleId"], "458 bp")]
    assert read_selection(page)["selectedSampleIds"] == [sample["sampleId"]]
    assert_no_unexpected_requests_and_no_errors(events)


def test_clicking_an_allele_sequences_row_selects_its_sample_and_clicking_it_again_clears_the_selection(open_site_page):
    """Clicking a selectable Allele Sequences row that one sample holds selects that sample, highlights the row and
    highlights the sample's bars and cells. Clicking the row again clears the selection."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    interval = catalog_row["HPRC256_NarrowestInterval"]
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, interval)
    lps_allele_counts = {}
    for sample in samples:
        for allele_size in sample["lps"][0]:
            lps_allele_counts[allele_size] = lps_allele_counts.get(allele_size, 0) + 1
    table = read_allele_sequences_table(page)
    # A shown row that one sample holds, which has an LPS allele with a selectable bar
    row_id, holder = next(
        (row_id, holders[0]) for row_id in table["selectableRowIds"]
        for holders in [[sample for sample in samples if row_id in sample["alleleSequenceRowIds"]]]
        if len(holders) == 1 and any(lps_allele_counts[size] <= MAX_COUNT_OF_A_SELECTABLE_BIN
                                     for size in holders[0]["lps"][0]))

    click_allele_sequences_row(page, row_id)
    assert read_selection(page)["selectedSampleIds"] == [holder["sampleId"]]
    assert row_id in read_allele_sequences_table(page)["highlightedRowIds"]
    assert read_highlighted_data_points(page, "allele"), "no LPS bar is highlighted"
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, [holder["sampleId"]])

    click_allele_sequences_row(page, row_id)
    assert_selection_is_cleared(page)
    assert_no_unexpected_requests_and_no_errors(events)


@pytest.mark.parametrize("chart_kind, x_label, y_label, sample_id", [
    ("allele", 70, None, EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE),
    ("totalLengthBiallelic", "87-92", "87-92", EXAMPLE_LOCUS_SAMPLE_IN_THE_87_92_TOTAL_LENGTH_CELL),
])
def test_clicking_the_same_bar_or_cell_twice_clears_the_selection(open_site_page, chart_kind, x_label, y_label,
                                                                  sample_id):
    """Clicking a bar or cell selects its one sample, and clicking it again, while its samples are exactly the
    selection, clears the selection, its URL parameter, the highlights and the notes."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    assert click_data_point(page, chart_kind, x_label, y_label) == 1
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == [sample_id]
    assert f"hprc256ssi={sample_id}" in selection["urlHash"]

    assert click_data_point(page, chart_kind, x_label, y_label) == 1
    assert_selection_is_cleared(page)

    # A third click selects the sample again
    click_data_point(page, chart_kind, x_label, y_label)
    assert read_selection(page)["selectedSampleIds"] == [sample_id]
    assert_no_unexpected_requests_and_no_errors(events)


def test_clicking_a_bar_whose_samples_include_but_are_not_exactly_the_selection_replaces_it(open_site_page):
    """When the selection is one of the two samples of a bar, clicking the bar selects both samples rather than
    clearing the selection, and clicking it again, now that its samples are exactly the selection, clears it."""
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, catalog_row["HPRC256_NarrowestInterval"])
    allele_size, holders = next(
        (allele_size, holders) for allele_size in sorted({size for sample in samples for size in sample["lps"][0]})
        for holders in [[sample["sampleId"] for sample in samples if allele_size in sample["lps"][0]]]
        if len(holders) == 2 and sum(sample["lps"][0].count(allele_size) for sample in samples) == 2)
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID, f"&hprc256ssi={holders[0]}")
    assert read_selection(page)["selectedSampleIds"] == [holders[0]]

    assert click_data_point(page, "allele", allele_size) == 2
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == holders
    assert f"hprc256ssi={','.join(holders)}" in selection["urlHash"]
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, holders)

    click_data_point(page, "allele", allele_size)
    assert_selection_is_cleared(page)
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_clear_selection_button_clears_the_selection_and_its_url_parameter(open_site_page):
    """The panel's Clear Selection button empties the selection, its URL parameter, the panel, the highlights and the
    notes."""
    sample_ids = [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE, EXAMPLE_LOCUS_SAMPLE_IN_THE_87_92_TOTAL_LENGTH_CELL]
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID, f"&hprc256ssi={','.join(sample_ids)}")
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == sample_ids
    assert len(selection["panelRows"]) == 2
    assert [row[0] for row in selection["alleleSequencesPanelRows"]] == [sample_ids[0]] * 2 + [sample_ids[1]] * 2
    assert read_highlighted_data_points(page, "allele") == [(70, 1)]

    page.click("#hprc256-clear-selected-samples-button")
    assert_selection_is_cleared(page)
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_panel_is_below_the_last_chart_with_a_clear_selection_button_beside_its_title_and_no_sample_id_box(
        open_site_page):
    """The selected samples panel comes after the last HPRC256 chart (the allele methylation heatmap) and before the
    Literature Review, in the page and on screen. It has its title and instructions with a Clear Selection button in
    the same row to their right, and no text box for sample ids or other buttons."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    layout = page.evaluate("() => hprc256PageTestHelpers.readSelectionPanelLayout()")
    assert layout["isAfterTheCharts"]
    assert layout["isBeforeTheLiteratureReview"]
    assert layout["lastChartColumn"] == "HPRC256_AlleleSizeAndMethylationDistribution"
    assert layout["lastChartTitle"] == "Allele Methylation Heatmap from HPRC 256 PacBio samples"
    assert layout["panelPosition"]["top"] >= layout["lastChartPosition"]["bottom"]

    assert layout["titleAndInstructions"] == [
        "Selected HPRC256 Samples",
        f"Click a bar, cell or allele sequence with a count of {MAX_COUNT_OF_A_SELECTABLE_BIN} or less to select its "
        "samples."]
    assert layout["buttonLabels"] == ["Clear Selection"]
    assert layout["numTextBoxes"] == 0
    title_position = layout["titleAndInstructionsPosition"]
    button_position = layout["clearButtonPosition"]
    assert button_position["left"] >= title_position["right"]
    # In the same row: the button's middle is within the height of the title and instructions
    assert title_position["top"] <= (button_position["top"] + button_position["bottom"]) / 2 <= title_position["bottom"]
    assert page.evaluate("""() => ['#hprc256-sample-ids-input', '#hprc256-select-sample-ids-button',
        '#hprc256-unknown-sample-ids-note'].filter(selector => document.querySelector(selector))""") == []
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_bar_that_shows_3_under_a_filter_but_holds_more_than_5_overall_is_clickable(open_site_page):
    """Under a Population/Sex filter, a bar that shows 3 alleles is clickable even though it holds more than 5 for
    All, and a click selects only the samples the filter shows. Back at All, that bar isn't highlighted and the note
    says why."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    interval = catalog_row["HPRC256_NarrowestInterval"]
    samples = parse_samples_of_interval(EXAMPLE_LOCUS_ID, interval)

    def count_alleles(allele_size, population, sex):
        return sum(sample["lps"][0].count(allele_size) for sample in samples
                   if population in ("", sample["population"]) and sex in ("", sample["sex"]))
    population, sex, allele_size = next(
        (population, sex, allele_size) for population, sex in POPULATION_AND_SEX_FILTERS if population or sex
        for allele_size in sorted({size for sample in samples for size in sample["lps"][0]})
        if count_alleles(allele_size, population, sex) == 3
        and count_alleles(allele_size, "", "") > MAX_COUNT_OF_A_SELECTABLE_BIN)
    filtered_holders = [sample["sampleId"] for sample in samples if allele_size in sample["lps"][0]
                        and population in ("", sample["population"]) and sex in ("", sample["sex"])]

    controls = page.locator(f'{LOCUS_PAGE_CHARTS} .hprc256-stratum-controls[data-chart-kind="allele"]')
    controls.locator(".hprc256-pop-select").select_option(population)
    controls.locator(".hprc256-sex-select").select_option(sex)
    wait_for_chart_to_show_expected_value(page, LOCUS_PAGE_CHARTS, "allele", "bars", find_expected_chart_value(
        EXAMPLE_LOCUS_ID, "allele", interval, population, sex))
    assert click_data_point(page, "allele", allele_size) == 3
    assert read_selection(page)["selectedSampleIds"] == filtered_holders
    assert (allele_size, 3) in read_highlighted_data_points(page, "allele")
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, filtered_holders)

    controls.locator(".hprc256-pop-select").select_option("")
    controls.locator(".hprc256-sex-select").select_option("")
    wait_for_chart_to_show_expected_value(page, LOCUS_PAGE_CHARTS, "allele", "bars", find_expected_chart_value(
        EXAMPLE_LOCUS_ID, "allele", interval, "", ""))
    assert allele_size not in [size for size, _ in read_highlighted_data_points(page, "allele")]
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, filtered_holders)
    num_samples_only_in_common_bars = sum(
        1 for sample in samples if sample["sampleId"] in filtered_holders
        and all(count_alleles(size, "", "") > MAX_COUNT_OF_A_SELECTABLE_BIN for size in sample["lps"][0]))
    assert num_samples_only_in_common_bars > 0
    assert f"{num_samples_only_in_common_bars} only in bars with a count above {MAX_COUNT_OF_A_SELECTABLE_BIN}" \
        in read_chart(page, "allele")["selectionNote"]

    # A click on the bar, which now shows all of its alleles, is ignored
    assert click_data_point(page, "allele", allele_size) == count_alleles(allele_size, "", "")
    selection = read_selection(page)
    assert selection["selectedSampleIds"] == filtered_holders
    assert f"hprc256ssi={','.join(filtered_holders)}" in selection["urlHash"]
    assert selection["pageStateValue"] == ",".join(filtered_holders)
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_panel_lists_each_lps_value_at_the_position_of_its_own_allele(open_site_page):
    """The panel lists a sample's allele sequence lengths shortest first and its LPS values in that same allele order,
    so a sample whose shorter allele has the larger LPS (HG00096 at the example locus) shows "16, 14", not "14, 16"."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID, "&hprc256ssi=HG00096")
    interval = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))["HPRC256_NarrowestInterval"]
    sample = find_sample(EXAMPLE_LOCUS_ID, interval, "HG00096")
    assert list_lps_alleles_in_panel_order(EXAMPLE_LOCUS_ID, interval, sample) == [16, 14]

    panel_row = read_selection(page)["panelRows"][0]
    # The 83 bp allele has LPS 16 and the 116 bp allele LPS 14 (the variation cluster interval's lengths are 176, 210)
    assert (panel_row[3], panel_row[5]) == ("16, 14", "83, 116")
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_panel_sorts_total_length_and_purity_stored_largest_first(open_site_page):
    """Total length, purity and methylation are stored in FORMAT/AL order, which can differ from the genotype order of
    the LPS values and allele sequences: HG00741 at the example locus has total length "33,28" and purity
    "14/0.98,9/0.96" stored largest first, and LPS "9,14" stored smallest first. The panel lists every column smallest
    first, with purity as a percentage."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID, "&hprc256ssi=HG00741")
    assert read_selection(page)["panelRows"][0][3:8] == ["9, 14", "28, 33", "47, 73", "96% (9x), 98% (14x)", "-"]
    assert_no_unexpected_requests_and_no_errors(events)


def test_the_panel_orders_alleles_of_equal_length_by_lps(open_site_page):
    """Two alleles whose sequences have the same length are listed by LPS, smallest first: a sample with LPS stored as
    "21,18" shows "18, 21". The sample and its interval are made up, since no recorded locus has such a sample."""
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID)
    assert page.evaluate("""() => formatHprc256LpsAllelesForPanel(
        {lps: '21,18', alleleSequenceRowIds: '0,1'},
        {interval: 'made-up interval', uniqueAllelesString: 'CCCTTCCCTA|CCCTT,CCCTA|1|0;CCCTACCCTT|CCCTA,CCCTT|1|0'})""") \
        == "18, 21"
    assert_no_unexpected_requests_and_no_errors(events)


def test_switching_intervals_keeps_the_selection(open_site_page):
    """Switching the charts' interval to the variation cluster and back keeps the selected sample, in the page state and
    the URL, and moves its highlights, the Allele Sequences table and the panel's values to the shown interval."""
    sample_id = EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID, f"&hprc256ssi={sample_id}")
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    standalone_interval, variation_cluster_interval = find_service_intervals(EXAMPLE_LOCUS_ID)

    # The lengths of the sample's two allele sequences at each interval, shortest first
    expected_allele_lengths_by_interval = {variation_cluster_interval: "140, 523", standalone_interval: "47, 431"}
    for interval, selected_interval in [(variation_cluster_interval, variation_cluster_interval),
                                        (standalone_interval, None)]:
        select_interval_above_the_charts(page, interval)
        for chart_kind in CHART_KINDS_THAT_FOLLOW_THE_INTERVAL_SELECTOR:
            wait_for_chart_to_show_expected_value(
                page, LOCUS_PAGE_CHARTS, chart_kind, CHART_KIND_PROPERTIES[chart_kind][2], find_expected_chart_value(
                    EXAMPLE_LOCUS_ID, chart_kind, find_interval_shown_by_chart(catalog_row, chart_kind, selected_interval),
                    "", ""))
        wait_for_allele_sequences_table_interval(page, interval)
        selection = read_selection(page)
        assert selection["selectedSampleIds"] == [sample_id], interval
        assert f"hprc256ssi={sample_id}" in selection["urlHash"], interval
        assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, [sample_id], selected_interval)
        table = read_allele_sequences_table(page)
        assert sorted(table["highlightedRowIds"]) == keep_allele_sequence_rows_shown_in_table(
            find_expected_highlighted_allele_sequence_row_ids(EXAMPLE_LOCUS_ID, interval, [sample_id]), table)
        lps_alleles_column = selection["panelHeaders"].index(next(
            header for header in selection["panelHeaders"] if header.startswith("LPS alleles")))
        assert interval in selection["panelHeaders"][lps_alleles_column]
        assert selection["panelRows"][0][lps_alleles_column] == ", ".join(str(size) for size in list_lps_alleles_in_panel_order(
            EXAMPLE_LOCUS_ID, interval, find_sample(EXAMPLE_LOCUS_ID, interval, sample_id)))
        allele_lengths_column = next(index for index, header in enumerate(selection["panelHeaders"])
                                     if header.startswith("Allele lengths (bp)"))
        assert interval in selection["panelHeaders"][allele_lengths_column]
        assert selection["panelRows"][0][allele_lengths_column] == expected_allele_lengths_by_interval[interval]
        # The table under the selected samples table lists the sample's allele sequences at the same interval
        assert [(row[0], row[2]) for row in selection["alleleSequencesPanelRows"]] == [
            (sample_id, f"{length} bp") for length in expected_allele_lengths_by_interval[interval].split(", ")]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_hemizygous_chrX_sample_is_placed_on_the_diagonal_cell_of_its_one_allele(open_site_page):
    """On chrX, a male sample with one allele counts in the genotype heatmaps as that allele twice: its cell on the
    diagonal is highlighted and lists it in its tooltip, while its allele's bar, which holds more than 5 alleles, isn't
    highlighted."""
    locus_id = CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS
    catalog_row = read_recorded_row(build_locus_page_recording_path(locus_id))
    interval = catalog_row["HPRC256_NarrowestInterval"]
    samples = parse_samples_of_interval(locus_id, interval)
    genotype_counts = {}
    allele_counts = {}
    for sample in samples:
        genotype = find_sample_values_in_chart(sample, "genotypeCells", "biallelic")
        genotype_counts[genotype] = genotype_counts.get(genotype, 0) + 1
        for allele_size in sample["lps"][0]:
            allele_counts[allele_size] = allele_counts.get(allele_size, 0) + 1
    sample = next(
        sample for sample in samples if sample["sex"] == "male" and len(sample["lps"][0]) == 1
        and 1 <= genotype_counts[(sample["lps"][0][0],) * 2] <= MAX_COUNT_OF_A_SELECTABLE_BIN
        and allele_counts[sample["lps"][0][0]] > MAX_COUNT_OF_A_SELECTABLE_BIN)
    allele_size = sample["lps"][0][0]
    page, events = open_locus_page(open_site_page, locus_id, f"&hprc256ssi={sample['sampleId']}")
    find_label = build_genotype_cell_labeler(read_chart(page, "biallelic")["xLabels"])
    cell_label = find_label(allele_size)

    assert read_highlighted_data_points(page, "biallelic") == [(cell_label, cell_label, genotype_counts[(allele_size,) * 2])]
    assert read_highlighted_data_points(page, "allele") == []
    assert f"1 only in bars with a count above {MAX_COUNT_OF_A_SELECTABLE_BIN}" \
        in read_chart(page, "allele")["selectionNote"]
    assert not find_highlighting_differences(page, locus_id, catalog_row, [sample["sampleId"]])
    panel_row = read_selection(page)["panelRows"][0]
    assert panel_row[:4] == [sample["sampleId"], sample["population"], "XY", str(allele_size)]

    cell_holders = [holder for holder in samples
                    if find_sample_values_in_chart(holder, "genotypeCells", "biallelic") == (allele_size, allele_size)]
    karyotype_by_sex = {"female": "XX", "male": "XY"}
    assert read_tooltip_lines_of_data_point(page, "biallelic", cell_label, cell_label) == [
        f"{holder['sampleId']} ({holder['population']}, {karyotype_by_sex[holder['sex']]})" for holder in cell_holders]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_catalog_value_that_differs_from_the_per_sample_data_turns_off_only_that_charts_selection(open_site_page):
    """When the catalog's LPS allele histogram differs from the one computed from the per-sample data, the allele
    chart loses its sample selection and its Population/Sex dropdowns (set back to All), and every other chart keeps
    them."""
    def change_first_allele_count(catalog_row):
        first_item, *other_items = catalog_row["HPRC256_AlleleHistogram"].split(",")
        allele_size, count = first_item.split(":")
        catalog_row["HPRC256_AlleleHistogram"] = ",".join([f"{allele_size}:{int(count) + 1}", *other_items])

    sample_id = EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID, f"&hprc256ap=EUR&hprc256ssi={sample_id}",
                                   change_catalog_row=change_first_allele_count)
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    selection = read_selection(page)
    assert selection["chartKindsTurnedOff"] == ["allele"]
    assert selection["selectedSampleIds"] == [sample_id]
    assert "hprc256ap" not in selection["urlHash"]
    allele_chart = read_chart(page, "allele")
    assert allele_chart["areDropdownsDisabled"]
    assert (allele_chart["population"], allele_chart["sex"]) == ("", "")
    assert "does not match" in allele_chart["dropdownTitle"]
    assert not allele_chart["hasClickHandler"]
    assert read_highlighted_data_points(page, "allele") == []
    assert "doesn't match the catalog" in allele_chart["selectionNote"]
    for chart_kind in CHART_KIND_PROPERTIES:
        reading = read_chart(page, chart_kind)
        if chart_kind != "allele" and reading:
            assert not reading["areDropdownsDisabled"], chart_kind
    assert read_highlighted_data_points(page, "biallelic"), "the LPS genotype heatmap highlights nothing"
    # Every other chart that has data keeps its click handler and highlights the sample
    assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, [sample_id],
                                             chart_kinds_turned_off=["allele"])
    assert any("doesn't match its catalog HPRC256_AlleleHistogram" in warning for warning in events["consoleWarnings"])
    assert_no_unexpected_requests_and_no_errors(events)


def test_opening_or_reloading_with_hprc256ssi_restores_the_selection(open_site_page):
    """The selected samples are kept in the URL's hprc256ssi parameter, whose ids are matched without regard to case
    and whose ids that aren't HPRC256 samples are ignored. Opening the page with it, and reloading the page, selects
    its samples."""
    catalog_row = read_recorded_row(build_locus_page_recording_path(EXAMPLE_LOCUS_ID))
    sample_ids = [EXAMPLE_LOCUS_SAMPLE_WITH_THE_70_REPEAT_ALLELE, EXAMPLE_LOCUS_SAMPLE_IN_THE_87_92_TOTAL_LENGTH_CELL]
    page, events = open_locus_page(open_site_page, EXAMPLE_LOCUS_ID,
                                   f"&hprc256ssi={sample_ids[1].lower()},NOT_A_SAMPLE,{sample_ids[0].lower()}")
    for is_reloaded in [False, True]:
        if is_reloaded:
            page.reload()
            fail_with_unanswered_requests_when_waiting_times_out(
                events, lambda: wait_for_locus_page_sample_selection(page))
        selection = read_selection(page)
        assert selection["selectedSampleIds"] == sample_ids, f"reloaded: {is_reloaded}"
        assert [row[0] for row in selection["panelRows"]] == sample_ids
        assert read_highlighted_data_points(page, "allele") == [(70, 1)]
        assert ("87-92", "87-92", 1) in read_highlighted_data_points(page, "totalLengthBiallelic")
        assert not find_highlighting_differences(page, EXAMPLE_LOCUS_ID, catalog_row, sample_ids)
        table = read_allele_sequences_table(page)
        assert sorted(table["highlightedRowIds"]) == keep_allele_sequence_rows_shown_in_table(
            find_expected_highlighted_allele_sequence_row_ids(
                EXAMPLE_LOCUS_ID, catalog_row["HPRC256_NarrowestInterval"], sample_ids), table)
    assert_no_unexpected_requests_and_no_errors(events)


def test_search_page_polymorphism_dialog_dropdowns_work_and_show_no_selection_controls(open_site_page):
    """In the search page's polymorphism dialog, the HPRC256 charts' Population and Sex dropdowns show each filter's
    values, and there is no sample selection: no panel, no click handlers, no notes."""
    page, events = open_site_page("index.html")
    search_row = read_recorded_row(build_search_page_recording_path(EXAMPLE_LOCUS_ID))
    page.wait_for_selector("#search-query", timeout=30000)
    page.fill("#search-query", EXAMPLE_LOCUS_ID)
    page.click("#search-button")
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_selector(
        "#results-table tbody tr .cell-in-polymorphism-column", timeout=30000))
    page.locator("#results-table tbody tr .cell-in-polymorphism-column").first.click()
    page.wait_for_selector(f'{SEARCH_PAGE_DIALOG_CHARTS} .hprc256-stratum-controls[data-chart-kind="allele"]',
                           state="visible", timeout=30000)
    interval = search_row["HPRC256_NarrowestInterval"]

    # The dropdowns, used as a user would
    for chart_kind, population, sex in [("allele", "AFR", ""), ("allele", "AFR", "female"), ("biallelic", "EUR", ""),
                                        ("purity", "", "male")]:
        controls = page.locator(f'{SEARCH_PAGE_DIALOG_CHARTS} .hprc256-stratum-controls[data-chart-kind="{chart_kind}"]')
        controls.locator(".hprc256-pop-select").select_option(population)
        controls.locator(".hprc256-sex-select").select_option(sex)
        wait_for_chart_to_show_expected_value(
            page, SEARCH_PAGE_DIALOG_CHARTS, chart_kind, CHART_KIND_PROPERTIES[chart_kind][2],
            find_expected_chart_value(EXAMPLE_LOCUS_ID, chart_kind, interval, population, sex))

    differences = find_differences_between_charts_and_expected_rows(
        page, SEARCH_PAGE_DIALOG_CHARTS, EXAMPLE_LOCUS_ID, search_row, None)
    assert not differences, f"{len(differences)} differences:\n" + "\n".join(differences[:40])

    dialog = page.evaluate("""(container) => ({
        hasPanel: !!document.querySelector(
            '#locus-page-hprc256-selected-samples, #hprc256-selected-samples-table, #hprc256-clear-selected-samples-button'),
        numCharts: [...document.querySelectorAll(`${container} canvas`)].filter(canvas => Chart.getChart(canvas)).length,
        numChartsWithClickHandlers: [...document.querySelectorAll(`${container} canvas`)]
            .filter(canvas => Chart.getChart(canvas)?.config.options.onClick).length,
        selectionNotes: [...document.querySelectorAll(`${container} .hprc256-selection-note`)]
            .map(note => note.style.display === 'none' ? note.textContent : `shown: ${note.textContent}`).filter(text => text),
        numDisabledDropdowns: document.querySelectorAll(`${container} select:disabled`).length,
        isSelectionInitialized: HPRC256_SAMPLE_SELECTION_STATE.isInitialized,
        hasSelectionOptions: getHprc256SampleSelectionOptionsForChart('allele', window.searchResults.rows[0]) !== undefined,
    })""", SEARCH_PAGE_DIALOG_CHARTS)
    assert dialog["numCharts"] > 0
    assert not dialog["hasPanel"]
    assert dialog["numChartsWithClickHandlers"] == 0
    assert dialog["selectionNotes"] == []
    assert dialog["numDisabledDropdowns"] == 0
    assert not dialog["isSelectionInitialized"]
    assert not dialog["hasSelectionOptions"]
    assert [EXAMPLE_LOCUS_ID, ""] in events["lookupServiceRequests"]
    assert_no_unexpected_requests_and_no_errors(events)
