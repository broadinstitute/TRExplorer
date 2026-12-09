"""Tests of the Pfam Domains, Disordered Regions and Pfam/MobiDB Protein columns: their results table values and popups,
their place in the columns dialog, the popups of the Pfam and MobiDB-lite IGV tracks, and the (IGV) links of the popups,
including those inside IGV's shadow DOM.

No test queries the live site: the search page's queries are aborted (see capture_sql_of_searches), and showIgvAt is
replaced by a function that records its locus, so IGV isn't loaded.

Run only this file:
    cd website/tests && python3 -m pytest test_pfam_and_mobidblite_columns.py -q
"""

import json

from test_advanced_search import capture_sql_of_searches, open_index_page_with_custom_filters

# HTT's first Pfam match and its disordered region that overlaps the CAG repeat, as the TSV written by
# data-prep/protein_domains/build_pfam_and_mobidblite_annotations_for_catalog_loci.py has them
HTT_ROW = {
    "PfamDomains": "PF20926 Htt_N-HEAT_1 [Repeat] (aa 132-282)",
    "PfamDomainDetails": json.dumps([{
        "accession": "PF20926", "shortName": "Htt_N-HEAT_1", "description": "Huntingtin, N-terminal HEAT 1",
        "type": "Repeat", "aaStart": 132, "aaEnd": 282, "chrom": "chr4", "genomicStart": 3099319,
        "genomicEnd": 3115402}]),
    "MobiDBLiteDisorderedRegions": "aa 14-85",
    "MobiDBLiteDisorderedRegionDetails": json.dumps([{
        "aaStart": 14, "aaEnd": 85, "chrom": "chr4", "genomicStart": 3074864, "genomicEnd": 3075080}]),
    "PfamAndMobiDBLiteProteinId": "ENSP00000347184 (MANE Select)",
}

COLUMN_NAMES = ["PfamDomains", "MobiDBLiteDisorderedRegions", "PfamAndMobiDBLiteProteinId"]


def open_index_page(page, base_url):
    """Opens the search page without letting a search reach BigQuery, and records the loci that showIgvAt is called
    with in window.igvLociShown instead of loading IGV."""
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    page.evaluate("() => { window.igvLociShown = []; window.showIgvAt = async (locus) => igvLociShown.push(locus) }")


def test_the_results_table_values_open_popups_with_links_and_an_igv_link(page, base_url):
    """Each Pfam match shows as its short name and type and each disordered region as its range, each opening a popup
    with the InterPro or Ensembl link, the position with an (IGV) link spanning the match plus 200 bp on each side, and
    the Pfam type and description or the source. The protein links to its Ensembl page."""
    open_index_page(page, base_url)
    result = page.evaluate("""(row) => {
        const getPopupHtmls = (cellHtml) => {
            const div = document.createElement('div')
            div.innerHTML = cellHtml
            return [...div.querySelectorAll('.show-popup')].map(element => ({
                text: element.textContent, popupHtml: element.getAttribute('data-html')}))
        }
        return {
            pfam: getPopupHtmls(TABLE_COLUMNS.PfamDomains.getValue(row)),
            disordered: getPopupHtmls(TABLE_COLUMNS.MobiDBLiteDisorderedRegions.getValue(row)),
            protein: TABLE_COLUMNS.PfamAndMobiDBLiteProteinId.getValue(row),
            emptyRow: COLUMN_NAMES.map(columnName => TABLE_COLUMNS[columnName].getValue({})),
        }
    }""".replace("COLUMN_NAMES", json.dumps(COLUMN_NAMES)), HTT_ROW)

    assert [p["text"] for p in result["pfam"]] == ["Htt_N-HEAT_1 [Repeat]"]
    pfam_popup = result["pfam"][0]["popupHtml"]
    assert 'href="https://www.ebi.ac.uk/interpro/entry/pfam/PF20926/"' in pfam_popup
    assert "132-282aa" in pfam_popup
    assert 'data-igv-locus="chr4:3099120-3115602"' in pfam_popup
    assert 'data-igv-track="igv_pfam"' in pfam_popup
    assert "Repeat" in pfam_popup and "Huntingtin, N-terminal HEAT 1" in pfam_popup

    assert [p["text"] for p in result["disordered"]] == ["aa 14-85"]
    disordered_popup = result["disordered"][0]["popupHtml"]
    assert 'href="https://www.ensembl.org/id/ENSP00000347184"' in disordered_popup
    assert 'data-igv-locus="chr4:3074665-3075280"' in disordered_popup
    assert 'data-igv-track="igv_mobidblite"' in disordered_popup
    assert "MobiDB-lite consensus prediction (Ensembl 116)" in disordered_popup

    assert result["protein"] == (
        '<a href="https://www.ensembl.org/id/ENSP00000347184" target="_blank">ENSP00000347184</a> (MANE Select)')
    assert result["emptyRow"] == ["", "", ""]


def test_the_columns_are_in_the_columns_dialog_but_not_shown_by_default(page, base_url):
    open_index_page(page, base_url)
    result = page.evaluate("""(columnNames) => ({
        inDialog: columnNames.map(c => RESULTS_TABLE_COLUMN_SELECTION_CHECKBOXES_BY_DIALOG_COLUMN.flat().includes(c)),
        shownByDefault: columnNames.map(c => DEFAULT_GLOBAL_PAGE_STATE.showColumns.split(',').includes(c)),
        inCustomFilters: columnNames.map(c => CUSTOM_FILTER_COLUMNS.some(f => f.name === c)),
        igvTracks: REFERENCE_TRACKS.filter(t => ['igv_pfam', 'igv_mobidblite'].includes(t[0])).map(t => t[1]),
    })""", COLUMN_NAMES)
    assert result == {"inDialog": [True] * 3, "shownByDefault": [False] * 3, "inCustomFilters": [True] * 3,
                      "igvTracks": ["Pfam (Ensembl 116)", "MobiDB-lite Disordered Regions (Ensembl 116)"]}


def test_the_igv_track_popups_are_built_from_the_transcript_features_gtf_attributes(page, base_url):
    """IGV lists the clicked transcript's fields, then the clicked exon's, each ending with its Location. The popup is
    built from the transcript's, once per transcript."""
    open_index_page(page, base_url)

    def feature_fields(feature_type, location, attributes):
        return [{"name": "Name", "value": "x"}, {"name": "Type", "value": feature_type},
                {"name": "Source", "value": "Ensembl116"}] + [
            {"name": f"{key}:", "value": value} for key, value in attributes.items()] + [
            {"name": "Location", "value": location}]

    pfam_attributes = {"protein_id": "ENSP00000347184", "aa_start": "132", "aa_end": "282",
                       "pfam_accession": "PF20926", "pfam_short_name": "Htt_N-HEAT_1",
                       "pfam_description": "Huntingtin, N-terminal HEAT 1", "pfam_type": "Repeat"}
    popover_data = (feature_fields("transcript", "chr4:3,099,320-3,115,402", pfam_attributes) + ["<hr/>"]
                    + feature_fields("exon", "chr4:3,099,320-3,099,394", pfam_attributes))
    pfam_popup = page.evaluate("(data) => buildProteinFeatureIgvPopupHtml('igv_pfam', data)", popover_data)
    assert pfam_popup.count("Htt_N-HEAT_1") == 1
    assert 'data-igv-locus="chr4:3099120-3115602"' in pfam_popup
    assert "132-282aa" in pfam_popup and "Huntingtin, N-terminal HEAT 1" in pfam_popup

    disordered_attributes = {"protein_id": "ENSP00000347184", "aa_start": "14", "aa_end": "85"}
    disordered_popup = page.evaluate("(data) => buildProteinFeatureIgvPopupHtml('igv_mobidblite', data)",
                                     feature_fields("transcript", "chr4:3,074,865-3,075,080", disordered_attributes))
    assert 'href="https://www.ensembl.org/id/ENSP00000347184"' in disordered_popup
    assert 'data-igv-locus="chr4:3074665-3075280"' in disordered_popup

    assert page.evaluate("() => buildProteinFeatureIgvPopupHtml('igv_pfam', [])") is None


def test_the_igv_link_turns_on_its_track_and_shows_igv_there_also_inside_a_shadow_dom(page, base_url):
    """The (IGV) link of a popup on the page, and one inside a shadow DOM like IGV's own popups, each turn on the
    link's track and show IGV at the link's locus."""
    open_index_page(page, base_url)
    page.evaluate("""() => {
        // Above the rest of the page, so that the clicks reach the links
        const popup = document.createElement('div')
        popup.style.cssText = 'position: fixed; top: 0; left: 0; z-index: 100000; background: white'
        popup.innerHTML = buildProteinFeatureIgvLinkHtml('chr4', 3099319, 3115402, PFAM_IGV_TRACK_NAME)
        document.body.appendChild(popup)

        const host = document.createElement('div')
        host.id = 'shadow-host'
        host.style.cssText = 'position: fixed; top: 50px; left: 0; z-index: 100000; background: white'
        document.body.appendChild(host)
        host.attachShadow({mode: 'open'}).innerHTML =
            buildProteinFeatureIgvLinkHtml('chr4', 3074864, 3075080, MOBIDBLITE_IGV_TRACK_NAME)
    }""")
    assert page.evaluate("() => [GLOBAL_PAGE_STATE.igv_pfam, GLOBAL_PAGE_STATE.igv_mobidblite]") == [0, 0]

    page.click("body > div > .protein-feature-igv-link")
    page.locator("#shadow-host").locator(".protein-feature-igv-link").click()
    page.wait_for_function("() => igvLociShown.length === 2")
    assert page.evaluate("() => igvLociShown") == ["chr4:3099120-3115602", "chr4:3074665-3075280"]
    assert page.evaluate("() => [GLOBAL_PAGE_STATE.igv_pfam, GLOBAL_PAGE_STATE.igv_mobidblite]") == [1, 1]
