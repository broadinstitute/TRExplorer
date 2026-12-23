"""Tests of the Motif Amino Acids column: its results table value, and its place in the columns dialog and custom filters.

Run only this file:
    cd website/tests && python3 -m pytest test_motif_amino_acids_column.py -q
"""

from test_advanced_search import capture_sql_of_searches, open_index_page_with_custom_filters


def test_the_column_shows_its_value_and_is_in_the_columns_dialog_and_filters_but_not_shown_by_default(page, base_url):
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    assert page.evaluate("""() => ({
        value: TABLE_COLUMNS.MotifAminoAcids.getValue({MotifAminoAcids: '(Gln-Ala) x 2'}),
        emptyValue: TABLE_COLUMNS.MotifAminoAcids.getValue({MotifAminoAcids: null}),
        hasHelpText: Boolean(TABLE_COLUMNS.MotifAminoAcids.helpText),
        inDialog: RESULTS_TABLE_COLUMN_SELECTION_CHECKBOXES_BY_DIALOG_COLUMN.flat().includes('MotifAminoAcids'),
        inCustomFilters: CUSTOM_FILTER_COLUMNS.some(f => f.name === 'MotifAminoAcids'),
        shownByDefault: DEFAULT_GLOBAL_PAGE_STATE.showColumns.split(',').includes('MotifAminoAcids'),
    })""") == {"value": "(Gln-Ala) x 2", "emptyValue": "", "hasHelpText": True, "inDialog": True,
               "inCustomFilters": True, "shownByDefault": False}
