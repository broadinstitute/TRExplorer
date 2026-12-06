"""Page tests of the locus page's "Summary Stats For" radio buttons, which choose the summary statistics tables shown in
both sections (Total Allele Length and Longest Pure Segment): those of all alleles (the default), of the shorter allele
of each sample, or, at a chrX or chrY locus with these values, of the male samples' one allele. The choice is kept in
the URL as summaryStatsFor.

The pages are opened with the open_locus_page fixture of test_locus_page_asm305_allele_sequences.py, so the requests to
the BigQuery proxy and the lookup service are answered from the recordings and fixtures it describes, and only the
page's own files (served locally) and its CDN libraries are fetched, which needs network access.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_summary_stats_allele_group_choice.py -q
"""

from record_hprc256_locus_page_fixtures import EXAMPLE_LOCUS_ID
from test_locus_page_asm305_allele_sequences import (  # noqa: F401 (open_locus_page is a fixture)
    assert_no_unexpected_or_escaped_requests_and_no_errors, open_locus_page, read_url_hash)
from test_locus_page_hprc256_sample_selection import (
    CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS, fail_with_unanswered_requests_when_waiting_times_out)

ALL_ALLELES_OPTION = "All alleles"
SHORTER_ALLELES_OPTION = "Shorter alleles"
MALES_ONLY_OPTION = "Males only"

# What the summary statistics show: the radio buttons, in the section they are in, and the allele groups of the tables
# each section shows
READ_SUMMARY_STATS_JS = """() => {
    const sections = [...document.querySelectorAll('#locus-page-summary-stats > div')]
    return {
        radioButtonSectionIndexes: sections.map((section, i) => i).filter(
            i => sections[i].querySelector('.summary-stats-allele-group-choice')),
        radioButtonLabel: document.querySelector('.summary-stats-allele-group-choice > b')?.textContent ?? null,
        // The text of the section's first element after the radio buttons, i.e. the section title under them
        textUnderRadioButtons: document.querySelector('.summary-stats-allele-group-choice')?.nextElementSibling.textContent ?? null,
        options: [...document.querySelectorAll('input[name="summary-stats-allele-group"]')].map(input => ({
            text: input.parentElement.textContent.trim(), isSelected: input.checked})),
        shownAlleleGroupsBySection: sections.map(section => [...section.querySelectorAll('[data-allele-group]')]
            .filter(table => getComputedStyle(table).display !== 'none').map(table => table.dataset.alleleGroup)),
        // The pseudoautosomal region notes, each with the allele group of the table it is under
        pseudoautosomalRegionNotes: [...document.querySelectorAll('.summary-stats-pseudoautosomal-region-note')].map(
            note => [note.closest('[data-allele-group]').dataset.alleleGroup, note.textContent]),
    }
}"""


def open_locus_page_and_read_summary_stats(open_locus_page, page_path, change_catalog_row=None):
    """Opens a locus page, waits for its summary statistics tables, and returns (page, events, what they show).
    change_catalog_row, if given, changes the recorded catalog row (see open_locus_page)."""
    page, events = open_locus_page(page_path, change_catalog_row=change_catalog_row)
    # Attached rather than visible, since the first table is hidden when another allele group is chosen
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_selector(
        "#locus-page-summary-stats table", state="attached", timeout=30000))
    return page, events, page.evaluate(READ_SUMMARY_STATS_JS)


def choose_allele_group_and_read_summary_stats(page, option_text):
    """Chooses an option of the "Summary Stats For" radio buttons and returns what the summary statistics show."""
    page.locator(".summary-stats-allele-group-choice label", has_text=option_text).locator("input").check()
    return page.evaluate(READ_SUMMARY_STATS_JS)


def test_the_radio_buttons_choose_the_tables_of_both_sections_and_the_url_keeps_the_choice(open_locus_page):
    """At a chrX locus with males-only values, the "Summary Stats For" radio buttons above the title of the Total Allele
    Length section offer all alleles (chosen at first), shorter alleles and males only. Each choice shows only its
    tables, in both sections, and is kept in the URL, except all alleles, the default. Back returns to the previous
    choice."""
    page, events, summary_stats = open_locus_page_and_read_summary_stats(
        open_locus_page, f"locus.html#locusId={CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS}")
    assert summary_stats == {
        "radioButtonSectionIndexes": [0],
        "radioButtonLabel": "Summary Stats For:",
        "textUnderRadioButtons": "Allele Frequency Distribution Summary Statistics: Total Allele Length",
        "options": [{"text": ALL_ALLELES_OPTION, "isSelected": True},
                    {"text": SHORTER_ALLELES_OPTION, "isSelected": False},
                    {"text": MALES_ONLY_OPTION, "isSelected": False}],
        "shownAlleleGroupsBySection": [["allAlleles"], ["allAlleles"]],
        "pseudoautosomalRegionNotes": [],
    }

    for option_text, allele_group in [(SHORTER_ALLELES_OPTION, "shorterAllele"),
                                      (MALES_ONLY_OPTION, "maleAlleleOnChrXOrY")]:
        summary_stats = choose_allele_group_and_read_summary_stats(page, option_text)
        assert summary_stats["shownAlleleGroupsBySection"] == [[allele_group], [allele_group]]
        assert [option["text"] for option in summary_stats["options"] if option["isSelected"]] == [option_text]
        assert f"summaryStatsFor={allele_group}" in read_url_hash(page)

    page.go_back()
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_function(
        "() => document.querySelector('input[name=\"summary-stats-allele-group\"][value=\"shorterAllele\"]')?.checked",
        timeout=30000))
    assert page.evaluate(READ_SUMMARY_STATS_JS)["shownAlleleGroupsBySection"] == [["shorterAllele"], ["shorterAllele"]]

    summary_stats = choose_allele_group_and_read_summary_stats(page, ALL_ALLELES_OPTION)
    assert summary_stats["shownAlleleGroupsBySection"] == [["allAlleles"], ["allAlleles"]]
    assert "summaryStatsFor" not in read_url_hash(page)
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_an_autosomal_locus_has_no_males_only_option(open_locus_page):
    """At an autosomal locus, the radio buttons offer only all alleles and shorter alleles."""
    page, events, summary_stats = open_locus_page_and_read_summary_stats(
        open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}")
    assert [option["text"] for option in summary_stats["options"]] == [ALL_ALLELES_OPTION, SHORTER_ALLELES_OPTION]
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_a_link_with_summaryStatsFor_opens_with_its_tables_or_with_all_alleles_where_the_locus_has_none(open_locus_page):
    """A link with summaryStatsFor=maleAlleleOnChrXOrY opens the chrX locus with the males-only tables shown and chosen,
    and opens the autosomal example locus, which has no males-only values, with the all-alleles tables."""
    _, events, summary_stats = open_locus_page_and_read_summary_stats(
        open_locus_page, f"locus.html#locusId={CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS}&summaryStatsFor=maleAlleleOnChrXOrY")
    assert summary_stats["shownAlleleGroupsBySection"] == [["maleAlleleOnChrXOrY"], ["maleAlleleOnChrXOrY"]]
    assert [option["text"] for option in summary_stats["options"] if option["isSelected"]] == [MALES_ONLY_OPTION]
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)

    _, events, summary_stats = open_locus_page_and_read_summary_stats(
        open_locus_page, f"locus.html#locusId={EXAMPLE_LOCUS_ID}&summaryStatsFor=maleAlleleOnChrXOrY")
    assert summary_stats["shownAlleleGroupsBySection"] == [["allAlleles"], ["allAlleles"]]
    assert [option["text"] for option in summary_stats["options"] if option["isSelected"]] == [ALL_ALLELES_OPTION]
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)


def test_the_males_only_tables_of_a_pseudoautosomal_locus_have_a_note_that_males_have_two_copies(open_locus_page):
    """At a locus in a pseudoautosomal region (here the recorded chrX locus marked as in PAR1), the males-only table of
    each section ends with a note that males have two alleles there, and the other tables have none."""
    def mark_as_in_par1(catalog_row):
        catalog_row["PseudoautosomalRegion"] = "PAR1"

    _, events, summary_stats = open_locus_page_and_read_summary_stats(
        open_locus_page, f"locus.html#locusId={CHRX_LOCUS_ID_WITH_HEMIZYGOUS_CALLS}", change_catalog_row=mark_as_in_par1)
    note = ("This locus is in PAR1, a pseudoautosomal region where males have two alleles. TRGT genotypes each male as "
            "having one allele on chrX, so the values at this locus may not be as meaningful.")
    assert summary_stats["pseudoautosomalRegionNotes"] == [["maleAlleleOnChrXOrY", note], ["maleAlleleOnChrXOrY", note]]
    assert_no_unexpected_or_escaped_requests_and_no_errors(events)
