"""Page tests of the locus page's Protein Structure section (utils_for_protein_structure_viewer.html), which draws a 3D
structure of a coding locus's protein with the repeat highlighted, from the ProteinStructureDetails column.

The function tests load the generated locus.html without a locus and call the section's functions with hand-built
values. The page tests open the locus page of a recorded locus (see test_locus_page_asm305_allele_sequences.py) with
ProteinStructureDetails set in the replayed catalog row, and answer the AlphaFold and RCSB requests from the small
files in fixtures/protein_structure/. No request reaches the live site or those services.

Run only this file:
    cd website/tests && python3 -m pytest test_locus_page_protein_structure_section.py -q
"""

import copy
import hashlib
import json
from pathlib import Path

import pytest

from record_hprc256_locus_page_fixtures import EXAMPLE_LOCUS_ID
# open_locus_page and locus_page_without_a_locus are pytest fixtures, which pytest finds here because they're imported
from test_locus_page_asm305_allele_sequences import open_locus_page  # noqa: F401
from test_locus_page_links_to_other_websites import locus_page_without_a_locus  # noqa: F401
from test_locus_page_hprc256_sample_selection import (
    assert_no_unexpected_requests_and_no_errors, fail_with_unanswered_requests_when_waiting_times_out)

FIXTURES_DIR = Path(__file__).parent / "fixtures" / "protein_structure"
# RCSB's binary CIF file of PDB 1UBQ, which answers every RCSB request; its chain A has residues 18-27
PDB_ENTRY_FILE_BYTES = (FIXTURES_DIR / "pdb_entry_1ubq.bcif").read_bytes()
ALPHAFOLD_MODEL_FILE_TEXT = (FIXTURES_DIR / "alphafold_model.cif").read_text()
ALPHAFOLD_API_ANSWER = json.loads((FIXTURES_DIR / "alphafold_api_answer.json").read_text())
UNIPROT_SEQUENCE = ALPHAFOLD_API_ANSWER[0]["sequence"]

ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/P42858"
WHOLE_ENTRY_URL = "https://models.rcsb.org/v1/1abc/full?model_nums=1&encoding=bcif"
CHAIN_ONLY_URL = "https://models.rcsb.org/v1/9big/atoms?auth_asym_id=A&model_nums=1&encoding=bcif"
THREE_DMOL_URL = "https://cdn.jsdelivr.net/npm/3dmol@2.5.5/build/3Dmol-min.js"


def make_structure(pdb_id, is_eligible=True, num_atoms=1000, **fields):
    """Returns an experimentalStructures entry of ProteinStructureDetails for the fixtures' repeat (aa 18-27)."""
    return {"pdbId": pdb_id, "authorChainId": "A", "method": "X-ray", "resolutionInAngstroms": 2.0,
            "numRepeatResiduesResolved": 10, "highlightedAuthorResidueRanges": [[18, 27]],
            "fractionOfResolvedChainThatIsThisProtein": 1.0, "otherUniprotAccessionsInChain": [],
            "authorResidueRangesOfOtherProteins": [], "repeatLengthInStructure": 10, "numAtomsInEntry": num_atoms,
            "isEligibleAsDefault": is_eligible,
            "reasonsNotEligibleAsDefault": [] if is_eligible else ["mostly_other_protein"], **fields}


ELIGIBLE_STRUCTURE = make_structure("1abc")
FUSION_STRUCTURE = make_structure(
    "9big", is_eligible=False, num_atoms=50000, fractionOfResolvedChainThatIsThisProtein=0.12,
    otherUniprotAccessionsInChain=["P0AEX9"], authorResidueRangesOfOtherProteins=[[100, 457]],
    repeatLengthInStructure=8)


def make_details(experimental_structures=(), num_structures=None, **fields):
    """Returns a ProteinStructureDetails value whose repeat is aa 18-27 of the fixtures' UniProt sequence."""
    return {"uniprotAccession": "P42858", "uniprotSequenceLength": len(UNIPROT_SEQUENCE),
            "uniprotSequenceMd5": hashlib.md5(UNIPROT_SEQUENCE.encode()).hexdigest(),
            "repeatAaStartInEnsemblProtein": 18, "repeatAaEndInEnsemblProtein": 27, "repeatAaStartInUniprot": 18,
            "repeatAaEndInUniprot": 27, "repeatAminoAcidsInUniprot": "Q" * 10, "reasonRepeatNotPlaced": None,
            "numExperimentalStructuresThatResolveRepeat": len(experimental_structures) if num_structures is None
            else num_structures, "experimentalStructures": list(experimental_structures), **fields}


# What the section shows
READ_SECTION_JS = """() => {
    const section = document.querySelector('#locus-page-protein-structure')
    const picker = section.querySelector('#protein-structure-picker')
    const slot = section.querySelector('#protein-structure-viewer-slot')
    const caption = section.querySelector('#protein-structure-caption')
    return {
        text: section.textContent.replace(/\\s+/g, ' ').trim(),
        pickerOptions: picker ? [...picker.options].map(option => option.textContent) : null,
        selectedOption: picker ? picker.options[picker.selectedIndex].textContent : null,
        highlightedResidues: slot && slot.dataset.highlightedResidues ? JSON.parse(slot.dataset.highlightedResidues) : null,
        caption: caption ? caption.textContent.replace(/\\s+/g, ' ').trim() : null,
        isLoading: Boolean(section.querySelector('.loading-indicator')),
    }
}"""


def build_picker_options(page, details, alphafold_answer):
    """Returns [(kind, label)] of the picker options, and the label of the default one."""
    return page.evaluate("""([details, alphaFoldApiAnswer]) => {
        const options = buildProteinStructurePickerOptions(details, alphaFoldApiAnswer)
        const defaultOption = chooseDefaultProteinStructure(options)
        return {options: options.map(option => [option.kind, option.label]), defaultLabel: defaultOption && defaultOption.label}
    }""", [details, alphafold_answer])


def test_picker_lists_experimental_structures_then_alphafold_and_defaults_to_an_eligible_one(locus_page_without_a_locus):
    result = build_picker_options(
        locus_page_without_a_locus, make_details([FUSION_STRUCTURE, ELIGIBLE_STRUCTURE]), ALPHAFOLD_API_ANSWER[0])
    assert result["options"] == [
        ["experimental", "9BIG chain A, X-ray 2 Å: 10 of 10 repeat residues resolved; fused to UniProt P0AEX9, 12% of "
                         "chain is this protein; repeat 8 aa here, 10 in UniProt"],
        ["experimental", "1ABC chain A, X-ray 2 Å: 10 of 10 repeat residues resolved"],
        ["alphafold", "AlphaFold model AF-P42858-F1 (mean pLDDT 85)"],
    ]
    assert result["defaultLabel"].startswith("1ABC")


def test_default_is_alphafold_when_no_experimental_structure_is_eligible(locus_page_without_a_locus):
    result = build_picker_options(locus_page_without_a_locus, make_details([FUSION_STRUCTURE]), ALPHAFOLD_API_ANSWER[0])
    assert result["defaultLabel"].startswith("AlphaFold")


def test_default_is_the_best_remaining_structure_without_alphafold(locus_page_without_a_locus):
    result = build_picker_options(locus_page_without_a_locus, make_details([FUSION_STRUCTURE]), None)
    assert result["defaultLabel"].startswith("9BIG")
    assert build_picker_options(locus_page_without_a_locus, make_details([]), None) == {"options": [], "defaultLabel": None}


def test_whole_entry_is_downloaded_up_to_30000_atoms_and_only_the_chain_above(locus_page_without_a_locus):
    assert locus_page_without_a_locus.evaluate("""(structures) => structures.map(structure =>
        buildProteinStructureFileUrl({kind: 'experimental', structure}))""",
        [make_structure("1abc", num_atoms=30000), make_structure("9big", num_atoms=30001),
         make_structure("9big", num_atoms=None)]) == [WHOLE_ENTRY_URL, CHAIN_ONLY_URL, CHAIN_ONLY_URL]


@pytest.mark.parametrize("change_answer, expected_failure", [
    (lambda answer: answer.update(sequenceStart=1, sequenceEnd=20), "it models only part of the protein"),
    (lambda answer: answer.update(sequenceChecksum="0" * 32), "its sequence differs from the UniProt sequence"),
    (lambda answer: answer.update(sequence=UNIPROT_SEQUENCE.replace("Q", "N")), "its amino acids at the repeat"),
    (lambda answer: answer.update(fractionPlddtConfident=0.04, fractionPlddtVeryHigh=0.05), "fewer than 10%"),
], ids=["partial", "other sequence", "repeat mismatch", "under 10% confident"])
def test_alphafold_quality_checks(locus_page_without_a_locus, change_answer, expected_failure):
    check = "([answer, details]) => findAlphaFoldModelQualityCheckFailures(answer, details)"
    assert locus_page_without_a_locus.evaluate(check, [ALPHAFOLD_API_ANSWER[0], make_details()]) == []
    answer = copy.deepcopy(ALPHAFOLD_API_ANSWER[0])
    change_answer(answer)
    failures = locus_page_without_a_locus.evaluate(check, [answer, make_details()])
    assert len(failures) == 1 and failures[0].startswith(expected_failure), failures


def test_an_older_render_of_the_same_locus_doesnt_overwrite_a_newer_one(locus_page_without_a_locus):
    """The first render's AlphaFold answer arrives after the second render finished and the user picked another
    structure; the pick must stay."""
    assert locus_page_without_a_locus.evaluate("""async ([details, alphaFoldApiAnswer]) => {
        const row = {LocusId: '4-3074876-3074933-CAG', ProteinStructureDetails: JSON.stringify(details)}
        GLOBAL_PAGE_STATE['locusId'] = row.LocusId
        const originalFetch = window.fetch
        let releaseFirstAnswer
        const firstAnswerReleased = new Promise(resolve => { releaseFirstAnswer = resolve })
        let numAlphaFoldRequests = 0
        window.fetch = async (url, options) => {
            if (!String(url).includes('/api/prediction/')) return originalFetch(url, options)
            if (++numAlphaFoldRequests === 1) await firstAnswerReleased
            return new Response(JSON.stringify([alphaFoldApiAnswer]), {status: 200})
        }
        try {
            const firstRender = renderProteinStructureSection(row)
            await renderProteinStructureSection(row)
            const picker = document.querySelector('#protein-structure-picker')
            picker.selectedIndex = 1
            releaseFirstAnswer()
            await firstRender
            return document.querySelector('#protein-structure-picker') === picker && picker.selectedIndex === 1
        } finally {
            window.fetch = originalFetch
        }
    }""", [make_details([ELIGIBLE_STRUCTURE]), ALPHAFOLD_API_ANSWER[0]])


def test_the_locus_page_asks_for_the_column(locus_page_without_a_locus):
    assert locus_page_without_a_locus.evaluate(
        "() => REQUIRED_DATA_COLUMNS_FOR_LOCUS_PAGE.includes('ProteinStructureDetails')")


def answer_structure_requests(alphafold_api_status=200, alphafold_api_answer=ALPHAFOLD_API_ANSWER,
                              rcsb_status=200, failing_rcsb_pdb_id=None, rcsb_body=PDB_ENTRY_FILE_BYTES):
    """Returns answer_request_by_host for open_locus_page: AlphaFold's API and file requests and RCSB's file requests
    are answered from the fixtures (with rcsb_status, or 500 for the entry failing_rcsb_pdb_id)."""
    def answer_alphafold_request(route):
        if "/api/prediction/" in route.request.url:
            route.fulfill(status=alphafold_api_status, content_type="application/json",
                          body=json.dumps(alphafold_api_answer) if alphafold_api_status == 200 else "{}")
        else:
            route.fulfill(status=200, body=ALPHAFOLD_MODEL_FILE_TEXT)

    def answer_rcsb_request(route):
        is_failing = failing_rcsb_pdb_id and f"/v1/{failing_rcsb_pdb_id}/" in route.request.url
        route.fulfill(status=500 if is_failing else rcsb_status, body=rcsb_body)

    return {"alphafold.ebi.ac.uk": answer_alphafold_request, "models.rcsb.org": answer_rcsb_request}


def open_locus_page_with_protein_structure_details(open_locus_page, details, **answer_options):
    """Opens the example locus's page with ProteinStructureDetails set to details (None for NULL), and returns (page,
    events, read_requested_urls), where read_requested_urls() returns the AlphaFold and RCSB URLs the page requested
    plus every resource it loaded (which includes 3Dmol.js)."""
    page, events = open_locus_page(
        f"locus.html#locusId={EXAMPLE_LOCUS_ID}",
        change_catalog_row=lambda row: row.update(ProteinStructureDetails=details and json.dumps(details)),
        answer_request_by_host=answer_structure_requests(**answer_options))
    return page, events, lambda: events["networkRequests"]["answered"] + page.evaluate(
        "() => performance.getEntriesByType('resource').map(entry => entry.name)")


def wait_for_section(page, events, condition_js):
    """Waits until condition_js(section) is true, where section is what READ_SECTION_JS returns, and returns section."""
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_function(
        f"(({condition_js})(({READ_SECTION_JS})()))", timeout=30000))
    return page.evaluate(READ_SECTION_JS)


def test_eligible_experimental_structure_is_drawn_from_the_whole_entry(open_locus_page):
    page, events, read_requested_urls = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([ELIGIBLE_STRUCTURE, FUSION_STRUCTURE], num_structures=12))
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith('PDB 1ABC')")
    assert section["pickerOptions"][2].startswith("AlphaFold model")
    assert section["selectedOption"].startswith("1ABC")
    assert section["highlightedResidues"] == {"chain": "A", "residueRanges": ["18-27"], "otherProteinResidueRanges": []}
    assert "Any other chains of the entry are drawn in light gray." in section["caption"]
    assert "Only" not in section["caption"]
    assert "10 more experimental structures at PDBe-KB" in section["text"]
    assert WHOLE_ENTRY_URL in read_requested_urls() and THREE_DMOL_URL in read_requested_urls()
    assert page.evaluate("() => proteinStructureViewer.getModel().selectedAtoms({chain: 'A', resi: ['18-27'], atom: 'CA'}).length") == 10
    assert_no_unexpected_requests_and_no_errors(events)

    # Picking the fusion structure downloads only its chain, since its entry has over 30,000 atoms
    page.select_option("#protein-structure-picker", index=1)
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith('PDB 9BIG')")
    assert CHAIN_ONLY_URL in read_requested_urls()
    assert "Only this chain is drawn, since the entry has 50,000 atoms." in section["caption"]
    assert "This chain is a fusion construct: 12%" in section["caption"]
    assert "Caution: under half of its resolved residues are this protein" in section["caption"]
    assert section["highlightedResidues"]["otherProteinResidueRanges"] == ["100-457"]


def test_alphafold_is_the_default_when_no_experimental_structure_is_eligible(open_locus_page):
    page, events, read_requested_urls = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([FUSION_STRUCTURE]))
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith('AlphaFold')")
    assert section["selectedOption"].startswith("AlphaFold model")
    assert "Its mean pLDDT is 40.0, and the whole model's is 85" in section["caption"]
    assert ALPHAFOLD_API_URL in read_requested_urls() and ALPHAFOLD_API_ANSWER[0]["cifUrl"] in read_requested_urls()
    assert_no_unexpected_requests_and_no_errors(events)


def test_without_an_alphafold_model_the_best_remaining_structure_is_shown(open_locus_page):
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([FUSION_STRUCTURE]), alphafold_api_status=404)
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith('PDB 9BIG')")
    assert section["pickerOptions"] == [section["selectedOption"]]
    # The fixtures' protein has 40 amino acids, so its length isn't given as the reason
    assert "AlphaFold has no model of this protein." in section["text"]
    assert "longer than" not in section["text"]
    # The browser logs the AlphaFold API's 404, which the page can't prevent
    events["consoleErrors"] = [error for error in events["consoleErrors"] if "status of 404" not in error]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_protein_too_long_for_alphafold_gets_that_reason(open_locus_page):
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([], uniprotSequenceLength=3159), alphafold_api_status=404)
    section = wait_for_section(page, events, "section => !section.isLoading && section.text.includes('No experimental')")
    assert ("No experimental structure resolves this repeat (UniProt P42858 aa 18-27). AlphaFold has no model of this "
            "protein because it is longer than 2,700 amino acids.") in section["text"]
    events["consoleErrors"] = [error for error in events["consoleErrors"] if "status of 404" not in error]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_failing_alphafold_model_is_not_offered_and_the_reason_is_shown(open_locus_page):
    page, events, read_requested_urls = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([], repeatAminoAcidsInUniprot="N" * 10))
    section = wait_for_section(page, events, "section => !section.isLoading && section.text.includes('No experimental')")
    assert section["pickerOptions"] is None
    assert ("The AlphaFold model isn't offered because its amino acids at the repeat's position differ from the "
            "repeat's") in section["text"]
    assert THREE_DMOL_URL not in read_requested_urls()
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_failed_structure_download_shows_an_error(open_locus_page):
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([ELIGIBLE_STRUCTURE]), rcsb_status=500)
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith(\"Couldn't\")")
    assert "the structure file request returned HTTP 500" in section["caption"]
    events["consoleErrors"] = [error for error in events["consoleErrors"]
                               if "500" not in error and "Failed to draw the protein structure" not in error]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_file_the_viewer_cant_read_shows_an_error(open_locus_page):
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([ELIGIBLE_STRUCTURE]), rcsb_body=b"not a structure file")
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith(\"Couldn't\")")
    assert "It can be viewed at RCSB" in section["caption"]
    events["consoleErrors"] = [error for error in events["consoleErrors"]
                               if "Failed to draw the protein structure" not in error]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_failed_download_after_a_drawn_structure_leaves_the_viewer_empty(open_locus_page):
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([ELIGIBLE_STRUCTURE, FUSION_STRUCTURE]), failing_rcsb_pdb_id="9big")
    wait_for_section(page, events, "section => section.caption && section.caption.startsWith('PDB 1ABC')")
    page.select_option("#protein-structure-picker", index=1)
    section = wait_for_section(page, events, "section => section.caption && section.caption.startsWith(\"Couldn't\")")
    assert "It can be viewed at RCSB" in section["caption"]
    assert page.evaluate("() => proteinStructureViewer.getModel()") is None
    events["consoleErrors"] = [error for error in events["consoleErrors"]
                               if "500" not in error and "Failed to draw the protein structure" not in error]
    assert_no_unexpected_requests_and_no_errors(events)


def test_alphafold_models_of_other_isoforms_only_are_not_offered(open_locus_page):
    isoform_answer = [{**ALPHAFOLD_API_ANSWER[0], "entryId": "AF-P42858-2-F1", "uniprotAccession": "P42858-2",
                       "sequenceChecksum": "0" * 32}]
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([]), alphafold_api_answer=isoform_answer)
    section = wait_for_section(page, events, "section => !section.isLoading && section.text.includes('No experimental')")
    assert "AlphaFold has models of other isoforms of this protein only" in section["text"]
    assert_no_unexpected_requests_and_no_errors(events)


def test_an_alphafold_model_of_an_older_sequence_version_is_not_offered(open_locus_page):
    # The canonical model, listed after an isoform's, was built from a sequence that differs from today's UniProt one
    answer = [{**ALPHAFOLD_API_ANSWER[0], "entryId": "AF-P42858-2-F1", "uniprotAccession": "P42858-2"},
              {**ALPHAFOLD_API_ANSWER[0], "sequenceChecksum": "0" * 32}]
    page, events, _ = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details([]), alphafold_api_answer=answer)
    section = wait_for_section(page, events, "section => !section.isLoading && section.text.includes('No experimental')")
    assert ("The AlphaFold model isn't offered because its sequence differs from the UniProt sequence the repeat was "
            "placed on") in section["text"]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_repeat_not_placed_on_uniprot_shows_the_reason_without_downloads(open_locus_page):
    page, events, read_requested_urls = open_locus_page_with_protein_structure_details(
        open_locus_page, make_details(reasonRepeatNotPlaced="repeat_differs_in_uniprot"))
    section = wait_for_section(page, events, "section => section.text.includes('other amino acids in place of the repeat')")
    assert section["pickerOptions"] is None
    assert not [url for url in read_requested_urls() if "alphafold" in url or "rcsb" in url or "3dmol" in url]
    assert_no_unexpected_requests_and_no_errors(events)


def test_a_locus_without_the_column_has_no_section_and_no_downloads(open_locus_page):
    page, events, read_requested_urls = open_locus_page_with_protein_structure_details(open_locus_page, None)
    # The Protein Structure section is filled right after the summary statistics, and the Tissue Expression section
    # (filled just before it) finishes loading
    fail_with_unanswered_requests_when_waiting_times_out(events, lambda: page.wait_for_function(
        """() => document.querySelector('#locus-page-summary-stats').innerHTML
                 && !document.querySelector('#locus-page-tissue-expression .loading-indicator')""", timeout=30000))
    assert page.evaluate("() => document.querySelector('#locus-page-protein-structure').innerHTML") == ""
    assert not [url for url in read_requested_urls() if "alphafold" in url or "rcsb" in url or "3dmol" in url]
    assert_no_unexpected_requests_and_no_errors(events)
