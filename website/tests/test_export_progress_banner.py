"""Tests the export progress banner of the search page with an export split into many files.

No test queries the live site: the page's queries to the server are answered here, and its export files are made-up
downloads answered here too.

Run only this file:
    cd website/tests && python3 -m pytest test_export_progress_banner.py -q
"""

import json

from test_advanced_search import open_index_page_with_custom_filters

NUM_EXPORT_FILES = 12


def answer_queries_with_an_export_split_into_files(page, num_files):
    """Answers the page's export query with num_files made-up files, served as downloads, and aborts any other query."""
    def answer_query(route):
        if route.request.post_data_json.get("export_to_file_format"):
            route.fulfill(status=200, content_type="application/json", body=json.dumps({
                "public_urls": [f"https://example.com/made_up_export_file_{i + 1}.bed.gz" for i in range(num_files)],
                "total_results": 1000}))
        else:
            route.abort()

    page.route("**/query_db", answer_query)
    page.route("https://example.com/made_up_export_file_*", lambda route: route.fulfill(
        status=200, headers={"Content-Disposition": "attachment"}, body="chr1\t100\t120\n"))


def test_a_long_file_list_shows_the_download_hint_first_and_scrolls_inside_the_window(page, base_url):
    """With more files than fit in the window, the banner starts with the hint about allowing multiple downloads, stays
    inside the window, and scrolls to its last file line."""
    page.set_viewport_size({"width": 1280, "height": 400})
    answer_queries_with_an_export_split_into_files(page, NUM_EXPORT_FILES)
    page.on("dialog", lambda dialog: dialog.accept())
    open_index_page_with_custom_filters(page, base_url)

    page.evaluate("() => { window.lastSearchConditions = []; performExport('gangstr') }")
    page.wait_for_selector("#export-progress-file-list div", state="visible")

    file_list_lines = page.locator("#export-progress-file-list > div").all_inner_texts()
    assert file_list_lines[0] == "If your browser asks whether to allow this site to download multiple files, choose Allow."
    # The page starts a download every 2 seconds, so the first files may already say so
    assert [line.split(":")[0] for line in file_list_lines[1:]] == [
        f"File {i + 1} of {NUM_EXPORT_FILES}" for i in range(NUM_EXPORT_FILES)]

    layout = page.evaluate("""() => {
        const banner = document.getElementById('export-progress-banner')
        banner.scrollTop = banner.scrollHeight
        const lastFileLine = document.querySelector('#export-progress-file-list > div:last-child')
        return {
            bannerBottom: banner.getBoundingClientRect().bottom,
            windowHeight: window.innerHeight,
            bannerScrolls: banner.scrollHeight > banner.clientHeight,
            lastFileLineBottom: lastFileLine.getBoundingClientRect().bottom,
        }
    }""")
    assert layout["bannerScrolls"]
    assert layout["bannerBottom"] <= layout["windowHeight"]
    assert layout["lastFileLineBottom"] <= layout["bannerBottom"]
