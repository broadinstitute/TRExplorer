"""Tests that the browser context of the tests (the context fixture of conftest.py) answers the site's analytics
requests itself, so that test runs aren't counted as visits to the site.

No test queries the live site: the search page's queries are aborted (see capture_sql_of_searches).

Run only this file:
    cd website/tests && python3 -m pytest test_analytics_requests_are_answered_locally.py -q
"""

import urllib.parse

from test_advanced_search import capture_sql_of_searches, open_index_page_with_custom_filters


def test_the_google_analytics_and_clarity_scripts_get_an_empty_answer(page, base_url):
    """The page asks for the Google Tag Manager and Microsoft Clarity scripts, and gets an empty answer for both, so
    Google Tag Manager never starts."""
    analytics_responses = []
    page.on("response", lambda response: analytics_responses.append(response) if (
        urllib.parse.urlparse(response.url).hostname or "").endswith(("googletagmanager.com", "clarity.ms")) else None)
    capture_sql_of_searches(page)
    open_index_page_with_custom_filters(page, base_url)
    page.wait_for_load_state("networkidle")

    assert {urllib.parse.urlparse(response.url).hostname for response in analytics_responses} == {
        "www.googletagmanager.com", "www.clarity.ms"}
    assert [response.body() for response in analytics_responses] == [b""] * len(analytics_responses)
    assert page.evaluate("() => typeof window.google_tag_manager") == "undefined"
