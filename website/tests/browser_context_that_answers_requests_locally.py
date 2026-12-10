"""Opens a Playwright browser context in which no request reaches the live site, for page tests that must not use the
site's BigQuery quota or its HPRC256 locus lookup service.

Only the page's own files (served locally) and its CDN libraries are fetched. Requests to the BigQuery proxy
(cloudfunctions.net), to the lookup service (run.app) and to any host the test names in answer_request_by_host are
answered by the functions the test passes in, and any other request gets an empty answer. A request that reaches the network any other way is recorded, so that the test can
fail on it.
"""

import urllib.parse

# The hosts whose requests go out: the local server of the generated pages, and the CDNs of the page's libraries and
# fonts. Also used by record_hprc256_locus_page_fixtures.py, which lets the BigQuery proxy's requests through as well.
HOSTS_ALLOWED_TO_REACH_THE_NETWORK = {"127.0.0.1", "localhost", "cdn.jsdelivr.net", "cdnjs.cloudflare.com",
                                      "code.jquery.com", "fonts.googleapis.com", "fonts.gstatic.com"}


def get_host(url):
    """Returns the host name of a URL."""
    return urllib.parse.urlparse(url).hostname or ""


def open_browser_context_that_answers_requests_locally(browser, answer_query_db_request, answer_lookup_service_request,
                                                       answer_request_by_host=None, **new_context_options):
    """Opens a browser context whose requests are answered as the module docstring describes.

    Args:
        browser: the Playwright browser.
        answer_query_db_request: a function that takes the Playwright route of a request to the BigQuery proxy
            (cloudfunctions.net) and fulfills it.
        answer_lookup_service_request: a function that takes the Playwright route of a request to the HPRC256 locus
            lookup service (run.app) and fulfills it.
        answer_request_by_host: optional {host name: a function that takes the Playwright route of a request to that
            host and fulfills it}, e.g. for the AlphaFold and RCSB requests of the Protein Structure section.
        **new_context_options: passed to browser.new_context (e.g. viewport).

    Returns:
        tuple: (context, requests), where requests is {"answered": [urls answered locally], "escaped": [urls that
        reached the network without being allowed to]}.
    """
    requests = {"answered": [], "escaped": []}

    def answer_request(route):
        url = route.request.url
        host = get_host(url)
        if host in HOSTS_ALLOWED_TO_REACH_THE_NETWORK:
            route.continue_()
            return
        requests["answered"].append(url)
        if host.endswith("cloudfunctions.net"):
            answer_query_db_request(route)
        elif host.endswith("run.app"):
            answer_lookup_service_request(route)
        elif host in (answer_request_by_host or {}):
            answer_request_by_host[host](route)
        else:
            route.fulfill(status=200, body="")

    def record_request_that_reached_the_network(request):
        if urllib.parse.urlparse(request.url).scheme in ("http", "https") \
                and get_host(request.url) not in HOSTS_ALLOWED_TO_REACH_THE_NETWORK \
                and request.url not in requests["answered"]:
            requests["escaped"].append(request.url)

    context = browser.new_context(**new_context_options)
    context.route("**/*", answer_request)
    context.on("requestfinished", record_request_that_reached_the_network)
    context.on("requestfailed", record_request_that_reached_the_network)
    return context, requests
