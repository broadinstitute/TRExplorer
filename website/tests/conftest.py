"""Shared fixtures for Playwright integration tests."""

import http.server
import os
import subprocess
import sys
import threading
import urllib.parse

import pytest


# Directory containing the generated HTML files (index.html, locus.html, etc.)
WEBSITE_DIR = os.path.join(os.path.dirname(__file__), "..", "..")

# Directory containing the Jinja2 templates and generate_website.py
TEMPLATE_DIR = os.path.join(os.path.dirname(__file__), "..")

# The hosts of the site's Google Analytics and Microsoft Clarity scripts (see header_template.html), and of the
# requests those scripts send
ANALYTICS_HOSTS = ("googletagmanager.com", "google-analytics.com", "clarity.ms")


def check_if_url_is_an_analytics_request(url):
    """Returns whether a URL's host is one of ANALYTICS_HOSTS or a subdomain of one."""
    host = urllib.parse.urlparse(url).hostname or ""
    return any(host == analytics_host or host.endswith(f".{analytics_host}") for analytics_host in ANALYTICS_HOSTS)


class QuietHTTPHandler(http.server.SimpleHTTPRequestHandler):
    """HTTP handler that suppresses request logging."""

    def log_message(self, format, *args):
        pass


@pytest.fixture(scope="session", autouse=True)
def regenerate_website():
    """Regenerate index.html / locus.html etc. from templates before tests run.

    Tests serve the static HTML at the repo root, but the source of truth is the
    Jinja2 templates in website/. Without this step, template-only changes would
    not be picked up unless the developer manually re-ran generate_website.py.
    """
    subprocess.check_call(
        [sys.executable, "generate_website.py"],
        cwd=TEMPLATE_DIR,
    )


@pytest.fixture(scope="session")
def base_url(regenerate_website):
    """Start a local HTTP server serving the generated website files."""
    handler = lambda *args, **kwargs: QuietHTTPHandler(*args, directory=WEBSITE_DIR, **kwargs)
    server = http.server.HTTPServer(("127.0.0.1", 0), handler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{port}"
    server.shutdown()


@pytest.fixture
def context(context):
    """pytest-playwright's browser context of each test, whose requests to the site's analytics get an empty answer, so
    that test runs aren't counted as visits to the site. The answer is an empty script rather than a blocked request,
    which would show as a console error. (Tests that open their own context with
    browser_context_that_answers_requests_locally.py already answer these requests that way.)"""
    context.route(check_if_url_is_an_analytics_request, lambda route: route.fulfill(status=200, body=""))
    return context


@pytest.fixture
def console_errors(page):
    """Collect JS errors emitted during the test."""
    errors = []
    page.on("console", lambda msg: errors.append(msg.text) if msg.type == "error" else None)
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    return errors


@pytest.fixture
def index_page(page, console_errors, base_url):
    """Navigate to the index page and wait for it to be ready.

    Depends on console_errors so its console/pageerror listeners are attached before this
    navigation happens -- otherwise JS errors thrown during initial page load would be missed
    by tests that assert on console_errors.
    """
    page.goto(f"{base_url}/index.html")
    page.wait_for_load_state("networkidle")
    return page
