"""
TEST.168 (UX.115): every kind of control on every page works against the sphere galaxy with its 96-bit object IDs.

`test_web_browser_controls.py` presses every plain button. This file drives the rest of the controls of every GET page of the
`web` blueprint (the pages and fixtures of `test_web_a11y.py`, whose galaxy is the spherical one with printed 96-bit IDs), in headless
Chromium, and fails on an uncaught exception, a console error or an answer of 500 and up from the server:

- every select is set to each of its options (up to a dozen);
- every text or search box is given values a visitor may type: a printed 96-bit object ID of the sample system, its sector's
  designation, a name, a bare number, a 96-bit number past the largest whole number a script holds exactly, symbols that a
  query string reserves, and a very long text;
- every checkbox and radio is switched and switched back;
- every link to the site's own pages is fetched and answers below 500 (a 401 or 403 where the page is the admin's and the visitor
  is not, a 404 where it names an object the sample galaxy lacks, and 429 are the answers a page may give).

Skipped without Playwright, Chromium or the MySQL test server, like `test_web_browser_controls.py`.
"""

import re

import pytest

pytest.importorskip("playwright.sync_api")

from tests.test_web_a11y import (  # noqa: E402,F401 -- fixtures
    PAGE_ENDPOINTS,
    admin_token,
    base_url,
    browser,
    page_targets,
    sample_job,
    sample_ledger_job,
    sample_params,
    sample_run,
    site_app,
    site_db,
)
from tests.test_web_browser_controls import _context, _settle  # noqa: E402

SELECT_OPTION_CAP = 12
LINK_CAP = 60
PER_SHAPE = 2
"""int: How many links of one shape (the address with its runs of digits and hex letters taken out: a belt page lists hundreds of `/belt-members/<rank>` pages) the sweep fetches."""
BEYOND_53_BITS = "79228162514264337593543950335"     # 2**96 - 1 in decimal: a script holding it as a number reads 7.922816251426434e+28
LONG_TEXT = "Ab1 " * 300
RESERVED = "a&b=c?d#e/f%20g<h>\"'`"

TEXT_BOXES = ("input:not([type]):not([disabled]):not([readonly]), input[type=text]:not([disabled]):not([readonly]), "
              "input[type=search]:not([disabled]):not([readonly]), input[type=number]:not([disabled]):not([readonly]), "
              "textarea:not([disabled]):not([readonly]), sl-input:not([disabled]):not([readonly])")
SELECTS = "select:not([disabled])"
SWITCHES = "input[type=checkbox]:not([disabled]), input[type=radio]:not([disabled])"
OWN_LINKS = "a[href]"
LEAVES_THE_SITE = ("/logout", "/admin/logout", "mailto:", "tel:", "javascript:")
"""tuple: Links the sweep does not fetch: signing out would end the admin's cookie for the pages after it."""
FINE_ANSWERS = (401, 403, 404, 429)


def _watch(page, problems):
    page.on("console", lambda msg: msg.type == "error" and problems.append(f"console error: {msg.text}"))
    page.on("pageerror", lambda exc: problems.append(f"uncaught exception: {exc}"))
    page.on("response", lambda resp: resp.status >= 500 and problems.append(f"HTTP {resp.status}: {resp.url}"))


def _typed_values(sample):
    """The texts a visitor may type into a box: the sample system's printed ID and its sector, a name, numbers and reserved symbols."""
    values = [str(sample.get("system_id") or ""), str(sample.get("sector_id") or ""), "Alpha", "1", "0", "-1",
              BEYOND_53_BITS, RESERVED, LONG_TEXT]
    return [value for value in values if value]


@pytest.mark.parametrize("endpoint", PAGE_ENDPOINTS)
def test_every_select_box_and_switch_works(browser, base_url, page_targets, admin_token, endpoint):
    path, needs_admin = page_targets[endpoint]
    if path is None:
        pytest.skip(needs_admin)
    context = _context(browser, base_url, admin_token, needs_admin, 1280)
    page = context.new_page()
    problems = []
    _watch(page, problems)
    try:
        page.goto(base_url + path, wait_until="load")
        _settle(page)
        page.wait_for_timeout(300)
        for index in range(page.locator(SELECTS).count()):
            box = page.locator(SELECTS).nth(index)
            if not box.is_visible():
                continue
            values = box.evaluate("(s) => [...s.options].filter((o) => !o.disabled).map((o) => o.value)")
            for value in values[:SELECT_OPTION_CAP]:
                box.select_option(value)
                page.wait_for_timeout(50)
                page.wait_for_load_state("load")
                if page.locator(SELECTS).count() <= index:
                    break
                box = page.locator(SELECTS).nth(index)
        for index in range(page.locator(SWITCHES).count()):
            box = page.locator(SWITCHES).nth(index)
            if not box.is_visible() or not box.is_enabled():
                continue
            for _ in range(2):
                box.evaluate("(e) => e.click()")
                page.wait_for_timeout(30)
    finally:
        context.close()
    assert not problems, f"{path}: {sorted(set(problems))}"


@pytest.mark.parametrize("endpoint", PAGE_ENDPOINTS)
def test_every_text_box_takes_what_a_visitor_types(browser, base_url, page_targets, admin_token, sample_params, endpoint):
    path, needs_admin = page_targets[endpoint]
    if path is None:
        pytest.skip(needs_admin)
    context = _context(browser, base_url, admin_token, needs_admin, 1280)
    page = context.new_page()
    problems = []
    _watch(page, problems)
    try:
        page.goto(base_url + path, wait_until="load")
        _settle(page)
        page.wait_for_timeout(300)
        for index in range(page.locator(TEXT_BOXES).count()):
            box = page.locator(TEXT_BOXES).nth(index)
            if not box.is_visible() or not box.is_enabled():
                continue
            kind = box.evaluate("(e) => e.getAttribute('type') || e.tagName.toLowerCase()")
            for value in _typed_values(sample_params):
                if kind == "number" and not value.lstrip("-").isdigit():
                    continue
                # typed as the box's own events say it was (an input event, then a change), not submitted: a form's POST is not under test here
                box.evaluate("""(e, text) => { e.value = text; e.dispatchEvent(new Event("input", {bubbles: true}));
                                               e.dispatchEvent(new Event("change", {bubbles: true})); }""", value)
                page.wait_for_timeout(60)
    finally:
        context.close()
    assert not problems, f"{path}: {sorted(set(problems))}"


@pytest.mark.parametrize("endpoint", PAGE_ENDPOINTS)
def test_every_link_to_the_site_answers(browser, base_url, page_targets, admin_token, endpoint):
    path, needs_admin = page_targets[endpoint]
    if path is None:
        pytest.skip(needs_admin)
    context = _context(browser, base_url, admin_token, needs_admin, 1280)
    page = context.new_page()
    broken = []
    try:
        page.goto(base_url + path, wait_until="load")
        _settle(page)
        page.wait_for_timeout(300)
        hrefs = page.evaluate("""() => [...new Set([...document.querySelectorAll("a[href]")]
                                    .map((a) => a.href).filter((h) => h.startsWith(location.origin)).map((h) => h.split("#")[0]))]""")
        hrefs = [h for h in hrefs if not any(skip in h for skip in LEAVES_THE_SITE)]
        seen, chosen = {}, []
        for href in hrefs:
            shape = re.sub(r"(?=[0-9A-Fa-f]*\d)[0-9A-Fa-f]{2,}|\d+", "#", href)
            if seen.get(shape, 0) < PER_SHAPE:
                seen[shape] = seen.get(shape, 0) + 1
                chosen.append(href)
        hrefs = chosen[:LINK_CAP]
        for href in hrefs:
            answer = context.request.get(href, max_redirects=5)
            if answer.status >= 500 or (answer.status >= 400 and answer.status not in FINE_ANSWERS):
                broken.append(f"{answer.status} {href}")
    finally:
        context.close()
    assert not broken, f"{path}: links that fail: {broken}"
