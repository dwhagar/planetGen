"""
planetgen/web/lib/fmt.py "Nearest:" rendering tests: `nearest_systems_html`
(links built from the stored `nearest_systems` neighbor rows). No database needed.

Run with: pytest src/tests/test_fmt_location.py
"""

from planetgen.web.lib.fmt import nearest_systems_html  # noqa: E402


def _url(system_id):
    return f"/system/{system_id}"


def test_every_stored_neighbor_is_linked_under_its_current_name():
    # A system saved as "Alpha Vesta II" (name uniqueness) is linked under that name.
    neighbors = [
        {"id": 7, "name": "Alpha Vesta II", "distance_ly": 4.21},
        {"id": 9, "name": "Beta", "distance_ly": 5.08},
    ]
    html = nearest_systems_html(neighbors, _url)
    assert "Voranthis" not in html
    assert '<a href="/system/7">Alpha Vesta II</a> (4.2 ly)' in html
    assert '<a href="/system/9">Beta</a> (5.1 ly)' in html
