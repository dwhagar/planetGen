# tests/test_systems_by_name_deep_pages.py

"""
The Systems table sorted by name (PERF.297): a deep page starts after the nearest of the stored name marks, and a star type on many systems is read by
walking the name index. Both must answer what the plain read answers.
"""

import pytest

from planetgen.db import countcache, query
from tests.test_api import _place_sector
from tests.test_count_cache import _until, counting  # noqa: F401 -- the fixture


def _ids(mysql_config, **kwargs):
    conn = query.open_readonly(mysql_config)
    try:
        return [row["id"] for row in query.list_systems(conn, sort="name", limit=2, **kwargs)]
    finally:
        conn.close()


def _six_systems(mysql_config):
    for number in range(6):
        _place_sector(mysql_config, f"Sector {number}", (5.0 + 40.0 * number, 5.0, 5.0))


def test_a_deep_page_by_name_starts_after_a_mark_and_matches_the_plain_read(counting, mysql_config, monkeypatch):  # noqa: F811
    _six_systems(mysql_config)
    monkeypatch.setattr(query, "NAME_MARK_STEP", 2)
    conn = query.open_readonly(mysql_config)
    try:
        marks = _until(lambda: query.system_name_marks(conn))
    finally:
        conn.close()
    assert len(marks) == 3
    for offset in range(0, 6):
        with_marks = _ids(mysql_config, offset=offset)
        monkeypatch.setattr(query, "NAME_MARK_STEP", 10 ** 9)
        plain = _ids(mysql_config, offset=offset)
        monkeypatch.setattr(query, "NAME_MARK_STEP", 2)
        assert with_marks == plain, offset


def test_the_marks_are_not_used_when_the_galaxy_has_changed_since_they_were_made(counting, mysql_config, monkeypatch):  # noqa: F811
    _six_systems(mysql_config)
    monkeypatch.setattr(query, "NAME_MARK_STEP", 2)
    conn = query.open_readonly(mysql_config)
    try:
        assert _until(lambda: query.system_name_marks(conn))
        monkeypatch.setattr(query, "galaxy_content_stamp", lambda c, state=None: "another")
        assert query.system_name_marks(conn) == []
    finally:
        conn.close()


def test_without_stored_counts_a_deep_page_has_no_marks(mysql_config, monkeypatch):
    monkeypatch.setenv(countcache.ENV_VAR, "off")
    conn = query.open_readonly(mysql_config)
    try:
        assert query.system_name_marks(conn) == []
    finally:
        conn.close()


@pytest.mark.parametrize("prefix", ["G", "O", "G2V", "Z"])
def test_a_star_type_read_by_walking_the_name_index_matches_the_join(mysql_config, monkeypatch, prefix):
    _six_systems(mysql_config)
    results = {}
    for label, matches in (("walk", 0), ("join", 10 ** 9)):
        monkeypatch.setattr(query, "NAME_STAR_WALK_MATCHES", matches)
        results[label] = [_ids(mysql_config, star_type_prefix=prefix, offset=offset) for offset in (0, 2, 4)]
    assert results["walk"] == results["join"]
