"""
OPS.395: `settle_references.py reset` keeps what a person tied, and `accept` survives a Crossref query that fails.

`reset` untied every key whose evidence began like a reason of `accept` ("the only record ..."), which is also what `accept` writes when a person ties a probable by hand, so a
reset threw away the hand work. And `accept` called Crossref without catching `SearchFailed`, so one query that failed every try stopped the command before the cache was saved
and the ties made so far in the batch were lost.
"""

import importlib.util
import os
import sys

import pytest

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scripts")


@pytest.fixture(scope="module")
def settle():
    sys.path.insert(0, SCRIPTS)
    try:
        spec = importlib.util.spec_from_file_location("settle_references_under_test", os.path.join(SCRIPTS, "settle_references.py"))
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(SCRIPTS)
    return module


def _cache():
    return {
        "entries": {"10.1/searched": {"via": "crossref search on author, year and the citing sentences"},
                    "10.1/hand": {"via": "chosen by hand from the citing sentences; author and year checked against the record"}},
        "authoryear_status": {
            "Smith 2001": {"n": 3, "matched": ["10.1/searched"], "tried": ["crossref"], "evidence": "the only record in the project's journals with this author and year"},
            "Jones 2002": {"n": 2, "matched": ["10.1/hand"], "hand": True, "tried": ["crossref"],
                           "evidence": "the only record in the project's journals with this author and year, and a person read the citing sentence and agreed"},
        },
    }


def test_a_reset_unties_what_the_search_tied_and_keeps_what_a_person_tied(settle):
    c = _cache()
    settle.cmd_reset(c)
    status = c["authoryear_status"]
    assert status["Smith 2001"]["matched"] == [] and "tried" not in status["Smith 2001"] and "evidence" not in status["Smith 2001"]
    assert status["Jones 2002"]["matched"] == ["10.1/hand"] and status["Jones 2002"]["hand"] is True
    assert status["Jones 2002"]["tried"] == ["crossref"] and status["Jones 2002"]["evidence"].startswith("the only record")
    assert "10.1/searched" not in c["entries"] and "10.1/hand" in c["entries"]


def _probables_cache():
    status = {k: {"n": n, "review": {"why": "w", "near": [{"doi": doi}], "probable": doi}} for k, n, doi in (("A 2001", 5, "10.1/a"), ("B 2002", 4, "10.1/b"), ("C 2003", 3, "10.1/c"))}
    return {"entries": {}, "authoryear_status": status, "candidates": {"authoryear": list(status)}}


def test_accept_leaves_a_key_whose_query_fails_on_the_review_list_and_ties_the_others(settle, monkeypatch):
    c = _probables_cache()

    def search(params):
        if params["filter"] == "doi:10.1/b":
            raise settle.SearchFailed("crossref")
        return [{"DOI": params["filter"][4:]}]

    monkeypatch.setattr(settle, "cr_items", search)
    monkeypatch.setattr(settle.br, "crossref_entry", lambda item: {"doi": item["DOI"]})
    settle.cmd_accept(c, "0-2", 1)
    status = c["authoryear_status"]
    assert status["A 2001"]["matched"] == ["10.1/a"] and status["A 2001"]["hand"] is True
    assert status["C 2003"]["matched"] == ["10.1/c"]
    assert not status["B 2002"].get("matched") and status["B 2002"]["review"]["probable"] == "10.1/b"
    assert set(c["entries"]) == {"10.1/a", "10.1/c"}
