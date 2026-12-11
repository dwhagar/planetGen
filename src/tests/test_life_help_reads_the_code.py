"""TEST.888: the life help texts and the habitability reference say the score top and the number of life classes the code holds, not a number typed in them."""

import re
from pathlib import Path

from planetgen import tuning
from planetgen.physics import life_classes
from planetgen.web import lib
from planetgen.web.lib import habitability_ref, life_help

LIB = Path(lib.__file__).resolve().parent


def _page_texts(topic):
    page = life_help.page(topic, href=lambda *a, **k: "/x")
    return [page["title"], page["description"], str(page["intro"]), str(page["sections"])]


def test_the_suitability_and_class_pages_say_the_score_top_and_the_class_count_of_the_code(monkeypatch):
    top, count = tuning.LIFE_SCORE_MAX, life_help.class_count()
    assert count == len({row.number for row in life_classes.CLASSES}) > 0
    assert f"0 to {top}" in " ".join(_page_texts("suitability"))
    assert life_help.class_count_word() in _page_texts("classes")[1].lower()
    summaries = {slug: summary for slug, _title, summary in life_help.TOPICS}
    assert summaries["suitability"].endswith(f"from 0 to {top}.")
    assert life_help.class_count_word() in summaries["classes"].lower()


def test_the_pages_follow_a_changed_score_top_and_class_list(monkeypatch):
    monkeypatch.setattr(tuning, "LIFE_SCORE_MAX", 7)
    monkeypatch.setattr(life_classes, "CLASSES", [row for row in life_classes.CLASSES if row.number <= 3])
    assert life_help.class_count() == 3 and life_help.class_count_word() == "three"
    assert "from 0 to 7" in " ".join(_page_texts("suitability"))
    assert "three life classes" in " ".join(_page_texts("classes")).lower()
    assert "nine" not in " ".join(_page_texts("classes")).lower()
    assert "0 to 9" not in " ".join(_page_texts("suitability"))


def test_no_literal_score_top_or_class_count_is_written_in_the_two_modules():
    """A literal "0 to 9" or "nine life classes" in a string of either module would be right only while the code says so."""
    for name in ("life_help.py", "habitability_ref.py"):
        code = [line for line in (LIB / name).read_text(encoding="utf-8").splitlines() if not line.lstrip().startswith("#")]
        text = "\n".join(code)
        assert not re.search(r"\b0 to 9\b|to 9 \(abundant\)|\bnine life classes\b|\(0, 3, 9\)", text), name
