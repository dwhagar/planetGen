# tests/test_stand_in_tests_exist.py

"""
TEST.935: every test a stand-in row of `docs/design/research/stand-in-values.md` names as its check (`test_file::test_name`) exists,
so a row cannot cite a test that was renamed or never written (TQ6 and fifteen more did).
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CITE = re.compile(r"\b(test_[a-z0-9_]+)::(test_[a-z0-9_]+)\b")


def _missing(text, tests_dir):
    """The `file::name` citations of `text` with no such test function in `tests_dir`."""
    missing = []
    for file_stem, name in sorted(set(CITE.findall(text))):
        path = tests_dir / f"{file_stem}.py"
        if not path.exists() or not re.search(rf"^\s*def {name}\(", path.read_text(encoding="utf-8"), re.M):
            missing.append(f"{file_stem}::{name}")
    return missing


def test_every_test_a_stand_in_row_names_exists():
    text = (ROOT / "docs/design/research/stand-in-values.md").read_text(encoding="utf-8")
    assert len(CITE.findall(text)) > 100, "the rows cite their tests as test_file::test_name"
    assert not _missing(text, ROOT / "src/tests")


def test_the_guard_finds_a_name_that_is_not_there(tmp_path):
    (tmp_path / "test_a.py").write_text("def test_here():\n    pass\n", encoding="utf-8")
    assert _missing("test_a::test_here test_a::test_gone test_b::test_here", tmp_path) == ["test_a::test_gone", "test_b::test_here"]
