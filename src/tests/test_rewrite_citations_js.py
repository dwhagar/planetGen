"""
OPS.397: `rewrite_citations.py` reads only the comments of a JavaScript file, and a `//` inside a string is not one.

`JS_COMMENT` matched every `//` to the end of its line, so `const url = "https://doi.org/10.1/x"; // Smith 2001` handed the rest of the string's line, address and all, to the rewriter as if it were a comment.
The stand-in rewriter below upper-cases whatever it is handed, so the text it was handed shows in the result.
"""

import os
import sys

import pytest

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scripts")


@pytest.fixture()
def rewritten(monkeypatch):
    sys.path.insert(0, SCRIPTS)
    try:
        import rewrite_citations as rc
    finally:
        sys.path.remove(SCRIPTS)
    monkeypatch.setattr(rc, "rewrite_text", lambda text, reg, stats: text.upper())
    return lambda text: rc.rewrite_js(text, None, {})


@pytest.mark.parametrize("code", [
    'const url = "https://doi.org/10.1/x";',
    "const url = 'https://doi.org/10.1/x';",
    "const url = `https://doi.org/${id}/x`;",
    r'const url = "a \" // still the string";',
    'fetch("https://a.example/b").then(r => r.json());',
])
def test_a_double_slash_inside_a_string_is_left_alone(rewritten, code):
    assert rewritten(code) == code


def test_a_comment_after_a_string_is_still_read(rewritten):
    assert rewritten('const url = "https://doi.org/10.1/x"; // smith 2001') == 'const url = "https://doi.org/10.1/x"; // SMITH 2001'


def test_line_and_block_comments_are_read_and_the_code_between_them_is_not(rewritten):
    code = "// first note\nlet a = 1; /* second\nnote */ let b = '//kept';\n"
    assert rewritten(code) == "// FIRST NOTE\nlet a = 1; /* SECOND\nNOTE */ let b = '//kept';\n"


def test_an_apostrophe_inside_a_comment_does_not_open_a_string(rewritten):
    assert rewritten("// don't touch\nlet a = 'x'; // it's here\n") == "// DON'T TOUCH\nlet a = 'x'; // IT'S HERE\n"
