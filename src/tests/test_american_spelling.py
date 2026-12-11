"""
DOC.102: the whole site is in American spelling (Boss, 10:33 AM EDT 2026-10-31). `util/plainwords.british_spellings` reads the words the
program shows: every string of the program's code that is a sentence or a piece of one (a docstring, a comment and a one-word name,
key, or stored value are not shown to a visitor), the text of every template, and the scripts and styles of the pages.
"""

import ast
import os
import re

from planetgen.util import plainwords

PACKAGE = os.path.dirname(os.path.dirname(os.path.abspath(plainwords.__file__)))

SKIPPED_FILES = ("util/plainwords.py", "db/models.py", "db/migrations/")
"""tuple: The files not read: the checker's own word list, the table definitions (their CHECK lists hold stored values) and the migrations."""

JINJA = re.compile(r"\{#.*?#\}|\{%.*?%\}|\{\{.*?\}\}", re.DOTALL)
"""re.Pattern: A Jinja comment, tag or expression: code, not the text a template shows."""


MARKUP_NAME = re.compile(r"data-[a-z-]+|[\w./-]*\.md")
"""re.Pattern: A data attribute name or a file name, which is code: it keeps the spelling the other code reads it by."""


def _skipped(path):
    relative = os.path.relpath(path, PACKAGE).replace(os.sep, "/")
    return any(relative.startswith(skipped) or relative == skipped for skipped in SKIPPED_FILES)


def _files(extensions):
    for folder, _dirs, names in os.walk(PACKAGE):
        if "__pycache__" in folder:
            continue
        for name in sorted(names):
            path = os.path.join(folder, name)
            if name.endswith(extensions) and not _skipped(path):
                yield path


def _shown_strings(path):
    """`[(line, string)]` of the strings of a Python file that read as text: not a docstring, and not a single word outside an f-string."""
    with open(path, encoding="utf-8") as handle:
        tree = ast.parse(handle.read())
    statements, pieces = set(), set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
            statements.add(id(node.value))
        if isinstance(node, ast.JoinedStr):
            pieces.update(id(value) for value in node.values)
    return [(node.lineno, node.value) for node in ast.walk(tree)
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in statements
            and (" " in node.value.strip() or id(node) in pieces)]


def test_the_strings_of_the_code_are_in_american_spelling():
    found = []
    for path in _files((".py",)):
        for line, text in _shown_strings(path):
            for _rule, detail in plainwords.british_spellings(MARKUP_NAME.sub(" ", text)):
                found.append(f"{os.path.relpath(path, PACKAGE)}:{line}: {detail}")
    assert not found, "British spelling in text the program shows (DOC.102):\n  " + "\n  ".join(sorted(found))


def test_the_templates_and_pages_are_in_american_spelling():
    found = []
    for path in _files((".html", ".js", ".css", ".txt", ".md")):
        with open(path, encoding="utf-8", errors="ignore") as handle:
            text = JINJA.sub(lambda match: re.sub(r"[^\n]", " ", match.group(0)), handle.read())    # the lines stay where they were
        for number, line in enumerate(text.split("\n"), 1):
            for _rule, detail in plainwords.british_spellings(line):
                found.append(f"{os.path.relpath(path, PACKAGE)}:{number}: {detail}")
    assert not found, "British spelling in a template or page (DOC.102):\n  " + "\n  ".join(sorted(found))


SCRIPTS = os.path.join(os.path.dirname(PACKAGE), "..", "scripts")

REFERENCE_DATA_SCRIPTS = ("references_curated.py",)
"""tuple: The scripts that hold reference data (the names an organization or a source gives itself, a paper's title), which the sweep leaves
alone for the same reason."""

BUILDER_NAMES = ("Centre de ", "VizieR catalogue access tool", "the page is filed as sulphur", "ammonium sulphate", "ammonium hydrosulphide",
                 "sulphuric acid", "catalogue.py", "organisation, standard, web page", "colour matching functions", "Hubble Space Telescope programme",
                 "a catalogue or web page")
"""tuple: What a page builder writes in a source's own spelling: a French institute's name, the title of a tool, the name a source files a
page under, the British synonyms a material is searched by, and the name of a module."""


def _builder_files():
    for name in sorted(os.listdir(SCRIPTS)):
        if name.endswith(".py") and name not in REFERENCE_DATA_SCRIPTS:
            yield os.path.join(SCRIPTS, name)
    templates = os.path.join(SCRIPTS, "todo_docs")
    for name in sorted(os.listdir(templates)):
        if name.endswith((".html", ".js", ".css")):
            yield os.path.join(templates, name)


def test_what_the_scripts_and_page_builders_write_is_in_american_spelling():
    """DOC.126: a script writes words of its own (a title, a header, a count line, a line it prints) that no scan of the package reads; a page
    that came out of one said "Colour" for a week. Read every sentence the scripts and the templates of the TODO pages hold."""
    found = []
    for path in _builder_files():
        if path.endswith(".py"):
            pieces = _shown_strings(path)
        else:
            with open(path, encoding="utf-8", errors="ignore") as handle:
                pieces = list(enumerate(handle.read().split("\n"), 1))
        for line, text in pieces:
            for name in BUILDER_NAMES:
                text = text.replace(name, " ")
            for _rule, detail in plainwords.british_spellings(MARKUP_NAME.sub(" ", text)):
                found.append(f"{os.path.basename(path)}:{line}: {detail}")
    assert not found, "British spelling in what a script or a page builder writes (DOC.126):\n  " + "\n  ".join(sorted(found))


def test_the_word_list_knows_the_spellings_the_sweep_found():
    for british in ("the cancelled run", "a disc of gas", "the catalogue", "moves towards", "a modelled value", "a labelling pass"):
        assert plainwords.british_spellings(british), british
    assert not plainwords.british_spellings("a canceled run in a disk of gas")


def test_the_forms_of_the_sweep_are_in_the_word_list():
    for british in ("the centre of it", "a vapour", "a flavour", "ionising light", "an oxidised crust", "cancelling a run", "nuclear disc"):
        assert plainwords.british_spellings(british), british


def test_no_british_word_is_left_in_the_tree():
    """DOC.103: the sweep script reads the whole tree (code, names, comments, tests, documents); a branch adds a word, `apply` fixes it."""
    import importlib.util
    root = os.path.dirname(os.path.dirname(PACKAGE))
    spec = importlib.util.spec_from_file_location("american_spelling_sweep", os.path.join(root, "scripts", "american_spelling_sweep.py"))
    sweep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sweep)
    found = sweep.left()
    assert not found, "British spelling left (run `python scripts/american_spelling_sweep.py apply`):\n  " + "\n  ".join(found[:40])
