#!/usr/bin/env python3
"""
Moves every citation out of the repository's text into the central registry (DOC.98): an author-year mention, a DOI and an arXiv number
become the source's citation ID in square brackets, `[R0123]` (the numbered style of NASA documents; the ID is the number).

    python scripts/rewrite_citations.py report [--scope SCOPE ...]   # what would change, by folder and kind; writes nothing
    python scripts/rewrite_citations.py apply  [--scope SCOPE ...]   # rewrite the files in place
    python scripts/rewrite_citations.py check  [--scope SCOPE ...]   # exit 1 when a citation is still written out

A scope is a git path prefix (`docs/design`, `src/planetgen/physics`). With no scope the whole repository is read. What is rewritten:

* A text file (`.md`, `.txt`, `.rst`, `.yml`, `.yaml`, `.tsv`, `.toml`): the whole file.
* A Python file: its comments and docstrings, always; its other string literals only with `--strings` (a string can reach a page or a
  stored record, so the output is checked first). Without `--strings`, the syntax tree of the rewritten file, docstrings left out, must
  equal the one before, or the file is not written; either way the rewritten file must still parse.
* A JavaScript file: its `//` and `/* */` comments, always; strings only with `--strings`.
* A data or markup file (`.json`, `.csv`, `.html`, `.sh`): only with `--strings`.

A mention is replaced only when the registry ties it to exactly one source: the last settle step (`scripts/settle_references.py`) recorded the
paper, or the volume and page, the identifier or the letter beside the mention (`2023a`) pick one of several, or, when none of those
does, more of one candidate's title words than of any other's stand in the text around the mention. A mention the registry calls
"not a paper" (a time stamp, an organization, a standard) or "for review", or does not know, is left alone, and so is one that fits
two sources and nothing beside it chooses: those are counted by `report` as ambiguous and listed with `-v` (with `--all-candidates`
such a mention cites every candidate instead). Nothing is guessed.

The files that must keep names are in `KEEP` (the registry itself and the build tools, the registry's tests, the licenses, the changelog
history, the download catalog, third-party source texts); the generated reports of `NOT_FILES` are not read either. Standard library
only, apart from `build_references`.
"""

import argparse
import ast
import io
import json
import os
import re
import subprocess
import sys
import tokenize
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
"""str: This script's folder, `scripts/`."""

ROOT = os.path.dirname(HERE)
"""str: The repository root: `git ls-files` runs there, and the paths it lists start there."""

# `scripts/` goes first on the import path, so that `build_references` (a script beside this one) imports
sys.path.insert(0, HERE)

import build_references as br  # noqa: E402

TEXT_FILES = (".md", ".txt", ".rst", ".yml", ".yaml", ".tsv", ".toml")
"""tuple: Endings of the text files, which are rewritten whole."""

DATA_FILES = (".json", ".csv", ".html", ".sh")
"""tuple: Endings of the data and markup files, which are rewritten whole, but only with `--strings`."""

PY_FILES = (".py",)
"""tuple: Ending of the Python files: their comments and docstrings are rewritten, and with `--strings` their other strings too."""

JS_FILES = (".js", ".mjs")
"""tuple: Endings of the JavaScript files: their comments are rewritten, and with `--strings` the whole file."""

KEEP = (
    "docs/REFERENCES.", "docs/reference/references-data.json", "docs/references/",
    "scripts/build_references.py", "scripts/settle_references.py", "scripts/references_curated.py", "scripts/rewrite_citations.py", "scripts/rewrite_bibliographies.py", "src/tests/test_rewrite_bibliographies.py",
    "DATA-LICENSE.md", "LICENSE.md", "CHANGELOG.md",
    "src/tests/test_references.py", "src/tests/test_citations_links.py", "src/tests/test_references_crawl.py", "src/tests/test_references_pages.py", "src/tests/test_references_papers.py", "src/tests/test_citations_outside_the_registry.py",
    "src/tests/test_settle_references_hand_ties.py", "src/tests/test_rewrite_citations_js.py",      # OPS.395, OPS.397: sample citations as text under test
    "src/planetgen/datasets/catalogue.py",
    "node_modules/", "vendor/", "three.min", ".min.js", "package-lock",
)
"""tuple: Path fragments of the files that keep author names, DOIs and arXiv numbers (the registry and its builders, the registry's tests, the licenses,
the changelog history, the download catalog that needs its addresses, third-party source texts)."""

NOT_FILES = ("src/.test-reports/",)
"""tuple: Path fragments of generated reports no one edits."""

JOURNALS = ("ApJ", "ApJS", "ApJL", "AJ", "A&A", "A&AS", "MNRAS", "Icarus", "Nature", "Science", "PASP", "ARA&A", "GeCoA", "GCA", "JGR", "GRL", "EPSL", "PSJ", "P&SS",
            "Astrobiology", "Space Sci. Rev.", "SSRv", "Phys. Rev. D", "PhRvD", "PhRvL", "Rev. Mod. Phys.", "RvMP", "A&ARv", "Sol. Phys.", "CeMDA", "NatAs", "NatGe",
            "Natur", "Sci", "Meteoritics", "Meteorit. Planet. Sci.", "MAPS", "JCP", "J. Chem. Phys.", "J. Phys. Chem. Ref. Data", "JPCRD")
"""tuple: Journal abbreviations whose volume and page that follow a replaced citation (`ApJ 758, 29`) are dropped with it."""

NAME = br.NAME
"""str: The pattern of one family name, shared with `build_references` (`br.NAME`)."""

PART = r"(?:(?:Di|De|Del|Della|Van|Von|van|von|de|der|den|du|La|Le|Mac|Mc|St\.|ter|ten|el|al)\s+)"
"""str: A name particle and its space (`Di `, `van `, `de `), which can begin a family name in an author list."""

SEP = r"(?:,\s+and\s+|\s+and\s+|,\s+&\s+|\s+&\s+|,\s+)"
"""str: What stands between two names of an author list: a comma, `and` or `&`, or a comma and either."""

BEFORE = re.compile(r"(?:(?:" + PART + r"?" + NAME + r")" + SEP + r"){1,3}\Z|" + PART + r"\Z|(?:(?:" + PART + r"?" + NAME + r")" + SEP + r"){1,3}" + PART + r"\Z")
"""re.Pattern: The names that come before the author `br.AUTHYEAR` found, which belong to the same author list: `Moe, Kratter` before `and Badenes 2019`
(the harvest reads only the last two names), `Moe and Di` before `Stefano 2017`."""

LETTERS = re.compile(r"(?:\s*[,/&]\s*[a-z]\b)*")
"""re.Pattern: Further year letters after the first (`2019a, b`, `2019a/b`), read as part of the mention."""

JOURNAL = r"(?:" + "|".join(re.escape(j) for j in sorted(JOURNALS, key=len, reverse=True)) + r")"
"""str: The pattern of a journal of `JOURNALS`, the longer names tried first."""

TAIL = re.compile(r"(?P<sep>,?\s+)" + JOURNAL + r"\s+\d{1,4}(?:,\s*[A-Za-z]?\d{1,6})?\b")
"""re.Pattern: A journal, volume and page right after a replaced mention (`, ApJ 758, 29`), dropped with it."""

JOURNAL_PART = re.compile(JOURNAL + r"\s+\d{1,4}(?:,\s*[A-Za-z]?\d{1,6})?\b")
"""re.Pattern: A journal with its volume and page, which `biblio_only` takes out of a parenthesis before it judges the rest."""

PLACE = re.compile(r"(?:Table|Tables|Fig\.|Figs\.|Figure|Section|Sections|Sec\.|Eq\.|Appendix|Annex|p\.|pp\.)\s+[A-Z]?\d+(?:\.\d+)*[a-z]?(?:\s*(?:to|and|-)\s*\d+)?")
"""re.Pattern: A place inside a source (`Table 4`, `Fig. 2`, `Sec. 3.1`, `pp. 10 to 12`); the one place found in a citation's
parenthesis goes into its bracket, `[R0123: Table 4]`."""

DOI_LINK = re.compile(r"\[[^\]\n]*\]\((?:https?://(?:dx\.)?doi\.org/(?P<d>[^)\s]+)|https?://arxiv\.org/(?:abs|pdf)/(?P<x>[^)\s]+?)(?:v\d+)?(?:\.pdf)?)\)", re.I)
"""re.Pattern: A Markdown link to a DOI or an arXiv address, `[text](https://doi.org/...)`, replaced whole, its text too."""

DOI_BARE = re.compile(r"(?:https?://(?:dx\.)?doi\.org/|\bdoi:\s*|\bDOI:?\s+)(?P<d>10\.\d{4,9}/(?:[^\s\"'`<>,;|\\\[\]{}()]|\([^\s()]*\))+)", re.I)
"""re.Pattern: A DOI after a doi.org address, `doi:` or `DOI`; the prefix is replaced too."""

DOI_NAKED = re.compile(r"(?<![\w/.])(?P<d>10\.\d{4,9}/(?:[^\s\"'`<>,;|\\\[\]{}()]|\([^\s()]*\))+)")
"""re.Pattern: A DOI with nothing before it, and not inside a word, a path or an address."""

ARXIV_ID = re.compile(
    r"https?://(?:www\.|export\.|ar5iv\.(?:labs\.)?)?arxiv\.org/(?:abs|pdf|html)/(?P<x>" + br.RE_ARXIV_NEW + "|" + br.RE_ARXIV_OLD + r")(?:v\d+)?(?:\.pdf)?"
    r"|\barXiv[:\s.]*(?:abs/)?(?P<x2>" + br.RE_ARXIV_NEW + "|" + br.RE_ARXIV_OLD + r")(?:v\d+)?", re.I)
"""re.Pattern: An arXiv number in an arxiv.org address (`abs`, `pdf` or `html`) or after `arXiv`, new style (`YYMM.NNNNN`) or old
(`astro-ph/YYMMNNN`), with or without its version."""

ID = r"R\d{4,}"
"""str: The pattern of a source ID: `R` and four or more digits."""

STOP = set("""about their these those which where while there other using their under between through could would should around within without
across study results first second third stars star planet planets using based model models""".split())
"""set: Common words that say nothing about which paper a title names; the title-word step of `Registry.pick` does not count them."""

BRACKET = re.compile(r"\[(" + ID + r")\]")
"""re.Pattern: One bracket of one ID, `[R0123]`. Nothing reads it."""

GROUP = re.compile(r"\[(" + ID + r")\](?:\s*(?:;|,|\band\b|&)\s*\[(" + ID + r")\])+")
"""re.Pattern: Two or more brackets of one ID each, in a row, joined by `;`, `,`, `and` or `&`, which `tidy` merges into one."""


class Registry:
    """The registry as the rewriter needs it: which source an author-year mention names, and the ID of a DOI or an arXiv number."""

    def __init__(self, cache=None, all_candidates=False):
        self.all_candidates = all_candidates
        """bool: Cite every candidate of a mention that fits several sources when nothing beside it chooses (`--all-candidates`)."""
        self.unresolved = []
        """list: `(key, mention)` of each author-year mention the rewrite met that the list has no outcome for (`unknown`, or `for review`), in the order met."""
        self.c = cache or br.load_cache()
        """dict: The registry cache of `build_references`, read from its file unless `cache` is given."""
        # every source gets its ID (in this copy of the cache: nothing here saves it)
        br.assign_ids(self.c)
        self.ids = self.c["ids"]
        """dict: Each name a source has gone by (its key, its DOI, `arxiv:` and its number), in lower case -> its ID."""
        self.status = self.c["authoryear_status"]
        """dict: The settle outcome of each author-year key (`first|second|kind|year`): the sources it `matched`, or its `not_a_paper`
        or `review` mark."""
        self.ents = self.c["entries"]
        """dict: Each source's record, by its key."""
        # the sources with authors or a title, papers and datasets apart, as the reference list letters them
        papers = {k: e for k, e in self.ents.items() if (e.get("authors") or e.get("title")) and e.get("type") != "dataset"}
        datas = {k: e for k, e in self.ents.items() if (e.get("authors") or e.get("title")) and e.get("type") == "dataset"}
        self.suffix = {}
        """dict: The letter after the year (the `a` of `2023a`) of each source that shares its first author, year and number of authors
        with another, as the reference list gives it."""
        self.suffix.update(br.sorted_entries(papers)[1])
        self.suffix.update(br.sorted_entries(datas)[1])

    def id_of(self, key):
        """The ID of the source the registry knows by the name `key` (looked up in lower case)."""
        return self.ids[key.lower()]

    def key_of(self, m):
        """
        The status key of an author-year match `m`: `first|second|kind|year`, kind `pair`, `etal` or `one`. Nothing calls it, and a call
        would fail: it reads the named groups `a`, `b` and `y`, which `br.AUTHYEAR` does not have (`rewrite_text` builds the same key from
        the numbered groups).
        """
        a, b = m.group("a"), m.group("b")
        kind = "pair" if b else ("etal" if "et al" in m.group(0) else "one")
        return "|".join((a, b or "", kind, m.group("y")))

    def pick(self, key, letters, after, before=""):
        """
        `(ID, "")` for the one source the mention of the status key `key` names, or `(None, why)`. A mention names one source when the
        settle step tied it to one; or tied it to several and the year letters `letters`, a DOI or arXiv number or the volume and page in
        the 260 characters `after` it pick one; or, failing those, more of one candidate's title words (five letters or more, not in
        `STOP`) than of any other's stand in the text around it (`before` and `after`). `why` is `not a paper`, `for review`, `unknown`
        or `ambiguous (IDs)`.
        """
        st = self.status.get(key, {})
        # the sources the settle step tied the key to that are still in the list
        matched = [m for m in st.get("matched", []) if m in self.ents]
        if not matched:
            return None, "not a paper" if st.get("not_a_paper") else ("for review" if st.get("review") else "unknown")
        ids = sorted({self.id_of(m) for m in matched})
        if len(ids) == 1:  # one source, even when the settle step recorded it under more than one name
            return ids[0], ""
        if letters:  # the year letters as the reference list gives them
            want = [x.strip() for x in re.split(r"[,/&]", letters) if x.strip()]
            hit = sorted({self.id_of(m) for m in matched if self.suffix.get(m) in want})
            if len(hit) == 1:
                return hit[0], ""
        # a DOI, an arXiv number, or the volume and page of one candidate in the 260 characters after the mention
        head = after[:260]
        found = []
        for m in matched:
            e = self.ents[m]
            vol, page = str(e.get("volume") or ""), str(e.get("page") or "")
            if (e.get("doi") and e["doi"].lower() in head.lower()) or (e.get("arxiv") and e["arxiv"].lower() in head.lower()):
                found.append(m)
            elif vol and page and re.search(r"\b" + re.escape(vol) + r",?\s+" + re.escape(page) + r"\b", head):
                found.append(m)
        hit = sorted({self.id_of(m) for m in found})
        if len(hit) == 1:
            return hit[0], ""
        # title words of one candidate (not of the others) in the sentence around the mention
        window = (before + " " + after[:400]).lower()
        score = {}
        for m in matched:
            words = {w for w in re.findall(r"[a-z]{5,}", (self.ents[m].get("title") or "").lower()) if w not in STOP}
            score[self.id_of(m)] = len({w for w in words if w in window})
        ranked = sorted(score.items(), key=lambda kv: -kv[1])
        if ranked[0][1] >= 1 and ranked[0][1] > ranked[1][1]:
            return ranked[0][0], ""
        return None, "ambiguous (%s)" % ", ".join(ids)


def join_group(ids):
    """One bracket that holds each ID of `ids` once, sorted and separated by commas."""
    return "[" + ", ".join(sorted(set(ids))) + "]"


def tidy(text):
    """
    Merges neighboring brackets, unwraps a parenthesis that holds only a citation, moves a place inside the source into the bracket
    (`[R0123], Table 4` becomes `[R0123: Table 4]`), and keeps one of a bracket written twice in a row.
    """
    # brackets of one ID in a row, joined by `,`, `;`, `and` or `&`, become one bracket
    text = GROUP.sub(lambda m: join_group(re.findall(ID, m.group(0))), text)
    # a parenthesis that holds nothing but one bracket is dropped
    text = re.sub(r"\(\s*(\[" + ID + r"(?:, " + ID + r")*\])\s*\)", r"\1", text)
    # a place in the source after a bracket of one ID moves into it
    text = re.sub(r"\[(" + ID + r")\],?\s+(Table|Tables|Fig\.|Figs\.|Figure|Section|Sec\.|Eq\.|Appendix|Annex|p\.|pp\.)\s+([A-Z]?\d+(?:\.\d+)*[a-z]?(?:\s*(?:to|and|-)\s*\d+)?)(?![\w.]\w)", r"[\1: \2 \3]", text)
    # the same source twice in a row
    text = re.sub(r"\[(" + ID + r")\](\s*[,;]\s*|\s+)\[\1\]", r"[\1]", text)
    return text


def biblio_only(seg):
    """`(ok, extra IDs, place)` for the inside of a parenthesis: ok when it holds nothing but journal, volume, page, a place in the source, other
    citation IDs and words like Letters, so the whole parenthesis goes with the citation it follows."""
    rest = seg
    extra = re.findall(r"\[(" + ID + r")\]", rest)
    rest = re.sub(r"\[" + ID + r"\]", "", rest)
    rest = JOURNAL_PART.sub("", rest)
    rest = re.sub(JOURNAL + r"(?:\s+Letters?)?\b", "", rest)
    places = PLACE.findall(rest)
    rest = PLACE.sub("", rest)
    rest = re.sub(r"\b(?:Letters?|Erratum|in press|submitted|preprint|arXiv|doi|published|accepted)\b", "", rest, flags=re.I)
    return bool(re.fullmatch(r"[\s,;.:]*", rest)), extra, (places[0] if len(places) == 1 else "")


def after_year(text, pos, opened, sid):
    """
    What follows the year of a mention. Returns `(end, place, extra IDs, reopen)`: where the mention ends, a place inside the source (`Table 4`), the other
    IDs named in the same parenthesis, and whether the parenthesis stays open because words follow that are not bibliography ("Name (2019, found that ...)").
    """
    # `Name (YEAR)`: the mention's own parenthesis closes right after the year
    if opened and text[pos:pos + 1] == ")":
        return pos + 1, "", [], False
    start = pos
    # a mention outside a parenthesis: a parenthesis right after the year may hold its bibliography
    if not opened:
        lead = re.match(r"\s*\(", text[pos:])
        if not lead:
            return pos, "", [], False
        start = pos + lead.end()
    # the inside of the parenthesis when it closes within 200 characters, holds no other parenthesis and no paragraph break
    close = text.find(")", start)
    seg = text[start:close] if 0 < close - start <= 200 else None
    if seg is not None and "(" not in seg and "\n\n" not in seg:
        ok, extra, place = biblio_only(seg)
        if ok:
            return close + 1, place, extra, False
    # a parenthesis after the mention that holds more than bibliography is not the mention's
    if not opened:
        return pos, "", [], False
    # words follow the year inside the mention's own parenthesis: it stays open, and a comma or semicolon after the year goes
    skip = re.match(r"[,;]?\s*", text[pos:])
    return pos + (skip.end() if skip else 0), "", [], True


def rewrite_text(text, reg, stats=None, where=""):
    """`text` with each tied citation replaced; `stats` (a Counter) counts the outcomes; `reg` is a `Registry`; `where` is not read."""
    stats = stats if stats is not None else Counter()

    def ref_of(doi=None, arxiv=None):
        """
        The ID of a DOI or an arXiv number, or None when the registry does not hold it. The DOI loses its trailing `.,;:`, and a
        trailing `)` or `]` while it has more `)` than `(`; the arXiv number loses its version. The DOI is looked up first.
        """
        names = []
        if doi:
            d = doi.rstrip(".,;:").lower()
            while d and d[-1] in ")]" and d.count("(") < d.count(")"):
                d = d[:-1]
            names.append(d)
        if arxiv:
            names.append("arxiv:" + re.sub(r"v\d+$", "", arxiv.lower()))
        for n in names:
            if n and n in reg.ids:
                return reg.ids[n]
        return None

    def links(m):
        """A Markdown link to a DOI or an arXiv address -> its bracket; left as it is when the registry does not hold it."""
        sid = ref_of(m.group("d"), m.group("x"))
        if not sid:
            stats["identifier not in the registry"] += 1
            return m.group(0)
        stats["identifier"] += 1
        return "[%s]" % sid

    def bare(m):
        """A DOI, with its prefix when it has one -> its bracket; left as it is when the registry does not hold it."""
        sid = ref_of(doi=m.group("d"))
        if not sid:
            stats["identifier not in the registry"] += 1
            return m.group(0)
        stats["identifier"] += 1
        return "[%s]" % sid

    def arx(m):
        """An arXiv address or number -> its bracket; left as it is when the registry does not hold it."""
        sid = ref_of(arxiv=m.group("x") or m.group("x2"))
        if not sid:
            stats["identifier not in the registry"] += 1
            return m.group(0)
        stats["identifier"] += 1
        return "[%s]" % sid

    # the identifiers first: links, then DOIs after a prefix, DOIs alone, and arXiv numbers
    text = DOI_LINK.sub(links, text)
    text = DOI_BARE.sub(bare, text)
    text = DOI_NAKED.sub(bare, text)
    text = ARXIV_ID.sub(arx, text)

    # then each author-year mention, left to right; `pos` is where the text not yet copied to `out` begins
    out, pos = [], 0
    for m in br.AUTHYEAR.finditer(text):
        a, b, y = m.group(1), m.group(2), m.group(3)
        # skipped: inside text already replaced, a word that is not a name, or a year outside 1900 to 2026
        if m.start() < pos or a in br.NOT_NAMES or (b and b in br.NOT_NAMES) or not (1900 <= int(y) <= 2026):
            continue
        kind = "pair" if b else ("etal" if "et al" in m.group(0) else "one")
        key = "|".join((a, b or "", kind, y))  # the settle step's key: first|second|kind|year
        end = m.end()
        # the year letter, and any more after it (`2019a, b`)
        letters = m.group(4) or ""
        more = LETTERS.match(text, end)
        if more and more.end() > end:
            letters += more.group(0)
            end = more.end()
        # the mention opened a parenthesis before its year: `Name (YEAR`
        opened = "(" in m.group(0)[:m.group(0).rindex(y)]
        # the 300 characters after the mention and the 200 before it choose between candidates
        sid, why = reg.pick(key, letters, text[end:end + 300], text[max(0, m.start() - 200):m.start()])
        group = []
        # --all-candidates: an ambiguous mention cites every candidate
        if not sid and why.startswith("ambiguous") and reg.all_candidates:
            group = re.findall(ID, why)
            sid = group[0]
            stats["cited every candidate (same author and year, nothing beside it chooses)"] += 1
            stats["ambiguous: " + key] += 1
        # left as written: counted by its outcome, and an unknown or for-review key is kept in `reg.unresolved`
        if not sid:
            stats[why.split(" (")[0]] += 1
            if why in ("unknown", "for review"):
                reg.unresolved.append((key, m.group(0)))
            if why.startswith("ambiguous"):
                stats["ambiguous: " + key] += 1
            continue
        # the earlier names of the same author list go with the mention (the harvest reads only the last two)
        start = m.start()
        before = BEFORE.search(text, max(pos, start - 160), start)
        if before and before.start() >= pos:
            start = before.start()
        out.append(text[pos:start])
        # what follows the year: the closing parenthesis, or a parenthesis of bibliography, goes with the mention
        new_end, place, extra, reopen = after_year(text, end, opened, sid)
        # one bracket; the place goes in only when the bracket holds one ID, and a parenthesis that stays open is opened again
        ids = sorted({sid, *extra, *group})
        out.append("[%s%s]" % (", ".join(ids), (": " + place) if place and len(ids) == 1 else "") + (" (" if reopen else ""))
        pos = new_end
        stats["author-year"] += 1
        # a journal, volume and page right after a mention outside a parenthesis go with it
        if not opened:
            tail = TAIL.match(text, pos)
            if tail:
                pos = tail.end()
                stats["journal tail"] += 1
    out.append(text[pos:])  # the text after the last mention
    text = tidy("".join(out))
    # a second pass: unwrapping a parenthesis in the first can leave two brackets joined by `and` (`[A] and ([B])`)
    return tidy(text)


# ---------------------------------------------------------------------------------------------------------- per file kind

def python_spans(text):
    """`[(start, end, kind)]` for each comment ("comment"), docstring ("doc") and other string ("string") of a Python file, by character offset."""
    # the character offset where each line begins (a token gives its line and column)
    lines = text.split("\n")
    offs = [0]
    for ln in lines:
        offs.append(offs[-1] + len(ln) + 1)
    docs = set()  # the (line, column) of each module, class and function docstring
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return None  # the caller leaves a file that does not parse as it is
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                docs.add((first.value.lineno, first.value.col_offset))
    spans = []
    for tk in tokenize.generate_tokens(io.StringIO(text).readline):
        if tk.type == tokenize.COMMENT:
            kind = "comment"
        elif tk.type == tokenize.STRING:
            kind = "doc" if tk.start in docs else "string"
        elif tk.type == getattr(tokenize, "FSTRING_MIDDLE", -1):
            kind = "string"  # the text parts of an f-string (Python 3.12 and later read them as separate tokens)
        else:
            continue
        spans.append((offs[tk.start[0] - 1] + tk.start[1], offs[tk.end[0] - 1] + tk.end[1], kind))
    return spans


def doc_less_dump(text):
    """
    The `ast.dump` of `text` with each module, class and function docstring replaced by `pass`: equal for two texts that differ only
    in their comments and those docstrings.
    """
    tree = ast.parse(text)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                node.body[0] = ast.Pass()
    return ast.dump(tree)


def rewrite_python(text, reg, stats, strings=False):
    """
    `text`, a Python file, with the citations of its comments and docstrings replaced, and with `strings` those of its other strings.
    It comes back unchanged, the reason counted in `stats`, when it does not parse, when the rewrite would change more than its comments
    and docstrings (without `strings`), or when the rewritten text no longer parses.
    """
    spans = python_spans(text)
    if spans is None:
        stats["python that does not parse"] += 1
        return text
    out, pos = [], 0
    for s, e, kind in spans:
        if kind == "string" and not strings:  # other strings only with --strings
            continue
        piece = text[s:e]
        new = rewrite_text(piece, reg, stats) if kind != "string" else rewrite_string_literal(piece, reg, stats)
        if new != piece:
            out.append(text[pos:s])
            out.append(new)
            pos = e
            stats["python " + kind] += 1  # one more comment, docstring or string changed
    out.append(text[pos:])
    new = "".join(out)
    # without --strings only comments and docstrings may change: the code, docstrings left out, must stay the same
    if new != text and not strings and doc_less_dump(new) != doc_less_dump(text):
        stats["python changed in more than its comments and docstrings"] += 1
        return text
    if new != text:
        try:
            ast.parse(new)
        except SyntaxError:
            stats["python that no longer parses"] += 1
            return text
    return new


def rewrite_string_literal(piece, reg, stats):
    """A string of a Python file, its quotes and prefix included, rewritten as text."""
    return rewrite_text(piece, reg, stats)


JS_TOKEN = re.compile(r"""'(?:\\.|[^'\\\n])*'|"(?:\\.|[^"\\\n])*"|`(?:\\.|[^`\\])*`|(?P<comment>//[^\n]*|/\*.*?\*/)""", re.S)
"""re.Pattern: A JavaScript string (`'...'`, `"..."`, or a template literal) or a `//` line comment or `/* */` block comment; the `comment` group is set only for a comment. A string is matched
so that a `//` inside it (an address) does not begin a comment (OPS.397). A regular expression literal is not told from a division, so a quote inside one can pair with a later quote of its line;
the match then covers some code, which is left as it is."""


def rewrite_js(text, reg, stats, strings=False):
    """`text`, a JavaScript file, with the citations of its comments replaced, or with `strings` those of the whole file."""
    if strings:
        return rewrite_text(text, reg, stats)
    return JS_TOKEN.sub(lambda m: rewrite_text(m.group(0), reg, stats) if m.group("comment") else m.group(0), text)


def rewrite_file(path, text, reg, stats, strings=False):
    """
    `text` rewritten by the rule for the kind of file `path` ends in: Python, JavaScript, text, or data (only with `strings`). Any
    other file comes back unchanged.
    """
    if path.endswith(PY_FILES):
        return rewrite_python(text, reg, stats, strings)
    if path.endswith(JS_FILES):
        return rewrite_js(text, reg, stats, strings)
    if path.endswith(TEXT_FILES):
        return rewrite_text(text, reg, stats)
    if path.endswith(DATA_FILES) and strings:
        return rewrite_text(text, reg, stats)
    return text


def tracked(scopes):
    """
    Yields each file git tracks that ends in a kind the rewriter reads, leaving out the files of `KEEP` and `NOT_FILES` and, when
    `scopes` names any path prefixes, every file outside them.
    """
    names = subprocess.check_output(["git", "ls-files"], cwd=ROOT, text=True).split("\n")
    for n in names:
        if not n or not n.endswith(TEXT_FILES + DATA_FILES + PY_FILES + JS_FILES):
            continue
        if any(k in n for k in KEEP + NOT_FILES) or (scopes and not any(n.startswith(s) for s in scopes)):
            continue
        yield n


def cmd(args):
    """
    Runs `report`, `apply` or `check` over the tracked files: prints how many files change and the count of each outcome (and with `-v`
    the counts by folder and the most frequent ambiguous keys). `apply` writes the files; `check` exits 1 when a mention or an
    identifier could still be replaced, or a mention is ambiguous.
    """
    reg = Registry(all_candidates=args.all_candidates)
    total = Counter()  # outcome -> count, over every file
    by_dir = defaultdict(Counter)  # folder (one level deeper under src/planetgen) -> its outcome counts
    ambiguous = Counter()  # status key of an ambiguous mention -> how many places
    changed = 0
    for n in tracked(args.scope):
        path = os.path.join(ROOT, n)
        try:
            with open(path, encoding="utf-8") as fh:
                text = fh.read()
        except (OSError, UnicodeDecodeError):  # a file that cannot be read, or not as UTF-8, is skipped
            continue
        stats = Counter()
        new = rewrite_file(n, text, reg, stats, args.strings)
        # an `ambiguous: KEY` count goes to the ambiguous keys, every other outcome to the totals
        for k, v in stats.items():
            if k.startswith("ambiguous: "):
                ambiguous[k[11:]] += v
            else:
                total[k] += v
                by_dir["/".join(n.split("/")[:3] if n.startswith("src/planetgen") else n.split("/")[:2])][k] += v
        if new != text:
            changed += 1
            if args.cmd == "apply":
                with open(path, "w", encoding="utf-8") as fh:
                    fh.write(new)
    print("files %s: %d" % ("rewritten" if args.cmd == "apply" else "that would change", changed))
    for k, v in sorted(total.items()):
        print("  %-60s %6d" % (k, v))
    if args.verbose:  # -v N: the counts by folder and the N most frequent ambiguous keys (30 with a bare -v)
        for d, c in sorted(by_dir.items()):
            print(d, dict(c))
        print("ambiguous (key: places):")
        for k, v in ambiguous.most_common(args.verbose):
            print("  ", k, v)
    # check fails when anything could still be replaced, or a mention is ambiguous
    if args.cmd == "check" and (total["author-year"] or total["identifier"] or ambiguous):
        sys.exit(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("report", "apply", "check"))
    ap.add_argument("--scope", nargs="*", default=[])  # path prefixes; none reads every tracked file
    ap.add_argument("--all-candidates", action="store_true", help="where nothing chooses between two papers of one author and year, cite both")
    ap.add_argument("--strings", action="store_true", help="also rewrite string literals and data files")
    ap.add_argument("-v", "--verbose", nargs="?", const=30, type=int, default=0)
    cmd(ap.parse_args())
