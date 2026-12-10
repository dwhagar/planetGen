**Headline:** The citation rewriter no longer takes the address inside a JavaScript string for a comment.

### Fixed
- OPS.397: `scripts/rewrite_citations.py` found JavaScript comments with `JS_COMMENT = //[^\n]*|/\*.*?\*/`, which does not skip strings, so a `//` inside one (`"https://doi.org/..."`) began a "comment" that ran to the end of the line and handed code and string text to the rewriter. `JS_TOKEN` matches the strings (`'...'`, `"..."`, template literals) first and only a `//` or `/* */` outside them counts as a comment. A regular expression literal is not told from a division (documented on the pattern).
- Tests: `test_rewrite_citations_js.py` (strings with `//`, a comment after a string, block comments, an apostrophe inside a comment); it fails on the old pattern.

generation-affects: none
generation-output: unchanged
