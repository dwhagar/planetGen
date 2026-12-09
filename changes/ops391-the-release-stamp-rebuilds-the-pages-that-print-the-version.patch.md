**Headline:** A release no longer leaves the site and the architecture map out of date on main.

### Fixed
- OPS.391: the release commit changes `README.md`'s version badge and `src/planetgen/_version.py`, and `docs/site/repo/README.html`, `docs/site/nav.json` and `docs/generated/architecture-map.html` print them, so `build_docs_site.py --check`, `test_the_site_is_up_to_date` and the architecture map's own check went red on main after every release, and every PR that rebuilt the pages collided on those three files. `scripts/bump_version.py` now runs the builders of `VERSION_PAGE_BUILDERS` (the architecture map and the site) in the checkout after it writes a release, and the release commit adds their outputs. The stamp workflow installs `markdown-it-py` (the version of `requirements.lock`) for the site builder. A builder that fails stops the stamp and names itself. A trial stamp of a note on the tree moved exactly those three pages and left both checks green.
- Tests: `test_bump_version.py` (a stamp rebuilds the pages, a committed stamp carries them, a failing builder stops it, and every tracked page under `docs/generated`, `docs/site` and `docs/reference` that prints the current version is an output of a listed builder, so a new page that prints it must be listed).

generation-affects: none
generation-output: unchanged
