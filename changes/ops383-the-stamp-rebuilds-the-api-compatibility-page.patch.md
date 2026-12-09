**Headline:** The release stamp now rebuilds the API compatibility page when it names the release of a new API version, so the page no longer says "next release" after the stamp.

### Fixed
- OPS.383: `scripts/bump_version.py` filled `first_release` in `docs/reference/api-versions.json` at the stamp (8.0.5050 for API 15) but left `docs/reference/api-compatibility.md` as it was, so the page kept saying "next release" until a later PR rebuilt it, and pregate's generated-files check and `test_the_compatibility_page_is_built_from_the_history` stood red on main in between. The stamp now rebuilds the page with `render` of `scripts/build_api_compatibility.py`, the builder that test holds the page to, and the release commit carries the page. New tests in `src/tests/test_bump_version.py` keep the page current after a stamp, leave it alone when no API note is stamped, and check the page is in the release commit.

generation-affects: none
generation-output: unchanged
