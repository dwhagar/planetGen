**Headline:** The CI runner puts Inter first for `system-ui`, and the map fixture's class O world is now class M.

### Fixed
- **Installing `fonts-inter` did not change the runner's font**: `system-ui` and `sans-serif` still answered DejaVu Sans (seen in the 12-23 log), so the layout tests still measured a wider font. The `test-env` action now writes a fontconfig file that puts Inter first and prints the answer.
- **`test_galaxy_map_class_markers_are_off_until_chosen...` looked for class O**, which was folded into M (GEN.2084), so its button no longer exists. The fixture system Fixture Eden now holds a class M world in place of the class O one, and the test checks for M.

**Generation affects:**
- nothing (CI workflow and test fixture only).
