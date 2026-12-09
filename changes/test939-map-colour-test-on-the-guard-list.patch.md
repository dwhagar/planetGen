**Headline:** The map colour test is on the guard list, so the guard of guard lists passes again.

### Fixed
- TEST.939 (bug): `tests/test_map_black.py` (MAP.442) reads every script of the static folder (`Path(STATIC_DIR).glob("*.js")`), and a test that reads the tree as text belongs on `scripts/data/guard_tests.txt` (TEST.895), since no list of changed files picks it. It was not added there, so `tests/test_guard_list.py::test_every_test_file_that_walks_the_tree_is_on_the_guard_list` has been red on main since the pages PR merged. It is listed now.

generation-affects: none
generation-output: unchanged
