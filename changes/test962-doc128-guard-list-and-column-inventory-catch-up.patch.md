**Headline:** The guard list names the old-schema fixture test, and the database column inventory lists Train 74's climate heat flux column, so both checks are green on main again.

### Fixed

- TEST.962: `test_guard_list.py::test_every_test_file_that_walks_the_tree_is_on_the_guard_list` was red on main since PR 7836 (TEST.929), whose new `tests/test_old_schema_fixtures_kept.py` walks the tree but was not on `scripts/data/guard_tests.txt`. It is now listed.
- DOC.128: `docs/generated/database-columns.md` lacked `climate_heat_flux_w_m2` (migration 0289, Train 74), so `build_reference_inventory.py --check` and `test_docs_site.py::test_the_code_inventories_are_up_to_date` (with `PLANETGEN_GLOBAL_DOCS=1`) were red on main. The inventory and its site page are rebuilt from the scripts.

generation-affects: none
generation-output: unchanged
