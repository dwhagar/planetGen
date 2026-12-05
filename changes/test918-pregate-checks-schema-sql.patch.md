**Headline:** The pre-gate now fails a branch whose schema.sql is not what the body-table declaration writes, or whose schema files the store cannot cut into whole statements.

### Fixed
- TEST.918: the pre-gate passed Train 73's first head with a broken `schema.sql` (the body tables were not regenerated after a column was renamed, and a `;` inside a column comment made the store's script splitter cut a statement in two), so every database test failed in setup and every lane lost time. `scripts/pregate.py` now has a `schema.sql` step: `scripts/build_body_tables.py --check` against the branch's own file, then `schema.sql` and `control_schema.sql` cut by the store's own `split_script` (the splitting that `executescript` did inline, now one function the DB.139 fix will change in one place), each statement beginning with a DDL word and closing its parentheses. No database is needed. `tests/test_pregate.py` covers the clean tree, the fragment and the declaration that differs.

generation-affects: none
generation-output: unchanged
