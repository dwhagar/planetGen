**Headline:** A train can no longer drop an old-schema fixture a test still loads.

### Fixed
- TEST.929: Train 73 dropped `schema_v283.sql.gz` while `test_migration_nebula_radius_indexes.py` still loaded it, and the test was red on main until Train 74 restored it. `test_old_schema_fixtures_kept.py` reads every test module for `load_old_schema` and `downgrade_to` calls (a number, a module constant, `alembic_runner.BASELINE_VERSION`, `migration_number("name")` with a `- k`, or the numbers of a `parametrize("version", [...])` list of a module that passes a variable) and requires the fixture file and its `- v<N>:` line in the folder's README (the baseline excepted); its own tests read the forms and name a version with no file. The check found two loaded fixtures with no README line (v238, v239): the lines are added. The draft of the guard is Lane 14's.

generation-affects: none
generation-output: unchanged
