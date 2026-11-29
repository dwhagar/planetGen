**Headline:** The docs site and reference pages are rebuilt after Train 65, and the EV6b kill-curve row moves into the air-history stand-in section its code tag names.

### Fixed

- The stand-in row EV6b (the end-Permian point of `air_events.KILL_CURVE`, GEN.1875) sat in the evaporite table of section 6.226, while the tag in `physics/air_events.py` names section 6.313. That made `test_stand_in_tags.py::test_every_tag_of_the_code_names_a_row_of_the_registry` red on main. The row now follows EV6 in section 6.313, and `stand-in-values.md` is regenerated from it. The text of the row is unchanged.

### Changed

- `docs/site/` and `docs/references/` are rebuilt from main after Train 65 (PR 7563).

generation-output: unchanged
