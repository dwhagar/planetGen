**Headline:** An admin's Regenerate, change of star or move of an asteroid belt now stores the whole belt and its members, so the stored belt is one belt and its page lists members inside it.

### Fixed
- ADM.158: `db/edits.py _save_belt` updated only eight columns of a belt's row and its composition, so Regenerate on a belt (`admin/edits.py regenerate_belt`) left a row that mixed two belts (the bug hunt's probe: albedo 0.1667 stored against the new belt's 0.1602, density 2199.6 against 2276.6) and the old belt's 300 members. It now writes every column `store.BELT_FIELDS` fills except the owner system and the parent (a trojan region's parent is its giant, which an edit does not know), the same `Field`s the insert reads, as `_update_body` does for a planet, and writes the members again with `store.insert_belt_members`, the loop of `insert_asteroid_belt` made one function both call.
- A belt moved by an edit left its stored members where they were: `change_star` (ADM.7) scaled the belt in `_scale_belt` and the engulfment shift moved it, so the belt page listed members outside the belt. `AsteroidBelt.shift_by` (the spacing push, and now the engulfment shift and an admin plan's Move of a belt) and the new `AsteroidBelt.scale_by` (replacing `_scale_belt`) move the stored members of a belt read back from a store with it.
- Tests in `src/tests/test_admin_edits.py` through a stored star with one belt: Regenerate stores every column of the new belt and its members, an unchanged save leaves the row and members as they were, a moved belt keeps its members between its limits, and a change of star (K2V, M2V) keeps the stored members inside the stored limits.

generation-affects: none
generation-output: unchanged
