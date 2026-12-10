**Headline:** Emptying a sector no longer leaves a damaged neighbor behind for the repair to undo, and an orbit update that moves a system into another sector keeps the galaxy's counts right.

### Fixed
- DB.142: emptying or deleting a sector deletes what was born in it wherever it is filed now, but only the rogue planets' sectors were told. A sector that held a system born elsewhere and drifted in kept its `modified_at`, got no checksum mark, no parity before-image and no figure refresh, so with parity on the storage check called it damaged and `repair-db` put the deleted system and its star back. Every other sector that held something born in the emptied sector now takes the same steps a single system delete takes (`parity_before` before, `touch_sector` and `refresh_edited_sectors` after).
- DB.143: the orbit update moved a system from one sector's rows to another's and left both sectors' stored figures (`sector_stats`, `sector_facets`) as they were, so the next edit in the receiving sector counted the system twice ("The galaxy holds 3 systems but the stored counts say 4") and one in the losing sector dropped it. The update now states the figures of every sector something moved in or out of again (new step under stage 3, "Sector figures: sectors", with its count), and the galaxy's running totals move by the right difference.

generation-affects: none
