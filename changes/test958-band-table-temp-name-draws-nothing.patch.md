**Headline:** The band table cache names its temporary file from the process and thread ids, so the generation packages again draw nothing outside the draw module.

### Fixed

- TEST.958: `test_reproducible_draws.py::test_generation_draws_only_through_the_draw_module` was red on main since PR 7810 (SEC.71), because `generation/band_table_cache.py` imported `secrets` to name its temporary file. The name is now `tmp<pid>-<thread id>.tmp`, opened with `O_EXCL | O_NOFOLLOW` at mode 0600 inside the cache folder's descriptor; a stale file of that name left by a dead process is removed and the open is tried once more. SEC.71's protection (no symlink follow, no shared name between writers) is kept. This file is an input of the band tables' own key, so the tables rebuild once after this update.

generation-affects: none
generation-output: unchanged
