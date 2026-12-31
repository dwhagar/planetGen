# Guidance for coding agents

Read this before you build and again before you open a pull request. It lists the defects that came back most often between 2026-09-10 and 2026-12-31 (from the git history and the CI red analysis), one rule each, with the command or file that checks it and one real case. Process rules (trains, gates, who owns TODO.md) stay in [docs/plan/standing-rules.md](docs/plan/standing-rules.md); testing is in [docs/reference/testing.md](docs/reference/testing.md).

## Before you build

1. **Reuse first.** Search for an existing helper before you write one (`grep -rn "def <name>" src`), and name what you reused in the PR. Twin copies drift: `pid_alive` had six copies and two lacked the zombie fix (now `util/process.py`). Format every unit with `planetgen.util.format`, never inline (`tests/test_hand_formatted_units.py`).
2. **Constants live once.** No bare numeric literal in `physics/` or `generation/`: use `physics/constants.py`, `tuning.py`, or a stand-in registered in `docs/design/research/stand-in-values.md` with tier and tweak level. Cases: Jupiter, Sun and Earth masses written once (`tests/test_mass_literals.py`); Roche 2.456 vs 2.44 (GEN.1689); a fixed 220 K standing in for physics (GEN.2029).
3. **A derived value follows its inputs.** If your change moves a body's star age, orbit, air, spin or temperature, everything computed from the old value must be made again after it. Use the shared end-stage helpers, not a new hand-written redo: `planets.end_stages_after_air` and `planets.settle_surroundings` (GEN.1652, `tests/test_finish_chain_helpers.py`). Cases: tides at final age (GEN.985), CO2 sink asked again at the new temperature (GEN.1309). Test it by building a body, moving the input, and comparing with a body built straight at the final value.
4. **Extreme inputs raise, they are never silently clamped.** Check zero, inf, NaN, a black hole or brown dwarf host, a hot giant, metallicity above +0.7 dex. A clamp needs a registered stand-in line. Cases: black hole planets crashed in haze bands (1006bc00b); promote clamped to 0 instead of raising (GEN.1924).
5. **Order must not depend on the hash seed.** Never iterate a `set` or an unsorted dict in code that draws numbers or sums in order; sort or keep given order. Check: run the test under two `PYTHONHASHSEED` values. Case: two gas blends in set order changed a sector (`tests/test_hash_seed_order.py`).
6. **Job engine writes are keyed by unit and safe to repeat.** Go through the one transition table and the ledger in `src/planetgen/queue/`; a repeated piece must be a no-op, a lease names its holder. A new stage ships with a kill test (`tests/engine_kill_*.py`, `tests/test_engine_kill_*.py`). Cases: a rerun piece wrote rows twice (OPS.264); a lease left by a killed process held 1,800 s (OPS.336).
7. **Imports.** Do not break a cycle by importing late inside a function. Import your new module first in a fresh interpreter: `python -c "import planetgen.<module>"`; add it to `tests/test_import_cycles.py` when it sits in a cycle-prone area. Case: the web app stopped after Release 8.0.4973 (ae7c395c8).
8. **Tests do not name seeds or exact numbers.** Search seeds for a system with the property you need (4e1d07349) and use ranges tied to the registry. Case: a count riding on one seed (8d70968f3).

## Before you open a pull request

Run, in this order, and fix every red on your branch:

1. `python scripts/pregate.py` (static guards in seconds; add `--no-tests` for only the static part). It carries the guards that went red on main for days. Add `--train` for a train head.
2. `python scripts/allocate_numbers.py --check` after every merge or rebase onto main; without `--check` it renumbers migrations and epochs. Migration, epoch, citation `[R5xxx]`, stand-in section and TODO numbers collide at merge (migration 0281 to 0283 in one week; section 6.293 to 6.296 in a day). Ask the coordinator before taking a TODO number; never guess one.
3. **Registries are by hand: list what you add.** Each of these failed on main when forgotten:
   - New doc: list it in `docs/design/README.md` (`test_docs_links`, #7869 GEN.2085).
   - New env var: add it to the settings model (`test_architecture_map`, `PLANETGEN_DATASET_BACKUP`).
   - New module nothing reads yet: `python scripts/wiring_guard.py --check` and `docs/design/research/wiring-register.md`.
   - New stand-in or plan row: `docs/design/research/stand-in-values.md` (`test_stand_in_tags`, rows 4771 to 4779).
   - Citations: use the `[R0123]` id, never the author and year of a source (`test_citations_outside_the_registry`).
   - User-visible text: American spelling and the plain-words guide (`test_american_spelling`, `test_plain_words`); no TODO codes shown (`test_no_todo_codes_shown`).
   - A sleeping wait in a command (`test_no_sleep_in_commands`), a new writer of a checksummed table (`test_storage_checksum`), a module that reads star age (`test_star_age_refused`).
   - Generated files: `python scripts/regenerate_generated.py --check`.
4. **Output changes move pins and goldens.** If your change alters what a seed generates, run `python -m tests.golden_update --reason "..." --affects <stages>` and refresh the pins in the same PR: `python -m tests.civilized_pins refresh --hunt 4` (`test_population_streams`, `test_surface_air`, `test_earth_analog` fail otherwise, and ride on main for 10 days).
5. **After keeping main's side of a conflict,** check that every name the dropped side defined has no caller left (`git grep -n <name>`). Case: PR 6454 dropped a helper another file still called; every queued run failed.
6. `python scripts/test.py changed --resume` for your own files; add the test files named in your PR even when the picker misses them (a pin file imports the generator only indirectly).
7. Add `changes/<short-name>.<level>.md` (a `### Changed` style heading; see `changes/README.md`), or label the PR `no-release`.

## When a CI check is red

Check whether the red is yours before you chase it: `python scripts/train_gate.py reds` prints only failures that `scripts/data/known_reds.json` does not list. Hosted-runner timeouts (1,500 s files) and the non-root log-folder check are known noise, not your change.
