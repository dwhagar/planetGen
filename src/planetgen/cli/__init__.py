# planetgen/cli/__init__.py

"""
The command-line tools.

`generate.py` is the `planetgen` command (the entry point `planetgen.cli.generate:main`): the parser of every subcommand, the checks of their options, the run history and `main`. Its docstring lists
the subcommands. The work of most of them is in `planetgen.generation.run_<command>`; these modules hold the rest: `benchmark.py` and `benchmark_suite.py` (`planetgen benchmark`), `checkdb.py`
(`check-db`), `queue.py` (`queue`), `version_history.py` (`versions`), and `warm.py` with `warm_log.py` and `warm_progress.py` (`warm`).

The other tools run on their own, as `python3 -m planetgen.cli.<name>`:

- the database: `migrate` (the schema), `reset` (wipes the galaxy), `query` (lists what is stored), `orbits` (the orbital update a timer runs), `backup` and `species_check`;
- the site and its update: `maintenance`, `update_guard`, `clear_caches`, `warm_shape`, `tiles` (the whole Galaxy Map's node cache), `datasets` (the downloaded data) and `config` (the settings);
- the work queue: `supervisor`, `reset_jobs`, `pressure` and `smoke` (the nightly New galaxy run);
- the accounts: `accounts`, `lockouts`, `lift_lockout`, `forget_devices` and `reset_two_factor` (the last two share `admin_account_command.py`).

`benchmark`, `queue` and `version_history` run both ways. `stage_progress.py` is the progress bar of the maintenance commands. `docs/reference/cli.md` is the reference for all of them.
"""
