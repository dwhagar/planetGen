#!/usr/bin/env python3
# planetgen.cli.orbits

"""
The orbital update: moves every stored object that is due along its orbit, by the real time that has passed since its position was stored.

It is meant to be run now and then (the example timer, `examples/maintenance/planetgen-orbits@.timer`, runs it once a month, half an hour after the
monthly update) rather than on every generation run. It is the one script that touches every table with a position or phase that moves with time: the
planets and moons (their own orbits), the orbits inside a star system's tree (`orbit_nodes`), the comets and the facilities, and the galactic orbits of the
star systems and of everything that stands alone (`TABLE_LABELS` lists what a run counts), so a single run brings the whole database's motion up to date
in one pass.

Each object keeps its own clock (GEN.106, schema v66): `epoch_unix`, when
its stored position holds, and an indexed `next_update_due`, when it will
have moved far enough to be worth storing again -- 0.01 mpc on a galactic
orbit (stars, black holes, neutron stars, every other star-like object
outside a system), 0.01 AU in a system (planets, comets, a pair's mutual
orbit, facilities round a star or in a belt), 100,000 km round a planet
(moons and the facilities orbiting a planet or moon) -- worked out from
its speed (`planetgen.physics.position.update_interval_s`). A run
(`planetgen.db.store.orbit_clock`) moves each object that is due from its
own epoch to now, by the database server's clock, sets its epoch to now
and works out its next due time; an object that isn't due is neither moved
nor counted. Rows without a due time yet (new, or edited since) get one
first, from the last run's time (`orbit_simulation_state.last_updated_at`,
which `finish_orbit_update` sets at the end of a run).

`planetgen.db.store.advance_orbital_phases` moves planets and moons (their
own orbit) and binary pairs' mutual orbits. A planet or moon is its state
vector (GEN.289): `kepler.universal_step` moves `position_x/y/z_km` and
`velocity_x/y/z_kms` from the body's own epoch, with no stored phase.
`orbital_inclination_deg`/`orbital_ascending_node_deg`/`orbital_speed_kms`
(fixed at generation time) and `rotation_period_hours` (a static
descriptive stat -- this generator doesn't track rotational phase) are
untouched; see `planetgen.physics.planets.generate_orbital_motion_properties`.

Every star's `galactic_orbital_phase_deg` (its position around the galactic
center) and a close pair's `star_systems.binary_galactic_orbital_phase_deg`
advance with their system's galactic move (`advance_galactic_positions`,
below), on the system's clock. The orbit of a pair of stars (and of every other node of a system's tree) is a row of `orbit_nodes` with a clock of its
own (its `epoch_unix`, GEN.313), and the pair's mutual position and each star's place about its center of mass are worked out from it when read
(GEN.640 slice a, `orbit_trees.pair_places_km`): the update writes no `star_systems.binary_mutual_*` or `binary_*_position_*` column.

Every standalone exotic phenomenon (`planetgen phenomenon`, `generation/run_phenomenon.py`; schema v16/v17) --
a black hole/neutron star with no owning `StarSystem`, a nebula, a
supernova remnant, a rogue planet, an interstellar comet, or a standalone
asteroid field -- gets its own `galactic_orbital_phase_deg` advanced with its galactic move,
on its own clock, the way a lone star's is: unbound from any specific STAR doesn't
mean unbound from the galaxy itself, so these still orbit the galactic
center on the same timescale. See `schema.sql`'s "v17" header note.

Star-bound comets (schema v18, `planetgen.db.store.advance_comet_orbits`)
are handled by a SEPARATE call, not folded into `advance_orbital_phases`
above: a comet keeps an orbital anomaly, not a state vector like a planet's
or a moon's, and it moves far faster near perihelion (Kepler's second law),
so turning its advanced anomaly into a distance and a position means solving
Kepler's equation (an elliptical comet) or Barker's (a parabolic one), in
`kepler.comet_orbital_state`. See `advance_comet_orbits`'s own
docstring and `docs/design/systems/comet-orbital-realism.md`.

Schema v20 layers a proper two-body (barycentric) "reflex offset"/
"wobble" on top of the above, for every relationship where the orbited
body isn't overwhelmingly more massive than what orbits it: a
planet-hosting star's own small displacement from its planets' combined
pull, a moon-hosting planet's from its moons', and (for a binary pair)
each star's own offset from the pair's shared barycenter rather than one
star sitting fixed while the other orbits it. None of the position
columns above change meaning -- these are new, additive columns
(`reflex_offset_x/y/z_km` on `stars`/`planets`,
`binary_planetary_wobble_*_km` on `star_systems`), recomputed fresh on
every run from whatever the already-advanced children currently look
like, with no due time of their own. See
`schema.sql`'s "v20" header note and
`planetgen.physics.orbits.calculate_reflex_offset`'s docstring for the
formula.

Galactic motion (GEN.6): after the phases above,
`planetgen.db.store.advance_galactic_positions` turns every due star
system, standalone phenomenon and stand-alone facility about the galactic
axis by the angle its galactic phase advances (the galaxy's nucleus,
the quasar, stays put). Sectors are fixed cells, so an object that drifts
into another generated sector is refiled there: `sector_id`, its
sector-relative position and octant. `refresh_after_motion` then
recomputes containment (`refresh_containment`, counting what entered or
left a nebula or supernova remnant, GEN.107), octants and the stored
nearest systems (`refresh_nearest_systems`) for every placed sector, and
rewrites the `location` text of every system whose sector or nearest
systems changed, and states the stored figures of every sector something moved in or out of again (`refresh_edited_sectors`, DB.143). Last, the saved sector paths (GEN.123,
`planetgen.db.sector_paths`) are recomputed for every sector holding a star
system, rogue planet or comet. Orbital facilities advance their orbit phase like moons
(`advance_facility_orbits`). Page text is rendered from these rows
(schema v29), so nothing else names the old sector.

A run's work has a ceiling (PERF.103, `--row-ceiling`, default `tuning.ORBIT_UPDATE_ROW_CEILING`): when more rows are
due than that, the run moves the oldest-due rows of each table up to a share of the ceiling, warns with the backlog and
the tables it sits in, and leaves the rest due, so the next run takes them first. 0 moves everything that is due.

While an update runs (`update.sh`, or a failed one that left the site closed:
`planetgen.admin.updateguard`, OPS.54) it moves nothing: it leaves every epoch
and due time as they were, says why and exits with 75 (`EX_TEMPFAIL`), so the
next timer firing simply tries again. The update lists and cancels a run that
is already under way (OPS.53); the run then finishes the update of the stored
positions it is in, so a cancel never leaves them half moved: each row's
position and its epoch change in one statement, and the containment, nearest
systems and sector paths that follow the move are recomputed before the run
ends (`_Cancel`).

Run it as `python3 -m planetgen.cli.orbits` from anywhere (the editable
install makes `planetgen` importable).

Usage:
    python3 -m planetgen.cli.orbits [--mysql-host HOST] [--mysql-port PORT]
                                [--mysql-user USER] [--mysql-password PASSWORD]
                                [--mysql-database DATABASE] [--row-ceiling N]

    Every flag defaults to the same $PLANETGEN_MYSQL_* environment
    variable every other entry point in this project reads (see
    `planetgen.db.store.MySQLConfig`). Needs a read-write database
    account (like `generation/run_sector.py`/`generation/run_system.py`, not `planetgen.db.query`'s
    read-only one) -- this script mutates rows.
"""

import argparse
import contextlib
import signal
import sys

from planetgen import tuning
from planetgen.admin import updateguard
from planetgen.db import dataversion
from planetgen.cli.stage_progress import StageProgress
from planetgen.util import joblog, log, logpaths, stagemark
from planetgen.db.sector_paths import compute_sector_paths
from planetgen.db import system_tracks
from planetgen.db.store import (
    add_mysql_connection_args,
    advance_comet_orbits,
    advance_facility_orbits,
    advance_galactic_positions,
    advance_orbital_phases,
    finish_orbit_update,
    get_connection,
    get_orbit_update_elapsed_years,
    mysql_config_from_args,
    orbit_clock,
    refresh_after_motion,
    refresh_edited_sectors,
    RowBudget,
)
from planetgen._version import VersionAction, version_banner


TABLE_LABELS = {
    "planets": "planet(s)",
    "moons": "moon(s)",
    "orbit_nodes": "orbit node(s) of a star tree",
    "comets": "star-bound comet(s)",
    "facilities": "orbital facilit(ies)",
    "star_systems": "star system(s) on their galactic orbits",
    "binary_galactic_orbits": "close binary galactic orbit(s)",
    "black_holes": "standalone black hole(s)",
    "neutron_stars": "standalone neutron star(s)",
    "nebulae": "nebula(e)",
    "supernova_remnants": "supernova remnant(s)",
    "rogue_planets": "rogue planet(s)",
    "interstellar_comets": "interstellar comet(s)",
    "asteroid_fields": "asteroid field(s)",
    "retired_asteroid_fields": "asteroid field(s) retired past a light year",
    "space_facilities": "stand-alone facilit(ies)",
    "bright_stars": "unbuilt bright star(s)",
    "phenomenon_scatter": "unbuilt scattered phenomen(a)",
}
"""dict: The count keys of `advance_orbital_phases`, `advance_comet_orbits`,
`advance_facility_orbits` and `advance_galactic_positions` -> the label in
this script's summary line. Each counts only objects that were due (GEN.106);
the derived wobbles, recomputed every run, aren't listed."""


STAGES = (
    "Advancing orbital phases",
    "Advancing comets and facilities",
    "Moving along galactic orbits",
    "Refreshing containment, nearest systems and locations",
    "Recomputing sector paths",
    "Screening systems for crossing orbits",
)
"""tuple: The stages of a run, in order, as the progress bar names them."""


def _stage_label(index):
    """What the bar says for stage `index` of `STAGES`: `Stage 2 of 5: Advancing comets and facilities`."""
    return f"{stagemark.marker(index + 1, len(STAGES))}: {STAGES[index]}"


class _Cancel:
    """
    SIGTERM and SIGINT during a run (the update's cancel, Ctrl+C). Before anything has moved the run stops at once;
    once the first stage has begun it finishes the whole update of the positions (the rows' epochs, the refiling,
    the containment and nearest systems, the sector paths, the clock) and only then exits, so a cancel never
    leaves positions half moved. A second Ctrl+C stops it regardless.
    """

    def __init__(self):
        """`moving` is set by the run when its first stage is about to begin (`_run`), `requested` by a cancel that came after that; `previous` holds the handlers to put back."""
        self.moving = False
        self.requested = False
        self.previous = {}

    def handle(self, signum, frame):
        """The handler of both signals: raises `KeyboardInterrupt` while nothing has moved, and for a Ctrl+C that follows a request; otherwise it notes the request, says so once, and
        lets the run finish."""
        if not self.moving or (self.requested and signum == signal.SIGINT):
            raise KeyboardInterrupt
        if not self.requested:
            log.normal("Cancel requested: finishing this orbital update first so the stored positions stay consistent.")
        self.requested = True

    def __enter__(self):
        """Takes over SIGTERM and SIGINT and keeps the handlers they had; off the main thread, where no handler can be set, it takes over nothing."""
        for signum in (signal.SIGTERM, signal.SIGINT):
            with contextlib.suppress(ValueError):      # not the main thread
                self.previous[signum] = signal.signal(signum, self.handle)
        return self

    def __exit__(self, *exc):
        """Puts back the handlers it replaced."""
        for signum, handler in self.previous.items():
            signal.signal(signum, handler)


def main():
    """
    Parses the command line and runs one orbital update (`_update`) inside its record in `orbits.log`.

    The process ends with status 0 when the update ran, 75 (`updateguard.EX_TEMPFAIL`) when an update of the site was running and nothing moved, 1 when the database could not be opened or the
    run failed, and 130 when it was interrupted: before anything moved, or by a second Ctrl+C.
    """
    parser = argparse.ArgumentParser(
        description="Advance every planet's, moon's, star's, binary system's, and standalone exotic "
                    "phenomenon's orbital position based on real elapsed time.",
    )
    add_mysql_connection_args(parser)
    parser.add_argument('--row-ceiling', type=int, default=tuning.ORBIT_UPDATE_ROW_CEILING, metavar='N',
                        help="The most rows this run moves, counted across every table (default "
                             f"{tuning.ORBIT_UPDATE_ROW_CEILING}); 0 moves everything that is due. When more are due the "
                             "run moves the oldest of each table, warns with the backlog and leaves the rest due "
                             "for the next run.")
    parser.add_argument('--version', action=VersionAction, banner=version_banner('planetgen.cli.orbits'))
    log.add_debug_arguments(parser)
    args = parser.parse_args()
    log.apply_debug_arguments(args, parser, errors_to_stderr=True)
    if args.row_ceiling < 0:
        parser.error("--row-ceiling must be 0 (no ceiling) or more.")

    config = mysql_config_from_args(args)

    # OPS.101: the run is appended to orbits.log in the log folder, whoever started it (the monthly timer or a hand run).
    with joblog.JobLog(logpaths.ORBITS_LOG_NAME, "orbits", "Orbital update", started_by=joblog.started_by_environment()):
        _update(args, config)


def _update(args, config):
    """One orbital update, start to end; it leaves the process with `sys.exit` where it stops."""
    try:
        updateguard.refuse_while_updating("The orbital update")
    except updateguard.UpdateRunning as exc:
        log.error(f"The orbital update did not run and moved nothing: {exc}")
        sys.exit(updateguard.EX_TEMPFAIL)

    try:
        conn = get_connection(config)
    except Exception as exc:
        log.error(f"The database could not be opened ({exc}).")
        sys.exit(1)

    cancel = _Cancel()
    try:
        with updateguard.running("orbits", "Orbital update"), cancel:
            _run(conn, cancel, args.row_ceiling)
        if cancel.requested:
            log.normal("The cancel request came during the run: the update finished first, so nothing is half moved.")
    except KeyboardInterrupt:
        log.error("Stopped part-way by a second interrupt: run the orbital update again to finish it." if cancel.moving
                  else "Canceled before any position moved.")
        sys.exit(130)
    except Exception as exc:
        log.error(str(exc))
        sys.exit(1)
    finally:
        conn.close()
        # The positions (and which sector holds what) changed: the pages read them afresh (PERF.104).
        dataversion.record(config.database, "orbits")


def _screen_systems(conn, bar):
    """
    The crossing screen over every system that holds a planet, read only (no event is written yet): `({'systems', 'pairs', 'systems_with_pairs'}, skipped_rows)`.
    """
    ids = [row["star_system_id"] for row in conn.execute("SELECT DISTINCT star_system_id FROM planets ORDER BY star_system_id").fetchall()]
    found = {"systems": 0, "pairs": 0, "systems_with_pairs": 0}
    skipped = 0
    for done, system_id in enumerate(ids, start=1):
        pairs, left_out = system_tracks.screen_system(conn, system_id)
        found["systems"] += 1
        found["pairs"] += len(pairs)
        found["systems_with_pairs"] += bool(pairs)
        skipped += left_out
        bar.detail("systems screened", done, len(ids))
    return found, skipped


def _run(conn, cancel, row_ceiling):
    """One orbital update on `conn`; from the first stage on it does not stop for a cancel (`_Cancel`)."""
    elapsed_years = get_orbit_update_elapsed_years(conn)
    if elapsed_years is None:
        log.normal("No previous orbit update found for this database -- moving what is due since each "
              "object was made.")
    elif elapsed_years < 0:
        # The server's clock went back since the last run: never move
        # anything backwards; this run restarts the clock from now.
        log.normal(f"The last orbit update is {-elapsed_years:.6f} years in the future (the database server's "
              "clock moved back?) -- moving nothing and restarting the clock from now.")
    else:
        log.normal(f"{elapsed_years:.6f} years elapsed since the last update -- advancing what is due.")
    clock = orbit_clock(conn)
    budget = RowBudget(row_ceiling)
    budget.plan(conn, clock)
    cancel.moving = True

    # A bar over the steps, with the tables (or sectors) of the step
    # under way beneath it; the Generate page's job status draws the
    # same two bars.
    with StageProgress(len(STAGES), kind="orbits") as bar:
        bar.stage(_stage_label(0))
        counts = advance_orbital_phases(conn, clock, on_progress=bar.detail, budget=budget)
        # A comet keeps an anomaly, which Kepler's or Barker's equation turns
        # into a position, so it has a step of its own (advance_comet_orbits).
        bar.stage(_stage_label(1))
        counts["comets"] = advance_comet_orbits(conn, clock, budget=budget)
        counts["facilities"] = advance_facility_orbits(conn, clock, budget=budget)

        # Galactic motion: move what is due along its galactic orbit,
        # refile what drifted into another sector, then recompute what
        # depends on position (containment, octants, nearest systems,
        # location text).
        bar.stage(_stage_label(2))
        motion = advance_galactic_positions(conn, clock, on_progress=bar.detail, budget=budget)
        counts.update(motion["counts"])
        finish_orbit_update(conn, clock)
        bar.stage(_stage_label(3))
        after = refresh_after_motion(conn, motion["sectors"], on_progress=bar.detail)
        # DB.143: a refile moves a system between two sectors' rows, so both sectors' stored figures and the totals above them are stated
        # again from what they hold (the galaxy's running totals move by the difference, DB.121).
        moved_into = sorted(set(motion["sectors"]) - {None})
        for start in range(0, len(moved_into), 100):
            refresh_edited_sectors(conn, moved_into[start:start + 100])
            bar.detail("Sector figures: sectors", min(start + 100, len(moved_into)), len(moved_into))
        conn.commit()
        # Paths of every sector holding a star system, rogue planet or comet (they all begin
        # where their body is now, which just moved), and of the ones that emptied.
        bar.stage(_stage_label(4))
        holding = conn.execute(
            "SELECT sector_id FROM star_systems UNION SELECT sector_id FROM rogue_planets"
            " UNION SELECT sector_id FROM interstellar_comets").fetchall()
        sectors = sorted({row["sector_id"] for row in holding}.union(motion["sectors"]) - {None})
        for done, sector_id in enumerate(sectors, start=1):
            compute_sector_paths(conn, sector_id)
            bar.detail("sector paths", done, len(sectors))
        conn.commit()
        # GEN.2160 first half: the crossing screen (GEN.2135) over every stored system, with the real count of systems and of crossing pairs on the bar.
        bar.stage(_stage_label(5))
        crossing, skipped = _screen_systems(conn, bar)
    summary = ", ".join(f"{counts[table]} {label}" for table, label in TABLE_LABELS.items())
    log.normal(f"Updated: {summary} (only what was due).")
    warning = budget.warning()
    if warning:
        log.warning(warning)
    elif budget.limits:
        log.normal("Everything that was due fit under the row ceiling.")
    log.normal(f"Moved {motion['moved']} object(s) along their galactic orbits; {motion['refiled']} changed "
          f"sector. Refreshed nearest systems and containment; rewrote {after['locations']} location(s).")
    log.normal(f"Screened {crossing['systems']:,} system(s) for crossing orbits: {crossing['pairs']:,} crossing pair(s) in {crossing['systems_with_pairs']:,} system(s)"
               + (f"; {skipped:,} planet row(s) the screen could not read." if skipped else "."))
    log.normal(f"{after['entered_nebula']} object(s) entered a nebula and {after['left_nebula']} left one; "
          f"{after['entered_remnant']} entered a supernova remnant and {after['left_remnant']} left one.")


if __name__ == "__main__":
    main()
