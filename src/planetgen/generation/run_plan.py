# planetgen/generation/run_plan.py

"""
Run Plan
========

The `plan` command: the galaxy's density skeleton (`galaxy_shape`/
`galaxy_shell`, the outline with one row per shell) that
a run consults to decide, cheaply and exactly,
whether an address is worth generating, and the galaxy-wide bright-star
scatter and its per-sector bands.

It also holds the other work on the planned galaxy that is not a sector fill:

- the star scatter's passes and the band down to a lower level (`scatter_bright_stars`, `add_bright_star_band`), and
  the sector-by-sector draws a backfill makes (`_draw_sector_bands`, `_draw_sector_masses`, read by `run_galaxy`);
- the phenomenon scatter with its special phenomena and indexes, and the nebula field (`scatter_phenomena`,
  `redraw_nebula_field`, `clean_nebula_field`);
- the Galaxy Map's block totals (`make_block_lights`, `fill_block_totals`, `fill_nebula_blocks`), the map luminosity
  fill, the habitability re-score and the effect ledger refill;
- the clear of one stored scatter (`clear_scatter`), and the stages a `galaxy` run leaves out because what they would
  make is stored, or what they would clear holds nothing (`stored_scatter_skips`, `empty_clear_skips`).

Most are commands of the queue engine: an `expand_*` function cuts the command's stage into units, the `*_pieces`,
`*_do` and `*_gather` (or `*_result`) functions run a unit in a worker, and a `followed.Follower` follows the units from
the process that started the run.
"""

import collections
import concurrent.futures
import dataclasses
import itertools
import math
import multiprocessing
import os
import threading
import time
import types

import pymysql

from planetgen.queue import commands, progress_rate, splitter, taskprogress, unitbeat, units, wrapper
from planetgen.db import block_lights, cell_gravity, block_stats, galaxy_counts, containers as containersDb, contention, derived_stamp, nebula_blocks, query, sky_tier_ledger as skyTierLedger, statementmark, storage_checksum, store, uncharted_index
from planetgen.generation import bright_stars as brightStars
from planetgen.generation import component_pass as componentPass
from planetgen.generation import generator_battery as generatorBattery
from planetgen.generation import containers as generationContainers
from planetgen.generation import phenomenon_cuts as phenomenonCuts
from planetgen.generation import phenomenon_reach, phenomenon_scatter
from planetgen.generation import scatter_companions as scatterCompanions
from planetgen.generation import ring_remnants as ringRemnants
from planetgen.generation import star_population as starPopulation
from planetgen.generation.star_labels import describe_types, star_label
from planetgen.galaxy import nebula_field as nebulaField, seed as galaxySeed
from planetgen.galaxy import dials
from planetgen.galaxy import shape_draw as shapeDraw
from planetgen.names import naming_key
from planetgen import tuning as program_constants
from planetgen.physics.units import ly_to_pc
from planetgen.util import draw
from planetgen.util import log
from planetgen.util import logrecord
from planetgen.util import step_timer as stepTimer
from planetgen.util import ticker
from planetgen.util.ticker import Pulse, Ticker, stamp
from planetgen.util.settings import get_settings
from planetgen.galaxy.density import relative_density
from planetgen.galaxy import scatter_limits, spherical
from planetgen.galaxy.spherical import sector_position_pc
from planetgen.galaxy.skeleton import (
    DEFAULT_REACH_SHELL, expected_system_count_at_density_1, shell_candidate_sector_count,
)
from planetgen.generation import plan_outline as planOutline
from planetgen.generation import followed, run_common
from planetgen.generation import stages, steps
from planetgen.util.format import format_duration_seconds


BACKFILL_CHUNK_SECTORS = 200
"""int: How many sectors one backfill transaction locks, draws and
records (GEN.44)."""


def _outline(conn):
    """The stored outline as `(shell_index, high_band)` pairs, the core first."""
    return [(shell, high) for shell, high, _cells in store.get_galaxy_shells(conn)]


def _scatter_limits_and_seed(conn, skeleton):
    """The galaxy scatter's limits by place (`store.scatter_limits_of`; none before any scatter) and the seed
    every sector's own draws use: the scatter's, else the galaxy seed's
    (GEN.39), else 0 for a galaxy planned before v51."""
    limits = store.scatter_limits_of(conn, skeleton)
    settings = store.bright_star_scatter_settings(conn)
    if settings is not None:
        return limits, settings[1]
    if skeleton.galaxy_seed is None:
        return limits, 0
    return limits, galaxySeed.short_seed(skeleton.galaxy_seed, "bright-stars", "scatter")


def _limits_text(limits):
    """One line naming the limits by place a scatter runs at (the core, baseline and halo tiers)."""
    parts = []
    for name, found in zip(scatter_limits.TIER_NAMES, limits.tiers):
        mass = "no mass pass" if found.mass_limit_sol is None else f"{found.mass_limit_sol:g} solar masses"
        parts.append(f"{name} {found.min_luminosity_sol:g} L_sun and {mass}")
    return "Scatter limits by place: " + "; ".join(parts) + "."


def _effective_level(level, galaxy_level):
    """A sector's bright-star level (GEN.44): its own when it has one (0
    filled, or a backfill's floor), else the galaxy scatter's (`None`
    when no scatter ran: untouched)."""
    if level is not None and level >= 0:
        return level
    return galaxy_level


def _needs_band(level, galaxy_level, floor):
    """Whether a sector at stored `level` lacks stars down to `floor`."""
    current = _effective_level(level, galaxy_level)
    return current is None or current > floor


def _tick(on_sector, ticked, index):
    """Calls `on_sector` for the sector at `index` of a chunk unless an earlier try of the chunk already did (`ticked[0]` is how many it has ticked)."""
    if index >= ticked[0]:
        ticked[0] = index + 1
        on_sector()


def _draw_sector_bands(conn, skeleton, addresses, floors, limits, seed, ceiling_cap=None, counts=None,
                       on_sector=None, shells=None):
    """
    Draws each of `addresses` down to its floor (`floors`, a dict or one
    number) from the level it holds (else its band's scatter level, `limits`, a
    `galaxy.scatter_limits.ScatterLimits`: GEN.333), `BACKFILL_CHUNK_SECTORS` at a time
    (`_draw_sector_chunks`): locks the chunk's `sector_stats` rows, rechecks each level under the
    lock (another run may have got there first, or filled it), wipes the
    stray stars of a sector with no level at all (a failed run, GEN.44),
    writes the stars and the new levels, and commits. `ceiling_cap` caps
    the ceiling (a band run never draws above the galaxy's old level; a dict gives each address its own).
    `counts`, when given, adds up the stars written per population.
    `on_sector`, when given, is called once per address visited (a
    progress bar's tick, PERF.28). `shells`, when given, adds up the stars
    written per shell and kind: `shells[shell_index]` is a `Counter`
    of `star_label` pairs (GEN.131).

    Returns:
        tuple: `(sectors drawn, stars written)`.
    """
    e_value = skeleton.expected_system_count_at_density_1

    def draw_one(c, address, locked, held_masses, filled, blocks):
        """One sector of the chunk, in its transaction: `None` for a sector filled or already down to its floor, else
        the band's rows from the sector's ceiling down to its floor, and the floor as its new level."""
        floor = floors if isinstance(floors, (int, float)) else floors[address]
        level = locked.get(address)
        galaxy_level = limits.level_at(address[0], address[1])
        if address in filled or not _needs_band(level, galaxy_level, floor):
            return None
        ceiling = _effective_level(level, galaxy_level)
        if ceiling is None:
            # No level here and no finished scatter: any unbuilt star in
            # this cell is left over from a run that failed before it
            # recorded one (TEST.25, GEN.44). This draw has no ceiling,
            # so it is wiped and drawn again whole.
            store.delete_unbuilt_bright_stars(c, address)
        if ceiling_cap is not None:
            cap = ceiling_cap if isinstance(ceiling_cap, (int, float)) else ceiling_cap[address]
            ceiling = cap if ceiling is None else min(ceiling, cap)
        held = held_masses.get(address)
        # GEN.185: a galaxy whose mass pass placed every heavy star draws the lighter ones here
        # (GEN.187: a sector a mass backfill took lower holds every star from its own mass up).
        mass_limit = limits.mass_limit_at(address[0], address[1])
        mass_cap = mass_limit if held is None else held if mass_limit is None else min(held, mass_limit)
        rows = brightStars.backfill_cells(skeleton.shape, [address], skeleton.edge_pc, e_value, floor, ceiling, seed,
                                          mass_range=None if mass_cap is None else (None, mass_cap), memo=blocks)
        return rows, floor

    return _draw_sector_chunks(conn, skeleton, addresses, limits, draw_one, store.set_sector_bright_levels,
                               "Sector band backfill", settled_levels_now=False, counts=counts, on_sector=on_sector,
                               shells=shells)


def _draw_sector_masses(conn, skeleton, targets, limits, seed, on_sector=None, shells=None, blocks=None, sky_ledger=None):
    """
    The mass backfill's draw (GEN.187): takes each sector of `targets` (a
    dict, `(shell, band, wedge)` -> the lightest initial mass to place,
    solar masses) down to its target, `BACKFILL_CHUNK_SECTORS` at a time,
    the way `_draw_sector_bands` does for luminosity (`_draw_sector_chunks`): locks the chunk's
    `sector_stats` rows, rechecks each sector under the lock (another run
    may have got there first, or filled it), writes the stars and the new
    mass (`store.set_sector_bright_masses`; the galaxy scatter's level too,
    so the sector counts as having its own state from then on), and
    commits.

    A sector holds its stars from `held` up: its own backfill's mass, else
    its band's mass limit (`limits`, GEN.333; `None`: none placed by mass). The stars drawn
    are those born in [target, held) that are dimmer than the sector's
    luminosity level (`_effective_level`): the brighter ones were placed
    already. A sector at or below its target, or filled, is skipped.

    `blocks` (the blocks' candidates) and `sky_ledger` are what a draw made of several calls (the engine's pieces of one unit, OPS.202) keeps between them, as `_draw_sector_chunks` keeps them
    through one call.

    Returns:
        tuple: `(sectors drawn, stars written)`.
    """
    e_value = skeleton.expected_system_count_at_density_1
    edges = brightStars.mass_band_edges([found.mass_limit_sol for found in limits.tiers or ()])

    def draw_one(c, address, locked, masses, filled, blocks):
        """One sector of the chunk, in its transaction: `None` for a sector filled (or at level 0, a filled one's mark)
        or already holding its stars down to the target, else the rows born in [target, held) and dimmer than its
        level, and `(target, the galaxy scatter's level when the sector had none of its own)` to record."""
        target = targets[address]
        level = locked.get(address)
        galaxy_level = limits.level_at(address[0], address[1])
        held = masses.get(address, limits.mass_limit_at(address[0], address[1]))
        if address in filled or level == 0 or (held is not None and held <= target):
            return None
        ceiling = _effective_level(level, galaxy_level)
        if ceiling is None and held is None:
            # Nothing was placed here by any pass: an unbuilt star in this
            # cell is left over from a run that failed before it recorded
            # a level (TEST.25, GEN.44), so it is wiped and drawn again.
            store.delete_unbuilt_bright_stars(c, address)
        rows = brightStars.backfill_mass_cells(skeleton.shape, [address], skeleton.edge_pc, e_value, target, held,
                                               ceiling, seed, edges, memo=blocks)
        own = galaxy_level if galaxy_level is not None and (level is None or level < 0) else None
        return rows, (target, own)

    return _draw_sector_chunks(conn, skeleton, sorted(targets), limits, draw_one, store.set_sector_bright_masses,
                               "Sector mass backfill", settled_levels_now=True, on_sector=on_sector, shells=shells, blocks=blocks, sky_ledger=sky_ledger, ring_remnants=True)


def _write_ring_remnants(c, skeleton, limits, addresses):
    """
    The below-cut neutron stars and black holes of `addresses`, sectors a backfill chunk has just taken down (GEN.1682), written into `phenomenon_scatter` with their classes in the chunk's own transaction
    (the caller commits). Nothing is drawn while the galaxy has no recorded phenomenon scatter (a run's backfill: its `write-special-phenomena` unit draws them) or the scatter has no cut.
    """
    settings = store.phenomenon_scatter_settings(c)
    if settings is None or settings[1] is None:
        return
    seed, min_mass = settings
    rows = ringRemnants.rows_for(c, skeleton, limits, seed, phenomenonCuts.Cuts.of(skeleton, min_mass), addresses)
    if rows:
        scatterCompanions.insert_phenomenon_scatter(c, rows, shape=skeleton.shape)
        store.add_phenomenon_scatter_classes(c, _class_counts(rows))


def _class_counts(rows):
    """`{(kind, subtype): count}` of scatter rows, as `store.add_phenomenon_scatter_classes` takes them."""
    counts = collections.Counter(phenomenon_scatter.class_label(row[3], row[4]) for row in rows)
    return {phenomenon_scatter.split_label(label): count for label, count in counts.items()}


def _draw_sector_chunks(conn, skeleton, addresses, limits, draw_one, write_states, label, settled_levels_now,
                        counts=None, on_sector=None, shells=None, blocks=None, sky_ledger=None, ring_remnants=False):
    """
    The one sector backfill loop (GEN.1662), shared by `_draw_sector_bands` and `_draw_sector_masses`: takes
    `addresses` `BACKFILL_CHUNK_SECTORS` at a time, each chunk one transaction (DB.114) run with retries: locks the
    chunk's `sector_stats` rows, reads the masses held and the filled cells, settles what the sky tiers drew there
    (VIEW.25; `settled_levels_now` writes the settled levels at once, as the mass draw does, else they go out with
    the chunk's own states), then calls `draw_one(c, address, locked, masses, filled, blocks)` per address, which
    returns `None` to skip the cell or `(rows, state)`: the rows to insert and the state `write_states(c, {address:
    state})` records for it. `counts`, `on_sector` and `shells` are as in `_draw_sector_bands`. `ring_remnants` (the mass backfill's, GEN.1682) also
    draws, in the same transaction, the below-cut neutron stars and black holes of the sectors the chunk took down, when the galaxy's phenomenon scatter has
    run (`ring_remnants.rows_for`); while a run's scatter is being drawn it has not (the seed is recorded at its end), and the run's `write-special-phenomena` unit draws them.

    Returns:
        tuple: `(sectors drawn, stars written)`.
    """
    sectors = stars = 0
    e_value = skeleton.expected_system_count_at_density_1
    blocks = {} if blocks is None else blocks        # the blocks' candidates, drawn once for the whole draw (GEN.309)
    sky_ledger = skyTierLedger.read(conn) if sky_ledger is None else sky_ledger      # VIEW.25: the spheres the sky tiers drew
    for start in range(0, len(addresses), BACKFILL_CHUNK_SECTORS):
        chunk = addresses[start:start + BACKFILL_CHUNK_SECTORS]
        ticked = [0]      # the progress ticks already given: a retried chunk does not tick its sectors twice

        def attempt(c):
            """The chunk as one transaction (DB.114): locks, rechecks, wipes, writes and commits; it keeps nothing between tries."""
            contention.begin_read_committed(c)
            entries = []
            for address in chunk:
                density = max(relative_density(sector_position_pc(*address, skeleton.edge_pc), skeleton.shape), 0.0)
                entries.append((address, density, density * e_value))
            locked = store.lock_sector_stats(c, entries)
            masses = store.sector_bright_masses(c, chunk, current=True)
            filled = store.get_occupied_addresses(c, {address[0] for address in chunk})
            rows, states = [], {}
            settled = skyTierLedger.settle(sky_ledger, chunk, skeleton.edge_pc, limits, locked, masses)    # VIEW.25: what the sky spheres drew here
            if settled.masses:
                store.set_sector_bright_masses(c, settled.masses)
                masses.update({address: mass for address, (mass, _own) in settled.masses.items()})
                locked.update({address: galaxy for address, (_mass, galaxy) in settled.masses.items() if galaxy is not None and locked.get(address, -1) < 0})
            if settled_levels_now:
                if settled.levels:
                    store.set_sector_bright_levels(c, settled.levels)
            else:
                states.update(settled.levels)
            locked.update(settled.levels)
            took_down = []
            for index, address in enumerate(chunk):
                drawn = draw_one(c, address, locked, masses, filled, blocks)
                if drawn is not None:
                    new_rows, states[address] = drawn
                    rows.extend(new_rows)
                    took_down.append(address)
                if on_sector is not None:
                    _tick(on_sector, ticked, index)
            scatterCompanions.insert_bright_stars(c, rows)
            write_states(c, states)
            if ring_remnants and took_down:
                _write_ring_remnants(c, skeleton, limits, took_down)
            c.commit()
            return rows, states

        rows, states = contention.run_once(conn, attempt)
        if counts is not None:
            for row in rows:
                counts[row[6]] += 1
        if shells is not None:
            for row in rows:
                shells.setdefault(row[0], collections.Counter())[star_label(row[7], row[8])] += 1
        sectors += len(states)
        stars += len(rows)
    return sectors, stars


SKELETON_OPTIONS = ("reach_shells", "cell_star_ceiling", "fill_luminosity_cap", "core_min_luminosity",
                    "core_mass_limit", "halo_min_luminosity", *(row.dest for row in dials.LEVERS))
"""tuple: The options of `planetgen plan` that shape the skeleton, the parameters of the `plan-skeleton` command: the
scan's own and every row of the lever table (`galaxy.dials`)."""


def skeleton_params(args, mysql_config):
    """The parameters of the `plan-skeleton` command for the parsed `args` (plain JSON): the database, the seed the
    user asked for (32 hex digits, or `None`), whether the unit prints its step table (`--timing` or `--debug`, UX.162)
    and each of `SKELETON_OPTIONS` the arguments carry. A `cell_star_ceiling` the arguments leave out is the deployment's `generation.cell_cap`
    (GEN.303), read here, at the start of the run, and stored with the galaxy."""
    seed = getattr(args, "seed", None)
    params = {"database": wrapper.database_args(mysql_config),
              "galaxy_seed": None if seed is None else galaxySeed.format_seed(seed),
              "timing": bool(getattr(args, "timing", False) or getattr(args, "debug", None) is not None),
              **{name: getattr(args, name) for name in SKELETON_OPTIONS if hasattr(args, name)}}
    if params.get("cell_star_ceiling") is None:             # GEN.303: the run starts with the deployment's own cell cap, as config.json has it
        params["cell_star_ceiling"] = float(get_settings().generation.cell_cap)
    return params


class _UnitPhases:
    """
    The phases of a unit that works in a few steps without a count of its own (OPS.170, the standard's rule 6): `next(text)` says the
    phase begins (a log line with the time since the unit began, the unit's phase for the heartbeat, and the unit's `report` moved to the
    steps done) and `finish()` reports the unit whole. `say` also gets the line, for a unit that keeps its lines for the stage's result.

    Args:
        report (callable): The unit's `report(done, estimate)`.
        total (int): How many phases the unit has.
        say (callable, optional): Gets each line too.
        loud (bool): False for one of a stage's many units (a range of ids): its lines are debug records, and the stage's bar and the heartbeat carry the progress.
    """

    def __init__(self, report, total, say=None, loud=True):
        """Starts the unit's clock, with no phase done."""
        self.report, self.total, self.done, self._say, self._loud = report, total, 0, say, loud
        self.began = time.monotonic()

    def next(self, text):
        """Phase `text` begins: its line (stamped with the time since the unit began) is logged, loud or as debug, and
        given to `say`; the unit's phase for the beat is the text (its first 120 characters); and the unit's count moves to
        the phases done before it."""
        line = ticker.stamp(text, self.began)
        (log.normal if self._loud else log.debug)(line)
        unitbeat.phase(text[:120])
        if self._say is not None:
            self._say(line)
        self.report(self.done, self.total)
        self.done += 1

    def within(self, fraction):
        """The phase begun last is `fraction` (0 to under 1) done: the unit's count moves between two phases, for one that is long and counts its own work."""
        self.report(max(self.done - 1, 0) + min(max(fraction, 0.0), 0.999), self.total)

    def sql(self, text):
        """
        `with phases.sql(text): ...` : the statement or statements of the block are the next step (OPS.200: `next(text)`), and while they run the beat names them
        (`db/statementmark.py`), so a clear or a drop that takes minutes shows "in SQL since ...: text" and a bar that counts one step to a statement.
        """
        self.next(text)
        return statementmark.labelled(text)

    def nothing(self, text):
        """A clear that found nothing to clear (OPS.254) says so as its one phase: the line, the unit's phase and the bar's first step, and `finish` fills the bar."""
        self.next(text)

    def finish(self):
        """Reports the unit whole: every phase done."""
        self.report(self.total, self.total)


def _battery_waiter(phases=None):
    """
    `on_progress` for the wait on the generator battery's digest process (OPS.184): the ticker says the cases and the sampling tables built so far (the cold digest of a new code
    key is mostly tables), which is also the unit's second-level count (OPS.192), and the unit's heartbeat is told whenever a table was built, so a process that still works never
    looks quiet and one that does not does. A unit that counts its phases by hand (`_UnitPhases`) passes them and its bar moves a case at a time between two phases; a unit of the
    engine's pieces (OPS.199) passes none.
    """
    pace = Ticker("Generator battery digest, cases", total=len(generatorBattery.CASES))
    seen = []

    def step(cases, total, tables):
        """The digest has run `cases` of `total` cases and built `tables` sampling tables; a report that repeats the last
        changes nothing."""
        if seen and seen[-1] == (cases, tables):
            return
        seen.append((cases, tables))
        del seen[:-1]
        if phases is not None:
            phases.within(cases / total if total else 0.0)
        unitbeat.moving()
        pace.tick(cases, detail=f"{tables:,} sampling tables built")
    return step


def _counting(report, label, total, every=100):
    """
    `step(done)` for a unit that walks `total` things (OPS.170): moves the unit's `report` every `every` of them and, through the ticker (OPS.169), says
    `Label: 4,000 of 200,000 done (2%), ...` every `PROGRESS_LOG_SECONDS`, so a long unit shows a bar and a line instead of only the heartbeat.
    """
    pace = Ticker(label, total=total)

    def step(done):
        """`done` things are walked: the unit's count and the ticker move every `every` of them, and at the last."""
        if done % every == 0 or done == total:
            report(done, max(total, 1))
            pace.tick(done)
    return step


def expand_plan_skeleton(params):
    """The `plan-skeleton` command's stage: one unit, the whole skeleton, given the command's parameters."""
    return commands.Expansion([(params, 1.0)], {})


SKELETON_PIECES = ("clear", "outline", "report", "components", "shells", "battery", "shape", "containers", "naming")
"""tuple: The nine pieces of the `plan-skeleton` unit, in order (OPS.199; the nine phases OPS.170 counted by hand)."""


def skeleton_pieces(params, cursor):
    """
    The pieces of the `plan-skeleton` unit (OPS.199): `SKELETON_PIECES`. They hand each other what they made through `ctx.state["skeleton"]` (they run in one process, in order), so
    a unit starts from its first piece whatever the cursor says: restarting the whole is what the unit did before.
    """
    return list(SKELETON_PIECES)


def plan_skeleton_do(params, piece, ctx):
    """One piece of the `plan-skeleton` unit: `_SKELETON_PIECE_FUNCTIONS[piece]` with the unit's state."""
    state = ctx.state.get("skeleton")
    if state is None:
        state = ctx.state["skeleton"] = types.SimpleNamespace(
            unit_started=time.perf_counter(), lines=[], timer=stepTimer.StepTimer(), edge_pc=run_common._edge_pc(),
            e_value=expected_system_count_at_density_1(program_constants.DEFAULT_SECTOR_EDGE_LY), finish_battery=None)
        state.say = state.lines.append
        state.threshold_rho = 1.0 / state.e_value
    return _SKELETON_PIECE_FUNCTIONS[piece](params, ctx, state)


def _skeleton_clear(params, ctx, st):
    """
    The first piece: the checks of the request, then everything drawn on the old outline is cleared: the bright stars (a new
    outline invalidates every pre-placed one, schema v43), the phenomena, the nebula field, the block light totals, and the
    uncharted rows of the cells those scatters filled (MAP.402).

    Raises:
        ValueError: `reach_shells` is out of range, or a seed other than the stored one is asked for in a galaxy that
            has sectors.
    """
    st.reach_shell_index = params.get("reach_shells", DEFAULT_REACH_SHELL)
    try:
        spherical.check_reach(st.reach_shell_index)
    except ValueError as exc:
        raise ValueError(f"--reach-shells {st.reach_shell_index}: {exc}") from exc
    st.mysql_config = ctx.config
    st.requested_seed = None if params["galaxy_seed"] is None else galaxySeed.parse_seed(params["galaxy_seed"])
    conn = ctx.db
    st.stored_seed = store.get_galaxy_seed(conn)
    if (st.requested_seed is not None and st.stored_seed is not None and st.requested_seed != st.stored_seed
            and store.has_galaxy_sectors(conn)):
        raise ValueError(f"The galaxy already has sectors made from seed {galaxySeed.format_seed(st.stored_seed)}; "
                         f"a different --seed needs a wiped galaxy.")
    # A new outline invalidates every pre-placed bright star (schema v43) and with it the phenomena and the nebula
    # field drawn on the old one: a plan alone leaves them to the scatters, which draw them again (PERF.121).
    ctx.phase("Clearing the scatters the old outline drew")
    with st.timer.step("clearing the scatters the old outline drew"):
        store.clear_bright_stars(conn)
        store.clear_phenomenon_scatter(conn)
        store.clear_nebula_field(conn)
        block_lights.clear(conn)
        ctx.commit()
        uncharted_index.clear_unoccupied(conn, on_phase=log.normal)       # MAP.402: the rows made for the cells those scatters filled


def _skeleton_outline(params, ctx, st):
    """The seed is settled first: the shape (GEN.401), the globular clusters (GEN.159, GEN.160) and the satellites (GEN.237) all come from it, and the components go in the outline's bound."""
    st.galaxy_seed = st.requested_seed or st.stored_seed or galaxySeed.new_seed()
    # A new seed records the generator battery's digest with the galaxy (store.save_galaxy_shape): worked out in a
    # process of its own while the rest of the plan runs, instead of waited for at the end (PERF.176).
    st.finish_battery = generatorBattery.start_running_digest() if st.galaxy_seed != st.stored_seed else None
    st.shape_args = types.SimpleNamespace(**{name: dials.restored(params.get(name)) for name in SKELETON_OPTIONS})
    ctx.phase("Building the galaxy's outline")
    st.built = planOutline.build(st.shape_args, st.galaxy_seed, st.edge_pc, st.reach_shell_index)
    shape, drawn = st.built.shape, st.built.drawn
    st.say(
        f"Building skeleton: edge {st.edge_pc:g} pc, stellar mass {drawn.chain.stellar_mass_solar:.3g} solar masses "
        f"({drawn.stage}-type), disk scale length {shape.disk_scale_length_pc:.0f} pc, "
        f"disk scale height {shape.disk_scale_height_pc:.0f} pc, "
        f"bulge scale radius {shape.bulge_scale_radius_pc:.0f} pc, bulge-to-total mass ratio {drawn.bulge_to_total:.3f}, "
        f"{shape.arm_count} spiral arms, pitch angle {drawn.pitch_angle_deg:.1f} degrees, "
        f"density normalization {shape.k_norm:.4f} (a factor, no unit), "
        f"lowest density kept {st.threshold_rho:.6f} x the local average"
    )
    st.say(f"{dials.describe_pins(shapeDraw.pins_of(st.shape_args, shape.disk_scale_length_pc))}.")


def _skeleton_report(params, ctx, st):
    """
    The third piece: the halo's line, the outline's line and their warnings are said (`plan_outline.report`), and the
    time of each part of the outline's build joins the unit's table.

    Raises:
        ValueError: The outline is empty (`plan_outline.EMPTY_OUTLINE_REASON`).
    """
    ctx.phase("Working out the outline's report")
    with st.timer.step("the report lines (pins, halo, outline)"):
        halo_line, halo_warning = shapeDraw.halo_report(st.built.drawn)
        made = planOutline.report(st.built)
    st.say(f"{halo_line}.")
    if halo_warning:
        st.say(f"WARNING: {halo_warning}")
    st.say(f"{made.line()}.")
    for note in made.warnings:
        st.say(f"WARNING: {note}")
    if made.empty:
        raise ValueError(planOutline.EMPTY_OUTLINE_REASON)
    st.timer.steps.extend(st.built.timer.steps)


def _skeleton_components(params, ctx, st):
    """The fourth piece: the globular clusters, the young open clusters and the satellite galaxies the outline drew
    replace the stored ones, and the line that says how many systems they hold."""
    ctx.phase("Storing the clusters and satellites")
    found, young, dwarfs = st.built.clusters, st.built.young, st.built.satellites
    with st.timer.step("storing the clusters and satellites"):
        store.replace_galaxy_components(ctx.db, found + young, kind="cluster")
        store.replace_galaxy_components(ctx.db, dwarfs, kind="satellite")
        ctx.commit()
    ctx.close_db()
    with st.timer.step("the system counts of the 'Drew' line"):
        st.say(f"Drew {len(found):,} globular clusters holding {sum(c.expected_systems for c in found):,.0f} systems, "
               f"{len(young):,} young open clusters holding {sum(c.expected_systems for c in young):,.0f} systems "
               f"and placed {len(dwarfs):,} satellite galaxies holding {sum(c.expected_systems for c in dwarfs):,.0f} systems.")


def _skeleton_shells(params, ctx, st):
    """The fifth piece: the outline's shells replace the stored ones (`store.replace_galaxy_shells`)."""
    ctx.phase("Storing the shells")
    with st.timer.step("storing the shells"):
        store.replace_galaxy_shells(st.built.extents, config=st.mysql_config)


def _skeleton_battery(params, ctx, st):
    """The wait for the generator battery's digest, which only a new seed has started; a piece that does nothing for a seed the galaxy already had."""
    if st.finish_battery is None:
        return
    ctx.phase("Waiting for the generator battery's digest")
    with st.timer.step("the generator battery's digest, as far as it was waited for"):
        st.finish_battery(_battery_waiter())


def _skeleton_shape(params, ctx, st):
    """The seventh piece: the galaxy's shape row (`store.save_galaxy_shape`) with the edge, the outer and reach shells,
    the seed, the cell cap and the scatter floors the request set, and the pinned levers; the seed it returns is the
    galaxy's from then on."""
    ctx.phase("Storing the galaxy's shape")
    built, shape = st.built, st.built.shape
    with st.timer.step("storing the shape"):
        st.galaxy_seed = store.save_galaxy_shape(
            shape, edge_pc=st.edge_pc, outer_shell_index=built.outer_shell_index,
            expected_system_count_at_density_1=st.e_value, config=st.mysql_config, galaxy_seed=st.galaxy_seed,
            reach_shell_index=st.reach_shell_index, cell_star_ceiling=params.get("cell_star_ceiling"),
            fill_luminosity_cap_sol=params.get("fill_luminosity_cap"),
            core_min_luminosity_sol=params.get("core_min_luminosity"),
            core_mass_limit_sol=params.get("core_mass_limit"),
            halo_min_luminosity_sol=params.get("halo_min_luminosity"),
            pinned_stellar_mass_solar=shapeDraw.pinned_stellar_mass(st.shape_args, built.drawn),
            pins=shapeDraw.pins_of(st.shape_args, shape.disk_scale_length_pc),
        )


def _skeleton_containers(params, ctx, st):
    """The eighth piece: the containers (`_store_containers`), then the line of the scatter limits by place and the line
    that says where the galaxy's seed came from."""
    ctx.phase("Storing the containers")
    with st.timer.step("storing the containers"):
        st.say(_store_containers(st.mysql_config, st.galaxy_seed, st.edge_pc, st.built.outer_shell_index))
    core_floor = params.get("core_min_luminosity")
    core_mass = params.get("core_mass_limit")
    halo_floor = params.get("halo_min_luminosity")
    limits = store.GalaxySkeletonInfo(
        st.built.shape, st.edge_pc, st.built.outer_shell_index, st.e_value, None, core_min_luminosity_sol=core_floor,
        core_mass_limit_sol=core_mass,
        halo_min_luminosity_sol=program_constants.HALO_MIN_LUMINOSITY_SOL if halo_floor is None else halo_floor)
    with st.timer.step("the scatter limits line"):
        st.say(
            f"Scatter limits by place: core luminosity floor {scatter_limits.core_min_luminosity_sol(limits, None):,.0f} "
            f"L_sun{'' if core_floor is not None else ' (the baseline plus a tenth)'}, core mass limit "
            f"{scatter_limits.core_mass_limit_sol(limits, None):g} M_sun{'' if core_mass is not None else ' (the baseline plus a tenth)'}, "
            f"halo luminosity floor {scatter_limits.halo_min_luminosity_sol(limits):,.0f} L_sun.")
    if st.requested_seed is not None:
        source = "from --seed"
    elif st.stored_seed is not None:
        source = "kept from the earlier plan"
    else:
        source = "drawn at random"
    st.say(f"Galaxy seed {galaxySeed.format_seed(st.galaxy_seed)} ({source}).")


def _skeleton_naming(params, ctx, st):
    """The ninth piece: the galaxy's naming key (`_draw_naming_key`), a new one when the seed is new."""
    ctx.phase("Drawing the naming key")
    with st.timer.step("the naming key"):
        st.say(_draw_naming_key(st.mysql_config, st.galaxy_seed, new_seed=st.stored_seed != st.galaxy_seed))


_SKELETON_PIECE_FUNCTIONS = {"clear": _skeleton_clear, "outline": _skeleton_outline, "report": _skeleton_report, "components": _skeleton_components,
                             "shells": _skeleton_shells, "battery": _skeleton_battery, "shape": _skeleton_shape, "containers": _skeleton_containers,
                             "naming": _skeleton_naming}
"""dict: The function of each of `SKELETON_PIECES`, called with the command's params, the unit's context and the state
the pieces share (`plan_skeleton_do`)."""


def plan_skeleton_result(params, results, ctx):
    """
    The `plan-skeleton` command's result (PERF.106), made from what its pieces left: the galaxy's skeleton is built and persisted by them: `galaxy_shape` (the shape
    parameters, calibration constant, edge length and outer shell -- one singleton row) and `galaxy_shell` (the
    galaxy's outline: one row per shell, from the core out, holding the highest band that shell reaches -- see
    `galaxy.skeleton.build_shell_extents`). Together they are the bounds every generation path checks first. The edge
    is always the standard `program_constants.DEFAULT_SECTOR_EDGE_PC`. No sector content or individual addresses are stored -- that stays lazy (a run makes it).
    Re-running replaces the whole skeleton. The summary's `elapsed_s` is the outline's walk alone; the unit's other parts
    (the components, the containers, the generator battery's digest for a new seed) take longer, and `timing` lists them.

    Returns:
        dict: `summary` (`outer_shell_index`, `reach_shell_index`, `shell_count`, `total_candidate_sectors`,
            `elapsed_s` and `edge_confirmed`) and `lines`, what the run says about it, for the process that started the
            run to log (this unit may run in a worker); with `params["timing"]` they end with the table of where the
            unit's time went.

    Raises:
        ValueError: (in the pieces) `reach_shells` is out of range, or a different seed is asked for in a galaxy that has sectors.
    """
    st = ctx.state["skeleton"]
    built = st.built
    st.timer.steps.append(("the rest of the unit (the checks, the report, the limits)",
                           max(0.0, time.perf_counter() - st.unit_started - st.timer.total())))
    if params.get("timing"):
        st.lines.extend(st.timer.lines("Where the plan's time went"))
    return {"summary": {
        "outer_shell_index": built.outer_shell_index,
        "reach_shell_index": st.reach_shell_index,
        "shell_count": len(built.extents),
        "total_candidate_sectors": shell_candidate_sector_count(built.extents),
        "elapsed_s": built.elapsed_s,
        "edge_confirmed": built.edge_confirmed,
    }, "lines": st.lines}


def _store_containers(mysql_config, galaxy_seed, edge_pc, outer_shell_index):
    """
    Writes the galaxy's containers (DB.85): each globular cluster and each superbubble, drawn from the stored shape and
    seed (the shape as the API reads it back, so the stored bubbles are the ones it draws). Returns the line to report.
    """
    conn = store.get_connection(mysql_config)
    try:
        skeleton = store.get_galaxy_shape(conn)
        components = store.get_galaxy_components(conn, kind="cluster", profile=generationContainers.GLOBULAR_PROFILE)
        made = generationContainers.build(galaxy_seed, skeleton.shape, edge_pc, (outer_shell_index + 1) * edge_pc,
                                          components)
        containersDb.replace(conn, made)
        conn.commit()
    finally:
        conn.close()
    clusters = sum(1 for c in made if c.kind == generationContainers.GLOBULAR_CLUSTER)
    return f"Stored {clusters:,} globular clusters and {len(made) - clusters:,} superbubbles as containers."


class UnitBarFollower(followed.Follower):
    """
    A stage of one unit whose own reports (`report(done, estimate)`, OPS.170) move a share-done bar: drawn only if the unit runs past
    `tuning.PROGRESS_BAR_SECONDS` (`steps.Step`, UX.289), full when the unit is back. A subclass names the stage's `key` and `label`.
    """

    bar = None
    """steps.Step: The stage's bar, once the stage is cut."""

    def on_plan(self, plan):
        """The stage is cut: its bar, which draws itself only once the unit has run long."""
        self.bar = self.hold(steps.Step(self.label, None, 1.0, args=self.args, progress=self.progress, percent=True, record=False, predicted=0.0))

    def on_progress(self, unit, done, estimate):
        """The unit's report moves the bar to its share done."""
        if self.bar is not None:
            self.bar.update(completed=min(done / max(estimate, 1e-9), 1.0), total=1.0)

    def on_result(self, unit, result):
        """The unit is back: the bar is full."""
        if self.bar is not None:
            self.bar.update(completed=1.0, total=1.0)


class SkeletonFollower(UnitBarFollower):
    """
    The galaxy skeleton as a stage of a run (PERF.106, PERF.202): the `plan-skeleton` command builds it in one unit
    (the `plan-skeleton` unit) and this side logs what the unit says. The skeleton stage is only that unit, so the unit that
    completes it stores the stage's row.

    Attributes:
        summary (dict): The build's summary (the `plan-skeleton` unit), once the unit is back.
    """

    key = "skeleton"
    label = "Galaxy skeleton"

    def __init__(self, args):
        """No summary until the unit is back."""
        super().__init__(args)
        self.summary = None

    def params(self):
        """The `plan-skeleton` unit's parameters (`skeleton_params`)."""
        return skeleton_params(self.args, store.mysql_config_from_args(self.args))

    def on_result(self, unit, result):
        """The unit is back: its lines are logged here, in the process that started the run, and its summary kept."""
        super().on_result(unit, result)
        for line in result["lines"]:
            log.normal(line)
        self.summary = result["summary"]


def _skeleton_on_queue(args):
    """
    Builds the skeleton on the new queue as a run of the `SkeletonFollower` stage.

    Returns:
        dict: The build's summary (the `plan-skeleton` unit).

    Raises:
        SystemExit: The unit refused its parameters (the reach, or a seed that does not match a galaxy with sectors).
    """
    try:
        return followed.run_planned(args, planned_skeleton(args))
    except units.RunStopped as exc:
        marker = "ValueError: "
        if marker not in str(exc):
            raise
        log.error(str(exc).split(marker, 1)[1])
        raise SystemExit(1) from exc


def planned_skeleton(args):
    """The skeleton build as a `followed.Planned`; its result is the build's summary."""
    follower = SkeletonFollower(args)
    return followed.Planned([follower], "Galaxy skeleton", lambda: follower.summary)


def _draw_naming_key(mysql_config, galaxy_seed, new_seed):
    """
    GEN.70: the galaxy's naming key, drawn from its seed into the control
    database. A new seed draws a new key; planning again over the same seed
    keeps the key an admin may have changed. Without a control database the
    plan still succeeds and the key is drawn the first time an admin asks.

    Returns:
        str: What to say about it: the key, or why none was drawn.
    """
    try:
        conn = store.get_control_connection(store.control_mysql_config(mysql_config))
    except Exception as exc:  # noqa: BLE001 -- no control database yet
        log.swallowed("generation/run_plan", "_draw_naming_key", exc)
        return f"No naming key drawn: the control database can't be opened ({exc}). Run update.sh."
    try:
        key = naming_key.draw(conn, mysql_config.database, galaxy_seed, replace=new_seed)
    except Exception as exc:  # noqa: BLE001 -- control schema older than v9
        log.swallowed("generation/run_plan", "_draw_naming_key", exc)
        return f"No naming key drawn: {exc}. Run update.sh."
    finally:
        conn.close()
    return f"Naming key {key}."


class _BrightStarBook:
    """What the passes of one bright-star scatter add up to: the limits it says before the first, the sectors it leaves
    out, and the line that sums the stars up after the last. The mass limit, the seed and the limits line are worked out when
    the first pass opens (PERF.212) and come with its plan."""

    def __init__(self, min_luminosity_sol):
        """`min_luminosity_sol` is the scatter's luminosity floor; the passes' followers are added by
        `bright_star_followers`, and the rest comes with the first pass's plan (`begin`)."""
        self.min_luminosity_sol = min_luminosity_sol
        self.mass_limit = self.seed = self.limits_text = None
        self.followers = []
        self.started = None

    def begin(self, detail):
        """The first pass's plan has arrived: says the limits, and how many sectors the scatter leaves out."""
        if self.started is not None:
            return
        self.started = time.perf_counter()
        self.mass_limit, self.seed, self.limits_text = detail["mass_limit_sol"], detail["seed"], detail["limits_text"]
        log.normal(self.limits_text)
        if detail.get("filled"):
            log.normal(f"Leaving out the {detail['filled']:,} sectors already filled.")

    def summary(self):
        """`{"counts", "total", "elapsed_s"}` of the passes so far: the stars written per population."""
        counts = {population: 0 for population in brightStars.POPULATIONS}
        for follower in self.followers:
            for population, count in (follower.counts or {}).items():
                counts[population] += count
        return {"counts": counts, "total": sum(counts.values()),
                "elapsed_s": 0.0 if self.started is None else time.perf_counter() - self.started}

    def log(self):
        """Sums the scatter up, once its last pass is done."""
        summary = self.summary()
        massive = sum((self.followers[0].counts or {}).values()) if self.followers[0].key == "mass" else 0
        log.normal(
            f"Placed {summary['total']:,} bright stars ({massive:,} born at {self.mass_limit:g} solar masses or more, the rest at least "
            f"{self.min_luminosity_sol:g} L_sun bright) in {format_duration_seconds(summary['elapsed_s'])}: "
            + ", ".join(f"{count:,} {population}" for population, count in summary["counts"].items()) + "."
        )
        log.debug("Bright-star scatter: %s stars, seed %s, threshold %g L_sun, mass limit %g solar masses.", summary["total"], self.seed,
                  self.min_luminosity_sol, self.mass_limit)


def bright_star_followers(args, passes=("mass", "luminosity"), refuse=None, tag="", prepare=False):
    """
    The stages that pre-place the galaxy's bright stars on the stored plan into `bright_stars`, in the three star
    passes of GEN.185 (pass 1, the phenomena above the mass limit, and pass 5, the other phenomena, are
    `phenomena_followers`'):

    2. the mass pass: every star born at or above the mass limit (`--phenomenon-min-mass`, the stellar mass limit, one
       of 8 to 20 solar masses), whatever its luminosity (`brightStars.scatter` with `mass_range=(limit, None)`);
    3. the marks: each sector holding a pass 2 star at least as bright as the luminosity floor is marked
       (`store.bright_star_marked_addresses`);
    4. the luminosity pass: every star born lighter than the mass limit and at least `--bright-star-min-luminosity`
       bright, skipping the marked sectors, which already hold a star that bright.

    Each pass is a stage with a unit per run of shells. Sectors already filled are always left out (GEN.30): the
    scatter never adds stars to a generated sector. `passes` names the passes to draw. Both (the default, what `galaxy`
    draws) replace the whole scatter: the first stage empties `bright_stars` when it opens (`clear_bright_stars_do`, a stage of its own).
    One alone is what `planetgen scatter --mass` or `--luminosity` draws (PERF.121) after `run_scatter` has found none
    of it stored (Boss's F7: `planetgen clear-scatter` empties a kind first, so no draw replaces another): the
    luminosity pass works at the mass limit the mass pass stored, and needs one (`planetgen scatter --mass` first).
    The last pass stores what the scatter used (`conclude_scatter_pass`), which the stages after it read.

    Args:
        refuse (str, optional): The kind of scatter that is refused when its rows are stored (`_refuse_stored_scatter`, what
            `planetgen scatter` does), when the first pass opens.
        tag (str): Names this scatter among the others of the run that holds it (PERF.203), for what it reads when it opens.
        prepare (bool): A stage of its own after the clear (`StoreScatterLimitsFollower`, the `store-scatter-limits` command,
            OPS.257) stores the limits the scatter will run at (`store.record_bright_star_scatter`), so the backfill that now runs
            between the clear and the passes reads the scatter's floor, mass limit and seed and draws only the stars the passes
            leave out. With the luminosity pass alone there is no clear (the one before the backfill emptied the table) and
            nothing is refused.

    Returns:
        tuple: `(followers, book)`: a `ScatterFollower` for each pass, and the `_BrightStarBook` that adds them up.

    Raises:
        RuntimeError: The skeleton was never built, or a luminosity pass is asked for with no mass pass stored.
    """
    mysql_config = store.mysql_config_from_args(args)
    min_luminosity_sol = float(args.bright_star_min_luminosity)
    passes = [name for name in ("mass", "luminosity") if name in set(passes)]
    if prepare and passes == ["luminosity"]:
        refuse = None       # OPS.280: the prepared mass scatter before the backfill already refused a galaxy that held a scatter and emptied the table; what is under the mass limit now is the backfill's own (the sky tiers)

    def settings(stage):
        """What the stage's seed, mass limit and clearing are, worked out from the database when it opens (`resolve_scatter_settings`)."""
        return wrapper.deferred("scatter-settings", merge=True, scope="bright-stars", stage=stage,
                                database=wrapper.database_args(mysql_config), min_luminosity_sol=min_luminosity_sol,
                                phenomenon_min_mass=getattr(args, "phenomenon_min_mass", None), passes=passes,
                                run_id=getattr(args, "generation_run_id", None), refuse=refuse, tag=tag, prepare=prepare)

    book = _BrightStarBook(min_luminosity_sol)
    if "mass" in passes:
        book.followers.append(ScatterFollower(args, "mass", "Massive stars", {
            "min_luminosity_sol": min_luminosity_sol, "settings": settings("mass")}, None, book, last=passes == ["mass"]))
    if "luminosity" in passes:
        book.followers.append(ScatterFollower(args, "luminosity", "Bright stars", {
            "min_luminosity_sol": min_luminosity_sol, "settings": settings("luminosity")}, None, book, last=True))
    if not passes:
        return [], book
    if prepare and passes == ["luminosity"]:      # the clear before the backfill emptied the table already; this pass's own would take the backfill's stars
        return list(book.followers), book
    limits = [StoreScatterLimitsFollower(args, settings("mass"))] if prepare and passes[0] == "mass" else []
    return _standing_followers(args, [ClearBrightStarsFollower(args, passes[0], settings(passes[0])), *limits, *book.followers]), book


def _bright_star_settings(marker):
    """
    What the passes of one bright-star scatter work from, read from the database when the first of them opens (PERF.212; the
    values `bright_star_followers` read when it built the followers): `{pass: params}` for each pass of the marker. The
    mass limit is `--phenomenon-min-mass`, else the one stored with the star scatter; the luminosity pass alone works at the mass
    limit the mass pass stored and clears only itself, split from the mass pass at the stored limits.

    Raises:
        RuntimeError: The skeleton was never built, or a luminosity pass is asked for with no mass pass stored.
    """
    conn = store.get_connection(_mysql_config_of(marker))
    try:
        if marker.get("refuse"):
            _refuse_stored_scatter(conn, marker["refuse"])
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            raise RuntimeError(SKELETON_NEVER_BUILT)
        mass_limit = _stellar_mass_limit(types.SimpleNamespace(phenomenon_min_mass=marker["phenomenon_min_mass"]), conn)
        stored_limit = store.bright_star_mass_limit(conn)
        stored_settings = store.bright_star_scatter_settings(conn)
    finally:
        conn.close()
    passes, min_luminosity_sol = marker["passes"], marker["min_luminosity_sol"]
    only_light = passes == ["luminosity"]
    if only_light and stored_limit is None:
        raise RuntimeError("No massive-star pass is stored yet, and the luminosity pass is split from it at its "
                           "mass limit -- run 'planetgen scatter --mass' first.")
    seed = _bright_star_seed(skeleton, "scatter")
    mass_seed = _bright_star_seed(skeleton, "mass-scatter")
    if only_light:
        mass_limit = stored_limit
    record = {"min_luminosity_sol": min_luminosity_sol, "seed": seed, "mass_limit_sol": float(mass_limit),
              "passes": passes, "run_id": marker["run_id"]}
    found = {}
    if "mass" in passes:
        found["mass"] = {"mass_limit_sol": float(mass_limit), "clear": "all", "seed": mass_seed,
                         **({"record": record} if passes == ["mass"] else {}),
                         **({"prepare": record} if marker.get("prepare") else {})}
    if "luminosity" in passes:
        clear = ({"clear": "luminosity", "clear_floor_sol": float(stored_settings[0] if stored_settings is not None
                                                                 else min_luminosity_sol),
                  "clear_limit_sol": float(stored_limit)} if only_light else {})
        found["luminosity"] = {"mass_limit_sol": float(mass_limit), **clear, "record": record, "seed": seed}
    return found


def resolve_scatter_settings(conn, run_id, marker):
    """
    The resolver of the `scatter-settings` deferred parameter (PERF.212): the params of one stage (`marker["stage"]`) of a
    bright-star scatter (`marker["scope"]` `bright-stars`) or of the phenomenon scatter (`phenomena`), read from the database when
    the first stage of the scatter opens and kept in the run record (`wrapper.cached`), so a stage that comes after another has
    emptied what they were read from, and the stage's conclude, take the same.
    """
    work = _bright_star_settings if marker["scope"] == "bright-stars" else _phenomena_settings
    return wrapper.cached(conn, run_id, wrapper.scatter_settings_name(marker), lambda: work(marker))[marker["stage"]]


LOOK_PIECE = "Looking at what is stored"
"""str: The piece that opens a clear which has a shortcut for a galaxy with nothing to clear (OPS.254, OPS.257): it asks, and the pieces after it do nothing when the answer is yes."""


def _clear_piece(ctx, piece, make_plan, holds_nothing=None, nothing=None):
    """
    One piece of a unit that clears (OPS.196): the piece `LOOK_PIECE` asks `holds_nothing(conn)` (when the clear has such a shortcut) and says `nothing` when the answer is yes; any other piece is
    the step of `make_plan()` (`store.clear_*_plan`, a list of `(label, function)`) that its name is, said as a phase and run labeled for the beat, unless there was nothing to clear. The plan is
    made once for the unit (`ctx.kept`).
    """
    if piece == LOOK_PIECE:
        ctx.phase(piece)
        ctx.state["nothing"] = holds_nothing(ctx.db)
        if ctx.state["nothing"]:
            ctx.phase(nothing)
            log.normal(f"{nothing}.")       # OPS.305: the stage is said in the run's log, not only on the unit's step
        return
    if ctx.state.get("nothing"):
        return
    ctx.phase(piece)
    store.run_step(ctx.db, ctx.kept("plan", make_plan), piece)


def expand_clear_bright_stars(params):
    """The `clear-bright-stars` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def clear_bright_stars_pieces(params, cursor):
    """
    The pieces of the `clear-bright-stars` unit (OPS.196): the steps of the clear its `clear` names, one to a statement, in the order they run: all (`store.clear_bright_stars_plan`, after a piece that
    looks whether there is anything to clear), or the luminosity pass alone (`store.clear_bright_star_pass_plan`). No `clear`, no piece.
    """
    clear = params.get("clear")
    if clear is None:
        return []
    if clear == "all":
        return [LOOK_PIECE] + [label for label, _ in store.clear_bright_stars_plan()]
    return [label for label, _ in store.clear_bright_star_pass_plan("luminosity", None, (0.0,))]


def clear_bright_stars_do(params, piece, ctx):
    """
    One piece of the `clear-bright-stars` unit (OPS.123; the `prepare` of the shell scatter commands before it, PERF.172; one piece to a statement, OPS.196): empties what the scatter is about to
    draw again. `params["clear"]` "all" empties `bright_stars` and the scatter's record (`store.clear_bright_stars_plan`); "luminosity" empties the luminosity pass alone, split from the mass pass at
    the limits `clear_floor_sol` and `clear_limit_sol` name (`store.clear_bright_star_pass_plan`).
    """
    if params["clear"] == "all":
        _clear_piece(ctx, piece, store.clear_bright_stars_plan, store.bright_stars_hold_nothing, "No bright stars are stored, nothing to clear")
        return

    def plan():
        """The luminosity pass's clear, split from the mass pass at the limits the params name, with the pass masses the
        table holds; made once for the unit."""
        limits = scatter_limits.ScatterLimits.of(store.get_galaxy_shape(ctx.db), params["clear_floor_sol"], params["clear_limit_sol"])
        return store.clear_bright_star_pass_plan("luminosity", limits, store.pass_masses(ctx.db, limits))

    _clear_piece(ctx, piece, plan)


def clear_bright_stars_gather(params, results, ctx):
    """The `clear-bright-stars` unit's result: `cleared`, what was emptied (`"all"`, `"luminosity"` or `None`)."""
    return {"cleared": params.get("clear")}


def expand_store_scatter_limits(params):
    """The `store-scatter-limits` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def store_scatter_limits_pieces(params, cursor):
    """The pieces of the `store-scatter-limits` unit (OPS.257): the one write."""
    return ["store"]


def store_scatter_limits_do(params, piece, ctx):
    """
    The one piece of the `store-scatter-limits` command's unit (OPS.257; the limits the clear of the earlier bright stars stored before, OPS.123): records the floor, mass limit and seed
    the star scatter will run at (`params["prepare"]`), so the backfill that runs between this stage and the passes reads them and draws only the stars the passes leave out. It runs
    whether or not there was anything to clear.
    """
    prepared = params["prepare"]
    ctx.step("Storing the star scatter's floor, mass limit and seed", 1)
    store.record_bright_star_scatter(ctx.db, prepared["min_luminosity_sol"], prepared["seed"], prepared["mass_limit_sol"])
    ctx.commit()
    log.normal(f"Stored the star scatter's limits: floor {prepared['min_luminosity_sol']:,.6g} solar luminosities, mass limit {prepared['mass_limit_sol']:,.6g} solar masses, seed {prepared['seed']}.")    # OPS.305


class StoreScatterLimitsFollower(UnitBarFollower):
    """The recording of the star scatter's limits as a stage of a run (OPS.257): the `store-scatter-limits` command, one unit, between the clear and the backfill."""

    key, label = stages.LIMITS_STAGE.key, stages.LIMITS_STAGE.label

    def __init__(self, args, settings):
        """`settings` is the mass pass's deferred settings (`bright_star_followers`), whose `prepare` holds the limits."""
        super().__init__(args)
        self._settings = settings

    def params(self):
        """The unit's parameters: the deferred settings, worked out when the stage opens."""
        return {"settings": self._settings}


class ClearBrightStarsFollower(UnitBarFollower):
    """
    The emptying of the earlier bright stars as a stage of a run (OPS.123): the `clear-bright-stars` command, one unit, before the
    first pass of the scatter. It reads the same deferred settings as that pass (`bright_star_followers`), so what it empties is
    worked out from the database when the stage opens. The stage is the first pass's: `mass-clear` or `luminosity-clear`.
    """

    def __init__(self, args, first_pass, settings):
        """The stage is the clear of `first_pass`; `settings` is that pass's deferred settings."""
        super().__init__(args)
        self.key, self.label = stages.BRIGHT_CLEAR_STAGE[first_pass].key, stages.BRIGHT_CLEAR_STAGE[first_pass].label
        self._settings = settings

    def params(self):
        """The unit's parameters: the deferred settings, worked out when the stage opens."""
        return {"settings": self._settings}


def conclude_scatter_pass(params, plan, results, seconds):
    """The `conclude` of the shell scatter commands (PERF.172): after the scatter's last pass, stores the threshold, seed
    and mass limit it used (`store.record_bright_star_scatter`), which the stages after it read (`params["record"]`), and
    the generator epoch the passes were drawn under (`store.record_scatter_epoch`)."""
    record = params.get("record")
    if record is None:
        return {}
    conn = store.get_connection(_mysql_config_of(params))
    try:
        store.record_bright_star_scatter(conn, record["min_luminosity_sol"], record["seed"], record["mass_limit_sol"])
        store.record_scatter_epoch(conn, record["passes"], record["run_id"])
        conn.commit()
    finally:
        conn.close()
    return {}


def scatter_bright_stars(args, passes=("mass", "luminosity"), refuse=None):
    """
    Pre-places the galaxy's bright stars (`bright_star_followers`) as one run: the passes, then the Galaxy Map's block
    light totals made again (`BlockLightsFollower`).

    Returns:
        dict: `counts` (per population), `total` and `elapsed_s`.

    Raises:
        RuntimeError: The skeleton was never built, or a luminosity pass is asked for with no mass pass stored.
    """
    planned = planned_bright_stars(args, passes, refuse)
    if len(passes) == 1:          # the seed the run record names is the one pass's own (a galaxy's two passes have two)
        planned.options["seed"] = _recorded_seed(args, lambda skeleton: _bright_star_seed(
            skeleton, "mass-scatter" if "mass" in passes else "scatter"))
    return _refusals_as_errors(lambda: followed.run_planned(args, planned))


def _recorded_seed(args, seed_of):
    """`seed_of(skeleton)` for the stored galaxy, to record with a run that starts from its own process; `None` with no skeleton or
    no seed (the stage says the skeleton is missing when it opens, and a galaxy with no seed draws one then)."""
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        skeleton = store.get_galaxy_shape(conn)
    finally:
        conn.close()
    return None if skeleton is None or skeleton.galaxy_seed is None else seed_of(skeleton)


def _refusals_as_errors(run):
    """`run()`, with a refusal a stage made when it opened (a `RuntimeError` in a worker, PERF.212) raised again as the `RuntimeError`
    it was, the way the verbs raised it before their stages took their params when they opened."""
    try:
        return run()
    except units.RunStopped as exc:
        marker = "RuntimeError: "
        if marker not in str(exc):
            raise
        raise RuntimeError(str(exc).split(marker, 1)[1]) from exc


def planned_bright_stars(args, passes=("mass", "luminosity"), refuse=None, tag="", prepare=False):
    """The bright-star passes of `scatter_bright_stars` as a `followed.Planned`; its result is `book.summary()`."""
    followers, book = bright_star_followers(args, passes, refuse, tag, prepare)
    return followed.Planned(followers + [BlockLightsFollower(args)], "Bright stars", book.summary)


def _bright_star_seed(skeleton, address):
    """
    The 63-bit seed of a bright-star scatter (`"scatter"`) or band, which
    its shells and the backfill's blocks derive their own streams from:
    the top 63 bits of the unit seed `bright-stars:<address>` (GEN.39),
    since `galaxy_shape.bright_star_seed` is a `BIGINT UNSIGNED`. A galaxy
    with no seed (planned before schema v51) draws one from the stream
    draws come from (`util.draw`: the unit's, else the run's).
    """
    if skeleton.galaxy_seed is None:
        return draw.getrandbits(63)
    return galaxySeed.short_seed(skeleton.galaxy_seed, "bright-stars", address)


class _ShellTracker:
    """
    The bright-star scatter's progress (PERF.4, PERF.9): the main bar
    counts expected work (`brightStars.shell_weight`, in stars) rather
    than tasks, credited as each task in progress reports its stars,
    so its ETA follows the galaxy's shape; and while tasks finish
    slower than one per `SLOW_TASK_SECONDS`, a second bar under it
    shows the stars of the tasks being drawn, done of their estimate,
    with their own ETA. The second bar goes again once tasks finish
    faster than one per `FAST_TASK_SECONDS` (the gap keeps it from
    flashing on and off near the line). A task is a run of consecutive
    shells (`static_shell_chunks`); `names` says which ones, `sizes` how many.
    Called from the run's own thread and the one following the units' progress
    (`wrapper.run`), so every change holds `lock`.
    """

    SLOW_TASK_SECONDS = taskprogress.SHOW_SECONDS      # PERF.147: a task gets its own bar after 15 s (it was 30 s), the one threshold every bar shares
    FAST_TASK_SECONDS = 10.0
    """float: Once the second bar shows, it goes again when tasks finish faster than one per this many seconds; under
    `SLOW_TASK_SECONDS`, so the bar does not flash on and off near the line."""

    def __init__(self, progress, label, weights, clock=time.monotonic, prior=None, bar=None, sizes=None, names=None):
        """Opens the main bar on `progress`, over the tasks' summed `weights` and starting from the speed `prior`, or takes
        over `bar`, a step of the run (UX.84). Without `sizes` and `names` each task is one shell, named by its key."""
        self.progress = progress
        self.bar = bar
        self.label = label
        self.weights = weights
        self.sizes = sizes if sizes is not None else {key: 1 for key in weights}
        self.names = names if names is not None else {key: str(key) for key in weights}
        self.clock = clock
        self.lock = threading.Lock()
        self.in_flight = {}
        self.credited = {}
        self.finished = set()
        self.done_weight = 0.0
        self.done_shells = 0
        self.task_rate = progress_rate.DecayingRate(clock=clock)
        self.last_done = clock()
        self.detail = None
        self.task = None
        if bar is None:
            self.task = progress.add_task(self._description(), total=max(sum(weights.values()), 1.0), percent=True,
                                          prior=prior)
            progress.main_task = self.task
        else:
            bar.update(description=self._description())     # a step (UX.84): it draws itself when it is long

    def _description(self):
        """The main bar's text: the label and the shells done."""
        return f"{self.label} ({self.done_shells:,} of {sum(self.sizes.values()):,} shells)"

    def task_progress(self, key, done, estimate):
        """A task in progress has drawn `done` of about `estimate` stars.
        A report that arrives after its task finished (reports come
        through the channel's thread) is ignored, or that task would be
        counted twice (PERF.23)."""
        with self.lock:
            if key in self.weights and key not in self.finished:
                self.in_flight[key] = (done, estimate)
                self._refresh()

    def task_done(self, key):
        """Task `key` has finished: its whole weight and its shells are credited once (a second report is ignored), and the
        rate of finished tasks counts it."""
        with self.lock:
            if key in self.finished:
                return
            self.finished.add(key)
            self.in_flight.pop(key, None)
            self.credited.pop(key, None)
            self.done_weight += self.weights.get(key, 0.0)
            self.done_shells += self.sizes.get(key, 1)
            self.last_done = self.clock()
            self.task_rate.add(1)
            self._refresh()

    def slow(self):
        """Whether tasks are finishing slower than one per
        `SLOW_TASK_SECONDS` (or, once the second bar shows, not yet
        faster than one per `FAST_TASK_SECONDS`)."""
        limit = self.FAST_TASK_SECONDS if self.detail is not None else self.SLOW_TASK_SECONDS
        since = self.clock() - self.last_done
        rate = self.task_rate.rate
        return since > limit or (rate is not None and rate < 1.0 / limit)

    def _refresh(self):
        """Moves the main bar to the finished tasks' weight plus each running task's share of its own (a share never goes
        back), and shows, moves or takes away the second bar of the running tasks' stars as `slow` says. Called holding
        `lock`."""
        partial = 0.0
        for key, (done, estimate) in self.in_flight.items():
            share = min(done / estimate, 1.0) if estimate > 0 else 0.0
            # Never back: an estimate that grows doesn't take credit away.
            credit = max(self.credited.get(key, 0.0), share * self.weights[key])
            self.credited[key] = credit
            partial += credit
        if self.bar is not None:
            self.bar.update(completed=self.done_weight + partial, description=self._description())
        else:
            self.progress.update(self.task, completed=self.done_weight + partial, description=self._description())
        if self.in_flight and self.slow():
            done = sum(item[0] for item in self.in_flight.values())
            estimate = sum(max(item[0], item[1]) for item in self.in_flight.values())
            keys = sorted(self.in_flight)
            names = ", ".join(self.names[key] for key in keys[:4]) + (", ..." if len(keys) > 4 else "")
            description = f"  Shell{'s' if sum(self.sizes[key] for key in keys) > 1 else ''} {names}: stars"
            if self.detail is None:
                self.detail = self.progress.add_task(description, total=max(estimate, 1.0), completed=done)
                self.progress.detail_task = self.detail
            # A new total writes the progress file at once.
            self.progress.update(self.detail, completed=done, total=max(estimate, 1.0), description=description)
        elif self.detail is not None and not self.slow():
            self.progress.remove_task(self.detail)
            self.progress.detail_task = None
            self.detail = None


MAX_SHELLS_PER_CHUNK = 64
"""int: The most consecutive shells one task draws, so the progress moves steadily at the thin edge of the galaxy,
where thousands of shells hold almost nothing."""


def static_shell_chunks(rows):
    """
    The units of a scatter on the new queue (PERF.97): the outline cut into runs of consecutive shells of about
    equal expected work, from the rows alone (`units.static_chunks`), so the same galaxy is the same units at any
    worker count. The heaviest unit first.

    Args:
        rows (list): `(shell_index, high_band, weight)`, innermost shell first.
    """
    chunks = units.static_chunks(rows, max_rows=MAX_SHELLS_PER_CHUNK)
    return sorted(chunks, key=lambda chunk: -sum(row[2] for row in chunk))


def _shell_names(shells):
    """`shells` (a chunk's rows) as "7" or "100-131"."""
    first, last = shells[0][0], shells[-1][0]
    return str(first) if first == last else f"{first}-{last}"


def _cells_in(shells):
    """Sectors in `shells` (`(shell_index, high_band)` pairs) inside the outline (none in a shell the outline does not
    reach, `high_band` -1)."""
    return sum(spherical.cells_in_band_range(shell, high) for shell, high in shells if high >= 0)


def log_shells(label, shells):
    """`_log_shell` for each shell of a sector-by-sector draw (`_draw_sector_bands`'s `shells`), innermost first."""
    for shell_index in sorted(shells):
        _log_shell(label, shell_index, shells[shell_index])


def _log_shell(label, shell_index, types):
    """One line saying how many stars a shell was given, by kind (GEN.131);
    nothing for a shell that drew none (GEN.79's note says how many did)."""
    total = sum(types.values())
    if total:
        log.normal(f"{label}, shell {shell_index}: added {total:,} stars: {describe_types(types)}.")


def _unit_note(position, count, expected, what="stars"):
    """` (unit 3 of 512, about 1,200 stars expected)`: which unit of its stage a log line is about and how big the cut
    made it, so the sizes of the units can be read off the log."""
    return f" (unit {position:,} of {count:,}, about {round(expected):,} {what} expected)"


def _log_shell_range(label, shells, types, unit=""):
    """`_log_shell` for a task of several shells: the stars it added, by kind, over the shells it covers. `unit` is
    `_unit_note`'s, put after the shells."""
    total = sum(types.values())
    if total:
        log.normal(f"{label}, shell{'s' if len(shells) > 1 else ''} {_shell_names(shells)}{unit}: added {total:,} stars: "
                   f"{describe_types(types)}.")


COMPONENT_TASK_SHELL = -1
"""int: The shell the components' tasks are listed under in a scatter's tasks (they have none of their own)."""


COMPONENT_REPORT_ROWS = 200
"""int: How many of a component task's stars are drawn between the reports of its progress (`report` itself lets a few
through a second); a star takes a few milliseconds."""


def _galaxy_components(mysql_config):
    """The galaxy's stored clusters and satellites (`component_pass.COMPONENT_KINDS`), none for a galaxy without."""
    conn = store.get_connection(mysql_config)
    try:
        return [component for component in store.get_galaxy_components(conn)
                if component.kind in componentPass.COMPONENT_KINDS]
    finally:
        conn.close()


@dataclasses.dataclass
class _ScatterShape:
    """
    How a shell scatter is cut (`_plan_shape`): the tasks (`tasks`, unit -> its `(shell_index, high_band, weight)`
    rows), each one's expected work (`weights`, in stars), shell count (`sizes`) and name (`names`), the stars expected
    by shell (`expected`; the components' tasks are listed under `COMPONENT_TASK_SHELL`, as one total), the key of the
    far shells' task and the components' tasks (`component_parts`: task -> the `[kind, name, slice, slices]` lists of
    `component_pass.parts`). `first_far` is the first of the far shells and `reach_shell` the last shell of the grid's
    reach, `reach_on` whether the pass covers the reach (`tuning.SCATTER_COVERS_REACH`), `e_value` the systems a sector
    expects at density 1, `band_share` the pass's share of the stars (`_band_fractions`) and `component_count` the
    galaxy's components. What a process following the run needs: it travels as JSON (`to_json`).
    """

    tasks: dict
    weights: dict
    sizes: dict
    names: dict
    expected: dict
    far_key: int = None
    component_parts: dict = dataclasses.field(default_factory=dict)
    first_far: int = 0
    reach_shell: int = 0
    reach_on: bool = False
    e_value: float = 0.0
    band_share: float = 0.0
    component_count: int = 0

    @property
    def special_keys(self):
        """The keys of the tasks that are not a run of shells: the far shells' and the components'."""
        return {self.far_key, *self.component_parts}

    def to_json(self):
        """The shape as plain JSON, the tasks' parts as lists in key order, for the stage's detail."""
        order = range(len(self.tasks))
        return {"tasks": [[list(row) for row in self.tasks[key]] for key in order],
                "weights": [self.weights[key] for key in order], "sizes": [self.sizes[key] for key in order],
                "names": [self.names[key] for key in order],
                "expected": [[shell, stars] for shell, stars in self.expected.items()],
                "far_key": self.far_key, "component_parts": [[key, parts] for key, parts in self.component_parts.items()],
                "first_far": self.first_far, "reach_shell": self.reach_shell, "reach_on": self.reach_on, "e_value": self.e_value,
                "band_share": self.band_share, "component_count": self.component_count}

    @classmethod
    def from_json(cls, data):
        """The shape `to_json` wrote, with its dicts keyed again."""
        order = range(len(data["tasks"]))
        return cls(
            tasks={key: [tuple(row) for row in data["tasks"][key]] for key in order},
            weights={key: data["weights"][key] for key in order}, sizes={key: data["sizes"][key] for key in order},
            names={key: data["names"][key] for key in order},
            expected={shell: stars for shell, stars in data["expected"]}, far_key=data["far_key"],
            component_parts={key: parts for key, parts in data["component_parts"]}, first_far=data["first_far"],
            reach_shell=data["reach_shell"],
            reach_on=data["reach_on"], e_value=data["e_value"], band_share=data["band_share"],
            component_count=data["component_count"])

    def expected_of(self, key):
        """The stars task `key` is expected to place: its shells' expected stars (the outline's and the part of each
        shell beyond it), the far shells' together, or the components' share. The task's `weights` also count the
        bands it walks, so they are not a count of stars (GEN.398)."""
        if key == self.far_key:
            return self.expected[self.first_far]
        if key in self.component_parts:
            return self.tasks[key][0][2]
        return sum(self.expected[shell] for shell, _high, _weight in self.tasks[key])

    def log_line(self, label):
        """The line a pass says when its stage is cut: the stars expected, the shells and the components."""
        return (f"{label}: about {round(sum(self.expected.values())):,} stars expected in "
                f"{sum(self.sizes.values()):,} shells, {self.reach_shell:,} shells being the grid's reach"
                + (f", and {self.component_count:,} components." if self.component_count else "."))


def _band_fractions(tiered, min_luminosity_sol, max_luminosity_sol, mass_range, galaxy_shape):
    """A scatter pass's expected share of the stars by population (`fractions`) and its sum for the baseline
    (`band_share`), for a tiered pass or a single band, with the ages spread as the draw of `galaxy_shape` spreads
    them (GEN.546)."""
    age_laws = brightStars.age_laws_of(galaxy_shape)
    if tiered is None:
        fractions = brightStars.band_fractions(min_luminosity_sol, max_luminosity_sol, mass_range, age_laws)
        return fractions, sum(fractions.values())
    fractions = brightStars.tier_fractions_of(tiered, age_laws)
    shares = [sum(item.values()) for item in fractions]
    return fractions, shares[scatter_limits.BASELINE] or max(shares)


SHELL_WEIGHT_PARALLEL_MIN = 64
"""int: Fewer shells than this are weighed in the process itself (a pool costs more than it saves)."""

SHELL_WEIGHT_PROCESSES = 8
"""int: Most processes that weigh a pass's shells (`_shell_weights`)."""

_weighing = None
"""tuple or None: What a forked weighing process reads (`_shell_weights` sets it before the fork)."""


def _weigh(shells, start, stop):
    """`(weight, expected stars)` of each of `shells[start:stop]` (`brightStars.shell_weight`) on the numbers `_weighing`
    holds: one run of shells in a forked process, or every shell in the process itself."""
    skeleton, e_value, fractions, estimates = _weighing
    return [brightStars.shell_weight(skeleton.shape, shell_index, high_band, skeleton.edge_pc, e_value, fractions,
                                     beyond=None if estimates is None else estimates[shell_index])
            for shell_index, high_band in shells[start:stop]]


def _shell_weights(skeleton, shells, e_value, fractions, estimates):
    """
    `brightStars.shell_weight` of each `(shell, high_band)` of `shells`, in order: `(weight, expected stars)`. Each shell
    samples the density at a few dozen places, 10 ms a shell, and the passes weigh 2,600 shells before any unit can start
    (26 s at the default size, per pass, with the workers idle), so the shells go to forked processes in runs. Each shell
    is worked out by the same call on the same numbers wherever it runs, so the weights are those of a loop (PERF.159).
    """
    global _weighing
    count = min(os.cpu_count() or 1, SHELL_WEIGHT_PROCESSES)
    if count < 2 or len(shells) < SHELL_WEIGHT_PARALLEL_MIN or "fork" not in multiprocessing.get_all_start_methods():
        _weighing = (skeleton, e_value, fractions, estimates)
        try:
            return _weigh(shells, 0, len(shells))
        finally:
            _weighing = None
    runs = max(1, len(shells) // (count * 8))
    cuts = [(start, min(start + runs, len(shells))) for start in range(0, len(shells), runs)]
    _weighing = (skeleton, e_value, fractions, estimates)
    try:
        with concurrent.futures.ProcessPoolExecutor(count, mp_context=multiprocessing.get_context("fork")) as pool:
            parts = list(pool.map(_weigh, [shells] * len(cuts), [cut[0] for cut in cuts], [cut[1] for cut in cuts]))
    finally:
        _weighing = None
    return [weighed for part in parts for weighed in part]


def _plan_shape(skeleton, extents, fractions, band_share, components, tiered):
    """
    Cuts a shell scatter into tasks (`_ScatterShape`): the outline's shells and the shells past it (GEN.322: the
    pass covers the grid's whole reach; the shells past the outline are drawn one by one while they hold stars to
    speak of, and the faint ones further out together, as one task), then the components' tasks (GEN.324): the small
    components bundled, a large one in slices (`component_pass.parts`). The cut is the static one
    (`static_shell_chunks`), the same at any worker count.
    """
    e_value = skeleton.expected_system_count_at_density_1
    rows, expected = [], {}
    outer_shell = max((shell for shell, _high in extents), default=0)
    reach_on = program_constants.SCATTER_COVERS_REACH
    reach_shell = getattr(skeleton, "reach_shell_index", None) if reach_on else None
    reach_shell = outer_shell if reach_shell is None else max(reach_shell, outer_shell)
    first_beyond = outer_shell + 1
    first_far, _means = brightStars.far_shells(
        skeleton.shape, first_beyond, reach_shell, skeleton.edge_pc, e_value, fractions)
    beyond_shells = [(shell, -1) for shell in range(first_beyond, first_far)]
    estimates = brightStars.reach_estimates(
        skeleton.shape, list(extents) + beyond_shells, skeleton.edge_pc, e_value, fractions) if reach_on else {}
    shells = list(extents) + beyond_shells
    for (shell_index, high_band), (weight, expected[shell_index]) in zip(
            shells, _shell_weights(skeleton, shells, e_value, fractions, estimates if reach_on else None)):
        rows.append((shell_index, high_band, weight))
    tasks = dict(enumerate(static_shell_chunks(rows)))
    weights = {key: sum(row[2] for row in chunk) for key, chunk in tasks.items()}
    sizes = {key: len(chunk) for key, chunk in tasks.items()}
    names = {key: _shell_names(chunk) for key, chunk in tasks.items()}
    far_key = None
    component_parts = {}
    if first_far <= reach_shell:
        far_key = len(tasks)
        far_expected = brightStars.far_expected_stars(
            skeleton.shape, first_far, reach_shell, skeleton.edge_pc, e_value, fractions)
        expected[first_far] = far_expected
        tasks[far_key] = [(first_far, reach_shell, far_expected)]
        weights[far_key] = far_expected + brightStars.OBJECT_FIRST_BAND_WEIGHT_STARS
        sizes[far_key] = reach_shell - first_far + 1
        names[far_key] = f"{first_far}-{reach_shell}"
    # GEN.324: the globular clusters and satellite galaxies place their own stars, in tasks of their own.
    if components:
        cut = componentPass.parts(componentPass.star_weights(components, fractions, tiered),
                                  componentPass.STAR_SLICE_STARS)
        # The cut is by the candidates (the most a slice holds, and what keeps the streams where they were); the stars
        # a task is expected to place are what its components keep at the places they lie (GEN.678).
        kept = {(component.kind, component.key): stars for component, stars in
                componentPass.kept_weights(components, fractions, tiered, skeleton.edge_pc)}
        cut = [(sum(kept[(kind, name)] / slices for kind, name, _index, slices in task_parts), task_parts)
               for _candidates, task_parts in cut]
        expected[COMPONENT_TASK_SHELL] = sum(task_expected for task_expected, _parts in cut)
        for number, (task_expected, task_parts) in enumerate(cut, 1):
            key = len(tasks)
            component_parts[key] = task_parts
            tasks[key] = [(COMPONENT_TASK_SHELL, COMPONENT_TASK_SHELL, task_expected)]
            weights[key] = task_expected + brightStars.OBJECT_FIRST_BAND_WEIGHT_STARS
            sizes[key] = 0
            names[key] = f"components {number} of {len(cut)}"
    return _ScatterShape(tasks, weights, sizes, names, expected, far_key, component_parts, first_far, reach_shell,
                         reach_on, e_value, band_share, len(components or []))


@dataclasses.dataclass
class _ScatterPass:
    """What a shell scatter draws with besides its shape: the galaxy's skeleton, the sectors to leave out (`filled`),
    the pass's limits and seed and the components (`None` for a galaxy without)."""

    skeleton: object
    filled: set
    min_luminosity_sol: float
    max_luminosity_sol: float
    seed: int
    mass_range: tuple
    tiered: object
    components: list
    skip_by_shell: dict = dataclasses.field(init=False)

    def __post_init__(self):
        """Sorts the sectors left out by shell, so a task is given only its own shells' (`payload`)."""
        self.skip_by_shell = collections.defaultdict(set)
        for address in self.filled:
            self.skip_by_shell[address[0]].add(address)

    def payload(self, shape, key):
        """What one task of the pass is given besides the database, the shape and the progress channel."""
        chunk = shape.tasks[key]
        special = key in shape.special_keys
        return {
            "shells": [] if special else [(shell, high) for shell, high, _weight in chunk],
            "far": (shape.first_far, shape.reach_shell) if key == shape.far_key else None, "reach": shape.reach_on,
            "components": self.components if key in shape.component_parts else None,
            "component_parts": shape.component_parts.get(key),
            "expected_by_shell": ({shape.first_far: shape.expected[shape.first_far]} if key == shape.far_key else
                                  {COMPONENT_TASK_SHELL: chunk[0][2]} if key in shape.component_parts else
                                  {shell: shape.expected[shell] for shell, _high, _weight in chunk}),
            "edge_pc": self.skeleton.edge_pc, "expected": shape.e_value,
            "min_luminosity_sol": self.min_luminosity_sol, "max_luminosity_sol": self.max_luminosity_sol,
            "seed": self.seed, "skip": (set(self.filled) if key in shape.component_parts else
                                        set().union(*(self.skip_by_shell.get(shell, set())
                                                      for shell, _high, _weight in chunk))),
            "mass_range": self.mass_range, "tiered": self.tiered,
        }

    def unit_args(self, shape, key, mysql_config):
        """The arguments of the unit that runs task `key` (`scatter_shells_pieces`): `payload` as plain JSON, and the
        database's name, host, port and user -- never its password. The components are read by the unit from the
        database."""
        payload = self.payload(shape, key)
        return {
            "database": wrapper.database_args(mysql_config), "key": key,
            "shells": [list(pair) for pair in payload["shells"]],
            "far": None if payload["far"] is None else list(payload["far"]),
            "reach": payload["reach"], "component_parts": payload["component_parts"],
            "expected_by_shell": [[shell, expected] for shell, expected in payload["expected_by_shell"].items()],
            "skip": sorted(list(address) for address in payload["skip"]),
            "edge_pc": payload["edge_pc"], "expected": payload["expected"],
            "min_luminosity_sol": payload["min_luminosity_sol"], "max_luminosity_sol": payload["max_luminosity_sol"],
            "seed": payload["seed"],
            "mass_range": None if payload["mass_range"] is None else list(payload["mass_range"]),
            "tiered": scatter_limits.tiered_to_json(payload["tiered"]),
        }


class _ShellBars:
    """
    The progress of a shell scatter: the console's progress display, and, once the scatter's shape is known (`open`),
    the bar counting each task's expected work (PERF.9) with its tracker (`_ShellTracker`). Closes the bar, as a
    success only when the scatter did not fail.
    """

    def __init__(self, args, label, stats_kind, workers, progress=None):
        """With `progress` (a run's display) the bars go on it; without, the scatter opens a display of its own."""
        self.args, self.label, self.stats_kind, self.workers = args, label, stats_kind, workers
        self.bar = self.tracker = None
        self.progress = progress        # a run's display, which is not this scatter's to open or close
        self._display = None if progress is not None else run_common._generation_progress()

    def __enter__(self):
        """Opens the scatter's own display, if it has one, and sends the console's lines through it."""
        if self._display is not None:
            self.progress = self._display.__enter__()
            log.set_console(self.progress.console)
        return self

    def open(self, shape):
        """The scatter's shape is known: its bar, over the tasks' summed weights, and the tracker that moves it."""
        # PERF.33: the bar starts from the stars a second this server recorded for this many workers.
        prior = run_common._generation_stats(self.args).pool_rate(self.stats_kind, self.workers)
        self.bar = steps.Step(self.label, self.stats_kind, max(sum(shape.weights.values()), 1.0), args=self.args,
                              progress=self.progress, workers=self.workers, percent=True, record=False,
                              prior=prior).__enter__()
        self.tracker = _ShellTracker(self.progress, self.label, shape.weights, prior=prior, bar=self.bar,
                                     sizes=shape.sizes, names=shape.names)

    def __exit__(self, exc_type, exc, traceback):
        """Closes the bar (a success when nothing was raised) and the scatter's own display, if it has one."""
        if self._display is None:
            if self.bar is not None:
                self.bar.close(success=exc_type is None)
            return False
        try:
            if self.bar is not None:
                self.bar.close(success=exc_type is None)
        finally:
            log.reset_console()
            suppressed = self._display.__exit__(exc_type, exc, traceback)
        return suppressed


class _ScatterTally:
    """What a shell scatter adds up as its tasks finish: the stars written per population, the shells that drew
    some and the stars with companions. The speed of each task is the executor's to record (`stages.record_unit_samples`, from the `samples` its unit reports)."""

    def __init__(self, label, shape, tracker):
        """Nothing counted yet; `tracker` (`_ShellTracker`) is told as each task finishes."""
        self.label, self.shape, self.tracker = label, shape, tracker
        self.counts = {population: 0 for population in brightStars.POPULATIONS}
        self.drew = set()
        self.systems = 0

    def on_done_for(self, key):
        """What to do with the result of task `key` (`task_done`)."""
        shape, chunk = self.shape, self.shape.tasks[key]

        def task_done(result):
            """Logs what the task added, by kind, adds its counts up and tells the tracker it is done."""
            task_counts = result["counts"]
            types = collections.Counter({(name, plural): count for name, plural, count in result["types"]})
            note = _unit_note(key + 1, len(shape.tasks), shape.expected_of(key))
            if key in shape.component_parts:
                if sum(types.values()):
                    log.normal(f"{self.label}, {shape.names[key]}{note}: added {sum(types.values()):,} stars: "
                               f"{describe_types(types)}.")
            else:
                _log_shell_range(self.label, chunk, types, note)
            for population, count in task_counts.items():
                self.counts[population] += count
            self.systems += result.get("systems", 0)
            self.tracker.task_done(key)
            for shell_index, shell_stars in result["shells"]:
                if shell_stars:
                    self.drew.add(shell_index)
        return task_done

    def finish(self):
        """Says where the stars landed and notes the stage; returns the stars written per population."""
        # Every shell is walked, but only the ones that drew a star count as holding any (GEN.79).
        shells = sum(self.shape.sizes.values())
        if self.drew:
            log.normal(f"{self.label}: stars landed in {len(self.drew):,} of {shells:,} shells "
                       f"(shells {min(self.drew)} to {max(self.drew)}); {self.systems:,} of them have companions.")
        else:
            log.normal(f"{self.label}: no stars landed in any of the {shells:,} shells.")
        stages.note(shells=shells, shells_modified=len(self.drew), objects=sum(self.counts.values()))
        return self.counts


STATS_KIND_OF_STAGE = {"mass": "scatter-mass", "luminosity": "scatter-bright", "band": "scatter-bright"}
"""dict: The speed stats kind of the tasks of each shell scatter (PERF.10)."""


def _task_density(shape, key):
    """The density a shell scatter task's speed is recorded under: the stars it was expected to draw over what a
    standard sector at density 1 holds in its cells, scaled to the pass's share of the stars (PERF.53)."""
    chunk = shape.tasks[key]
    cells = _cells_in([(shell, high) for shell, high, _weight in chunk])
    wanted = sum(shape.expected[shell] for shell, _high, _weight in chunk)
    return wanted / (shape.e_value * shape.band_share * cells) if shape.band_share and cells else 0.0


def _mysql_config_of(params):
    """The `MySQLConfig` a command's params name (`wrapper.database_args`; the password is this process's settings')."""
    named = params["database"]
    return store.MySQLConfig(host=named["host"], port=named["port"], user=named["user"], database=named["database"])


def _expansion(mysql_config, skeleton, extents, skip, min_luminosity_sol, max_luminosity_sol, mass_range, tiered, seed,
               stage, extra=None):
    """
    A shell scatter's stage cut into its units (`_ScatterShape`, `static_shell_chunks`): the same at any worker count,
    from the galaxy and the pass's limits alone. `skip` is the sectors the pass leaves out; `stage` names the pass
    (`STATS_KIND_OF_STAGE`); `extra` is added to the stage's JSON summary.

    Returns:
        commands.Expansion: A unit per task, its cost the task's expected stars, and the shape as JSON.
    """
    fractions, band_share = _band_fractions(tiered, min_luminosity_sol, max_luminosity_sol, mass_range, skeleton.shape)
    components = _galaxy_components(mysql_config)
    shape = _plan_shape(skeleton, extents, fractions, band_share, components, tiered)
    drawing = _ScatterPass(skeleton, skip, min_luminosity_sol, max_luminosity_sol, seed, mass_range, tiered, components)
    kind = STATS_KIND_OF_STAGE[stage]
    units = []
    for key in shape.tasks:
        unit = drawing.unit_args(shape, key, mysql_config)
        # PERF.53: a special task (the far shells, a component) is no run of shells, so its speed is not recorded under the stage's kind
        unit["speed"] = None if key in shape.special_keys else {"kind": kind, "density": _task_density(shape, key)}
        units.append((unit, shape.weights[key]))
    return commands.Expansion(units, {**shape.to_json(), "stats_kind": kind, "row_totals": {"shells": sum(shape.sizes.values())},
                                      **(extra or {})})


def _stored_galaxy(conn):
    """`(skeleton, extents, filled)` of the stored galaxy, for a shell scatter.

    Raises:
        RuntimeError: The skeleton was never built.
    """
    skeleton = store.get_galaxy_shape(conn)
    if skeleton is None:
        raise RuntimeError("The galaxy's skeleton has never been built -- run 'planetgen plan' first.")
    return skeleton, _outline(conn), store.filled_sector_addresses(conn)


def _scatter_facts(params, limits):
    """What a bright-star pass's plan says about the scatter it belongs to, for the log the followers write (`_BrightStarBook.begin`):
    the mass limit, the seed and the limits line, which were worked out when the stage opened (PERF.212)."""
    return {"mass_limit_sol": params["mass_limit_sol"], "seed": params["seed"], "limits_text": _limits_text(limits)}


def expand_scatter_mass(params):
    """
    The `scatter-mass` command's stage cut into its units (PERF.118): the massive-star pass over the stored galaxy,
    a unit per run of shells (`static_shell_chunks`, the same at any worker count), from `params` and the database
    alone, so the same params and galaxy give the same units.

    Args:
        params (dict): `database` (`wrapper.database_args`), `min_luminosity_sol` (the baseline luminosity floor),
            `mass_limit_sol` (the stellar mass limit) and `seed` (the pass's).

    Returns:
        commands.Expansion: The units, and the `_ScatterShape` as JSON.
    """
    mysql_config = _mysql_config_of(params)
    conn = store.get_connection(mysql_config)
    try:
        skeleton, extents, filled = _stored_galaxy(conn)
    finally:
        conn.close()
    limits = scatter_limits.ScatterLimits.of(skeleton, params["min_luminosity_sol"], params["mass_limit_sol"])
    floor = starPopulation.MASS_PASS_MIN_LUMINOSITY_SOL
    return _expansion(mysql_config, skeleton, extents, filled, floor, None, None,
                      scatter_limits.mass_pass(limits, floor), params["seed"], "mass",
                      {"filled": len(filled), **_scatter_facts(params, limits)})


def expand_scatter_luminosity(params):
    """
    The `scatter-luminosity` command's stage cut into its units (PERF.106): the luminosity pass (GEN.185 pass 4):
    every star born lighter than the mass limit and at least the luminosity floor bright, in the sectors that are
    neither filled nor marked by the mass pass (a sector holding a mass-pass star that bright already has one). The
    marks are read here, when the stage starts, between the passes, while the table holds only the mass pass's stars.

    Args:
        params (dict): `database` (`wrapper.database_args`), `min_luminosity_sol` (the baseline luminosity floor),
            `mass_limit_sol` (the stellar mass limit) and `seed` (the pass's).

    Returns:
        commands.Expansion: The units, and the `_ScatterShape` as JSON with `marked`, the sectors left out as marked.
    """
    mysql_config = _mysql_config_of(params)
    conn = store.get_connection(mysql_config)
    try:
        skeleton, extents, filled = _stored_galaxy(conn)
        limits = scatter_limits.ScatterLimits.of(skeleton, params["min_luminosity_sol"], params["mass_limit_sol"])
        marked = store.bright_star_marked_addresses(conn, limits)
    finally:
        conn.close()
    return _expansion(mysql_config, skeleton, extents, set(filled) | marked, params["min_luminosity_sol"], None, None,
                      scatter_limits.luminosity_pass(limits), params["seed"], "luminosity",
                      {"marked": len(marked), "filled": len(filled), **_scatter_facts(params, limits)})


def expand_scatter_band(params):
    """
    The `scatter-band` command's stage cut into its units (PERF.106): the band of bright stars from the new level up
    to the stored one (`planetgen scatter --band --down-to`), each tier from its new floor up to its old one, in the sectors that
    are neither filled nor backfilled to their own level.

    Args:
        params (dict): `database` (`wrapper.database_args`), `target_luminosity_sol` (the new level),
            `current_luminosity_sol` (the stored one), `mass_limit_sol` (the stored mass limit, or `None`) and `seed`.

    Returns:
        commands.Expansion: The units, and the `_ScatterShape` as JSON with `own`, the backfilled sectors left out.
    """
    mysql_config = _mysql_config_of(params)
    mass_limit = params["mass_limit_sol"]
    conn = store.get_connection(mysql_config)
    try:
        skeleton, extents, filled = _stored_galaxy(conn)
        own = store.sector_bright_level_keys(conn)
    finally:
        conn.close()
    older = scatter_limits.ScatterLimits.of(skeleton, params["current_luminosity_sol"], mass_limit)
    newer = scatter_limits.ScatterLimits.of(skeleton, params["target_luminosity_sol"], mass_limit)
    return _expansion(mysql_config, skeleton, extents, set(filled) | set(own), params["target_luminosity_sol"],
                      params["current_luminosity_sol"], None if mass_limit is None else (None, mass_limit),
                      scatter_limits.band_pass(newer, older), params["seed"], "band", {"own": len(own)})


class ScatterFollower(followed.Follower):
    """
    A shell scatter pass (PERF.97, PERF.106, PERF.118) as a stage of a run: the wrapper selects the stage's command
    (`scatter-mass`, `scatter-luminosity` or `scatter-band`) from the run's steps, cuts the pass into units (the
    command's `expand`) and queues them, and this process follows the units' results and progress with the same bar
    as the other scatters until all are done. `--workers` (or `PLANETGEN_WORKERS`) is how many workers the run starts,
    one included.

    Args:
        key (str): The stage (`mass`, `luminosity` or `band`).
        params (dict): What the command's expansion and hooks read besides the database (`expand_scatter_mass` and the
            others, `conclude_scatter_pass`).
        seed (int or None): The pass's seed; `None` when it comes with the params' deferred settings (PERF.212).
        book (_BrightStarBook, optional): The scatter the pass is one of, which says its limits and adds it up.
        last (bool): Whether the pass is the scatter's last, which sums it up.
        own_row (bool): Whether the pass is the whole stage, so the unit that completes it stores the stage's row; false
            when the starter still does more inside the stage (the band tops up backfilled sectors), so the starter
            stores the row for all of it.

    Attributes:
        counts (dict): Stars written per population, once the pass is done.
    """

    def __init__(self, args, key, label, params, seed, book=None, last=False, own_row=True):
        """Nothing is known of the pass until its stage is cut (`on_plan`)."""
        super().__init__(args)
        self.key, self.label, self.own_row = key, label, own_row
        self._params, self._seed, self.book, self.last = params, seed, book, last
        self.counts = None
        self.shape = self.tally = self.bars = None

    def params(self):
        """The command's params, with the seed when the follower was given one."""
        return {**self._params, **({} if self._seed is None else {"seed": self._seed})}

    def on_plan(self, plan):
        """The pass is cut: the scatter's limits (on its first pass), the marked sectors and the pass's line are said, and
        its bar, tracker and tally are opened."""
        detail = plan["detail"]
        if self.book is not None:
            self.book.begin(detail)
        self.shape = _ScatterShape.from_json(detail)
        if detail.get("marked") is not None:
            log.normal(f"{detail['marked']:,} sectors hold a star born at their band's mass limit or more "
                       "and at least its luminosity floor bright; the luminosity pass skips them.")
        log.normal(self.shape.log_line(self.label))
        self.bars = self.hold(_ShellBars(self.args, self.label, STATS_KIND_OF_STAGE[self.key], self.workers,
                                         progress=self.progress))
        self.bars.open(self.shape)
        self.tally = _ScatterTally(self.label, self.shape, self.bars.tracker)

    def on_result(self, unit, result):
        """A unit is back: the tally logs and counts it."""
        self.tally.on_done_for(unit)(result)

    def on_progress(self, unit, done, estimate):
        """A unit still drawing reports its stars: the tracker moves the bars."""
        self.bars.tracker.task_progress(unit, done, estimate)

    def on_done(self, conclusion):
        """The pass is done: its stars are counted, and the scatter is summed up after its last pass."""
        self.counts = self.tally.finish()
        if self.book is not None and self.last:
            self.book.log()


def _scatter_on_queue(args, key, label, params, seed, own_row=True):
    """A shell scatter pass as a run of its own (`ScatterFollower`). Returns the stars written per population."""
    return followed.run_planned(args, planned_scatter(args, key, label, params, seed, own_row))


def planned_scatter(args, key, label, params, seed, own_row=True):
    """A shell scatter pass as a `followed.Planned`; its result is the stars written per population."""
    follower = ScatterFollower(args, key, label, params, seed, own_row=own_row)
    return followed.Planned([follower], label, lambda: follower.counts, seed=seed)


def add_bright_star_band(args):
    """
    Lowers the galaxy's star-fill level to `--down-to`:
    keeps every bright star already placed and scatters only the band from
    the new level up to (not including) the stored one, then stores the new
    level. Sectors already filled are left out: their own systems were
    drawn below the old level, so they already hold stars that bright.
    A sector a backfill took to its own level (GEN.44) is left out of the
    shell scatter too and gets only what it lacks, sector by sector, and a
    band an earlier run left unfinished is removed first (GEN.32).

    Returns:
        dict or None: `counts` (per population), `total`, `elapsed_s`,
            `from_luminosity_sol` and `to_luminosity_sol`; `None` when there
            was nothing to do (no scatter yet, or the level asked for is not
            below the current one).

    Raises:
        RuntimeError: The galaxy's skeleton was never built.
    """
    mysql_config = store.mysql_config_from_args(args)
    target = float(args.down_to)
    conn = store.get_connection(mysql_config)
    try:
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            raise RuntimeError("The galaxy's skeleton has never been built -- run 'planetgen plan' first.")
        settings = store.bright_star_scatter_settings(conn)
        mass_limit = store.bright_star_mass_limit(conn)
        if settings is None:
            log.normal("No bright stars are scattered yet, so there is no level to go below. Run "
                       f"'planetgen scatter --luminosity --bright-star-min-luminosity {target:g}' instead.")
            return None
        current, first_seed = float(settings[0]), settings[1]
        # GEN.333: each tier's floor moves with the baseline unless it was set, so each band goes from its tier's new
        # floor up to its old one, and a tier whose floor does not fall adds nothing.
        older = scatter_limits.ScatterLimits.of(skeleton, current, mass_limit)
        newer = scatter_limits.ScatterLimits.of(skeleton, target, mass_limit)
        if target >= current:
            log.normal(f"Nothing to add: every star of {current:g} L_sun or more is already placed, "
                       f"and {target:g} is not below that.")
            return None
        filled = store.filled_sector_addresses(conn)
        # Sectors a backfill took to their own level (GEN.44) already hold
        # part of the band: the shell scatter leaves them out and each gets
        # only what it lacks below its level, sector by sector.
        own = store.sector_bright_level_keys(conn)
        skip = set(filled) | set(own)
        # GEN.32: a band run that stopped part way left the band in the
        # shells it finished; this run draws the whole band again, so it
        # starts from none of it.
        stale = store.delete_unfinished_band(conn, older, skip)
        conn.commit()
        if stale:
            log.normal(f"Removed {stale:,} bright stars an unfinished earlier run left below {current:g} L_sun.")
        seed = _bright_star_seed(skeleton, f"band/{target:g}-{current:g}")
        log.normal(f"Adding the bright stars from {target:g} up to {current:g} L_sun"
                   + (f", leaving out {len(filled):,} filled sectors" if filled else "")
                   + (f" and {len(own):,} backfilled sectors" if own else "") + ".")
        t0 = time.perf_counter()
        counts = _scatter_on_queue(args, "band", f"Bright stars {target:g}-{current:g} L_sun", {
            "target_luminosity_sol": target, "current_luminosity_sol": current,
            "mass_limit_sol": None if mass_limit is None else float(mass_limit)}, seed, own_row=False)
        floors = {address: newer.level_at(address[0], address[1]) for address in own}
        topped = sorted(address for address, level in own.items() if address not in filled and level > floors[address]
                        and floors[address] < older.level_at(address[0], address[1]))
        if topped:
            # Its own bar and ETA, like the backfill's (ADM.26): the web
            # page shows the progress file, and this phase can take minutes.
            with run_common._generation_progress() as progress:
                log.set_console(progress.console)
                try:
                    with steps.Step("Topping up backfilled sectors", "topup", len(topped), args=args,
                                    progress=progress) as bar:
                        topped_shells = {}
                        _sectors, stars = _draw_sector_bands(
                            conn, skeleton, topped, floors, older, first_seed,
                            ceiling_cap={address: older.level_at(address[0], address[1]) for address in topped},
                            counts=counts, shells=topped_shells, on_sector=bar.advance)
                finally:
                    log.reset_console()
            log_shells("Topping up backfilled sectors", topped_shells)
            log.normal(f"Topped up {len(topped):,} backfilled sectors with {stars:,} bright stars.")
        # The first scatter's seed stays: it names the galaxy's scatter.
        store.record_bright_star_scatter(conn, target, first_seed)
        store.record_scatter_epoch(conn, "band", getattr(args, "generation_run_id", None))
        conn.commit()
    finally:
        conn.close()
    elapsed = time.perf_counter() - t0
    total = sum(counts.values())
    log.normal(
        f"Added {total:,} bright stars ({target:g} to {current:g} L_sun) in {format_duration_seconds(elapsed)}: "
        + ", ".join(f"{count:,} {population}" for population, count in counts.items())
        + f". The star-fill level is now {target:g} L_sun."
    )
    log.debug("Bright-star band: %s stars, seed %s, %g to %g L_sun.", total, seed, target, current)
    return {"counts": counts, "total": total, "elapsed_s": elapsed,
            "from_luminosity_sol": current, "to_luminosity_sol": target}


def scatter_shells_pieces(unit_args, cursor):
    """
    The `pieces` of the shell scatters (`scatter-mass`, `scatter-luminosity`, `scatter-band`; OPS.198): one piece for each shell of the unit's run, then the faint shells far out drawn
    together (GEN.322, `far`) and the clusters' and satellites' stars (GEN.324, `component_parts`), in the order the unit has always drawn and written them, so the rows land in the
    same order. A piece is `{"run": "shell", "shell": index, "high": high band}`, `{"run": "far", "first": ..., "last": ...}` or `{"run": "components"}`.
    """
    pieces = [{"run": "shell", "shell": shell, "high": high} for shell, high in unit_args["shells"]]
    if unit_args.get("far"):
        pieces.append({"run": "far", "first": unit_args["far"][0], "last": unit_args["far"][1]})
    if unit_args.get("component_parts"):
        pieces.append({"run": "components"})
    return pieces[cursor:]


def scatter_shells_do(unit_args, piece, ctx):
    """
    One piece of a shell scatter (OPS.198): draws the shell, the far shells or the components' stars (`brightStars.scatter_shell`, `scatter_far`, `componentPass.scatter_stars`; each has its
    own random stream, so the pieces are independent) and writes its rows in batches of 10,000 (`scatterCompanions.write_once`: a batch an earlier try of the piece wrote is not
    written again, OPS.264; a deadlock rolls the batch back and the engine runs the unit again), then
    `ctx.commit()`. The galaxy's shape, its components and the pass's tiers are read once for the unit (`ctx.kept`). The second level counts the stars drawn against the shell's expected number.

    Returns:
        dict: `counts` (stars written per population), `types` (`[label, plural, count]` triples), `shells` (`[shell_index, stars]` pairs, one for a shell and the far shells' and
            components' one for each shell they landed in), `systems` (the stars written with members) and `seconds` the piece took.
    """
    started = time.monotonic()
    skeleton = ctx.kept("skeleton", lambda: store.get_galaxy_shape(ctx.db))
    mass_range = unit_args.get("mass_range")
    mass_range = None if mass_range is None else tuple(mass_range)
    tiered = ctx.kept("tiered", lambda: scatter_limits.tiered_from_json(unit_args.get("tiered"), skeleton))
    skip = ctx.kept("skip", lambda: {tuple(address) for address in unit_args["skip"]})
    expected_by_shell = {shell: expected for shell, expected in unit_args["expected_by_shell"]}
    shape, edge_pc, expected = skeleton.shape, skeleton.edge_pc, skeleton.expected_system_count_at_density_1
    min_luminosity, max_luminosity, seed = unit_args["min_luminosity_sol"], unit_args.get("max_luminosity_sol"), unit_args["seed"]
    drawn_so_far = [0]

    def progress(done, estimate):
        """The shell's draw has made `done` stars: the second-level count moves by the new ones."""
        ctx.advance(done - drawn_so_far[0])
        drawn_so_far[0] = done

    if piece["run"] == "shell":
        key = piece["shell"]
        rows = brightStars.scatter_shell(shape, key, piece["high"], edge_pc, expected, min_luminosity, seed, skip_addresses=skip, max_luminosity_sol=max_luminosity,
                                         on_progress=progress, mass_range=mass_range, tiered=tiered, reach=unit_args.get("reach", False))
    elif piece["run"] == "far":
        key = piece["first"]       # GEN.322: the faint shells far out, drawn together
        rows = brightStars.scatter_far(shape, piece["first"], piece["last"], edge_pc, expected, min_luminosity, seed, skip_addresses=skip, max_luminosity_sol=max_luminosity,
                                       on_progress=progress, mass_range=mass_range, tiered=tiered)
    else:
        key = COMPONENT_TASK_SHELL       # GEN.324: the clusters' and satellites' stars (`component_pass`)
        components = ctx.kept("components", lambda: _galaxy_components(ctx.config))
        fractions, pass_bands = brightStars.pass_of(tiered, min_luminosity, max_luminosity, mass_range)
        these, slices = componentPass.chosen(components, unit_args["component_parts"])
        rows = itertools.chain(componentPass.scatter_stars(these, edge_pc, seed, fractions, pass_bands, tiered=tiered, skip_addresses=skip, slices=slices),
                               componentPass.scatter_blue_stragglers(these, edge_pc, seed, skip_addresses=skip, slices=slices))
    ctx.step(f"Stars of {'the components' if key == COMPONENT_TASK_SHELL else 'shell ' + format(key, ',')}", expected_by_shell.get(key))
    counts = {population: 0 for population in brightStars.POPULATIONS}
    types = collections.Counter()
    landed = collections.Counter()
    systems = 0
    batch = []
    epoch = scatterCompanions.default_epoch_unix(ctx.db)
    drawn = 0
    for row in rows:
        counts[row[6]] += 1
        types[star_label(row[7], row[8])] += 1
        drawn += 1
        if key == COMPONENT_TASK_SHELL and drawn % COMPONENT_REPORT_ROWS == 0:
            ctx.advance(COMPONENT_REPORT_ROWS)      # a component's stars come one at a time, no shell's progress call
        landed[row[0]] += 1
        batch.append(row)
        if len(batch) >= 10000:
            systems += scatterCompanions.write_once(ctx.db, scatterCompanions.insert_bright_stars, batch, epoch, label=f"{unit_args['key']} scatter").systems
            batch = []
    if batch:
        systems += scatterCompanions.write_once(ctx.db, scatterCompanions.insert_bright_stars, batch, epoch, label=f"{unit_args['key']} scatter").systems
    ctx.commit()
    if piece["run"] == "far" or key == COMPONENT_TASK_SHELL:
        per_shell = [[shell, stars] for shell, stars in sorted(landed.items())]
    else:
        per_shell = [[key, drawn]]
    return {"counts": counts, "types": [[label, plural, count] for (label, plural), count in types.items()], "shells": per_shell, "systems": systems,
            "seconds": time.monotonic() - started}


def scatter_shells_gather(unit_args, results, ctx):
    """
    The result of a shell scatter unit (OPS.198), the result the stage's follower reads: the pieces' counts, types, shells and systems added up in the order
    the pieces ran, `seconds` the unit took, the speed `samples` (PERF.53) and the `row` of the stage's statistics.
    """
    counts = {population: 0 for population in brightStars.POPULATIONS}
    types = collections.Counter()
    shells, systems, seconds = [], 0, 0.0
    for result in results:
        for population, count in result["counts"].items():
            counts[population] += count
        for label, plural, count in result["types"]:
            types[(label, plural)] += count
        shells.extend(result["shells"])
        systems += result["systems"]
        seconds += result["seconds"]
    stars = sum(counts.values())
    speed = unit_args.get("speed")
    return {"counts": counts, "types": [[label, plural, count] for (label, plural), count in types.items()], "shells": shells, "systems": systems, "seconds": seconds,
            "samples": ([{"kind": speed["kind"], "density": speed["density"], "seconds": seconds, "systems": stars, "stars": stars}]
                        if speed is not None and stars else []),        # PERF.53: no star, no time per star
            "row": {"objects": stars, "touched": sorted({shell for shell, shell_stars in shells if shell_stars})}}


def _phenomenon_scatter_seed(skeleton):
    """
    The 63-bit seed of the phenomenon scatter (GEN.100): the top 63 bits of
    the unit seed `phenomenon-scatter:scatter` (GEN.39), since
    `galaxy_shape.phenomenon_scatter_seed` is a `BIGINT UNSIGNED`. A galaxy
    with no seed draws one from the stream draws come from (`util.draw`:
    the unit's, else the run's).
    """
    if skeleton.galaxy_seed is None:
        return draw.getrandbits(63)
    return galaxySeed.short_seed(skeleton.galaxy_seed, "phenomenon-scatter", "scatter")


def _stellar_mass_limit(args, conn):
    """The stellar mass limit (GEN.167, GEN.183, GEN.195): `--phenomenon-min-mass`,
    else the one already stored with the star scatter, else
    `tuning.PHENOMENON_MIN_MASS_SOLAR`. It governs stars only."""
    value = getattr(args, "phenomenon_min_mass", None)
    if value is None:
        value = store.bright_star_mass_limit(conn)
    return float(program_constants.PHENOMENON_MIN_MASS_SOLAR if value is None else value)


def _compact_mass_limit(args, conn):
    """The lowest mass of a neutron star or black hole the phenomena scatter
    places (GEN.195): `--compact-min-mass` when it is a number, the stellar
    mass limit for "star". Left out, it follows a `--phenomenon-min-mass` given
    in the same run, else keeps the cut already stored with the galaxy, else
    is the stellar limit."""
    value = getattr(args, "compact_min_mass", None)
    if value == program_constants.COMPACT_MIN_MASS_STAR:
        return _stellar_mass_limit(args, conn)
    if value is not None:
        return float(value)
    if getattr(args, "phenomenon_min_mass", None) is None:
        stored = store.phenomenon_scatter_settings(conn)
        if stored is not None and stored[1] is not None:
            return float(stored[1])
    return _stellar_mass_limit(args, conn)


def _log_phenomena_shells(shells, counts, unit=""):
    """One line saying how many phenomena a run of shells was given, by kind, as `_log_shell_range` does for stars;
    nothing for a run that drew none."""
    total = sum(counts.values())
    if total:
        log.normal(f"Phenomena, shell{'s' if len(shells) > 1 else ''} {_shell_names(shells)}{unit}: placed {total:,} phenomena: "
                   + ", ".join(f"{count:,} {kind}" for kind, count in sorted(counts.items())) + ".")


@dataclasses.dataclass
class _PhenomenaShape:
    """
    How the phenomenon scatter is cut (`_plan_phenomena`): the tasks (`tasks`, unit -> its `(shell_index, high_band,
    weight)` rows), each one's expected work (`weights`), the `far` task that draws the faint shells far out together
    (`(key, first shell, last shell)`, GEN.323), the components' tasks (GEN.324; `component_parts`: task -> the
    `[kind, name, slice, slices]` lists of `component_pass.parts`), whether each shell also draws its part beyond the
    outline (`reach`) and the totals the log and the bar count. It travels as JSON.
    """

    tasks: dict
    weights: dict
    far: tuple = None
    component_parts: dict = dataclasses.field(default_factory=dict)
    reach: bool = False
    shell_total: int = 0
    expected_rows: float = 0.0
    expected: dict = dataclasses.field(default_factory=dict)

    def expected_of(self, key):
        """The phenomena a task is expected to place: its rows, not the bar's weight (which adds a cost per band)."""
        return self.expected[key]

    @property
    def far_key(self):
        """The key of the far shells' task, or `None` when there is none."""
        return None if self.far is None else self.far[0]

    def shells_of(self, key):
        """A task's shells as the `(shell, high, weight)` rows `_shell_names` reads."""
        if key in self.component_parts:
            return []
        if key == self.far_key:
            return [(shell, -1, 0.0) for shell in range(self.far[1], self.far[2] + 1)]
        return self.tasks[key]

    def to_json(self):
        """The shape as plain JSON, the tasks' parts as lists in key order, for the stage's detail."""
        order = range(len(self.tasks))
        return {"tasks": [[list(row) for row in self.tasks[key]] for key in order],
                "weights": [self.weights[key] for key in order], "far": None if self.far is None else list(self.far),
                "component_parts": [[key, parts] for key, parts in self.component_parts.items()], "reach": self.reach, "shell_total": self.shell_total,
                "expected_rows": self.expected_rows, "expected": [self.expected[key] for key in order]}

    @classmethod
    def from_json(cls, data):
        """The shape `to_json` wrote, with its dicts keyed again."""
        order = range(len(data["tasks"]))
        return cls(tasks={key: [tuple(row) for row in data["tasks"][key]] for key in order},
                   weights={key: data["weights"][key] for key in order},
                   far=None if data["far"] is None else tuple(data["far"]),
                   component_parts={key: parts for key, parts in data["component_parts"]},
                   reach=data["reach"], shell_total=data["shell_total"], expected_rows=data["expected_rows"],
                   expected={key: data["expected"][key] for key in order})


def _plan_phenomena(skeleton, extents, galaxy_components, min_mass_solar):
    """
    Cuts the phenomenon scatter into tasks (`_PhenomenaShape`), the same at any worker count (`static_shell_chunks`).
    GEN.323: the pass covers the grid's whole reach, as the stars' does (GEN.322): the outline's shells also draw their
    bands beyond it, the shells past the outline one by one while they hold objects to speak of, and the faint ones
    further out together, as one task. GEN.324: the clusters' and satellites' phenomena are one more task.
    `min_mass_solar` is a mass or the scatter's cuts by place (`phenomenon_cuts.Cuts`, GEN.377), as the estimates take it.
    """
    e_value = skeleton.expected_system_count_at_density_1
    outer_shell = max((shell for shell, _high in extents), default=0)
    reach_on = program_constants.SCATTER_COVERS_REACH
    reach_shell = getattr(skeleton, "reach_shell_index", None) if reach_on else None
    reach_shell = outer_shell if reach_shell is None else max(reach_shell, outer_shell)
    first_far, beyond_shells, estimates = reach_shell + 1, [], {}
    if reach_on:
        first_far, _means = phenomenon_reach.far_shells(
            skeleton.shape, outer_shell + 1, reach_shell, skeleton.edge_pc, e_value, min_mass_solar)
        beyond_shells = [(shell, -1) for shell in range(outer_shell + 1, first_far)]
        estimates = phenomenon_reach.reach_estimates(
            skeleton.shape, list(extents) + beyond_shells, skeleton.edge_pc, e_value, min_mass_solar)
    rows, rows_of_shell = [], {}
    expected_rows = 0.0     # the rows expected, not the bar's weight (that adds a cost per band, GEN.397)
    for shell, high in list(extents) + beyond_shells:
        weight = shell_rows = 0.0
        if high >= 0:
            shell_rows = phenomenon_scatter.shell_expected(skeleton.shape, shell, high, skeleton.edge_pc, e_value,
                                                           min_mass_solar)
            weight = shell_rows + brightStars.BAND_WEIGHT_STARS * (2 * high + 1)
        if reach_on:
            shell_rows += estimates[shell][0]
            weight += estimates[shell][0] + brightStars.OBJECT_FIRST_BAND_WEIGHT_STARS * estimates[shell][1]
        expected_rows += shell_rows
        rows_of_shell[shell] = shell_rows
        rows.append((shell, high, weight))
    tasks = dict(enumerate(static_shell_chunks(rows)))
    weights = {key: sum(row[2] for row in chunk) for key, chunk in tasks.items()}
    expected = {key: sum(rows_of_shell[row[0]] for row in chunk) for key, chunk in tasks.items()}
    far = None
    if reach_on and first_far <= reach_shell:
        far = (len(tasks), first_far, reach_shell)
        far_weight = phenomenon_reach.far_expected(
            skeleton.shape, first_far, reach_shell, skeleton.edge_pc, e_value, min_mass_solar)
        expected_rows += far_weight
        tasks[far[0]] = [(first_far, reach_shell, far_weight)]
        weights[far[0]] = far_weight + brightStars.OBJECT_FIRST_BAND_WEIGHT_STARS
        expected[far[0]] = far_weight
    component_parts = {}
    if galaxy_components:
        cut = componentPass.parts([(component, componentPass.expected_phenomena(component, min_mass_solar))
                                   for component in galaxy_components], componentPass.PHENOMENON_SLICE_ROWS)
        for task_weight, task_parts in cut:
            key = len(tasks)
            component_parts[key] = task_parts
            expected_rows += task_weight
            tasks[key] = [(COMPONENT_TASK_SHELL, COMPONENT_TASK_SHELL, task_weight)]
            weights[key] = task_weight + brightStars.OBJECT_FIRST_BAND_WEIGHT_STARS
            expected[key] = task_weight
    shell_total = len(extents) + len(beyond_shells) + (0 if far is None else reach_shell - first_far + 1)
    return _PhenomenaShape(tasks, weights, far, component_parts, reach_on, shell_total, expected_rows, expected)


def expand_scatter_phenomena(params):
    """
    The `scatter-phenomena` command's stage cut into its units (PERF.106): the shells of the phenomenon scatter
    (neutron stars, black holes, planetary nebulae, supernova remnants, hypervelocity stars, and the clusters' and
    satellites' own), a unit per run of shells, from `params` and the stored galaxy alone. The earlier scatter is
    cleared, and the special phenomena, the nebula field and the indexes are done, around the stage, not by it.

    Args:
        params (dict): `database` (`wrapper.database_args`), `min_mass_solar` (the lowest mass of a neutron star or
            black hole placed) and `seed` (the scatter's).

    Returns:
        commands.Expansion: The units, a unit's cost its task's expected work, and the `_PhenomenaShape` as JSON.
    """
    mysql_config = _mysql_config_of(params)
    conn = store.get_connection(mysql_config)
    try:
        skeleton, extents, filled = _stored_galaxy(conn)
    finally:
        conn.close()
    cuts = phenomenonCuts.Cuts.of(skeleton, params["min_mass_solar"])
    shape = _plan_phenomena(skeleton, extents, _galaxy_components(mysql_config), cuts)
    filled_by_shell = collections.defaultdict(list)
    for address in filled:
        filled_by_shell[address[0]].append(list(address))
    units_ = []
    for key in range(len(shape.tasks)):
        special = key == shape.far_key or key in shape.component_parts
        shells = [] if special else [(shell, high) for shell, high, _weight in shape.tasks[key]]
        if key in shape.component_parts:
            skip = sorted(list(address) for address in filled)
        else:
            skip = sorted(address for shell, _high, _weight in shape.shells_of(key) for address in filled_by_shell[shell])
        units_.append(({"database": wrapper.database_args(mysql_config), "key": key, "shells": [list(pair) for pair in shells],
                        "far": None if key != shape.far_key else list(shape.far[1:]), "reach": shape.reach,
                        "component_parts": shape.component_parts.get(key), "seed": params["seed"],
                        "min_mass_solar": params["min_mass_solar"], "skip": skip, "weight": shape.weights[key]}, shape.weights[key]))
    return commands.Expansion(units_, {**shape.to_json(), "filled": len(filled), "outline_shells": len(extents),
                                       "min_mass_solar": params["min_mass_solar"], "min_mass_tiers": list(cuts.tiers),
                                       "row_totals": {"shells": shape.shell_total}})


def scatter_phenomena_pieces(unit_args, cursor):
    """
    The `pieces` of the phenomenon scatter (`scatter-phenomena`; OPS.198): one piece for each shell of the unit's run (the shell's rows, and its part beyond the outline when the scatter
    covers the reach, GEN.323), then the faint shells far out together and the clusters' and satellites' phenomena, in the order the unit has always written them. A piece is
    `{"run": "shell", "shell": index, "high": high band}`, `{"run": "far", "first": ..., "last": ...}` or `{"run": "components"}`.
    """
    pieces = [{"run": "shell", "shell": shell, "high": high} for shell, high in unit_args["shells"]]
    if unit_args.get("far"):
        pieces.append({"run": "far", "first": unit_args["far"][0], "last": unit_args["far"][1]})
    if unit_args.get("component_parts"):
        pieces.append({"run": "components"})
    return pieces[cursor:]


def scatter_phenomena_do(unit_args, piece, ctx):
    """
    One piece of the phenomenon scatter (OPS.198): draws the shell (`phenomenon_scatter.scatter_shell`, then its part beyond the outline with `phenomenon_reach.scatter_shell` when the
    scatter covers the reach, GEN.323), or the faint shells far out together (`phenomenon_reach.scatter_far`), or the components' phenomena (`componentPass.scatter_phenomena`), and writes
    the rows with their members (`scatterCompanions`) in batches of 10,000, then `ctx.commit()`. The second level counts the phenomena placed.

    Returns:
        dict: `counts` (rows written per kind), `write_seconds` (the time spent writing them, the rest being the drawing, PERF.54), `systems` and `seconds` the piece took.
    """
    started = time.monotonic()
    skeleton = ctx.kept("skeleton", lambda: store.get_galaxy_shape(ctx.db))
    skip = ctx.kept("skip", lambda: {tuple(address) for address in unit_args["skip"]})
    shape, edge_pc, expected = skeleton.shape, skeleton.edge_pc, skeleton.expected_system_count_at_density_1
    seed, min_mass = unit_args["seed"], phenomenonCuts.Cuts.of(skeleton, unit_args["min_mass_solar"])      # GEN.377: the cut of each band's tier
    runs = []
    if piece["run"] == "shell":
        shell_index, high_band = piece["shell"], piece["high"]
        runs.append(phenomenon_scatter.scatter_shell(shape, shell_index, high_band, edge_pc, expected, seed, skip_addresses=skip, min_mass_solar=min_mass)
                    if high_band >= 0 else iter(()))
        if unit_args.get("reach"):
            runs.append(phenomenon_reach.scatter_shell(shape, shell_index, high_band, edge_pc, expected, seed, skip_addresses=skip, min_mass_solar=min_mass))
        what = f"shell {shell_index:,}"
    elif piece["run"] == "far":
        runs.append(phenomenon_reach.scatter_far(shape, piece["first"], piece["last"], edge_pc, expected, seed, skip_addresses=skip, min_mass_solar=min_mass))
        what = f"the far shells {piece['first']:,} to {piece['last']:,}"
    else:
        components = ctx.kept("components", lambda: _galaxy_components(ctx.config))
        these, slices = componentPass.chosen(components, unit_args["component_parts"])
        runs.append(componentPass.scatter_phenomena(these, edge_pc, seed, skip_addresses=skip, min_mass_solar=min_mass, shape=shape, slices=slices))
        what = "the components"
    ctx.step(f"Phenomena of {what}")
    counts = {}
    write_seconds = 0.0
    systems = 0
    batch = []
    epoch = scatterCompanions.default_epoch_unix(ctx.db)
    write_rows = scatterCompanions.phenomenon_writer(shape)       # GEN.1893: the trees of the rows are drawn at their places' [Fe/H]
    placed = 0
    for rows in runs:
        for row in rows:
            label = phenomenon_scatter.class_label(row[3], row[4])
            counts[label] = counts.get(label, 0) + 1
            batch.append(row)
            placed += 1
            if placed % PHENOMENA_REPORT_ROWS == 0:
                ctx.advance(PHENOMENA_REPORT_ROWS)
            if len(batch) >= 10000:
                wrote = time.perf_counter()
                systems += scatterCompanions.write_once(ctx.db, write_rows, batch, epoch, label="Phenomenon scatter").systems
                write_seconds += time.perf_counter() - wrote
                batch = []
    wrote = time.perf_counter()
    if batch:
        systems += scatterCompanions.write_once(ctx.db, write_rows, batch, epoch, label="Phenomenon scatter").systems
    ctx.commit()
    write_seconds += time.perf_counter() - wrote
    return {"counts": counts, "write_seconds": write_seconds, "systems": systems, "seconds": time.monotonic() - started}


def scatter_phenomena_gather(unit_args, results, ctx):
    """
    The result of a phenomenon scatter unit (OPS.198), the result the stage's follower reads: the pieces' counts, write time and systems added up, `seconds` the
    unit took, the speed `samples` (PERF.54) and the `row` of the stage's statistics.
    """
    counts = {}
    write_seconds, systems, seconds = 0.0, 0, 0.0
    for result in results:
        for label, count in result["counts"].items():
            counts[label] = counts.get(label, 0) + count
        write_seconds += result["write_seconds"]
        systems += result["systems"]
        seconds += result["seconds"]
    placed = sum(counts.values())
    weight = unit_args["weight"]
    return {"counts": counts, "write_seconds": write_seconds, "systems": systems, "seconds": seconds,
            "samples": ([{"kind": "phenomena", "density": 0.0, "seconds": seconds, "systems": weight, "stars": weight},
                         {"kind": "phenomena-write", "density": 0.0, "seconds": write_seconds, "systems": weight, "stars": weight}]
                        if placed else []),
            "row": {"objects": placed, "touched": [unit_args["key"]] if placed else []}}


PHENOMENA_REPORT_ROWS = 1000
"""int: How many phenomena a phenomenon scatter piece draws between two moves of its second-level count. Defined by the program, not a physical value."""


SKELETON_NEVER_BUILT = "The galaxy's skeleton has never been built -- run 'planetgen plan' first."
"""str: What a stage that needs the plan says when the galaxy has none (said when the stage opens, PERF.203)."""

NEBULA_DRAW_KEY = "nebula-draw"
"""str: The key of the step that draws the nebula field: a step of a run of its own, not a stage the plan lists."""
NEBULA_CLEAR_KEY = "nebula-clear"
"""str: The key of the stage that empties the nebula field table before it is drawn again (`EmptyNebulaFieldFollower`)."""


def nebula_slab_cut(first, last):
    """
    The units of the nebula field for the slabs `first` to `last` (inclusive): `(first slab, slabs)` for each, a unit a
    slab for a galaxy of up to `units.MAX_UNITS` slabs and `units.coarsen`'s whole multiple of that beyond it (PERF.192),
    so a large galaxy makes bigger units, not a stage `enqueue_units` refuses. The same slabs always give the same cut.
    """
    count = last - first + 1
    per = units.coarsen(count, 1)
    return [(start, min(per, last + 1 - start)) for start in range(first, last + 1, per)]


def expand_draw_nebula_field(params):
    """
    The `draw-nebula-field` command's stage (PERF.106, DB.24): a unit per first-index slab of the field's cells (a run of
    consecutive slabs per unit in a galaxy with more than `units.MAX_UNITS` of them, PERF.192), from the stored galaxy
    alone. `detail` holds the cell edge, so a follower can name a slab's extent. A galaxy with no outline has no unit.
    """
    conn = store.get_connection(_mysql_config_of(params))
    try:
        skeleton = store.get_galaxy_shape(conn)
        extents = _outline(conn)
    finally:
        conn.close()
    if skeleton is None:
        raise RuntimeError(SKELETON_NEVER_BUILT)
    if not extents:
        return commands.Expansion([], {"cell_pc": program_constants.NEBULA_FIELD_CELL_PC, "slabs": 0})
    outer_shell = max(shell for shell, _high in extents)
    radius_pc, half_height_pc = nebulaField.field_extent_pc(skeleton.edge_pc, extents)
    edge = program_constants.NEBULA_FIELD_CELL_PC
    first, last = math.floor(-radius_pc / edge), math.floor(radius_pc / edge)
    return commands.Expansion(
        [({"database": params["database"], "i": start, "count": count, "radius_pc": radius_pc,
           "half_height_pc": half_height_pc, "edge_pc": skeleton.edge_pc, "outer_shell": outer_shell}, float(count))
         for start, count in nebula_slab_cut(first, last)],
        {"cell_pc": edge, "slabs": last - first + 1})


def draw_nebula_field_pieces(params, cursor):
    """The `pieces` of the nebula field draw (`draw-nebula-field`; OPS.198): one piece for each first-index slab of the unit (`count` consecutive ones from `i`)."""
    return list(range(params["i"], params["i"] + params["count"]))[cursor:]


def draw_nebula_field_do(params, slab, ctx):
    """
    One piece of the nebula field draw (OPS.198): the kept classes M and N clouds of one first-index slab of field cells, drawn from the galaxy's seed and shape and written to
    `nebula_field` (DB.24), then `ctx.commit()`. The second level counts the columns of cells drawn (OPS.185's `Ticker`, which a running unit reads as `ctx.advance`).

    Returns:
        dict: `written` (the rows written), `counts` (rows per class letter), `shells` (`(lowest, highest)` shell any of the clouds reaches, or `None` for a slab without clouds,
            GEN.222) and `slab` (the slab's index).
    """
    skeleton = ctx.kept("skeleton", lambda: store.get_galaxy_shape(ctx.db))
    galaxy_seed = ctx.kept("galaxy_seed", lambda: store.get_galaxy_seed(ctx.db))
    (log.normal if params["count"] > 1 else log.debug)(f"Drawing slab {slab:,} of the nebula field")      # a unit of one slab is one of many: the stage's bar carries the count
    edge_pc = params["edge_pc"]
    counts = {}
    reach = [None, None]

    def watched(rows):
        """The slab's rows as they are written, counted by class letter, with the lowest and highest shell each cloud
        reaches kept in `reach`."""
        for row in rows:
            letter = row[4]
            counts[letter] = counts.get(letter, 0) + 1
            radius_pc = ly_to_pc(row[5])
            distance = math.sqrt(row[6] ** 2 + row[7] ** 2 + row[8] ** 2)
            low = spherical.shell_index_at(max(distance - radius_pc, 0.0), edge_pc)
            high = spherical.shell_index_at(distance + radius_pc, edge_pc)
            reach[0] = low if reach[0] is None else min(reach[0], low)
            reach[1] = high if reach[1] is None else max(reach[1], high)
            yield row

    pace = Ticker(f"Nebula field, slab {slab:,}, columns of cells", say=log.debug)      # debug: a slab is one of many, the stage's bar carries the count

    def column_done(done, total):
        """`done` of the slab's `total` columns of cells are drawn: the unit is moving, and the ticker counts them."""
        # OPS.185: a slab is thousands of cells and few of them hold a cloud, so a column of cells is what the unit counts
        ctx.moving()
        pace.total = total
        pace.tick(done)

    if ctx.db.execute("SELECT 1 FROM nebula_field WHERE cell_i = ? LIMIT 1", (slab,)).fetchone() is not None:     # OPS.264: a slab drawn again after a try that wrote it takes the rows back, as the key refuses a second copy
        ctx.db.execute("DELETE FROM nebula_field WHERE cell_i = ?", (slab,))      # OPS.291: only when there are rows to take: a DELETE that matches none still gap-locks the index end and two slabs drawn at once then deadlocked at their first INSERT (MySQL 1213); one slab owns each `cell_i`, so the check cannot race
    written = store.insert_nebula_field(ctx.db, watched(nebulaField.table_rows(
        galaxy_seed, skeleton.shape, slab, params["radius_pc"], params["half_height_pc"], on_column=column_done)))
    ctx.commit()
    outer = params["outer_shell"]
    shells = None if reach[0] is None else (min(reach[0], outer), min(reach[1], outer))
    return {"written": written, "counts": counts, "shells": shells, "slab": slab}


def draw_nebula_field_gather(params, results, ctx):
    """The result of a nebula field unit (OPS.198), the result the stage's follower reads: `written`, the first `slab`, the `count` of slabs and `drawn`, a result for each slab."""
    return {"written": sum(result["written"] for result in results), "slab": params["i"], "count": params["count"], "drawn": results}


def _shell_range_text(shells):
    """`shells` (lowest, highest) as "shell 2" or "shells 1 to 3"."""
    low, high = shells
    return f"shell {low}" if low == high else f"shells {low} to {high}"


def _log_nebula_slab(i, edge_pc, result):
    """One line saying what a slab of the nebula field was given, by class, and which shells its clouds
    reach, as `_log_phenomena_shells` does for the phenomena; nothing for a slab that drew none (GEN.222)."""
    counts = result["counts"]
    total = sum(counts.values())
    if total:
        kinds = ", ".join(f"{count:,} {program_constants.NEBULA_CLASSES[letter]['name']} (class {letter})"
                          for letter, count in sorted(counts.items()))
        log.normal(f"Nebula field, slab {i} (x {i * edge_pc:,.0f} to {(i + 1) * edge_pc:,.0f} pc): {total:,} clouds"
                   f" in {_shell_range_text(result['shells'])}: {kinds}.")


class NebulaFieldFollower(followed.Follower):
    """
    The nebula field as a stage of a run (DB.24): the `draw-nebula-field` command draws every kept cloud of classes M and N
    of the galaxy's molecular cloud field from the seed, a unit per slab of field cells (a run of slabs in a large galaxy,
    PERF.192) and a piece per slab (`draw_nebula_field_pieces`), after
    the earlier table was emptied (`empty_nebula_field_do`, a stage of its own). A nebula already stored from the field is linked back to
    its row afterwards, and the Galaxy Map's nebula block totals are made again from the new field
    (`conclude_draw_nebula_field`).

    Attributes:
        written (int): The rows written.
    """

    key = NEBULA_DRAW_KEY
    label = "Nebula field"

    def __init__(self, args):
        """Nothing drawn yet; the slabs and the cell edge come with the plan."""
        super().__init__(args)
        self.written = 0
        self.slabs = self.done = 0
        self.cell_pc = None
        self.bar = None

    def params(self):
        """The run's id, which the conclude records the field's epoch under."""
        return {"run_id": getattr(self.args, "generation_run_id", None)}

    def on_plan(self, plan):
        """The stage is cut: its bar counts the slabs."""
        self.slabs, self.cell_pc = plan["detail"]["slabs"], plan["detail"]["cell_pc"]
        self.bar = self.hold(steps.Step("Drawing the nebula field", "nebula-field", max(self.slabs, 1), args=self.args,
                                        progress=self.progress, workers=self.workers))
        self.bar.update(description=f"Drawing the nebula field (0 of {self.slabs:,} slabs)")

    def on_result(self, unit, result):
        """A unit is back: a line for each of its slabs that drew clouds, and the bar moves by its slabs."""
        self.written += result["written"]
        for drawn in result["drawn"]:
            _log_nebula_slab(drawn["slab"], self.cell_pc, drawn)
        self.done += result["count"]
        self.bar.update(advance=result["count"], description=f"Drawing the nebula field ({self.done:,} of {self.slabs:,} slabs)")

    def on_done(self, conclusion):
        """The field is drawn: the clouds written and linked, and the nebula block totals made."""
        linked = conclusion["linked"]
        log.normal(f"Nebula field: {self.written:,} clouds of classes M and N"
                   + (f", {linked:,} already stored." if linked else "."))
        log.normal(f"Made {conclusion['blocks']:,} nebula block totals.")


def expand_empty_nebula_field(params):
    """The `empty-nebula-field` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def empty_nebula_field_pieces(params, cursor):
    """The pieces of the `empty-nebula-field` unit (OPS.196): a look at the galaxy and then the steps of `store.clear_nebula_field_plan`, one to a statement."""
    return [LOOK_PIECE] + [label for label, _ in store.clear_nebula_field_plan()]


def empty_nebula_field_do(params, piece, ctx):
    """
    One piece of the `empty-nebula-field` unit (OPS.123; the `prepare` of `draw-nebula-field` before it, PERF.172; one piece to a statement, OPS.196): empties the earlier table before the nebula field is
    drawn again. A galaxy with no outline has nothing to draw and nothing is emptied (PERF.203, checked here and not when the run starts, because an earlier stage of the same run may be what builds the plan).

    Raises:
        RuntimeError: The galaxy's skeleton has never been built.
    """
    if piece == LOOK_PIECE:
        if store.get_galaxy_shape(ctx.db) is None:
            raise RuntimeError(SKELETON_NEVER_BUILT)
        ctx.state["emptied"] = bool(_outline(ctx.db))
        ctx.state["nothing"] = not ctx.state["emptied"] or store.nebula_field_holds_nothing(ctx.db)
        ctx.phase(piece)
        if ctx.state["nothing"]:
            ctx.phase("No nebula field is stored, nothing to clear")
        return
    _clear_piece(ctx, piece, store.clear_nebula_field_plan)


def empty_nebula_field_gather(params, results, ctx):
    """The `empty-nebula-field` unit's result: `emptied`, whether the table was emptied (false for a galaxy with no outline)."""
    return {"emptied": ctx.state["emptied"]}


class EmptyNebulaFieldFollower(UnitBarFollower):
    """The emptying of the nebula field table as a stage of a run (OPS.123): the `empty-nebula-field` command, one unit, before the draw."""

    key = "nebula-clear"
    label = "Clear the earlier nebula field"


def conclude_draw_nebula_field(params, plan, results, seconds):
    """
    The `conclude` of the `draw-nebula-field` command (PERF.172): links the nebulae already stored from the field back to
    their rows (`store.link_nebula_field_stored`) and makes the nebula block totals of the Galaxy Map from the new field
    (MAP.172, `nebula_blocks.rebuild`).

    Returns:
        dict: `linked` (nebulae linked) and `blocks` (block totals made).
    """
    if not plan["slabs"]:
        return {"linked": 0, "blocks": 0}
    conn = store.get_connection(_mysql_config_of(params))
    try:
        store.record_scatter_epoch(conn, "nebula-field", params.get("run_id"))
        linked = store.link_nebula_field_stored(conn)
        blocks = nebula_blocks.rebuild(conn, store.get_galaxy_shape(conn).edge_pc)
        conn.commit()
    finally:
        conn.close()
    return {"linked": linked, "blocks": blocks}


MAP_LUMINOSITY_BATCH_IDS = 200_000
"""int: Ids per unit of the map luminosity fill, the size `expand_fill_map_luminosity` suggests to the queue engine's cut; a
unit writes them a piece of `MAP_LUMINOSITY_PIECE_IDS` at a time, one short statement and commit each, so readers never wait."""


def map_luminosity_sql(column="mass_solar"):
    """The SQL expression for `stellar_evolution.map_luminosity_sol` of `column`, from the same pieces."""
    clauses = []
    for piece in program_constants.MAP_MASS_LUMINOSITY_PIECES:
        value = f"{piece['coeff']!r} * POW({column}, {piece['exponent']!r})"
        if piece["max_mass_sol"] is None:
            clauses.append(f"ELSE {value}")
        else:
            clauses.append(f"WHEN {column} < {piece['max_mass_sol']!r} THEN {value}")
    return "CASE " + " ".join(clauses) + " END"


def _id_batches(top, size):
    """`(low, high)` id ranges of `size` ids covering 1 to `top`, in order: the cut of a batch fill, the same at any
    worker count."""
    return [(low, min(low + size - 1, top)) for low in range(1, top + 1, size)]


def expand_fill_map_luminosity(params):
    """The `fill-map-luminosity` command's stage (PERF.106): a unit per id range of `phenomenon_scatter`, its cost the ids it covers, cut by the queue engine (`splitter.cut`, OPS.243: the stage
    is flagged byte identical; `MAP_LUMINOSITY_BATCH_IDS` is the suggested size, a whole multiple of it past `units.MAX_UNITS` ranges, which it keeps when the profile has nothing usable); `detail` holds the
    highest id. It does not count the rows still empty: no index serves `mass_solar IS NOT NULL AND map_luminosity_sol IS NULL`,
    so the count was a read of the whole table before the first unit started (the units read the same rows, a range each, in
    parallel and under the memory gate)."""
    conn = store.get_connection(_mysql_config_of(params))
    try:
        top = int(conn.execute("SELECT COALESCE(MAX(id), 0) AS n FROM phenomenon_scatter").fetchone()["n"])
    finally:
        conn.close()
    ranges, decision = splitter.cut("fill-map-luminosity", range(1, top + 1), units.coarsen(top, MAP_LUMINOSITY_BATCH_IDS))       # OPS.243: the engine's cut, an id an item (the suggested size when the profile has nothing usable)
    return commands.Expansion(
        [({"database": params["database"], "low": ids[0], "high": ids[-1]}, float(len(ids))) for ids in ranges],
        {"top": top}, split=decision)


MAP_LUMINOSITY_PIECE_IDS = 20_000
"""int: Ids per piece of a map luminosity fill unit: one statement and one commit each, so the unit's count moves a piece at a time and a stopped unit loses at most one. Defined by the program, not a physical value."""


def fill_map_luminosity_pieces(params, cursor):
    """The `pieces` of the map luminosity fill (`fill-map-luminosity`; OPS.198): the unit's ids `low` to `high` cut into ranges of `MAP_LUMINOSITY_PIECE_IDS`, each `{"low", "high", "weight"}` (the weight is its ids)."""
    return [{"low": start, "high": min(start + MAP_LUMINOSITY_PIECE_IDS - 1, params["high"]), "weight": min(MAP_LUMINOSITY_PIECE_IDS, params["high"] - start + 1)}
            for start in range(params["low"], params["high"] + 1, MAP_LUMINOSITY_PIECE_IDS)][cursor:]       # OPS.243: a piece weighs its ids, the item the profile and the cut count in


def fill_map_luminosity_do(params, piece, ctx):
    """
    One piece of the map luminosity fill (OPS.198): `phenomenon_scatter.map_luminosity_sol` (DB.23, GEN.201) for the rows of ids `low` to `high` of the piece that have a mass and no value yet,
    one short statement and one commit, so readers never wait. It only touches rows still empty, so a stopped run carries on where it was. The values are
    `stellar_evolution.map_luminosity_sol` of the stored mass, worked out by the same pieces in SQL and stored as FLOAT, so a row agrees with the one a new scatter writes to float precision.

    Returns:
        dict: `filled`, the rows the piece filled.
    """
    low, high = piece["low"], piece["high"]
    log.debug(f"Map luminosity: ids {low:,} to {high:,}")
    # GEN.1476: the light of an unbuilt phenomenon that gets its value now is in its cell's part, so the cells are put right in the same transaction and the
    # block light stage rolls the parts up instead of making them again from every object.
    cells = [(row["shell_index"], row["band_index"], row["wedge_index"]) for row in ctx.db.execute(
        "SELECT DISTINCT shell_index, band_index, wedge_index FROM phenomenon_scatter WHERE id BETWEEN ? AND ? AND mass_solar IS NOT NULL"
        " AND map_luminosity_sol IS NULL AND built_at IS NULL", (low, high)).fetchall()]
    cursor = ctx.sql(
        f"UPDATE phenomenon_scatter SET map_luminosity_sol = {map_luminosity_sql()}"
        " WHERE id BETWEEN ? AND ? AND mass_solar IS NOT NULL AND map_luminosity_sol IS NULL",
        f"Filling the map luminosity of ids {low:,} to {high:,}", (low, high))
    if cells:
        block_lights.sync_cells(ctx.db, cells)
    ctx.commit()
    return {"filled": cursor.rowcount}


def fill_map_luminosity_gather(params, results, ctx):
    """The result of a map luminosity fill unit (OPS.198), the result the stage's follower reads: `filled`, the rows filled, and `ids`, how many ids the unit covered (for the bar)."""
    return {"filled": sum(result["filled"] for result in results), "ids": params["high"] - params["low"] + 1}


class BatchFollower(followed.Follower):
    """
    A stage of batch units over ids as a stage of a run (PERF.106, PERF.202): the wrapper selects the stage's command from
    this run's steps and cuts and queues the units, and this side follows their results with a bar of the ids they cover.
    The unit that completes the stage stores the stage's row.

    A subclass names the stage's `key`, `label`, `bar_label` and `noun` (the key of the count in a unit's result) and gives
    `plan_line(detail)`, the line to log when the stage is cut.

    Attributes:
        total (int): The sum of the units' counts.
    """

    bar_label = ""
    noun = ""

    def __init__(self, args):
        """Nothing counted yet."""
        super().__init__(args)
        self.total = 0
        self.bar = None

    def plan_line(self, detail):
        """The line to log when the stage is cut, from the expansion's `detail`: each subclass gives its own."""
        raise NotImplementedError

    def on_plan(self, plan):
        """The stage is cut: its line is logged, and its bar counts the ids up to the highest."""
        log.normal(self.plan_line(plan["detail"]))
        self.bar = self.hold(steps.Step(self.bar_label, self.key, 1, args=self.args, progress=self.progress,
                                        workers=self.workers))
        self.bar.update(total=max(plan["detail"]["top"], 1))

    def on_result(self, unit, result):
        """A unit is back: its count is added, and the bar moves by the ids it covered."""
        self.total += result[self.noun]
        self.bar.update(advance=result["ids"])


class MapLuminosityFollower(BatchFollower):
    """The map luminosity fill (`fill_map_luminosity_pieces`) as a stage of a run."""

    key = "map-luminosity"
    label = "Map luminosity"
    bar_label = "Filling the map luminosity"
    noun = "filled"

    def plan_line(self, detail):
        """The rows the fill looks at."""
        return f"Map luminosity: the scattered rows up to id {detail['top']:,} that have a mass and no value yet are filled."

    def on_done(self, conclusion):
        """Says the rows filled."""
        log.normal(f"Filled the map luminosity of {self.total:,} scattered rows.")


def fill_map_luminosity(args):
    """
    Fills `phenomenon_scatter.map_luminosity_sol` for the rows that have a mass and no value yet, on the new queue:
    the `fill-map-luminosity` command, a unit per id range (`fill_map_luminosity_pieces`), then the Galaxy Map's block light
    totals made again (`BlockLightsFollower`).

    Returns:
        int: The rows filled.
    """
    return followed.run_planned(args, planned_map_luminosity(args))


def planned_map_luminosity(args):
    """The map luminosity fill and the block lights after it as a `followed.Planned`; its result is the rows filled."""
    follower = MapLuminosityFollower(args)
    return followed.Planned([follower, BlockLightsFollower(args)], "Map luminosity", lambda: follower.total)


HABITABILITY_BATCH_SYSTEMS = 500
"""int: Ids of `star_systems` per unit of the habitability re-score and of the ledger refill (`_expand_stale_systems`); a
unit does one system at a time, each its own short transaction, so readers never wait."""


def expand_rescore_habitability(params):
    """The `rescore-habitability` command's stage (PERF.106, GEN.1479): a unit per id range of `HABITABILITY_BATCH_SYSTEMS`
    (a whole multiple of it past `units.MAX_UNITS` ranges) of `star_systems`, its cost the ids it covers. Only the systems whose
    `system_summary.habitability_stamp` is not the running code's count (`derived_stamp`), and the ranges run from the first of them
    to the last, so a rerun after no change to the formula makes no unit; `params["all"]` takes every system, as the command always
    did. `detail` holds the highest id, the systems to re-score and the systems left alone because they are current."""
    return _expand_stale_systems(params, "habitability")


def _expand_stale_systems(params, family):
    """The expansion of a command that walks the systems whose `family` stamp is not current (`derived_stamp`): see `expand_rescore_habitability`."""
    conn = store.get_connection(_mysql_config_of(params))
    try:
        total = int(conn.execute("SELECT COUNT(*) AS n FROM star_systems").fetchone()["n"])
        if params.get("all"):
            first, top = 1, int(conn.execute("SELECT COALESCE(MAX(id), 0) AS n FROM star_systems").fetchone()["n"])
            stale = total
        else:
            condition, values = derived_stamp.stale_condition(family, "sm")
            row = conn.execute(
                "SELECT COALESCE(MIN(ss.id), 0) AS first, COALESCE(MAX(ss.id), 0) AS top, COUNT(*) AS n FROM star_systems ss"
                f" LEFT JOIN system_summary sm ON sm.star_system_id = ss.id WHERE {condition}", values).fetchone()
            first, top, stale = int(row["first"]), int(row["top"]), int(row["n"])
    finally:
        conn.close()
    size = units.coarsen(max(top - first + 1, 0), HABITABILITY_BATCH_SYSTEMS) if stale else HABITABILITY_BATCH_SYSTEMS
    return commands.Expansion(
        [({"database": params["database"], "low": first + low - 1, "high": first + high - 1, "all": bool(params.get("all"))}, float(high - low + 1))
         for low, high in (_id_batches(top - first + 1, size) if stale else [])],
        {"top": top, "total": stale, "current": total - stale})


def rescore_habitability_pieces(params, cursor):
    """
    The pieces of a `rescore-habitability` unit (OPS.191, OPS.201): the ids of the systems of ids `low` to `high` that the unit re-scores (every system with `all`, otherwise the ones whose
    `habitability` stamp is not current, GEN.1479), after the first `cursor` of them. One piece is one system, so the unit's bar counts systems.
    """
    return _stale_system_pieces(params, "habitability", "habitability re-score", cursor)


def rescore_habitability_piece(params, system_id, ctx):
    """
    One piece of the `rescore-habitability` command: re-derives the stored habitability numbers of one system (GEN.217) from each body's stored conditions (`store.refresh_habitability`):
    the flux swing of a body in a double-star system and the whole score (index, six domains, tiers, equipment, note), and puts the habitable-world count of its sector right again (MAP.143;
    the block totals follow once, in `conclude_rescore_habitability`). For a galaxy generated before a change to the rules (GEN.148, GEN.207, GEN.215), so the planet chip, the search page and
    the facet counts agree with the description, which is always worked out from the same conditions when the page is drawn. Nothing but those columns is touched. The piece is one
    transaction at READ COMMITTED, and the recomputation is the same whenever it is run, so a stopped run is started again and ends in the same place; so is a piece that hit a deadlock or
    a lock wait timeout against another worker's range (PERF.228, `store.RETRYABLE_ERRORS`), up to `store.SECTOR_SAVE_ATTEMPTS` times.

    Returns:
        int: The bodies updated.
    """
    return _stale_system_piece(ctx, system_id, "habitability re-score", _rescore_habitability_system)


def _rescore_habitability_system(conn, system_id):
    """The work of a `rescore-habitability` piece: the habitability numbers of one system, the bodies updated."""
    updated = store.refresh_habitability(conn, system_id)
    store.recount_habitable_worlds(conn, [system_id])    # MAP.143; the block totals follow once, in `conclude_rescore_habitability`
    return updated


def stale_systems_result(params, results, ctx):
    """The result of a unit that walked stamped systems (`rescore-habitability`, `refill-effect-ledger`): `updated`, the sum of its pieces' results, `ids`, how many ids the unit covered, and `systems`, the systems walked."""
    return {"updated": sum(results), "ids": params["high"] - params["low"] + 1, "systems": len(results)}


def _stale_system_pieces(params, family, what, cursor):
    """
    The ids of the systems a unit of a command that walks stamped systems (`rescore_habitability_pieces`, `refill_effect_ledger_pieces`) does, after the first `cursor` of them: the systems of ids
    `low` to `high` whose `family` stamp is not current (every system with `all`). The unit says what it found.
    """
    conn = store.get_connection(_mysql_config_of(params))
    try:
        conn.commit()           # a connection that just checked the schema has a transaction open
        if params.get("all"):
            system_ids = [row["id"] for row in conn.execute(
                "SELECT id FROM star_systems WHERE id BETWEEN ? AND ? ORDER BY id", (params["low"], params["high"])).fetchall()]
        else:               # GEN.1479: the systems a formula change or an unfinished run left, not the ones the running code scored
            condition, values = derived_stamp.stale_condition(family, "sm")
            system_ids = [row["id"] for row in conn.execute(
                "SELECT ss.id FROM star_systems ss LEFT JOIN system_summary sm ON sm.star_system_id = ss.id"
                f" WHERE ss.id BETWEEN ? AND ? AND {condition} ORDER BY ss.id", (params["low"], params["high"], *values)).fetchall()]
    finally:
        conn.close()
    phases_text = f"The {what} of {len(system_ids):,} systems (ids {params['low']:,} to {params['high']:,})"
    log.debug(f"{phases_text} begins.")
    unitbeat.phase(phases_text[:120])
    return system_ids[cursor:]


def _stale_system_piece(ctx, system_id, what, work):
    """
    One piece of a command that walks stamped systems: `work(conn, system_id)` in one transaction at READ COMMITTED (PERF.228: no gap locks between the ranges of other workers), committed through
    `ctx.commit()`, and done again when it hit a deadlock or a lock wait timeout against another worker's range (`store.RETRYABLE_ERRORS`, up to `store.SECTOR_SAVE_ATTEMPTS` times). Returns what `work` returns.
    """
    for attempt in range(1, store.SECTOR_SAVE_ATTEMPTS + 1):
        conn = ctx.db
        try:
            conn.commit()           # the next statement starts a transaction, and the level below is the one it runs at
            conn.execute("SET SESSION TRANSACTION ISOLATION LEVEL READ COMMITTED")
            result = work(conn, system_id)
            ctx.commit()
            return result
        except pymysql.err.OperationalError as exc:
            if not exc.args or exc.args[0] not in store.RETRYABLE_ERRORS or attempt == store.SECTOR_SAVE_ATTEMPTS:
                raise
            conn.rollback()         # the piece starts over: it recomputes the same numbers whenever it is run
            log.debug(f"The {what} of system {system_id} hit MySQL error {exc.args[0]}; trying again ({attempt}/{store.SECTOR_SAVE_ATTEMPTS - 1}).")
            time.sleep((0.05 + os.getpid() % 8 * 0.03) * attempt)     # not a draw: the process id spreads the workers


def refill_effect_ledger_pieces(params, cursor):
    """
    The pieces of a `refill-effect-ledger` unit (OPS.191, OPS.201): the ids of the systems of ids `low` to `high` that the unit refills (every system with `all`, otherwise the ones whose
    `system_summary.ledger_stamp` is not the running code's), after the first `cursor` of them. One piece is one system.
    """
    return _stale_system_pieces(params, "ledger", "ledger refill", cursor)


def refill_effect_ledger_piece(params, system_id, ctx):
    """
    One piece of the `refill-effect-ledger` command (GEN.1498): writes again the light and ultraviolet rows of the effect ledger of one system (`store.refresh_effect_ledger`), so a galaxy drawn
    before the ledger existed, or before its floor (`tuning.EFFECT_LEDGER_FLOOR`) or its formulas changed, gains the rows a new one would have. Nothing but the ledger and its stamp is written,
    the rows of the other effects are left as they are, and a system already current is not listed at all; the piece is one transaction and the same whenever it is run, so a stopped run is
    started again.

    Returns:
        int: The ledger rows written.
    """
    return _stale_system_piece(ctx, system_id, "ledger refill", store.refresh_effect_ledger)


class HabitabilityFollower(BatchFollower):
    """The habitability re-score (`rescore_habitability_piece`) as a stage of a run."""

    key = "habitability"
    label = "Habitability"
    bar_label = "Re-scoring habitability"
    noun = "updated"

    def params(self):
        """Whether `--all` re-scores the systems that are current too."""
        return {"all": bool(getattr(self.args, "all", False))}

    def plan_line(self, detail):
        """The systems to re-score, and the ones left alone as current."""
        if detail.get("current"):
            return (f"Habitability: {detail['total']:,} systems to re-score; {detail['current']:,} already hold the numbers of this code "
                    "and are left alone (--all re-scores them too).")
        return f"Habitability: {detail['total']:,} systems to re-score."

    def on_done(self, conclusion):
        """Says the bodies re-scored."""
        log.normal(f"Re-scored the habitability of {self.total:,} bodies.")


class EffectLedgerFollower(BatchFollower):
    """The ledger refill (`refill_effect_ledger_piece`, GEN.1498) as a stage of a run."""

    key = "ledger"
    label = "Effect ledger"
    bar_label = "Refilling the effect ledger"
    noun = "updated"

    def params(self):
        """Whether `--all` refills the systems that are current too."""
        return {"all": bool(getattr(self.args, "all", False))}

    def plan_line(self, detail):
        """The systems to refill, and the ones left alone as current."""
        if detail.get("current"):
            return (f"Effect ledger: {detail['total']:,} systems to refill; {detail['current']:,} already hold the rows of this code "
                    "and are left alone (--all refills them too).")
        return f"Effect ledger: {detail['total']:,} systems to refill."

    def on_done(self, conclusion):
        """Says the ledger rows written."""
        log.normal(f"Wrote {self.total:,} light and ultraviolet ledger rows.")


def expand_refill_effect_ledger(params):
    """The `refill-effect-ledger` command's stage (GEN.1498): a unit per id range of the systems whose `system_summary.ledger_stamp` is not the running code's, as
    `expand_rescore_habitability` does for the habitability stamp (`params["all"]` takes every system). `detail` holds the highest id, the systems to refill and the systems left alone."""
    return _expand_stale_systems(params, "ledger")


def fill_effect_ledger(args):
    """
    Writes again the light and ultraviolet rows of the effect ledger of an existing galaxy (GEN.1498) on the queue: the `refill-effect-ledger` command, a unit per id range of systems
    (`refill_effect_ledger_piece`).

    Returns:
        int: The rows written.
    """
    return followed.run_planned(args, planned_effect_ledger(args))


def planned_effect_ledger(args):
    """The ledger refill as a `followed.Planned`; its result is the rows written."""
    follower = EffectLedgerFollower(args)
    return followed.Planned([follower], "Effect ledger", lambda: follower.total)


def conclude_rescore_habitability(params, plan, results, seconds):
    """
    The `conclude` of the `rescore-habitability` command (PERF.202): makes the blocks' habitable-world totals follow the
    sectors' counts (MAP.143, `block_stats.rebuild`), once, when every range is done.
    """
    conn = store.get_connection(_mysql_config_of(params))
    try:
        block_stats.rebuild(conn)
        conn.commit()
    finally:
        conn.close()
    return {}


def fill_habitability(args):
    """
    Re-derives the stored habitability numbers of an existing galaxy (GEN.217) on the new queue: the
    `rescore-habitability` command, a unit per id range of systems (`rescore_habitability_piece`).

    Returns:
        int: The bodies updated.
    """
    return followed.run_planned(args, planned_habitability(args))


def planned_habitability(args):
    """The habitability rescore as a `followed.Planned`; its result is the bodies updated."""
    follower = HabitabilityFollower(args)
    return followed.Planned([follower], "Habitability", lambda: follower.total)


BLOCK_LIGHTS_BAR_TOTAL = 100.0
"""float: The scale of the block light totals' bar (PERF.251): the two parts of the stage share it, so the bar never stands at its end while the next part works."""

BLOCK_LIGHTS_UNITS_SHARE = 85.0
"""float: How much of `BLOCK_LIGHTS_BAR_TOTAL` the units of shells take; adding up the levels above them takes the rest. The shares are a rough guess of the time each takes
on a full galaxy, here so neither looks like a stage that stopped (stand-in: a share of a progress bar; it changes no drawn value)."""


def make_block_lights(conn, report, say, rebuild=False):
    """
    The block light totals (MAP.259), on one bar (PERF.251): the units of shells and the levels above them added up, one share each, so the bar moves in both.

    The totals are rolled up from the parts the scatter writers kept (`db.block_lights.roll`, GEN.1476); the parts are checked first and made again from the objects
    when they do not match. `rebuild` makes them again from the objects whatever the check says: `fill-block-totals` is the repair and the proof. The uncharted cells
    need no rows of their own (OPS.154): the Sectors list reads them from the parts, so this stage makes none.

    Args:
        conn (Connection): A writable connection.
        report (callable): `report(done, total)` on the scale of `BLOCK_LIGHTS_BAR_TOTAL`.
        say (callable): `say(text)` for the phases of the work.
        rebuild (bool): Make the parts and the totals again from the objects.

    Returns:
        int: The block light rows written.
    """
    total = BLOCK_LIGHTS_BAR_TOTAL

    def units(done, count):
        """`done` of the `count` units of shells are rolled up: the units' share of the bar."""
        report(BLOCK_LIGHTS_UNITS_SHARE * done / count, total)

    def above(fraction):
        """`fraction` of the levels above the units is added up: the rest of the bar."""
        report(BLOCK_LIGHTS_UNITS_SHARE + (total - BLOCK_LIGHTS_UNITS_SHARE) * fraction, total)

    begun = time.monotonic()
    say("Block light totals: " + ("making the parts and the totals again from every pre-placed object." if rebuild
                                  else "checking that the stored parts match the scatter."))
    if rebuild:
        written = block_lights.rebuild(conn, on_progress=units, on_phase=say, on_above=above, parts=True)
    else:
        written, _used = block_lights.roll(conn, on_progress=units, on_phase=say, on_above=above)
    say(f"Block light totals: {written:,} rows written in {format_duration_seconds(time.monotonic() - begun)}.")
    cell_gravity.make(conn, store.get_orbit_epoch_unix(conn) or 0.0, say)     # GEN.2207: the pull of each cell of unbuilt objects, made from the same scatter
    report(total, total)
    return written


def refresh_block_lights(mysql_config, args=None):
    """
    MAP.259: makes the light totals of the Galaxy Map's blocks again (`make_block_lights`: rolled up from the parts
    the scatters kept, and made again from the objects only when the parts do not match, GEN.1476) once a scatter, a
    clear or the map-luminosity fill has changed the pre-placed objects, so the nodes' glow follows them. It has its
    own step with a bar over the units, and a log line before the scan, after it and every `program_constants.PROGRESS_LOG_SECONDS`
    (PERF.189). A failure only warns: `planetgen fill-block-totals` makes the totals again.

    Returns:
        int: The block rows written (0 when it failed).
    """
    try:
        conn = store.get_connection(mysql_config)
        try:
            with run_common._generation_progress() as progress:
                log.set_console(progress.console)
                try:
                    log.normal("Making the block light totals for the Galaxy Map from the parts the scatters kept (made again only when they do not match)...")
                    ticker = Ticker("Making the block light totals", total=1.0, percent=True)
                    with steps.Step("Making the block light totals", "block-lights", BLOCK_LIGHTS_BAR_TOTAL, args=args, progress=progress,
                                    force=True) as bar:
                        def on_progress(done, total):
                            """The roll-up's report moves the bar and the ticker."""
                            bar.update(completed=done, total=total)
                            ticker.tick(done / total)

                        written = make_block_lights(conn, on_progress, log.normal)
                finally:
                    log.reset_console()
        finally:
            conn.close()
    except Exception as exc:  # noqa: BLE001 -- the scatter is stored; the totals can be made again
        log.warning(f"Making the block light totals failed: {exc}")
        return 0
    log.normal(f"Made {written:,} block light totals.")
    return written


def fill_block_totals(args):
    """
    Makes the totals of the Galaxy Map's blocks again, in the two tables the map's nodes read: what the generated
    sectors hold (MAP.258, `db.block_stats.rebuild`, which nothing but a sector's deletion kept up to date before) and
    the light of the pre-placed stars and scattered phenomena (MAP.259, `db.block_lights.rebuild`, a unit of shells at a
    time). The sectors' masses are made again with the first (DB.108); a sector holding a body with no stored mass is
    listed in the log, left out of the sums and never guessed. The galaxy's running counts (`db.galaxy_counts`, DB.121) are made
    again too.

    Returns:
        int: The block rows written, both tables together.
    """
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        log.normal("Making the block totals...")
        stats = block_stats.rebuild(conn, on_skipped=lambda addresses: log.normal(
            f"{len(addresses):,} sectors hold a body with no stored mass and are left out of the mass sums: "
            + ", ".join("-".join(str(part) for part in address) for address in addresses)))
        conn.commit()
        counted = galaxy_counts.rebuild(conn)    # DB.121: the sectors' counts and the galaxy's running totals
        log.normal(f"Made the stored counts of {counted:,} sectors and the galaxy's totals.")
        lights = make_block_lights(conn, lambda done, total: log.debug("Block light totals: %.0f of %.0f.", done, total), log.normal,
                                   rebuild=True)      # the repair makes the parts again too (GEN.1476)
    finally:
        conn.close()
    log.normal(f"Made {stats:,} generated block totals and {lights:,} block light totals.")
    return stats + lights


def fill_nebula_blocks(args):
    """
    Makes the nebula totals of the Galaxy Map's blocks again (MAP.172, `db.nebula_blocks.rebuild`) from
    `nebula_field` and the stored nebulae, in one transaction.

    Returns:
        int: The block rows written.
    """
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        log.normal("Making the nebula block totals...")
        written = nebula_blocks.rebuild(conn, query.galaxy_edge_pc(conn))
        conn.commit()
    finally:
        conn.close()
    log.normal(f"Made {written:,} nebula block totals.")
    return written


def expand_clean_nebula_field(params):
    """The `clean-nebula-field` command's stage (PERF.106): one unit, the whole check and, with `apply`, the delete."""
    return commands.Expansion([(params, 1.0)], {})


def clean_nebula_field_pieces(params, cursor):
    """The pieces of the `clean-nebula-field` unit (OPS.196): read the stored field clouds, check each against the keep rates (the dry run, always done first) and, with `apply`, delete the rejected and refresh containment."""
    pieces = ["Reading the stored field clouds", "Checking each stored field cloud against the keep rates"]
    return pieces + ["Deleting the rejected field clouds", "Refreshing containment in the sectors the clouds reached"] if params["apply"] else pieces


def clean_nebula_field_do(params, piece, ctx):
    """
    One piece of the `clean-nebula-field` unit (GEN.205; pieces, OPS.196): brings an existing galaxy's stored field clouds in line with
    the current keep rates. Every stored dark nebula that is a field cloud (found in its cell's draw by its center) is
    checked against `cloud_kept`; the ones the rule now rejects are counted per class (the dry run, always done first).
    With `apply` they are deleted, which clears the `inside_nebula_id` of everything inside them (the foreign key sets
    it to NULL), and containment is refreshed in the sectors they reached. Nothing else is touched: a nebula with no
    cell draw at its center was not made by the field and stays. The clean-up draws nothing: `planetgen scatter
    --nebula-field` draws `nebula_field` again (the `draw-nebula-field` command).

    Raises:
        RuntimeError: The galaxy's skeleton has never been built.
    """
    conn, state = ctx.db, ctx.state
    ctx.phase(piece)
    if piece == "Reading the stored field clouds":
        state["skeleton"] = store.get_galaxy_shape(conn)
        if state["skeleton"] is None:
            raise RuntimeError("The galaxy's skeleton has never been built -- run 'planetgen plan' first.")
        state["galaxy_seed"] = store.get_galaxy_seed(conn)
        with statementmark.labelled(piece):
            state["clouds"] = conn.execute(
                "SELECT id, nebula_class, radius_ly, center_x_pc, center_y_pc, center_z_pc FROM nebulae"
                " WHERE nebula_type = ? AND center_x_pc IS NOT NULL ORDER BY id", (nebulaField.FIELD_FAMILY,)).fetchall()
    elif piece.startswith("Checking"):
        skeleton, galaxy_seed, clouds = state["skeleton"], state["galaxy_seed"], state["clouds"]
        draws = {}
        stored, rejected, doomed = collections.Counter(), collections.Counter(), []
        ctx.step("Field clouds checked", len(clouds))
        for number, row in enumerate(clouds, start=1):
            if number % 100 == 0 or number == len(clouds):
                ctx.advance(100 if number % 100 == 0 else number % 100)
            center = (row["center_x_pc"], row["center_y_pc"], row["center_z_pc"])
            index = nebulaField.cell_index(center)
            if index not in draws:
                draws[index] = nebulaField.cell_draw(galaxy_seed, skeleton.shape, index)
            match = next(((n, nebula) for n, nebula, drawn in draws[index]
                          if all(abs(a - b) <= store.FIELD_NEBULA_MATCH_PC for a, b in zip(drawn, center))), None)
            if match is None:
                continue
            stored[row["nebula_class"]] += 1
            if not nebulaField.cloud_kept(galaxy_seed, index, match[0], match[1], center, skeleton.shape):
                rejected[row["nebula_class"]] += 1
                doomed.append((row["id"], center, row["radius_ly"]))
        state.update(stored=stored, rejected=rejected, doomed=doomed, deleted=0, lines=[
            "Nebula field cleanup (dry run): " + (
                ", ".join(f"class {letter}: {rejected[letter]:,} of {stored[letter]:,} stored field clouds rejected" for letter in sorted(stored))
                or "no stored field clouds") + f"; {len(doomed):,} would be deleted."])
        if not params["apply"]:
            state["lines"].append("Nothing was changed. Run again with --apply to delete them and draw the nebula_field table again.")
    elif piece.startswith("Deleting"):
        doomed = state["doomed"]
        state["sector_ids"] = set()
        for _nebula_id, center, radius_ly in doomed:
            state["sector_ids"].update(store.sectors_reached_by(conn, center, ly_to_pc(radius_ly)))
        ctx.step("Field clouds deleted", len(doomed))
        for start in range(0, len(doomed), 500):
            ids = [nebula_id for nebula_id, _c, _r in doomed[start:start + 500]]
            storage_checksum.mark_rows(conn, "nebulae", ids)
            conn.execute(f"DELETE FROM nebulae WHERE id IN ({','.join('?' * len(ids))})", ids)
            conn.commit()
            ctx.advance(len(ids))
        state["deleted"] = len(doomed)
    else:
        with statementmark.labelled(piece):
            store.refresh_containment(conn, sorted(state["sector_ids"]))
        conn.commit()
        state["lines"].append(f"Deleted {state['deleted']:,} stored field clouds the current keep rates reject.")


def clean_nebula_field_gather(params, results, ctx):
    """The `clean-nebula-field` unit's result: `stored` and `rejected` (per class, field clouds only), `deleted` (the count removed) and `lines`, what the run says about it, for the process that started the run to log (this unit may run in a worker)."""
    state = ctx.state
    return {"stored": dict(state["stored"]), "rejected": dict(state["rejected"]), "deleted": state["deleted"], "lines": state["lines"]}


class CleanNebulaFieldFollower(followed.Follower):
    """
    The clean-up of the stored nebula field as a stage of a run (GEN.205, PERF.122, PERF.202): the `clean-nebula-field`
    command checks the clouds (the dry run, always done and logged first) and, with `--apply`, deletes the rejected ones
    (`clean_nebula_field_do`); this side logs what the unit says.

    Attributes:
        result (dict): The unit's result: `stored`, `rejected`, `deleted`, and the `lines` it said.
    """

    key = "nebula-field"
    label = "Nebula field"

    def __init__(self, args):
        """No result until the unit is back."""
        super().__init__(args)
        self.result = None

    def params(self):
        """Whether `--apply` deletes the rejected clouds."""
        return {"apply": bool(self.args.apply)}

    def on_plan(self, plan):
        """The stage is cut: its step, one unit."""
        self.hold(steps.Step("Cleaning up the nebula field", "nebula-field-clean", 1, args=self.args,
                             progress=self.progress))

    def on_result(self, unit, result):
        """The unit is back: its lines are logged here, and its result kept."""
        for line in result["lines"]:
            log.normal(line)
        self.result = result


def clean_nebula_field(args):
    """
    Brings an existing galaxy's stored field clouds in line with the current keep rates (GEN.205), on the new queue:
    the `clean-nebula-field` command checks them (the dry run, always done and logged first) and, with `--apply`,
    deletes the rejected ones (`clean_nebula_field_do`). It draws nothing: the table is drawn again by
    `planetgen scatter --nebula-field` (PERF.121, PERF.122).

    Returns:
        dict: `stored` and `rejected` (per class, field clouds only) and `deleted` (the count removed).
    """
    return _refusals_as_errors(lambda: followed.run_planned(args, planned_clean_nebula_field(args)))


def planned_clean_nebula_field(args):
    """The nebula field check (and clean) as a `followed.Planned`; its result is `stored`, `rejected` and `deleted`."""
    follower = CleanNebulaFieldFollower(args)
    return followed.Planned([follower], "Nebula field", lambda: {key: follower.result[key] for key in ("stored", "rejected", "deleted")})


def redraw_nebula_field(args):
    """
    Draws the nebula field table again from the galaxy seed, the one thing `planetgen scatter --nebula-field` does
    (PERF.121): the earlier table is cleared and the `draw-nebula-field` command draws it (`NebulaFieldFollower`).

    Returns:
        int: The rows written (0 for a galaxy with no outline).
    """
    return _refusals_as_errors(lambda: followed.run_planned(args, planned_nebula_field(args)))


def planned_nebula_field(args):
    """The nebula field table drawn again as a `followed.Planned`; its result is the rows written."""
    follower = NebulaFieldFollower(args)
    return followed.Planned(_standing_followers(args, [EmptyNebulaFieldFollower(args), follower]), "Nebula field", lambda: follower.written)


def _standing_followers(args, followers):
    """`followers` without the stages `args.stage_skips` names (PERF.256, OPS.257): a stage that need not run is not planned, and its stage is listed as skipped."""
    skips = getattr(args, "stage_skips", None) or {}
    return [follower for follower in followers if follower.key not in skips]


def expand_refresh_block_lights(params):
    """
    The `refresh-block-lights` command's stage as its one unit: the totals rolled up from the parts the scatters kept, or made again from the objects when the parts do
    not match (`block_lights.roll`) or `rebuild` says so. The uncharted index of OPS.153 is gone (OPS.154): the Sectors list reads the cells from the parts, so no unit
    makes sector rows for them.

    Args:
        params (dict): `database`, `run_id` and `rebuild`.

    Returns:
        commands.Expansion: The unit.
    """
    return commands.Expansion([(dict(params), 1.0)], {})


def refresh_block_lights_pieces(params, cursor):
    """The pieces of the `refresh-block-lights` unit (OPS.199): the one roll-up (OPS.154 ended the uncharted rows that were a piece of their own)."""
    return ["roll"]


def refresh_block_lights_do(params, piece, ctx):
    """
    The one piece of the `refresh-block-lights` command's unit (MAP.259, PERF.172, OPS.199): makes the light totals of the Galaxy Map's blocks again (`make_block_lights`: rolled up
    from the parts the scatters kept, and made again from the objects when they do not match or `rebuild` says so) once a
    scatter, a clear or the map-luminosity fill has changed the pre-placed objects, so the nodes' glow follows them. Its own counts are the second-level count (OPS.192, as a share of
    the piece). A failure only warns: `planetgen fill-block-totals` makes the totals again.
    """
    state = ctx.state
    state.setdefault("lines", [])
    ctx.step("Block light totals", 100)

    def share(done, total):
        """The roll-up's report as the piece's second-level count, in hundredths."""
        unitbeat.step_to(100.0 * min(done / max(total, 1e-9), 1.0), 100)

    try:
        state["written"] = make_block_lights(ctx.db, share, lambda text: ctx.phase(text, keep=state["lines"]), rebuild=bool(params.get("rebuild")))
    except Exception as exc:  # noqa: BLE001 -- the scatter is stored; the totals can be made again
        log.swallowed("generation/run_plan", "refresh_block_lights_unit", exc)
        state["warning"] = f"{type(exc).__name__}: {exc}"


def refresh_block_lights_result(params, results, ctx):
    """The `refresh-block-lights` unit's result: `written` (the block rows written, 0 when it failed), `lines` (what the run says about it) and `warning` (the failure, or `None`)."""
    state = ctx.state
    warning = state.get("warning")
    return {"written": 0 if warning else state.get("written", 0), "lines": state.get("lines", []), "warning": warning}


class BlockLightsFollower(followed.Follower):
    """The Galaxy Map's block light totals made again, as the last stage of a scatter or of the map luminosity fill (the
    `refresh-block-lights` unit): one unit. Its bar moves with the unit's reports, and a line every `PROGRESS_LOG_SECONDS`
    says how far it is (`_pulse_text`)."""

    key = "block-lights"
    label = "Make the block light totals"
    repeatable = True

    def __init__(self, args, rebuild=False):
        """`rebuild` makes the parts and the totals again from the objects whatever the check says."""
        super().__init__(args)
        self.bar = None
        self._ticker = Ticker("Making the block light totals", total=1.0, percent=True)
        self._pulse = Pulse(log.normal, self._pulse_text)      # started with the plan
        self._fractions = {}
        self._lock = threading.Lock()
        self._written = 0
        self._failed = False
        self.rebuild = rebuild      # make the parts again from the objects whatever the check says (GEN.1476)

    def params(self):
        """The run's id and whether to rebuild."""
        return {"run_id": getattr(self.args, "generation_run_id", None), "rebuild": self.rebuild}

    def on_plan(self, plan):
        """The stage is cut: its line, a fresh ticker and pulse, and its bar."""
        log.normal("Making the block light totals for the Galaxy Map (rolled up from the parts the scatters kept"
                   + ("; made again from every pre-placed object)..." if self.rebuild else ")..."))
        self._ticker = Ticker("Making the block light totals", total=1.0, percent=True)
        self._pulse.stop()
        self._pulse = Pulse(log.normal, self._pulse_text).start()
        self.bar = self.hold(steps.Step("Making the block light totals", "block-lights", BLOCK_LIGHTS_BAR_TOTAL, args=self.args,
                                        progress=self.progress, force=True))

    def _share(self):
        """How far the stage is, 0 to 1."""
        with self._lock:
            return max(self._fractions.values(), default=0.0)

    def on_progress(self, unit, done, estimate):
        """The unit's report moves the bar to its share done."""
        with self._lock:
            self._fractions[unit] = min(done / max(estimate, 1e-9), 1.0)
        self.bar.update(completed=BLOCK_LIGHTS_BAR_TOTAL * self._share(), total=BLOCK_LIGHTS_BAR_TOTAL)

    def _pulse_text(self):
        """What the stage says every `PROGRESS_LOG_SECONDS` from its own thread, so the log never goes quiet whatever the units are doing."""
        return self._ticker.text(self._share(), "still working")

    def on_done(self, conclusion):
        """The stage is done: the pulse stops, and the totals made are said unless the unit failed."""
        self._pulse.stop()
        if not self._failed:
            log.normal(f"Made {self._written:,} block light totals.")

    def on_result(self, unit, result):
        """The unit is back: its lines are logged, its rows counted, and a failure warned of (the totals can be made
        again with `planetgen fill-block-totals`)."""
        with self._lock:
            self._fractions[unit] = 1.0
            self._written += result["written"]
        for line in result["lines"]:
            log.normal(line)
        if result["warning"]:
            self._failed = True
            log.warning(f"Making the block light totals failed: {result['warning']}")


class _PhenomenaBook:
    """What the stages of one phenomenon scatter add up to: the phenomena placed per class (the shells' and the special
    ones), the stars with companions, and the line that sums them up when the scatter's table is complete."""

    def __init__(self):
        """Nothing counted yet; the scatter's clock starts."""
        self.shells = self.min_mass_solar = None        # the plan of the shells' stage says them (PERF.212)
        self.counts = collections.Counter()
        self.companions = 0
        self.landed = 0
        self.tasks = 0
        self.started = time.perf_counter()

    def summary(self):
        """`{"counts", "total", "elapsed_s"}`: the phenomena placed per class."""
        return {"counts": dict(self.counts), "total": sum(self.counts.values()),
                "elapsed_s": time.perf_counter() - self.started}

    def log(self):
        """Sums the scatter up, once its table is complete."""
        if self.landed:
            log.normal(f"Phenomena landed in {self.landed:,} of {self.tasks:,} runs of shells.")
        else:
            log.normal(f"No phenomena landed in any of the {self.shells:,} shells.")
        # Like the star count: only what was created.
        labels = [label for label in list(phenomenon_scatter.EXPECTED_LABELS) + sorted(
            set(self.counts) - set(phenomenon_scatter.EXPECTED_LABELS)) if self.counts.get(label)]
        listed = ": " + ", ".join(f"{self.counts[label]:,} {label}" for label in labels) if labels else ""
        summary = self.summary()
        log.normal(f"Placed {summary['total']:,} phenomena in {format_duration_seconds(summary['elapsed_s'])}{listed}; "
                   f"{self.companions:,} of them have companions.")


class PhenomenaFollower(followed.Follower):
    """
    The shells of the phenomenon scatter as a stage of a run (PERF.106): the `scatter-phenomena` command's units, a
    run of shells each. The earlier scatter was emptied, and the indexes taken off, by the two stages before it (OPS.123).
    """

    key = "phenomena"
    label = "Phenomena"

    def __init__(self, args, book, settings):
        """`book` adds the scatter up; `settings` is the stage's deferred settings."""
        super().__init__(args)
        self._params, self.book = {"settings": settings}, book
        self.shape = self.bar = None
        self.shells_done = 0

    def params(self):
        """The stage's deferred settings, worked out when the stage opens."""
        return dict(self._params)

    def on_plan(self, plan):
        """The shells are cut: the phenomena expected and the cuts are said, and the bar counts the shells."""
        shape = self.shape = _PhenomenaShape.from_json(plan["detail"])
        self.book.tasks = len(shape.tasks)
        self.book.shells, self.book.min_mass_solar = plan["detail"]["outline_shells"], plan["detail"]["min_mass_solar"]
        cuts = phenomenonCuts.Cuts.from_tiers(plan["detail"].get("min_mass_tiers") or [self.book.min_mass_solar] * 3)
        log.normal(f"Phenomena: about {round(shape.expected_rows):,} phenomena to place in {shape.shell_total:,} shells "
                   f"({phenomenon_scatter.cut_summary(cuts)}).")
        if plan["detail"].get("filled"):
            log.normal(f"Leaving out the {plan['detail']['filled']:,} sectors already filled.")
        self.bar = self.hold(steps.Step(f"Phenomena (0 of {shape.shell_total:,} shells)", "phenomena",
                                        max(sum(shape.weights.values()), 1.0), args=self.args, progress=self.progress,
                                        workers=self.workers, percent=True, record=False))

    def on_result(self, unit, result):
        """A unit is back: what it placed is counted in the book and logged, and the bar moves by its shells."""
        shape, book = self.shape, self.book
        task_counts = result["counts"]
        book.companions += result.get("systems", 0)
        for kind, count in task_counts.items():
            book.counts[kind] += count
        if sum(task_counts.values()):
            book.landed += 1
        note = _unit_note(unit + 1, len(shape.tasks), shape.expected_of(unit), "phenomena")
        if unit in shape.component_parts:
            if sum(task_counts.values()):
                log.normal(f"Phenomena, components{note}: placed {sum(task_counts.values()):,} phenomena: " + ", ".join(
                    f"{count:,} {kind}" for kind, count in sorted(task_counts.items())) + ".")
        else:
            _log_phenomena_shells(shape.shells_of(unit), task_counts, note)
        self.shells_done += len(shape.shells_of(unit))
        self.bar.update(advance=shape.weights[unit],
                        description=f"Phenomena ({self.shells_done:,} of {shape.shell_total:,} shells)")

    def on_done(self, conclusion):
        """Notes the stage's shells and objects for its row."""
        stages.note(shells=self.shape.shell_total, shells_modified=self.book.landed, objects=sum(self.book.counts.values()))


class WriteSpecialPhenomenaFollower(followed.Follower):
    """The special phenomena (the nucleus and the hypervelocity stars) drawn and written as a stage of a run (OPS.239: the `write-special-phenomena` command, one unit)."""

    key = "phenomena-special"
    label = "Write the special phenomena"

    def __init__(self, args, book, settings):
        """`book` adds the scatter up; `settings` is the stage's deferred settings."""
        super().__init__(args)
        self._params, self.book = {"settings": settings}, book
        self.bar = None

    def params(self):
        """The stage's deferred settings, worked out when the stage opens."""
        return dict(self._params)

    def on_plan(self, plan):
        """The stage is cut: its bar, one step a piece."""
        self.bar = self.hold(steps.Step("Drawing the special phenomena", "phenomena-special", 1, args=self.args, progress=self.progress, force=True))

    def on_progress(self, unit, done, estimate):
        """The unit's report: the bar moves and names the piece that runs (`WRITE_SPECIAL_PIECES`)."""
        self.bar.update(completed=done, total=estimate, description=("Drawing the special phenomena", "Writing the special phenomena", "Drawing the backfill rings' neutron stars and black holes")[min(int(done), 2)])

    def on_result(self, unit, result):
        """The unit is back: what it wrote is counted in the book and said."""
        special = result["special"]
        for label, count in special.items():
            self.book.counts[label] += count
        if special:
            log.normal("Special phenomena: " + ", ".join(f"{count:,} {kind}" for kind, count in sorted(special.items())) + ".")


class PhenomenaIndexFollower(UnitBarFollower):
    """The building of the phenomenon table's indexes as a stage of a run (OPS.239: the `build-phenomenon-indexes` command, one unit, a piece to an index)."""

    key = "phenomena-index"
    label = "Index the phenomena"

    def __init__(self, args, settings):
        """`settings` is the stage's deferred settings."""
        super().__init__(args)
        self._settings = settings

    def params(self):
        """The stage's deferred settings, worked out when the stage opens."""
        return {"settings": self._settings}


class RecordPhenomenaFollower(UnitBarFollower):
    """The recording of the finished phenomenon scatter as a stage of a run (OPS.239: the `record-phenomenon-scatter` command, one unit, the last of the scatter)."""

    key = "phenomena-record"
    label = "Record the phenomena"

    def __init__(self, args, book, settings):
        """`book` adds the scatter up; `settings` is the stage's deferred settings."""
        super().__init__(args)
        self._params, self.book = {"settings": settings, "run_id": getattr(args, "generation_run_id", None)}, book

    def params(self):
        """The stage's deferred settings and the run's id, which the scatter's epoch is recorded under."""
        return dict(self._params)

    def on_done(self, conclusion):
        """The scatter is recorded: its book sums it up."""
        self.book.log()


def phenomena_followers(args, refuse=None, tag=""):
    """
    The stages that pre-place the galaxy's black holes, neutron stars, planetary nebulae and supernova remnants
    (`phenomenon_scatter.scatter_shell`; neutron stars and black holes only from `--compact-min-mass` up, GEN.195), its
    hypervelocity stars and its nucleus into `phenomenon_scatter`, replacing any earlier scatter, and the nebula field:
    the earlier scatter emptied and its indexes taken off; the shells, a run of shells to a unit; the special phenomena,
    the indexes built again and the scatter recorded; and the nebula field emptied and drawn again, a slab of cells to a
    unit. Sectors already filled are left out, as the bright-star scatter does (GEN.30), and the nucleus and
    the hypervelocity stars are left out of a cell already filled.

    Args:
        refuse (str, optional): The kind of scatter that is refused when its rows are stored (`bright_star_followers`).
        tag (str): Names this scatter among the others of the run that holds it (PERF.203).

    Returns:
        tuple: `(followers, book)`: the stages' followers and the `_PhenomenaBook` that adds the scatter up.

    Raises:
        RuntimeError: The skeleton was never built.
    """
    book = _PhenomenaBook()
    followers = [EmptyPhenomenonScatterFollower(args, _phenomena_settings_marker(args, "phenomena", refuse, tag)),
                 DropPhenomenonIndexesFollower(args),
                 PhenomenaFollower(args, book, _phenomena_settings_marker(args, "phenomena", refuse, tag)),
                 WriteSpecialPhenomenaFollower(args, book, _phenomena_settings_marker(args, "phenomena-special", refuse, tag)),
                 PhenomenaIndexFollower(args, _phenomena_settings_marker(args, "phenomena-index", refuse, tag)),
                 RecordPhenomenaFollower(args, book, _phenomena_settings_marker(args, "phenomena-record", refuse, tag)),
                 EmptyNebulaFieldFollower(args), NebulaFieldFollower(args)]
    return _standing_followers(args, followers), book


def _phenomena_settings_marker(args, stage, refuse=None, tag=""):
    """The deferred parameter that gives a stage of the phenomenon scatter its seed and lowest compact mass when it opens."""
    return wrapper.deferred("scatter-settings", merge=True, scope="phenomena", stage=stage,
                            database=wrapper.database_args(store.mysql_config_from_args(args)),
                            phenomenon_min_mass=getattr(args, "phenomenon_min_mass", None),
                            compact_min_mass=getattr(args, "compact_min_mass", None), refuse=refuse, tag=tag)


def _phenomena_settings(marker):
    """
    What the stages of the phenomenon scatter work from, read from the database when the first of them opens (PERF.212; the values
    `phenomena_followers` read when it built the followers): `{stage: params}` with the scatter's seed and the lowest mass of a neutron
    star or black hole it places.

    Raises:
        RuntimeError: The skeleton was never built.
    """
    args = types.SimpleNamespace(phenomenon_min_mass=marker["phenomenon_min_mass"], compact_min_mass=marker["compact_min_mass"])
    conn = store.get_connection(_mysql_config_of(marker))
    try:
        if marker.get("refuse"):
            _refuse_stored_scatter(conn, marker["refuse"])
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            raise RuntimeError(SKELETON_NEVER_BUILT)
        seed = _phenomenon_scatter_seed(skeleton)
        min_mass_solar = _compact_mass_limit(args, conn)
    finally:
        conn.close()
    params = {"min_mass_solar": min_mass_solar, "seed": seed}
    return {key: params for key in ("phenomena", "phenomena-special", "phenomena-index", "phenomena-record")}


def scatter_phenomena(args, refuse=None):
    """
    Pre-places the galaxy's phenomena and its nebula field (`phenomena_followers`) as one run, then makes the Galaxy
    Map's block light totals again (`BlockLightsFollower`).

    Returns:
        dict: `counts` (per kind), `total` and `elapsed_s`.
    """
    planned = planned_phenomena(args, refuse)
    planned.options["seed"] = _recorded_seed(args, _phenomenon_scatter_seed)
    return _refusals_as_errors(lambda: followed.run_planned(args, planned))


def planned_phenomena(args, refuse=None, tag=""):
    """The phenomena scatter and the block lights after it as a `followed.Planned`; its result is `book.summary()`."""
    followers, book = phenomena_followers(args, refuse, tag)
    return followed.Planned(followers + [BlockLightsFollower(args)], "Phenomena", book.summary)


def expand_empty_phenomenon_scatter(params):
    """The `empty-phenomenon-scatter` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def empty_phenomenon_scatter_pieces(params, cursor):
    """The pieces of the `empty-phenomenon-scatter` unit (OPS.196): a look at what is stored and then the steps of `store.clear_phenomenon_scatter_plan`, one to a statement."""
    return [LOOK_PIECE] + [label for label, _ in store.clear_phenomenon_scatter_plan()]


def empty_phenomenon_scatter_do(params, piece, ctx):
    """
    One piece of the `empty-phenomenon-scatter` unit (OPS.123; the first half of the `prepare` of `scatter-phenomena` before it, PERF.172; one piece to a statement, OPS.196): empties the earlier
    phenomenon scatter before it is drawn again (`store.clear_phenomenon_scatter_plan`).
    """
    _clear_piece(ctx, piece, store.clear_phenomenon_scatter_plan, store.phenomenon_scatter_holds_nothing, "No phenomenon scatter is stored, nothing to clear")


def empty_phenomenon_scatter_gather(params, results, ctx):
    """The `empty-phenomenon-scatter` unit's result: `emptied`, always true."""
    return {"emptied": True}


def expand_drop_phenomenon_indexes(params):
    """The `drop-phenomenon-indexes` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def drop_phenomenon_indexes_pieces(params, cursor):
    """The pieces of the `drop-phenomenon-indexes` unit (OPS.196): one to an index the table can have (`store.PHENOMENON_SCATTER_INDEXES`), named for the statement that drops it."""
    return [f"Dropping the index {name} of phenomenon_scatter" for name in store.PHENOMENON_SCATTER_INDEXES]


def drop_phenomenon_indexes_do(params, piece, ctx):
    """
    One piece of the `drop-phenomenon-indexes` unit (OPS.123; the second half of the `prepare` of `scatter-phenomena` before it, PERF.172; one piece to an index, OPS.196): takes off the index the
    piece names where the table has it: none to keep up to date while tens of millions of rows go in, built once at the end (the `build-phenomenon-indexes` unit, PERF.73).
    """
    ctx.phase(piece)
    name = next(index for index in store.PHENOMENON_SCATTER_INDEXES if piece == f"Dropping the index {index} of phenomenon_scatter")
    with statementmark.labelled(piece):
        store.drop_phenomenon_scatter_index(ctx.db, name)


def drop_phenomenon_indexes_gather(params, results, ctx):
    """The `drop-phenomenon-indexes` unit's result: `dropped`, always true."""
    return {"dropped": True}


class EmptyPhenomenonScatterFollower(UnitBarFollower):
    """
    The emptying of the earlier phenomenon scatter as a stage of a run (OPS.123): the `empty-phenomenon-scatter` command, one unit,
    the first of the scatter. It reads the same deferred settings as the shells (`_phenomena_settings`), so a scatter that is refused
    because its rows are stored is refused before anything is emptied.
    """

    key = "phenomena-clear"
    label = "Clear the earlier phenomena"

    def __init__(self, args, settings):
        """`settings` is the deferred settings of the phenomena's shells."""
        super().__init__(args)
        self._settings = settings

    def params(self):
        """The deferred settings, worked out when the stage opens: a scatter refused because its rows are stored is
        refused then, before anything is emptied."""
        return {"settings": self._settings}


class DropPhenomenonIndexesFollower(UnitBarFollower):
    """The taking off of the phenomenon table's indexes as a stage of a run (OPS.123): the `drop-phenomenon-indexes` command, one unit."""

    key = "phenomena-unindex"
    label = "Take off the phenomenon indexes"


def conclude_scatter_phenomena(params, plan, results, seconds):
    """The `conclude` of the `scatter-phenomena` command (PERF.172): stores how many phenomena of each class the shells
    placed, for the Phenomena table (`store.record_phenomenon_scatter_classes`); the special phenomena add theirs."""
    counts = collections.Counter()
    for result in results:
        counts.update(result["counts"])
    conn = store.get_connection(_mysql_config_of(params))
    try:
        store.record_phenomenon_scatter_classes(
            conn, {phenomenon_scatter.split_label(label): count for label, count in counts.items()})
        conn.commit()
    finally:
        conn.close()
    return {}


def expand_write_special_phenomena(params):
    """The `write-special-phenomena` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


WRITE_SPECIAL_PIECES = ("draw", "write", "remnants")
"""tuple: The three pieces of the `write-special-phenomena` unit, in order (OPS.199, OPS.239, GEN.1682): the special rows drawn, written with their classes, and the below-cut neutron stars and black holes of the backfill ring sectors drawn and written with theirs."""

RING_REMNANT_DRAW_SECTORS = 200
"""int: How many backfill ring sectors the `remnants` piece draws before it writes what they hold. Defined by the program, not a physical value."""


def write_special_pieces(params, cursor):
    """The pieces of the `write-special-phenomena` unit (OPS.199, OPS.222, OPS.239) after `cursor`: `WRITE_SPECIAL_PIECES`. The write reads the drawn rows from the unit's stored results, so a unit stopped partway starts at the piece after the last it finished."""
    return list(WRITE_SPECIAL_PIECES)[cursor:]


def write_special_do(params, piece, ctx):
    """
    One piece of the `write-special-phenomena` command's unit (PERF.172, OPS.239; the first half of the `finish-phenomena` unit it was): draws the special phenomena (the nucleus and the hypervelocity stars, minus
    any in a cell already filled) and writes them with their classes (`store.add_phenomenon_scatter_classes`, in the same transaction, so a write that is repeated adds the classes once).

    The unit can be stopped between its pieces and started again after the last one it finished (OPS.222, `resumes`): the drawn rows are the first piece's result, which the write reads from the results the engine kept
    (`ctx.results`), and the write commits through `ctx.commit_piece()`, so its data and the cursor past it land together.
    """
    conn = ctx.db
    if piece == "draw":
        skeleton = store.get_galaxy_shape(conn)
        extents = _outline(conn)
        filled = store.filled_sector_addresses(conn)
        reach = getattr(skeleton, "reach_shell_index", None) if program_constants.SCATTER_COVERS_REACH else None
        return [list(row) for row in phenomenon_scatter.special_rows(extents, skeleton.edge_pc, params["seed"], skeleton.shape, filled, reach)]
    if piece == "remnants":
        return _write_special_remnants(params, ctx)
    special = ctx.results[0]
    counts = collections.Counter(phenomenon_scatter.class_label(row[3], row[4]) for row in special)

    def write_special(c):
        """The special rows, their Object IDs and their classes as one transaction (DB.114): other phenomenon units write the same table."""
        contention.begin_read_committed(c)
        store.insert_phenomenon_scatter(c, special)
        store.add_phenomenon_scatter_classes(c, {phenomenon_scatter.split_label(label): count for label, count in counts.items()})
        ctx.commit_piece(dict(counts))

    contention.run_once(conn, write_special)
    return dict(counts)


def _time_left_text(done, total, elapsed):
    """How long a loop that has done `done` of `total` in `elapsed` seconds has left at the pace it has kept (`about 1h 23m 45s left`), or nothing before it has a pace (OPS.289)."""
    if done <= 0 or elapsed <= 0 or done >= total:
        return None
    return f"about {logrecord.duration_text(elapsed * (total - done) / done)} left"


def _write_special_remnants(params, ctx):
    """
    The `remnants` piece of the `write-special-phenomena` unit (GEN.1682): draws the neutron stars and black holes below the scatter's cut for every backfill ring sector (`store.backfilled_uncharted_addresses`: a sector the
    mass backfill took down and no run has charted) that holds none yet, `RING_REMNANT_DRAW_SECTORS` sectors at a time, and writes them with their members and classes as one transaction with the piece's cursor (`ctx.commit_piece`).
    The galaxy's scatter is not recorded until a later unit, so the backfill itself, which ran before this unit, drew none. Reads the cells that hold some from one read of the table (it has no index now).

    Returns:
        dict: `{label: count}` of what was written, as the `write` piece returns.
    """
    conn = ctx.db
    skeleton = ctx.kept("skeleton", lambda: store.get_galaxy_shape(conn))
    min_mass = phenomenonCuts.Cuts.of(skeleton, params["min_mass_solar"])      # GEN.377: by place, as the scatter placed its phenomena
    limits = store.scatter_limits_of(conn, skeleton)
    addresses = store.backfilled_uncharted_addresses(conn)
    held = store.addresses_holding_below_cut_remnants(conn, min_mass)
    counts = collections.Counter()
    if addresses and "idx_phenomenon_scatter_address" not in store.phenomenon_scatter_index_names(conn):
        # PERF.284: the scatter took the address index off for its inserts, and every chunk below reads the light of the cells it reached (`block_lights.note_rows`)
        # by address: without the index each of those reads scans the whole table (2 to 3 s a chunk on a big galaxy, hours over the rings). One index, built
        # here, is all of it; the index stage after this one finds it present.
        ctx.phase("Building the phenomenon table's address index, which the block lights of the rings read")
        store.add_phenomenon_scatter_index(conn, "idx_phenomenon_scatter_address")
    label = "Neutron stars and black holes of the backfill rings"
    ctx.step(label, len(addresses))
    pace = Ticker(label, total=len(addresses))       # OPS.289: the count of sectors done, the rate and the time left, in the stage log and as the unit's second bar

    def write_remnants(c):
        """Every chunk's rows, their members and classes, as one transaction (DB.114): a try that fails is rolled back whole."""
        contention.begin_read_committed(c)
        counts.clear()
        done = 0        # a try that fails and runs again counts from the start
        for start in range(0, len(addresses), RING_REMNANT_DRAW_SECTORS):
            chunk = addresses[start:start + RING_REMNANT_DRAW_SECTORS]
            rows = ringRemnants.rows_for(c, skeleton, limits, params["seed"], min_mass, chunk, held=held)
            if rows:
                scatterCompanions.insert_phenomenon_scatter(c, rows, shape=skeleton.shape)
                counts.update(phenomenon_scatter.class_label(row[3], row[4]) for row in rows)
            done += len(chunk)
            pace.tick(done, detail=_time_left_text(done, len(addresses), pace.clock() - pace.began))
        pace.finish(done, detail=f"{sum(counts.values()):,} written")
        store.add_phenomenon_scatter_classes(c, {phenomenon_scatter.split_label(kind): count for kind, count in counts.items()})
        ctx.commit_piece(dict(counts))

    contention.run_once(conn, write_remnants)
    return dict(counts)


def write_special_result(params, results, ctx):
    """The `write-special-phenomena` unit's result: `special`, how many phenomena of each class were written (the `write` and `remnants` pieces' results added)."""
    special = collections.Counter()
    for result in results[1:]:
        special.update(result)
    return {"special": dict(special)}


def expand_build_phenomenon_indexes(params):
    """The `build-phenomenon-indexes` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


STAMP_PIECE = "Stamping the hypervelocity stars"
"""str: The last piece of the `build-phenomenon-indexes` unit (OPS.239): the epoch the hypervelocity stars' positions hold at."""


def build_phenomenon_indexes_pieces(params, cursor):
    """The pieces of the `build-phenomenon-indexes` unit (OPS.239) after `cursor`: one to an index the table can have (`store.PHENOMENON_SCATTER_INDEXES`, built one at a time, PERF.101), named for the statement that builds it, then the stamp."""
    pieces = [f"Building the index {name} of phenomenon_scatter" for name in store.PHENOMENON_SCATTER_INDEXES] + [STAMP_PIECE]
    return pieces[cursor:]


def build_phenomenon_indexes_do(params, piece, ctx):
    """
    One piece of the `build-phenomenon-indexes` unit (PERF.101, OPS.239; the indexes half of the `finish-phenomena` unit it was): builds the index the piece names where the table has not got it, or stamps the hypervelocity
    stars' epoch (`store.stamp_phenomenon_scatter_epoch`, which a repeat leaves as it was). A unit that is repeated builds only what is missing.
    """
    ctx.phase(piece)
    if piece == STAMP_PIECE:
        with statementmark.labelled(piece):
            store.stamp_phenomenon_scatter_epoch(ctx.db)
        return
    name = next(index for index in store.PHENOMENON_SCATTER_INDEXES if piece == f"Building the index {index} of phenomenon_scatter")
    with statementmark.labelled(piece):
        store.add_phenomenon_scatter_index(ctx.db, name)


def build_phenomenon_indexes_gather(params, results, ctx):
    """The `build-phenomenon-indexes` unit's result: `indexed`, always true."""
    return {"indexed": True}


def expand_record_phenomenon_scatter(params):
    """The `record-phenomenon-scatter` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def record_phenomenon_scatter_pieces(params, cursor):
    """The pieces of the `record-phenomenon-scatter` unit (OPS.239) after `cursor`: one."""
    return ["Recording the phenomenon scatter"][cursor:]


def record_phenomenon_scatter_do(params, piece, ctx):
    """
    The one piece of the `record-phenomenon-scatter` unit (GEN.167, OPS.239; the last of the four quarters of the `finish-phenomena` unit it was): records the scatter's seed and mass cut, which tells a sector fill to build its
    objects from the table (`store.record_phenomenon_scatter`), and the scatter's epoch. Both are updates that give the same rows when repeated.
    """
    ctx.phase(piece)
    with statementmark.labelled(piece):
        store.record_phenomenon_scatter(ctx.db, params["seed"], params["min_mass_solar"])
        store.record_scatter_epoch(ctx.db, "phenomena", params.get("run_id"))
        ctx.commit()


def record_phenomenon_scatter_gather(params, results, ctx):
    """The `record-phenomenon-scatter` unit's result: `recorded`, always true."""
    return {"recorded": True}


def run_plan(args):
    """
    Builds and persists the galaxy's density skeleton and nothing else (PERF.121): the scatters, the fills and the
    nebula field clean-up are commands of their own (`run_scatter`, `run_fill_map_luminosity`,
    `run_rescore_habitability`, `run_clean_nebula_field`), asked for in the run's step list.

    Args:
        args (argparse.Namespace): Validated arguments (`command ==
            "plan"`).
    """
    stages.begin(stages.plan_stages(args), args, "plan")
    stages.enter("skeleton")
    summary = _skeleton_on_queue(args)
    log_skeleton_summary(args, summary)
    stages.finish("the galaxy has no shells" if not summary["shell_count"] else None)


def log_skeleton_summary(args, summary):
    """Says what the skeleton build (the `plan-skeleton` unit's `summary`) made, and warns when the galaxy's edge was not reached."""
    if summary["shell_count"]:
        shells = f"{summary['shell_count']:,} shells"
    else:
        shells = "no shells (nothing clears the one-star-per-sector threshold)"
    log.normal(
        f"Skeleton built in {format_duration_seconds(summary['elapsed_s'])}: {shells}, outer edge = shell "
        f"{summary['outer_shell_index']}, ~{summary['total_candidate_sectors']:,} candidate sectors."
    )
    if not summary["edge_confirmed"]:
        if getattr(args, "edge", None) is None:
            # OPS.267: no --edge was given, so the walk was cut by the reach (`--reach-shells`, or its default), and `args.edge` has nothing to format.
            log.warning(f"The galactic plane still qualified at the reach (shell {summary['reach_shell_index']}, --reach-shells), so the galaxy's true edge was not reached. "
                        f"Re-run with a larger --reach-shells.")
        else:
            log.warning(f"The galactic plane still qualified at the --edge ({dials.lever('edge').format(args.edge)}), so the galaxy's true edge was not reached. "
                        f"Re-run with a larger --edge, or none.")


SCATTER_NAMES = {"mass": "massive-star", "luminosity": "bright-star", "phenomena": "phenomena",
                 "nebula-field": "nebula field"}
"""dict: What each kind of scatter is called in a message."""


def _refuse_stored_scatter(conn, kind):
    """
    Stops a `planetgen scatter` of `kind` when that scatter already has rows (Boss's F7): a scatter draws where none is
    stored, and `planetgen clear-scatter` empties a kind first. The band adds to the bright stars and is not refused. It is
    made when the scatter's first stage opens (PERF.203), so a run that clears a kind and draws it again is not refused.

    Raises:
        RuntimeError: The kind's rows are stored.
    """
    if kind != "band" and store.scatter_stored(conn, kind):
        raise RuntimeError(f"The {SCATTER_NAMES[kind]} scatter is already stored -- run "
                           f"'planetgen clear-scatter --{kind}' first.")


def _refuse_stored_scatter_of(args, kind):
    """`_refuse_stored_scatter` for the database `args` name, for a scatter that is drawn from the starting process."""
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        _refuse_stored_scatter(conn, kind)
    finally:
        conn.close()


STORED_SCATTER_STAGES = {"stars": ("mass-clear", "scatter-limits", "mass", "luminosity"), "phenomena": ("phenomena-clear", "phenomena-unindex", "phenomena", "phenomena-special", "phenomena-index", "phenomena-record"), "nebula-field": (NEBULA_CLEAR_KEY, NEBULA_DRAW_KEY)}
"""dict: The stages of a `galaxy` run that each stored scatter stands for (PERF.256): the emptying of the earlier bright stars (OPS.123), the stored
limits and the two star passes; the phenomena's clearing and index drop (OPS.123), shells, special phenomena, indexes and record; the nebula clear and draw."""


def _scatter_stands(conn, kinds, current, behind):
    """Whether every kind of `kinds` was drawn to its end and recorded (`record_scatter_epoch`; every clear forgets it, so a record is a finished draw, rows or none: a nebula field can be
    drawn and empty) under an epoch no later epoch changed the scatter stage of (`epoch_record.needs`)."""
    recorded = store.scatter_epochs(conn)
    return all(kind in recorded and not behind("scatter", recorded[kind], current) for kind in kinds)


def stored_scatter_skips(args):
    """
    The stages of a `galaxy` run that need not run because what they draw is stored and current (PERF.256; the planner rule "a job whose outputs are present is not
    planned"): `{stage key: reason}`, empty when nothing stands. A scatter stands when it was drawn to its end (`scatter_epochs` holds its record), the generator epoch it was drawn under is not one that changed the scatter
    stage (`epoch_record.needs`), and the settings the request would draw it with are the stored ones: the luminosity floor, the stellar mass limit and the seed of the star
    passes; the seed and the lowest compact mass of the phenomena (the galaxy's seed derives the nebula field's). The two star passes stand or are drawn together, as `galaxy` draws them
    (the bright stars are split from the massive ones at the mass limit), and the nebula field is drawn again whenever the phenomena are. Reads the database and changes nothing; a galaxy with no skeleton or no seed has no skips.
    """
    from planetgen.galaxy import epoch_record
    from planetgen.util import generator_epoch

    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None or skeleton.galaxy_seed is None:
            return {}
        current, behind = generator_epoch.generator_epoch(), epoch_record.needs
        floor, stored = float(args.bright_star_min_luminosity), store.bright_star_scatter_settings(conn)
        limit, stored_limit = _stellar_mass_limit(args, conn), store.bright_star_mass_limit(conn)
        stars = (stored is not None and stored_limit is not None and math.isclose(stored[0], floor, rel_tol=1e-12) and math.isclose(stored_limit, limit, rel_tol=1e-12)
                 and stored[1] == _bright_star_seed(skeleton, "scatter") and _scatter_stands(conn, ("mass", "luminosity"), current, behind)
                 and not (store.scatter_epochs(conn).get("band") is not None and behind("scatter", store.scatter_epochs(conn)["band"], current)))
        found = store.phenomenon_scatter_settings(conn)
        compact = _compact_mass_limit(args, conn)
        phenomena = (found is not None and found[1] is not None and found[0] == _phenomenon_scatter_seed(skeleton) and math.isclose(found[1], compact, rel_tol=1e-12)
                     and _scatter_stands(conn, ("phenomena",), current, behind))
        field = phenomena and _scatter_stands(conn, ("nebula-field",), current, behind)
        standing = {"stars": stars, "phenomena": phenomena, "nebula-field": field}
        reasons = {"stars": "the star scatter is stored under the current epoch with these settings",
                   "phenomena": "the phenomena scatter is stored under the current epoch with these settings",
                   "nebula-field": "the nebula field is stored under the current epoch"}
        return {key: reasons[kind] for kind, keys in STORED_SCATTER_STAGES.items() if standing[kind] for key in keys}
    finally:
        conn.close()


EMPTY_CLEAR_STAGES = {"mass": ("mass-clear",), "luminosity": (), "phenomena": ("phenomena-clear", NEBULA_CLEAR_KEY), "nebula-field": (NEBULA_CLEAR_KEY,)}
"""dict: The clearing stages of each kind of scatter that are left out of a run when what they clear holds nothing (OPS.257). The clear of the bright stars is not one of them: a run that prepares the
scatter's limits stores them in a stage of its own (`store_scatter_limits_unit`), which is not a clear and always runs."""


def empty_clear_skips(args, kinds, fresh=True):
    """
    The clearing stages of a run of the scatters `kinds` that need not run because what they clear holds nothing (OPS.257): `{stage key: reason}`. It is decided from what the database
    holds when the run is planned, which is after a wipe whatever route started it (the web's New galaxy runs the wipe as a step of its own, the galaxy the CLI starts has none), so a galaxy that
    was wiped clears no scatter. A galaxy with no skeleton has none (its stages say so themselves), and neither has a run (`fresh` false) in which an earlier stage of the same job may write what the
    clear would find.
    """
    wanted = [key for kind in kinds for key in EMPTY_CLEAR_STAGES.get(kind, ())]
    if not fresh or not wanted:
        return {}
    if not hasattr(args, "mysql_host"):         # arguments with no database named have nothing to ask
        return {}
    try:
        conn = store.get_connection(store.mysql_config_from_args(args))
    except pymysql.err.OperationalError:       # no such database yet: nothing is known about it, and every stage is planned
        return {}
    try:
        if store.get_galaxy_shape(conn) is None:
            return {}
        holds = {"mass-clear": store.bright_stars_hold_nothing, "phenomena-clear": store.phenomenon_scatter_holds_nothing, NEBULA_CLEAR_KEY: store.nebula_field_holds_nothing}
        return {key: "nothing is stored to clear" for key in dict.fromkeys(wanted) if holds[key](conn)}
    finally:
        conn.close()


def block_lights_skip(args, skips):
    """
    The reason the block light stage of a `galaxy` run need not run, or `None` (PERF.256): every scatter stands (`skips` holds the stages of all of them, `stored_scatter_skips`) and the stored
    totals hold every unbuilt object (`block_lights.totals_current`). The caller asks only for a run that generates no sector, since a backfill or a fill can still change a light.
    """
    if not all(key in skips for keys in STORED_SCATTER_STAGES.values() for key in keys):
        return None
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        return ("the scatters stand and the block light totals hold every pre-placed object"
                if block_lights.totals_current(conn) and cell_gravity.present(conn) else None)      # GEN.2207: the stage also makes the cell gravity table
    finally:
        conn.close()


def run_scatter(args):
    """
    `planetgen scatter` (PERF.121): draws the one kind of scatter `args` names (`stages.scatter_kind`) on the stored
    plan and nothing else. `--mass` and `--luminosity` each clear and rewrite only their own pass of the bright stars
    (`scatter_bright_stars`); `--phenomena` clears and rewrites the phenomena (`scatter_phenomena`); `--nebula-field`
    draws the nebula field table again (`redraw_nebula_field`); `--band` adds the band of dimmer stars down to
    `--down-to` (`add_bright_star_band`).
    """
    kind = stages.scatter_kind(args)
    if kind == "nebula-field":
        _refuse_stored_scatter_of(args, kind)
    args.stage_skips = empty_clear_skips(args, (kind,))       # OPS.257: a clear of nothing is not planned
    stages.begin(stages.scatter_stages(args), args, "scatter")
    if kind == "band":
        stages.enter("band")
        add_bright_star_band(args)
    elif kind == "phenomena":
        scatter_phenomena(args, refuse=kind)
    elif kind == "nebula-field":
        if "nebula-clear" not in args.stage_skips:
            stages.enter("nebula-clear")
        redraw_nebula_field(args)
    else:
        scatter_bright_stars(args, passes=(kind,), refuse=kind)
    stages.finish()


def expand_clear_scatter(params):
    """The `clear-scatter` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


class _CtxSteps(statementmark.Steps):
    """What a clear's `run_steps` is given when one piece runs the whole clear (OPS.196): each statement is said as a phase and counted in the piece's second-level count (`ctx.step`), and labeled for the beat."""

    def __init__(self, ctx):
        """`ctx` is the piece's context."""
        self.ctx = ctx

    def sql(self, label):
        """Statement `label` is next: said as the piece's phase, counted, and labeled for the beat while it runs."""
        self.ctx.phase(label)
        self.ctx.advance()
        return statementmark.labelled(label)


def clear_scatter_pieces(params, cursor):
    """
    The pieces of the `clear-scatter` unit (OPS.196): a look at what the scatter holds, the clear of it (a second-level count of its statements) and, for every scatter but the nebula field, the
    block light totals made again. A scatter that holds nothing ends the unit after the look: the pieces after it do nothing.
    """
    name = SCATTER_NAMES[params["part"]]
    return [f"Checking what the {name} scatter holds", f"Clearing the {name} scatter"] + ([] if params["part"] == "nebula-field" else ["Making the block light totals again"])


def clear_scatter_do(params, piece, ctx):
    """
    One piece of the `clear-scatter` unit (Boss's F7; pieces, OPS.196): empties the stored rows of one kind of scatter, `params["part"]`:
    "mass" (the massive stars, refused while the bright stars are stored, since they are split from these at the mass limit), "luminosity" (the bright stars, the band with them), "phenomena" or
    "nebula-field". Nothing else is touched.

    Raises:
        RuntimeError: The massive stars are asked for while the bright stars are stored.
    """
    part, name = params["part"], SCATTER_NAMES[params["part"]]
    conn = ctx.db
    if piece.startswith("Checking"):
        ctx.phase(piece)
        ctx.state["lines"] = [f"Cleared the {name} scatter."]
        if not store.scatter_stored(conn, part):
            store.forget_scatter_epoch(conn, ("luminosity", "band") if part == "luminosity" else part)   # drawn, and empty
            conn.commit()
            ctx.state["lines"] = [f"The {name} scatter has nothing stored."]
            ctx.state["nothing"] = True
            return
        if part == "mass" and store.scatter_stored(conn, "luminosity"):
            raise RuntimeError("The bright stars are split from the massive stars at the mass limit -- run "
                               "'planetgen clear-scatter --luminosity' first.")
        if part in ("mass", "luminosity"):
            if store.bright_star_mass_limit(conn) is None:      # no mass pass to split the stars at: they all go
                plan = store.clear_bright_stars_plan()
            else:
                limits = store.scatter_limits_of(conn)
                plan = store.clear_bright_star_pass_plan(part, limits, store.pass_masses(conn, limits))
        elif part == "phenomena":
            plan = store.clear_phenomenon_scatter_plan()
        else:
            plan = store.clear_nebula_field_plan()
        ctx.state["plan"] = plan
    elif ctx.state.get("nothing"):
        return
    elif piece.startswith("Clearing"):
        plan = ctx.state["plan"]
        ctx.step("Statements of the clear", len(plan))
        store.run_steps(conn, plan, _CtxSteps(ctx))
    else:
        ctx.phase(piece)
        ctx.close_db()
        refresh_block_lights(_mysql_config_of(params))


def clear_scatter_gather(params, results, ctx):
    """The `clear-scatter` unit's result: `part` and `lines`, what the run says about it, for the process that started the run to log (this unit may run in a worker)."""
    return {"part": params["part"], "lines": ctx.state["lines"]}


class ClearScatterFollower(UnitBarFollower):
    """
    The clearing of one scatter's stored rows as a stage of a run (Boss's F7, PERF.121, PERF.202): the `clear-scatter`
    command does it in one unit (`clear_scatter_do`, which refuses when the bright stars are split from the massive
    ones) and this side logs what the unit says. The stage is the kind's (`stages.CLEAR_STAGE`).
    """

    def __init__(self, args):
        """The stage is the clear of the kind `args` names."""
        super().__init__(args)
        kind = stages.clear_kind(args)
        self.key, self.label = stages.CLEAR_STAGE[kind].key, stages.CLEAR_STAGE[kind].label

    def on_result(self, unit, result):
        """The unit is back: the bar is full, and its lines are logged here."""
        super().on_result(unit, result)
        for line in result["lines"]:
            log.normal(line)


def clear_scatter(args):
    """`planetgen clear-scatter`'s work on the new queue: the `clear-scatter` command, one unit, and its lines logged."""
    _refusals_as_errors(lambda: followed.run_planned(args, planned_clear_scatter(args)))


def planned_clear_scatter(args):
    """The scatter clear as a `followed.Planned`."""
    follower = ClearScatterFollower(args)
    return followed.Planned([follower], follower.label)


def run_clear_scatter(args):
    """`planetgen clear-scatter` (Boss's F7): `clear_scatter`, the one stage of its run."""
    kind = stages.clear_kind(args)
    stages.begin(stages.clear_stages(args), args, "clear-scatter")
    stages.enter(stages.CLEAR_STAGE[kind].key)
    clear_scatter(args)
    stages.finish()


def run_fill_map_luminosity(args):
    """`planetgen fill-map-luminosity` (PERF.122): `fill_map_luminosity`, its stage and the block light totals."""
    stages.begin(stages.for_command("fill-map-luminosity", args), args, "fill-map-luminosity")
    fill_map_luminosity(args)
    stages.finish()


def run_rescore_habitability(args):
    """`planetgen rescore-habitability` (PERF.122): `fill_habitability`, the one stage of its run."""
    stages.begin(stages.for_command("rescore-habitability", args), args, "rescore-habitability")
    fill_habitability(args)
    stages.finish()


def run_refill_effect_ledger(args):
    """`planetgen refill-effect-ledger` (GEN.1498): `fill_effect_ledger`, the one stage of its run."""
    stages.begin(stages.for_command("refill-effect-ledger", args), args, "refill-effect-ledger")
    fill_effect_ledger(args)
    stages.finish()


def run_fill_nebula_blocks(args):
    """`planetgen fill-nebula-blocks` (MAP.172, PERF.122): `fill_nebula_blocks`, the one stage of its run."""
    stages.begin(stages.for_command("fill-nebula-blocks", args), args, "fill-nebula-blocks")
    stages.enter("nebula-blocks")
    fill_nebula_blocks(args)
    stages.finish()


def run_fill_block_totals(args):
    """`planetgen fill-block-totals` (MAP.259): `fill_block_totals`, the one stage of its run."""
    stages.begin(stages.for_command("fill-block-totals", args), args, "fill-block-totals")
    stages.enter("block-totals")
    fill_block_totals(args)
    stages.finish()


def run_clean_nebula_field(args):
    """`planetgen clean-nebula-field` (PERF.122): `clean_nebula_field`, the one stage of its run."""
    stages.begin(stages.for_command("clean-nebula-field", args), args, "clean-nebula-field")
    stages.enter("nebula-field")
    clean_nebula_field(args)
    stages.finish()
