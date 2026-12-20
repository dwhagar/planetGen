# planetgen/generation/run_galaxy.py

"""
Run Galaxy
==========

The `galaxy` command: many sectors placed as one galaxy, each at its
shell/band/wedge address in the spherical grid, with its systems inside
the sector's own cell. Modes: `--shell` (a shell, or with `--band` one band
of it, or with `--wedge` too one sector), `--shells/--bands/--wedges` (a
span), `--block` (a block of the Galaxy Map's ladder), `--center-sector`/`--radius-pc` (local neighborhood), `--course`,
`--around` (the region of `--radius-pc` around a point, GEN.1128) or none (random start). `--region` moves a single-address or
local-neighborhood run to the anchor sector of the region that holds it (GEN.826).
The sector logic is for runs only: no page or API route generates a sector while it answers (PERF.149), so a visit to an
uncharted cell shows its profile and generates nothing. `regenerate_sector_cell` makes one sector as a run, and an admin's
visit queuing a one-sector run is PERF.204.

What else is here:

- the job queue's commands that the sectors of a run are made of, each with the follower that shows it in the process
  that started the run: the sector stages (`expand_generate_sectors`, `generate_sectors_do`, `SectorsFollower`), the link
  of the new sectors to their neighbors (`link-neighbors`, `LinkFollower`), the bright-star backfill around them and the
  sky tiers it charts (`scatter-backfill`, `BackfillFollower`), the settle of their bodies' paths
  (`settle-sector-paths`, `SettleFollower`) and the block totals brought up to them (`refresh-run-blocks`,
  `RunBlocksFollower`);
- `planetgen sectors`, `link`, `backfill` and `settle` (`run_sectors`, `run_link`, `run_backfill`, `run_settle`): the
  sector stages alone, and the stages after them run on their own for the sectors saved since a start time;
- the fills an API job runs (`generate_sector_neighborhood`, `generate_block`, `regenerate_sector_cell`,
  `settle_named_sectors`) and the estimate of one cell (`estimate_cell`);
- the deferred plan (PERF.214, `_plan_sectors(deferred=True)`): stages that work their sectors out when they open, for a
  run that is built before the galaxy it reads is.
"""

import argparse
import collections
import copy
import math
import os
import time

from planetgen.datasets import catalogue as datasetCatalogue, fetch
from planetgen.db import block_lights, block_stats, connection_loss, nebula_blocks, query, region, region_stats, scatter_systems, sector_paths, sky_tier_ledger, store
from planetgen.generation import bright_stars as brightStars
from planetgen.generation import phenomenon_cuts as phenomenonCuts
from planetgen.generation import bodybeat
from planetgen.galaxy import density, drill, named_regions, region_run, resolution as galaxyResolution, seed as galaxySeed, version_check
from planetgen.queue import commands, engine, itemfile, splitter, units as queueUnits, wrapper
from planetgen import tuning as program_constants
from planetgen.util import log
from planetgen.util.ticker import Ticker
from planetgen.galaxy.profile import profile_at, sector_profile
from planetgen.galaxy.region import Region
from planetgen.galaxy import spherical
from planetgen.galaxy.frame import galactic_radius_pc
from planetgen.galaxy.span import Span, parse_range
from planetgen.galaxy.spherical import (
    SectorCell, enumerate_sectors_within_radius, neighbor_addresses,
    provisional_sector_designation, sector_address_at, sector_position_pc,
)
from planetgen.physics.units import ly_to_pc, pc_to_ly
from planetgen.generation import fill_order, followed, object_timing
from planetgen.generation import nebula_contents as nebulaContents
from planetgen.generation import run_common
from planetgen.generation import run_plan
from planetgen.generation import run_population
from planetgen.generation import run_sector
from planetgen.generation import stages, steps
from planetgen.generation import stats as generationStats
from planetgen.util import draw
from planetgen.util import detmath
from planetgen.util.format import format_duration_seconds, format_megabytes


LARGE_RUN_WARNING_THRESHOLD = 2000
"""int: `--shell I` (and a span) requires `--limit` or `--yes` when it holds
more sectors than this -- a band of shell 200 holds a few hundred, a whole
shell from about shell 12 on. Anything larger takes a real, unbounded amount
of time and disk, so it needs an explicit choice."""


def _format_address(address):
    """`(shell, band, wedge)` as the words the CLI prints."""
    shell_index, band_index, wedge_index = address
    return f"shell {shell_index} band {band_index} wedge {wedge_index}"


class _BatchDensity:
    """
    Checks each address against the galaxy's reach and resolves each
    sector's own `--density` from its sector profile (`galaxy.profile`, the
    skeleton's real position-based `relative_density`), for `galaxy` mode's
    batch/local-neighborhood/random-start generation -- the same mechanism
    a single-address run uses, applied across a whole run instead of every
    sector sharing one flat CLI value.

    The reach check (`galaxy.skeleton.GalaxyBounds.contains`) always
    applies and is the only refusal (GEN.235): a cell the grid has no
    address for is never generated, even with an explicit
    `--density`/`--num-systems`. Past it, an explicit flag is a deliberate,
    uniform override for the whole run (`resolve` returns `args`
    unchanged); otherwise `resolve` sets each sector's density from its
    profile. A sparse sector, in the outline or far out in the halo, is
    generated like any other (GEN.76).

    The skeleton and bounds are fetched once, on first use -- neither
    changes mid-run.
    """

    def __init__(self, config):
        """Nothing is read yet: the skeleton and outline of the database `config` names are read on first use."""
        self._config = config
        self._skeleton = None
        self._bounds = None

    def _load(self):
        """Reads the stored skeleton and outline, once.

        Raises:
            RuntimeError: The galaxy's skeleton has never been built.
        """
        if self._skeleton is None:
            conn = store.get_connection(self._config)
            try:
                self._skeleton = store.get_galaxy_shape(conn)
                self._bounds = store.get_galaxy_bounds(conn)
            finally:
                conn.close()
            if self._skeleton is None:
                raise RuntimeError(
                    "The galaxy's skeleton has never been built (no galaxy_shape row) -- run "
                    "'planetgen plan' first, so every sector can be checked against the galaxy's "
                    "bounds before it is generated."
                )

    @property
    def skeleton(self):
        """The stored `store.GalaxySkeletonInfo`."""
        self._load()
        return self._skeleton

    @property
    def bounds(self):
        """The stored outline, a `galaxy.skeleton.GalaxyBounds`."""
        self._load()
        return self._bounds

    def profile(self, address):
        """The address's `galaxy.profile.SectorProfile`."""
        return sector_profile(address, self.skeleton)

    def resolve(self, args, address, position_pc):
        """
        The arguments one sector generates with: the run's own, or a copy at the sector's profile density.

        Args:
            args (argparse.Namespace): The `galaxy` subcommand's own parsed
                (and validated) arguments.
            address (tuple): This sector's `(shell, band, wedge)`.
            position_pc (tuple): This sector's `(x, y, z)` center, parsecs.

        Returns:
            argparse.Namespace or None: `None` if this address is beyond the
                grid's reach. Otherwise `args` itself when a
                density/count was given explicitly, else a fresh copy with
                `.density` set to this address's profile density (its
                `relative_density`) and `.num_systems` cleared. A sparse
                address is never skipped (GEN.76): the predicted density only
                sets how many systems the draw expects, and the draw always
                runs.
        """
        if not self.bounds.contains(address[0], address[1]):
            return None
        if args.density is not None or args.num_systems is not None:
            return args

        resolved = copy.copy(args)
        resolved.density = profile_at(position_pc, self.skeleton.shape, self.skeleton.edge_pc,
                                      self.skeleton.expected_system_count_at_density_1).density
        resolved.num_systems = None
        return resolved


class _Pending:
    """
    The sectors a run still has to generate, walked and not listed (PERF.36): a batch of a million sectors would hold a
    million resolved copies of the arguments, so a run counts its sectors in a first pass (`survey`), works its estimate
    out from a sample of them (`sample_args`, over `generationStats.SAMPLE_ABOVE`; below that, `items` as a list) and
    resolves each sector only as it is handed to the work queue (`items`, one more pass). The same occupancy,
    reach and `--limit` rules decide every pass.

    Attributes:
        count (int): The sectors to generate; set by `survey`.
        existed (int): The addresses left out because they were already generated, or named in `skip`.
        skipped (int): The addresses left out because they lie beyond the grid's reach.
    """

    def __init__(self, args, walk, place, occupied, batch_density, skip=(), limit=None):
        """
        Args:
            args (argparse.Namespace): The run's arguments.
            walk (callable): `walk()` -> a new iterable of `(address, extra)` each time, in the order to generate.
            place (callable): `place(address, extra)` -> `(position_pc, suffix)` of the sector.
            occupied (set): The addresses already generated.
            batch_density (_BatchDensity): Resolves each sector's own arguments.
            skip (iterable): Addresses to leave out too.
            limit (int or None): Generate at most this many.
        """
        self.args = args
        self._walk = walk
        self._place = place
        self._occupied = occupied
        self._density = batch_density
        self._skip = skip
        self._limit = limit
        self.count = self.existed = self.skipped = 0

    @classmethod
    def of_addresses(cls, args, addresses, occupied, batch_density, edge_pc, limit=None):
        """The addresses `addresses()` yields (a callable giving a fresh iterable each time)."""
        return cls(args, lambda: ((address, None) for address in addresses()),
                   lambda address, _extra: (sector_position_pc(*address, edge_pc), ""),
                   occupied, batch_density, limit=limit)

    @classmethod
    def of_candidates(cls, args, candidates, occupied, batch_density, suffix="", skip=()):
        """The `_neighborhood_candidates` list, with `suffix` (it may hold `{distance}`, pc) on each."""
        return cls(args, lambda: ((candidate[:3], candidate) for candidate in candidates),
                   lambda _address, candidate: (candidate[3:6], suffix.format(distance=candidate[6])),
                   occupied, batch_density, skip=skip)

    def _eligible(self):
        """The `(address, extra)` to generate, counting `existed` and `skipped` as it goes."""
        existed = skipped = taken = 0
        bounds = self._density.bounds
        for address, extra in self._walk():
            if address in self._occupied or address in self._skip:
                existed += 1
                continue
            if self._limit is not None and taken >= self._limit:
                break
            if not bounds.contains(address[0], address[1]):
                log.debug("Skipped %s, beyond the grid's reach.", _format_address(address))
                skipped += 1
                continue
            taken += 1
            yield address, extra
        self.count, self.existed, self.skipped = taken, existed, skipped

    def survey(self):
        """Counts the sectors to generate (`count`, `existed`, `skipped`)."""
        for _entry in self._eligible():
            pass
        return self.count

    def items(self):
        """Each sector to generate as a `_submit_batch` item `(address, position_pc, sector_args, suffix)`, resolved as
        it is reached."""
        for address, extra in self._eligible():
            position_pc, suffix = self._place(address, extra)
            yield address, position_pc, self._density.resolve(self.args, address, position_pc), suffix

    def located(self):
        """Each address to generate with its suffix (`place`'s second answer), in order, its sector unresolved."""
        for address, extra in self._eligible():
            yield address, self._place(address, extra)[1]

    def addresses(self):
        """The addresses to generate, in order, unresolved (a run's cut needs no more than where its sectors are)."""
        for address, _extra in self._eligible():
            yield address

    def sample_args(self, size=None):
        """The resolved arguments of `size` sectors spread evenly through the run (`generationStats.sample_positions`);
        `survey` first."""
        wanted = generationStats.sample_positions(self.count, size)
        sample = []
        if not wanted:
            return sample
        for place, (address, extra) in enumerate(self._eligible()):
            if place == wanted[len(sample)]:
                position_pc, _suffix = self._place(address, extra)
                sample.append(self._density.resolve(self.args, address, position_pc))
                if len(sample) == len(wanted):
                    break
        return sample


def _plan_pending(pending):
    """
    Counts what `pending` (a `_Pending`) has to generate and chooses how the run goes on (PERF.36): up to
    `generationStats.SAMPLE_ABOVE` sectors, a list with the estimate worked out from all of them; above it, the sectors
    streamed as they are submitted and the estimate worked out from a sample.

    Returns:
        tuple: `(batch, estimate_args, total)`: the items to submit (a list or a generator), the arguments the estimate
            reads and the size of the run when they are a sample of it (else `None`).
    """
    if pending.survey() > generationStats.SAMPLE_ABOVE:
        return pending.items(), pending.sample_args(), pending.count
    batch = list(pending.items())
    return batch, [item[2] for item in batch], None


HOT_HOST_PATTERN = "^(O[0-9]|B[012])V"
"""str: The spectral types that can light an emission region (`tuning.NEBULA_HOST_RULES`: O and B0 to B2 rows)."""


def _emission_hosts(conn, skeleton, address, profile):
    """
    The emission regions (D and E) lit by the pre-placed hot stars of the sectors around `address` (GEN.321): every
    `bright_stars` row, built or not, within the reach of a region's members of the sector's cube, rolled as its own
    sector rolled it (`nebula_contents.row_host`, with that sector's `"nebula"` factor), as `(nebula, host_name,
    host_position_pc)`. The sector's own stars are left out: its fill makes their regions itself. A hot star the
    scatter did not place is no row, so its region reaches no neighbor.
    """
    reach = profile.edge_pc * math.sqrt(3) / 2 + nebulaContents.emission_reach_pc()
    rows = region.region_rows(
        conn, "bright_stars",
        "p.shell_index, p.band_index, p.wedge_index, p.star_type, p.age_gy, p.mass_kg, p.temperature_k, "
        "p.position_x_mpc, p.position_y_mpc, p.position_z_mpc",
        ("p.position_x_mpc / 1000.0", "p.position_y_mpc / 1000.0", "p.position_z_mpc / 1000.0"),
        profile.position_pc, reach, where=f"p.star_type REGEXP '{HOT_HOST_PATTERN}'")
    factors, found = {}, []
    for row in sorted((dict(r) for r in rows),
                      key=lambda r: (r["shell_index"], r["band_index"], r["wedge_index"], r["position_x_mpc"],
                                     r["position_y_mpc"], r["position_z_mpc"])):
        host_address = (row["shell_index"], row["band_index"], row["wedge_index"])
        if host_address == tuple(address) or nebulaContents.row_host(row) is None:
            continue
        if host_address not in factors:
            factors[host_address] = sector_profile(host_address, skeleton).kind_factors.get("nebula", 1.0)
        host = nebulaContents.row_host(row, factors[host_address])
        if host is not None:
            found.append(host)
    return found


def _fill_context(args, address):
    """The `brightStars.FillContext` for one galaxy sector: its sector
    profile (`galaxy.profile`: the population mix and the rest), its unfilled pre-placed bright stars down to its own level and
    mass (`store.bright_star_fill_level`, `store.bright_star_fill_mass_limit`:
    its backfill's, GEN.44, GEN.187, else the galaxy scatter's), and its unbuilt scattered phenomena when the galaxy's
    phenomenon scatter ran (GEN.100). `None` without a stored skeleton
    (nothing to take the mix from).

    It also holds the cell's resolution (`galaxy.resolution.cell_resolution`), the remnants the phenomenon scatter left
    below its cut (GEN.168), the hot stars of the sectors around that light emission regions here (`_emission_hosts`,
    GEN.321), what the sector already holds from elsewhere (`store.arrived_residents`, GEN.1124), the stored member trees
    of its rows (GEN.315, GEN.1893) and the orbit epoch. Before it reads the sector's stars it draws more of them: a cell
    above the star ceiling is drawn down to its cap (GEN.281), and any other cell down to the deepest backfill floor
    (`_take_to_the_deepest_floor`, GEN.633)."""
    config = store.mysql_config_from_args(args)
    conn = store.get_connection(config)
    try:
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            return None
        profile = sector_profile(address, skeleton)
        residents = store.arrived_residents(conn, address)
        limits, backfill_seed = run_plan._scatter_limits_and_seed(conn, skeleton)
        # The resolution reads the reference metallicity, which depends on the galaxy's own disk scale length: bind the
        # galaxy as the fill will, so the cell is aimed at the number its stored stats then record.
        with galaxySeed.seeded(skeleton.galaxy_seed, "sector", address,
                               disk_scale_length_pc=skeleton.shape.disk_scale_length_pc, shape=skeleton.shape):
            resolution = galaxyResolution.cell_resolution(
                profile, skeleton.cell_star_ceiling, skeleton.fill_luminosity_cap_sol,
                limits.mass_limit_at(address[0], address[1]))
        if resolution.capped:
            # GEN.281: a cell above the ceiling is taken down to the cap and no further.
            run_plan._draw_sector_bands(conn, skeleton, [tuple(address)], resolution.luminosity_cap_sol,
                                        limits, backfill_seed)
        if not resolution.capped:
            _take_to_the_deepest_floor(config, skeleton, address, limits, backfill_seed)
            conn.commit()   # the draw ran on a connection of its own: this one's snapshot must see its stars (and the remnants it drew, GEN.1682)
        phenomena = below_cut = None
        phenomenon_trees = {}
        settings = store.phenomenon_scatter_settings(conn)
        if settings is not None:
            phenomena = store.phenomena_for_sector(conn, *address)
            # GEN.1893: a remnant or planetary nebula row with members is built from the tree it stored, as a star row is
            phenomenon_trees = scatter_systems.read_stored_trees(conn, "phenomenon_scatter", [r["id"] for r in phenomena if r.get("member_count")])
            seed, min_mass_solar = settings
            if min_mass_solar is not None:
                # GEN.377: the cut of the sector's own band (the core, the baseline or the halo), as the scatter placed its phenomena.
                min_mass_solar = phenomenonCuts.Cuts.of(skeleton, min_mass_solar).cut_at(address[0], address[1])
            if min_mass_solar is not None and not resolution.capped and not store.sector_holds_below_cut_remnants(conn, address, min_mass_solar):
                # GEN.168: what the scatter left below its cut, at the
                # density it used (the plan's, not this sector's own roll). A capped cell makes no remnant of its
                # own: they are dark, below the cap, and part of what it leaves unresolved. A sector the backfill
                # drew them for before (GEN.1682) holds them as scatter rows, which `phenomena` has just read: the
                # fill builds those and draws none again.
                expected = profile.expected_systems
                below_cut = brightStars.BelowCut(tuple(address), min_mass_solar, seed, expected)
        level = store.bright_star_fill_level(conn, *address)
        mass_limit = store.bright_star_fill_mass_limit(conn, *address)
        emission_hosts = _emission_hosts(conn, skeleton, address, profile)
        if level is None and mass_limit is None:
            return brightStars.FillContext(profile, phenomenon_rows=phenomena, below_cut=below_cut,
                                           resolution=resolution, emission_hosts=emission_hosts, residents=residents,
                                           phenomenon_trees=phenomenon_trees, orbit_epoch_unix=store.get_orbit_epoch_unix(conn))
        rows = store.bright_stars_for_sector(conn, *address)
        # GEN.315: a row with members is built from the tree it stored
        member_trees = scatter_systems.read_stored_trees(conn, "bright_stars", [r["id"] for r in rows if r.get("member_count")])
        orbit_epoch_unix = store.get_orbit_epoch_unix(conn)
        clusters = {each.id: each for each in store.get_galaxy_components(conn, kind="cluster", ids=[r["cluster_id"] for r in rows if r.get("cluster_id")])}
    finally:
        conn.close()
    return brightStars.FillContext(profile, rows, min_luminosity_sol=level, clusters=clusters,
                                   phenomenon_rows=phenomena, below_cut=below_cut, star_mass_limit_sol=mass_limit,
                                   resolution=resolution, emission_hosts=emission_hosts, member_trees=member_trees,
                                   orbit_epoch_unix=orbit_epoch_unix, residents=residents, phenomenon_trees=phenomenon_trees)


def _take_to_the_deepest_floor(config, skeleton, address, limits, seed):
    """
    GEN.633: before a sector is filled, takes its pre-placed bright stars down to the deepest floor the mass backfill
    ever uses (the first of `BRIGHT_STAR_BACKFILL_RING_MASSES_SOL`), whatever the backfill has reached so far. The
    backfill skips a sector once it is filled, so without this a sector the backfill reached first held the dimmer
    stars of its ring and one generated before the backfill reached it did not, and its contents depended on the order
    the sectors were generated in. A sector's draw is seeded from the scatter's seed, its address and fixed mass
    bands, so the stars drawn here are the ones the backfill would have drawn, and a sector the backfill already took
    to a heavier floor is topped up with only the masses it lacks. A sector at or below the floor (a band whose mass
    limit already reaches it) is left alone.

    The draw runs on a connection of its own, so the fill's connection keeps its snapshot; the draw itself runs at READ COMMITTED and
    a deadlock or lock wait timeout ends the unit and the engine runs it again (`contention.run_once`, OPS.261): the fills of
    several workers write `bright_stars` rows at once.
    """
    floor = float(min(program_constants.BRIGHT_STAR_BACKFILL_RING_MASSES_SOL))
    mass_limit = limits.mass_limit_at(address[0], address[1])
    if mass_limit is not None and mass_limit <= floor:
        return
    conn = store.get_connection(config)
    try:
        run_plan._draw_sector_masses(conn, skeleton, {tuple(address): floor}, limits, seed)
    finally:
        conn.close()


def backfill_step_targets(addresses, bounds, step_masses=None):
    """
    The mass backfill's steps (GEN.187) outward from some sectors: step 1 is
    the sectors a face away from `addresses` (no diagonals,
    `spherical.neighbor_addresses`), step 2 the ones a face away from step 1,
    and so on, one step per entry of `step_masses` (default
    `program_constants.BRIGHT_STAR_BACKFILL_RING_MASSES_SOL`). Cells outside the
    galaxy's outline (`bounds`) are left out.

    Returns:
        dict: `(shell, band, wedge)` -> the lightest initial mass (solar
            masses) its step takes stars down to; the nearest step has the
            lowest. `addresses` themselves are not in it.
    """
    masses = program_constants.BRIGHT_STAR_BACKFILL_RING_MASSES_SOL if step_masses is None else step_masses
    seen = set(addresses)
    frontier = sorted(seen)
    targets = {}
    for mass in masses:
        following = set()
        for address in frontier:
            for neighbor in neighbor_addresses(*address):
                if neighbor in seen or not bounds.qualifies(neighbor[0], neighbor[1]):
                    continue
                seen.add(neighbor)
                following.add(neighbor)
        for address in following:
            targets[address] = float(mass)
        frontier = sorted(following)
        if not frontier:
            break
    return targets


def backfill_bright_stars_around(config, centers_pc, progress=None):
    """
    The bright-star backfill around generated sectors (GEN.23; by initial
    mass in steps since GEN.187, per sector since GEN.44): the sectors a face
    away from `centers_pc`' sectors get every star born from 1 solar mass
    up, the step after that from 2, then 5, then 8
    (`backfill_step_targets`); past the fourth step the scatter's own mass
    limit stands. A sector filled, or already taken that deep (by an earlier
    backfill, or by the scatter's mass pass), is skipped, and one a nearer
    sector reaches later is topped up with only the masses it lacks, so no
    star is ever drawn twice. A sector with no level anywhere that still
    holds stars is left over from a run that failed part way: they are wiped
    and it is drawn whole.

    Sectors are drawn a few hundred at a time, under their rows' locks,
    and each one's new mass is written in the transaction that writes its
    stars. A sector's draw is seeded from the galaxy's scatter seed, its
    address and fixed mass bands (`brightStars.backfill_mass_cells`), so it
    is the same whichever sector reached it first, and whatever steps took
    it there.

    No run calls this: a run draws the same backfill as units of the `scatter-backfill` stage
    (`expand_backfill_bright_stars`, `backfill_do`). This one call is what the tests and
    `tests/sector_support` backfill with (the wiring register lists it as kept by design).

    Args:
        config (MySQLConfig): Connection parameters.
        centers_pc (list): Generated sectors' `(x, y, z)` centers,
            galaxy-frame parsecs.
        progress (Progress, optional): A live `_generation_progress`
            display: the backfill adds its own bar, counting the sectors
            it visits, with its ETA (PERF.28).

    Returns:
        dict: `sectors` (drawn now) and `stars` (placed now), both int;
            zeros without a stored skeleton.
    """
    summary = {"sectors": 0, "stars": 0}
    shells = {}
    # Finding the sectors to draw can take a while on a large run; the
    # bar is there from the start (ADM.26), unmeasured until the count is known.
    bar = steps.Step("Bright-star backfill (finding sectors)", "backfill", None, progress=progress,
                     stats=run_common._stats_for_config(config)).__enter__()
    failed = True
    conn = store.get_connection(config)
    try:
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            return summary
        limits, seed = run_plan._scatter_limits_and_seed(conn, skeleton)
        todo = backfill_targets(conn, skeleton, limits, centers_pc)
        on_sector = None
        if todo:
            bar.update(description="Bright-star backfill (sectors)", total=len(todo))

            def on_sector():
                """Advances the bar by the sector just drawn."""
                bar.update(advance=1)
        drawn = run_plan._draw_sector_masses(conn, skeleton, todo, limits, seed,
                                             on_sector=on_sector, shells=shells)
        summary["sectors"], summary["stars"] = drawn
        failed = False
    except BaseException:
        conn.rollback()
        raise
    finally:
        conn.close()
        bar.close(success=not failed)     # nothing to draw: no bar left unmeasured
    run_plan.log_shells("Bright-star backfill", shells)
    if summary["sectors"]:
        log.debug("Bright-star backfill: %s stars in %s sector(s), masses %s Msun.", summary["stars"], summary["sectors"],
                  ",".join(f"{mass:g}" for mass in program_constants.BRIGHT_STAR_BACKFILL_RING_MASSES_SOL))
    return summary


def backfill_targets(conn, skeleton, limits, centers_pc):
    """
    The sectors a bright-star backfill around `centers_pc` has stars to draw in, found once from the stored galaxy
    (PERF.108): the sectors out from the centers' sectors (`backfill_step_targets`) that a band's mass limit does not
    already cover (GEN.333), that are not filled and that are not already taken that deep.

    Returns:
        dict: `(shell, band, wedge)` -> the lightest initial mass to place there, solar masses.
    """
    bounds = store.get_galaxy_bounds(conn)
    centers = {sector_address_at(center, skeleton.edge_pc) for center in centers_pc}
    targets = backfill_step_targets(centers, bounds)
    # GEN.333: a sector backfills the masses under its own band's mass limit.
    targets = {address: mass for address, mass in targets.items()
               if (limit := limits.mass_limit_at(address[0], address[1])) is None or mass < limit}
    held = store.sector_bright_masses(conn, targets)
    filled = store.get_occupied_addresses(conn, {address[0] for address in targets})
    return {address: mass for address, mass in targets.items()
            if address not in filled and mass < held.get(address, math.inf)}


def _chunks(items, unit_size, units_max):
    """`items` cut in order into static chunks (PERF.107): each of at least `unit_size`, and at most `units_max` of them, the same
    at any worker count. Returns `(size, chunks)`."""
    size = max(unit_size, -(-len(items) // units_max))
    return size, [items[start:start + size] for start in range(0, len(items), size)]


def _database_now(config):
    """The database's clock, on a connection of its own (the start a stage's `since` is measured from)."""
    conn = store.get_connection(config)
    try:
        return store.database_now(conn)
    finally:
        conn.close()


BACKFILL_UNIT_CELLS = 10_000
"""int: The fewest sectors a backfill unit draws (PERF.108): the draw is about 0.06 ms a sector, so a smaller unit is
mostly overhead."""

BACKFILL_UNITS_MAX = 2000
"""int: The most units a backfill is cut into, however many sectors it has."""


def expand_backfill_bright_stars(params):
    """
    The `scatter-backfill` command's stage (PERF.108): the sectors to draw (`backfill_targets` around the sectors
    created since `params["since"]`, or around `params["center_pc"]` for an API job's one requested sector) are found once, here, and cut in order into static chunks of at least
    `BACKFILL_UNIT_CELLS` sectors (and at most `BACKFILL_UNITS_MAX` chunks), the same at any worker count. A stage with
    nothing to draw is one empty unit, so the stage still stores its row.
    """
    conn = store.get_connection(_mysql_config_of(params))
    try:
        skeleton = store.get_galaxy_shape(conn)
        todo, centers = {}, []
        skip = sky_skip = None
        if skeleton is not None:
            limits, _seed = run_plan._scatter_limits_and_seed(conn, skeleton)
            centers = ([tuple(params["center_pc"])] if params.get("center_pc") is not None
                       else store.sector_centers_since(conn, params["since"]))
            todo = backfill_targets(conn, skeleton, limits, centers)
            skip = None if centers else "the run generated no sector"
            if not limits.scatter_ran and params.get("sky_limit") is not None and centers:
                # OPS.256: a plan-and-stop galaxy has no scatter, so no luminosity level or mass limit to cost and draw a sky ring by (`sky_charting.walk_edges_and_ceiling`): no sky yet
                sky_skip = "the galaxy has no star scatter yet, so there is no level to chart a sky under"
    finally:
        conn.close()
    addresses = sorted(todo)
    _size, chunks = _chunks(addresses, BACKFILL_UNIT_CELLS, BACKFILL_UNITS_MAX)
    units = [({"database": params["database"], "items": [[*address, todo[address]] for address in chunk]}, float(len(chunk)))
             for chunk in chunks]
    sky, sky_detail = _sky_units(params, centers) if params.get("sky_limit") is not None and centers and sky_skip is None else ([], {})
    return commands.Expansion((units or [({"database": params["database"], "items": []}, 1.0)]) + sky,
                              {"sectors": len(addresses), **({"sky_costs": [cost for _unit, cost in sky], **sky_detail} if sky else {}),
                               **({} if sky_skip is None else {"sky_skip": sky_skip}), **({} if skip is None else {"skip": skip})})


SKY_SECTOR_SECONDS = 6.0e-5
"""float: What drawing a sector costs the bar of the backfill (the draw is about 0.06 ms a sector, `BACKFILL_UNIT_CELLS`): a sky unit's predicted seconds are turned into the bar's
unit of sectors with it."""

SKY_WRITE_FACTOR = 4.6
"""float: How many times the walk's predicted seconds (`sky_tiers.BLOCK_VISIT_SECONDS` a visit) a sky unit really takes: locking and writing the cells costs more than finding them. Measured on a full default galaxy,
one 7.5 observer cell 2,500 pc from the center, one worker: 1,826 s against 398 s predicted."""


SKY_PARTS = 16
"""int: How many units the sky draw of a backfill stage is cut into (OPS.253), whatever the worker count (the plan of a stage is the same at any): each draws its share of the rows of every sphere
(`sky_charting.chart_part`). More shares than workers, so the workers that finish early take another, and few enough that the walk each makes of a sphere's rows (every share looks at them all) stays small
beside the draw. (a setting of the run, defined by the work and the log it writes, not by physics)"""


def _sky_units(params, centers):
    """
    The units that draw the sky tiers (VIEW.25) of the observer cells the new sectors lie in (OPS.253): the observer cells (`sky_charting.observer_cell`) that the ledger does not hold all of, in
    order, each with the tiers it owes (what an earlier cell of the list draws is not owed again, as the draw one cell at a time finds it), and `SKY_PARTS` units that each draw their share of the rows
    of every one of those spheres (`sky_charting.chart_part`) side by side. Nothing waits for another unit: a cell is in one share of each sphere, and a share draws its cells in the order the draw of
    the whole takes them. The stage's `conclude` (`conclude_backfill`) records the spheres once every unit is in. A unit's cost is its share of the predicted seconds of the tiers
    (`sky_tiers.visits`), in the bar's unit of sectors.

    Returns:
        tuple: `(units, detail)`: the `(args, cost)` pairs and what the stage's plan says of them (JSON-able): `sky_cells` (the observer cells drawn), `sky_spheres` (the spheres to record at the end
            of the stage, in the order they are drawn) and `sky_floors` (`sky_tiers.floor_table` of the first cell).
    """
    from planetgen.generation import sky_charting, sky_tiers
    limit = float(params["sky_limit"])
    conn = store.get_connection(_mysql_config_of(params))
    try:
        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            return [], {}
        limits, _seed = run_plan._scatter_limits_and_seed(conn, skeleton)
        ledger = sky_tier_ledger.read(conn)
    finally:
        conn.close()
    cells = {}
    for center in centers:
        cell, center = sky_charting.observer_cell(center)
        cells[cell] = center
    observers, spheres, seconds, floors = [], [], 0.0, []
    for number, cell in enumerate(sorted(cells), 1):
        log.normal(f"Planning the sky draw: observer cell {number:,} of {len(cells):,}.")
        center, tiers = sky_charting.plan(cells[cell], limit, skeleton.edge_pc, limits=limits, skeleton=skeleton)
        owed = sky_charting.owed_tiers(tiers, ledger, center)
        if not owed:
            continue
        observers.append([list(center), sky_charting.tiers_owed(tiers, ledger, center)])
        if not floors and tiers.curve is not None:
            floors = sky_tiers.floor_table(tiers, tiers.curve, sky_tiers.FLOOR_DISTANCES_PC)
        seconds += sum(tier.visits for tier in owed) * sky_tiers.BLOCK_VISIT_SECONDS * SKY_WRITE_FACTOR
        drawn = [sky_charting.tier_draw(tier, center) for tier in sky_charting.tiers_in_order(tiers) if tier in owed]
        spheres.extend({"kind": d.kind, "low": d.low, "high": d.high, "center": list(d.center), "radius": d.radius_pc} for d in drawn)
        ledger = sky_tier_ledger.Ledger((*ledger.draws, *drawn))       # the cells after this one find these drawn
    if not observers:
        return [], {}
    share = seconds / SKY_PARTS
    # OPS.134: the unit's own expected seconds, which its time limit is a multiple of (`units.enqueue_units`): the stage's average is the sectors'
    units = [({"database": params["database"], "sky": {"observers": observers, "limit": limit, "part": [index, SKY_PARTS]}, "expected_seconds": share},
              max(share / SKY_SECTOR_SECONDS, 1.0)) for index in range(SKY_PARTS)]
    return units, {"sky_cells": len(observers), "sky_spheres": spheres, "sky_floors": floors}


def conclude_backfill(params, plan, results, seconds):
    """
    The `conclude` of the `scatter-backfill` command (OPS.253): once every unit is in, the spheres of the sky draw (`plan["detail"]["sky_spheres"]`) are recorded in the ledger
    (`sky_tier_ledger.conclude_parts`), in the order they were drawn, so the readers of the ledger see them whole and only then. A stage with no sky draw records nothing.
    """
    spheres = plan.get("sky_spheres") or []
    if not spheres:
        return {}
    from planetgen.db import sky_tier_ledger
    conn = store.get_connection(_mysql_config_of(params))
    try:
        recorded = sky_tier_ledger.conclude_parts(conn, [sky_tier_ledger.Draw(item["kind"], float(item["low"]), None if item["high"] is None else float(item["high"]),
                                                                              tuple(item["center"]), float(item["radius"])) for item in spheres])
        conn.commit()
    finally:
        conn.close()
    return {"sky_spheres_recorded": recorded}


def _progress_into(ctx, name, whole_unit=False):
    """
    An `on_progress(done, total)` that counts into the unit's second level (OPS.192): the first call names the count, each after it adds what was done since.

    Args:
        whole_unit (bool): The count is all the unit's work (a unit of one piece, whose own count stands at 0 of 1 until the piece ends, OPS.269): the unit's own count follows it too, as the share
            of the count done, so what follows the unit (the backfill bar, the queue page, the stage's ETA) sees it move.
    """
    last = [None]

    def progress(done, total):
        """Counts `done` of `total` into the unit's second level (and the unit's own count, with `whole_unit`)."""
        if last[0] is None:
            ctx.step(name, total)
            last[0] = 0
        ctx.advance(done - last[0])
        last[0] = done
        if whole_unit and total > 0.0:
            ctx.report(min(max(done / total, 0.0), 1.0), 1.0)

    return progress


def backfill_pieces(unit_args, cursor):
    """
    The pieces of one `scatter-backfill` unit (OPS.202), after `cursor`: a sky unit is one piece (its observer cell's tiers, `_sky_cell`); a unit of sectors has one piece for each
    `run_plan.BACKFILL_CHUNK_SECTORS` sectors, the chunk the draw already made one transaction of (DB.114), in the sorted order it drew them in.
    """
    if unit_args.get("sky") is not None:
        return [{"sky": True}][cursor:]
    items = sorted(unit_args["items"], key=lambda item: tuple(item[:3]))
    size = run_plan.BACKFILL_CHUNK_SECTORS
    return [{"items": items[start:start + size]} for start in range(0, len(items), size)][cursor:]


def backfill_do(unit_args, piece, ctx):
    """
    One piece of a `scatter-backfill` unit (PERF.108, OPS.202): a sky piece draws its cell's tiers (`_sky_cell`); a chunk of sectors is drawn down to the target masses (`run_plan._draw_sector_masses`,
    each sector rechecked under its lock), every sector from its own seed, so the stars are the same whichever sector reached it first and at any worker count. The galaxy's shape, the scatter limits, the
    blocks' candidates and the sky ledger are read once for the unit (`ctx.kept`), as the draw read them once before the engine cut it into pieces.

    Returns:
        dict: `sectors` (drawn), `stars` (placed) and `shells`, the stars placed per shell and kind (`shell index as text` -> `[[label, plural, count], ...]`); a sky piece's is `_sky_cell`'s.
    """
    if piece.get("sky"):
        return _sky_cell(unit_args, ctx)
    conn = ctx.db
    ctx.kept("sectors-counted", lambda: ctx.step("Sectors", len(unit_args["items"])) or True)
    targets = {tuple(item[:3]): item[3] for item in piece["items"]}
    skeleton = ctx.kept("skeleton", lambda: store.get_galaxy_shape(conn))
    shells = {}
    sectors = stars = 0
    try:
        if skeleton is not None and targets:
            limits, seed = ctx.kept("scatter-limits", lambda: run_plan._scatter_limits_and_seed(conn, skeleton))
            sectors, stars = run_plan._draw_sector_masses(conn, skeleton, targets, limits, seed, on_sector=ctx.advance, shells=shells, blocks=ctx.kept("blocks", dict),
                                                          sky_ledger=ctx.kept("sky-ledger", lambda: sky_tier_ledger.read(conn)))
        else:
            ctx.advance(len(targets))
    except BaseException:
        conn.rollback()
        raise
    return {"sectors": sectors, "stars": stars,
            "shells": {str(shell): [[*label, count] for label, count in types.items()] for shell, types in shells.items()}}


def backfill_gather(unit_args, results, ctx):
    """
    The unit's result from its pieces': `sectors`, `stars`, `visited` (the unit's sectors) and `shells` (the pieces' counts added in the order the kinds first appeared); a sky unit's is its one piece's.
    """
    if unit_args.get("sky") is not None:
        return results[0]
    shells = {}
    for result in results:
        for shell, types in result["shells"].items():
            into = shells.setdefault(shell, {})
            for *label, count in types:
                into[tuple(label)] = into.get(tuple(label), 0) + count
    return {"sectors": sum(result["sectors"] for result in results), "stars": sum(result["stars"] for result in results), "visited": len(unit_args["items"]),
            "shells": {shell: [[*label, count] for label, count in types.items()] for shell, types in shells.items()}}


SKY_UNIT_CONNECTION_TRIES = 3
"""int: How many connections a sky unit may use up, one after another, to lose to MySQL before it fails."""


def _sky_cell(unit_args, ctx):
    """
    The piece of one share of the stage's sky tiers (VIEW.25, OPS.253, `sky_charting.chart_part`): for each observer cell the stage owes tiers to, each tier from the top down over this share of its rows, in
    committed batches; a tier stopped part way goes on from its last batch. The second-level count (OPS.192) is the predicted cell visits of the share (`sky_charting.chart_part`'s `progress`), so it
    moves with every batch (OPS.134).

    Returns:
        dict: As `backfill_do`, with `sectors` 0, `stars` the stars drawn, no `shells`, and `sky`: `stars`, `seconds` and `spheres` (the shares of tiers drawn).
    """
    from planetgen.generation import sky_charting
    sky = unit_args["sky"]
    before, opened, ticked = None, 0.0, 0.0
    progress = _progress_into(ctx, "Sky tiers", whole_unit=True)

    for attempt in range(1, SKY_UNIT_CONNECTION_TRIES + 1):
        conn = ctx.db
        try:
            if before is not None:
                connection_loss.explain(conn, before, time.monotonic() - ticked, time.monotonic() - opened)      # DB.115: what the new connection says about the lost one
            before, opened = connection_loss.facts(conn), time.monotonic()
            ticked = opened

            def tick(batches, cells, stars):
                """Notes when the last batch was committed, which a lost connection's explanation reports."""
                nonlocal ticked
                ticked = time.monotonic()

            result = sky_charting.chart_part(conn, [(tuple(center), owed) for center, owed in sky["observers"]], float(sky["limit"]), tuple(sky["part"]),
                                             on_batch=tick, progress=progress)
            break
        except BaseException as exc:
            conn.rollback()
            # The draw is long (a cell can take half an hour) and MySQL may drop its connection; every batch is committed and the ledger
            # records the spheres, so a fresh connection goes on from the last batch (and the server released the draw's named lock with the old one).
            if attempt == SKY_UNIT_CONNECTION_TRIES or not store.is_lost_connection(exc):
                raise
            log.warning(f"Sky tiers: the connection to MySQL was lost ({exc!r}); going on from the last committed batch on a new one (try {attempt + 1} of {SKY_UNIT_CONNECTION_TRIES}).")
            ctx.close_db()
    drawn = [item for item in result["tiers"] if not item.skipped]
    return {"sectors": 0, "stars": result["stars"], "shells": {},
            "sky": {"stars": result["stars"], "seconds": result["seconds"], "spheres": len(drawn)}}


class BackfillFollower(followed.Follower):
    """
    The bright-star backfill of a run on the queue (PERF.108): the wrapper selects the `scatter-backfill` command from
    this run's steps, finds the sectors to draw once and cuts them into units (`expand_backfill_bright_stars`), this
    process follows the units with a bar of the sectors they visit (PERF.28) and says how many stars each shell was
    given, and the unit that completes the stage stores the stage's row. The sky tiers' units run beside the sectors' (their
    predicted cost counted on the same bar), and the log gets a line of the stage's real counts every `STATUS_SECONDS`.

    Args:
        args (argparse.Namespace): The run's arguments.
        started_at (datetime): The database's clock when the run started (or the deferred clock of the sectors stage,
            `wrapper.opened_by`): the backfill goes out from the sectors created since.
        center_pc (tuple, optional): Backfill around this one point instead (an API job's requested sector, GEN.30).

    Attributes:
        summary (dict): `sectors` (drawn) and `stars` (placed), summed over the units.
    """

    key = "backfill"
    label = "Bright-star backfill"

    def __init__(self, args, started_at, center_pc=None):
        """Nothing is counted yet: the bar, the sky parts and the units' credit are set when the plan comes (`on_plan`)."""
        super().__init__(args)
        self.started_at, self.center_pc = started_at, center_pc
        self.summary = {"sectors": 0, "stars": 0}
        self.shells = {}
        self.sky = []
        self.bar = None
        self.sky_costs = []
        self.chunks = 0
        self.credited = {}
        self.finished = set()
        self.sky_cells, self.sky_floors = 0, []
        self.clock = time.monotonic
        self.opened = self.said = None
        self.step = None
        self.total = 0.0
        self.sectors_planned = 0

    def params(self):
        """The stage's parameters: `since`, and `center_pc` and `sky_limit` (the level the sky tiers are charted under,
        `sky_charting.limit_of`) when there are any."""
        from planetgen.generation import sky_charting
        sky_limit = sky_charting.limit_of(self.args)
        return {"since": since_param(self.started_at),
                **({} if self.center_pc is None else {"center_pc": list(self.center_pc)}),
                **({} if sky_limit is None else {"sky_limit": sky_limit})}

    def on_plan(self, plan):
        """Says what the stage draws (or why it draws nothing) and opens its bar: the sectors to draw plus what the sky
        parts are predicted to cost, in sectors."""
        if plan["detail"].get("skip"):
            log.normal(f"Nothing to backfill: {plan['detail']['skip']}.")
            return
        if plan["detail"].get("sky_skip"):
            log.normal(f"No sky tiers are drawn: {plan['detail']['sky_skip']}.")
        self.sky_cells, self.sky_floors = int(plan["detail"].get("sky_cells") or 0), plan["detail"].get("sky_floors") or []
        if self.sky_cells:
            log.normal(f"Drawing the sky tiers of {self.sky_cells} observer cell(s) in {len(plan['detail'].get('sky_costs', ()))} parts at once, next to the sectors' backfill.")
        log.normal("Backfilling the bright stars out from the edge of the run...")
        self.sky_costs = [float(cost) for cost in plan["detail"].get("sky_costs", ())]
        self.chunks = plan["units"] - len(self.sky_costs)
        self.bar = self.hold(steps.Step("Bright-star backfill (sectors)", "backfill", 1, args=self.args,
                                        progress=self.progress, workers=self.workers))
        self.total = float(max(plan["detail"]["sectors"] + sum(self.sky_costs), 1))
        self.sectors_planned = int(plan["detail"]["sectors"])
        self.bar.update(total=self.total)
        self.opened = self.said = self.clock()

    def _credit(self, unit, amount):
        """Moves the bar to `amount` of the bar's own unit (sectors) for `unit`, never back: a unit's own counter and its result both say how far it is."""
        before = self.credited.get(unit, 0.0)
        if self.bar is not None and amount > before:
            self.credited[unit] = amount
            self.bar.update(advance=amount - before)

    def on_progress(self, unit, done, estimate):
        """A unit still working: a sector chunk counts the sectors it has drawn, a sky cell its share of the sectors its predicted seconds are worth (OPS.253: the bar did not move for the hours a sky cell takes)."""
        if self.bar is None or estimate <= 0.0:
            return
        if unit < self.chunks:
            self._credit(unit, min(done, estimate))
        elif unit - self.chunks < len(self.sky_costs):
            self._credit(unit, self.sky_costs[unit - self.chunks] * min(done / estimate, 1.0))
        self.say()

    def on_step(self, step):
        """The count inside the units still working (OPS.192) is kept for the status line (OPS.282) and drawn as the run's second bar."""
        self.step = step
        super().on_step(step)
        self.say()

    STATUS_SECONDS = 300.0
    """float: How often the log gets a line with the stage's real counts while it runs (OPS.282; the stage takes hours and its bars are not in a log)."""
    ETA_MIN_SHARE = 0.05
    """float: The share of the stage's work that must be finished in whole units before the log says a time left (OPS.302): the counts inside a working part move in bursts (a sky part that does
    6 percent in 25 minutes and 20 percent in the next 25), so the first lines said 2.08 years and then 10 hours. Not a physical value: a limit on a log line."""

    def status_line(self, now):
        """
        The stage's counts as a line (OPS.282): the sectors visited of those to draw, the sky parts finished of all, the stars placed by the units that are done, what the working units count inside
        themselves (`on_step`), and how long it still takes by the bar's own credit (HMS), or `None` before the stage has been cut.
        """
        if self.opened is None:
            return None
        visited = sum(credit for unit, credit in self.credited.items() if unit < self.chunks)
        parts = len(self.sky_costs)
        sky_done = len(self.sky)
        text = f"Backfill: {min(visited, self.sectors_planned):,.0f} of {self.sectors_planned:,} sectors visited"
        if parts:
            text += f", {sky_done:,} of {parts:,} sky parts done"
        text += f", {self.summary['stars']:,} stars placed by finished parts"
        if self.step:
            working = self.step.get("units")
            text += (f"; working parts: {self.step['name']} {self.step['done']:,.0f} of {self.step['total']:,.0f}"
                     + ("" if working is None else f" (the counts of {working:,} working part{'' if working == 1 else 's'} added)"))
        share = sum(self.credited.values()) / self.total
        elapsed = now - self.opened
        if 0.0 < share < 1.0 and elapsed > 0.0:
            finished = sum(self.credited.get(unit, 0.0) for unit in self.finished) / self.total
            if finished >= self.ETA_MIN_SHARE:
                text += f"; about {format_duration_seconds(elapsed * (1.0 - finished) / finished)} left, by the parts finished ({share * 100:.1f} percent of the work counted, {format_duration_seconds(elapsed)} in)"
            else:
                text += (f"; the time left is said once {self.ETA_MIN_SHARE * 100:g} percent of the work has finished in whole parts, "
                         f"{finished * 100:.1f} percent so far ({share * 100:.1f} percent of the work counted, {format_duration_seconds(elapsed)} in)")
        return text + "."

    def say(self):
        """Puts `status_line` in the log when `STATUS_SECONDS` have passed since the last one."""
        now = self.clock()
        if self.said is None or now - self.said < self.STATUS_SECONDS:
            return
        self.said = now
        line = self.status_line(now)
        if line:
            log.normal(line)

    def on_result(self, unit, result):
        """Adds a finished unit's sectors, stars, sky and stars per shell, and moves the bar to the whole unit."""
        self.finished.add(unit)
        self.summary["sectors"] += result["sectors"]
        self.summary["stars"] += result["stars"]
        if result.get("sky"):
            self.sky.append(result["sky"])
        for shell, types in result["shells"].items():
            counts = self.shells.setdefault(int(shell), collections.Counter())
            for label, plural, count in types:
                counts[(label, plural)] += count
        if self.bar is not None:
            sky_at = unit - self.chunks
            self._credit(unit, float(result["visited"]) if sky_at < 0 or sky_at >= len(self.sky_costs) else self.sky_costs[sky_at])

    def on_done(self, conclusion):
        """Closes the bar and says what the backfill drew: the stars per shell, the totals, and the sky tiers and the sky's
        floor when it drew any."""
        if self.bar is None:
            return
        self._held.close()
        run_plan.log_shells("Bright-star backfill", self.shells)
        stages.note(sectors=self.summary["sectors"], objects=self.summary["stars"])
        log.normal(f"Backfilled {self.summary['stars']:,} bright stars in {self.summary['sectors']:,} sectors.")
        if self.sky:
            stars, seconds = sum(item["stars"] for item in self.sky), sum(item["seconds"] for item in self.sky)
            sectors = max(self.summary["sectors"], 1)
            log.normal(f"Sky tiers: {stars:,} bright stars in {sum(item['spheres'] for item in self.sky):,} spheres around {self.sky_cells} observer cell(s), "
                       f"{format_duration_seconds(seconds)} of drawing ({format_duration_seconds(seconds / sectors)} a backfilled sector).")
            floors = self.sky_floors
            if floors:
                log.normal("Sky floor (the dimmest star the sky shows, least dust of any direction): "
                           + "; ".join(f"{row['distance_pc']:g} pc {row['floor_sol']:.3g} Lsun ({'drawn' if row['built'] else 'not drawn'}, {row['ledger']})" for row in floors) + ".")


def _backfill_on_queue(args, started_at, center_pc=None):
    """The backfill as a run of its own (`BackfillFollower`). Returns its `summary`: `sectors` (drawn) and `stars`
    (placed)."""
    return followed.run_planned(args, planned_backfill(args, started_at, center_pc))


def planned_backfill(args, started_at, center_pc=None):
    """The bright-star backfill as a `followed.Planned`; its result is the `summary`."""
    follower = BackfillFollower(args, started_at, center_pc)
    return followed.Planned([follower], "Bright-star backfill", lambda: follower.summary)


def since_param(started_at):
    """The `since` parameter of a stage that works on the sectors a run saved: the clock as text, or (PERF.213) the deferred
    parameter `wrapper.opened_by` that a run takes the clock of the sectors stage from when the stage opens."""
    return started_at if wrapper.is_deferred(started_at) else started_at.isoformat(sep=" ")


def _sectors_since(params):
    """The ids of the galaxy sectors a run created: those saved at or after `params["since"]` (the database's clock when
    the run started, as text), the set a unit of the link or the settle stage works on; or, for a run that names them
    (`params["sector_ids"]`), exactly those."""
    if params.get("sector_ids") is not None:      # an API job names the sectors it made or changed (PERF.119)
        return list(params["sector_ids"])
    conn = store.get_connection(_mysql_config_of(params))
    try:
        return sector_paths.sector_ids_since(conn, params["since"])
    finally:
        conn.close()


def _mysql_config_of(params):
    """The `MySQLConfig` a command's params name (`wrapper.database_args`)."""
    return run_plan._mysql_config_of(params)


SAVED_NO_SECTOR = "no sector was saved since the run started"
"""str: The reason a stage that works on the run's sectors gives for having nothing to do."""

LINK_UNIT_SECTORS = 500
"""int: Sectors in a unit of the `link-neighbors` stage (PERF.113). A sector links in about 70 ms at the default galaxy size,
so a unit is about 35 s and a long link is many short units (PERF.155)."""

LINK_UNITS_MAX = 1000
"""int: Most units the `link-neighbors` stage is cut into; a larger stage has bigger units."""


def expand_link_neighbors(params):
    """
    The `link-neighbors` command's stage (PERF.107, PERF.113): the sectors saved since `params["since"]` (or named in
    `params["sector_ids"]`) are found once, here, put in neighborhood order (`store.link_order`) and cut into chunks
    by the queue engine (`splitter.cut`, OPS.243: the stage is flagged byte identical, so the cut comes from the profile and the free resources; `LINK_UNIT_SECTORS` is the suggested size it
    keeps when the profile has nothing usable, in at most `LINK_UNITS_MAX` chunks), written to the stage's plan so a restarted unit has the same one. Each unit links its
    chunk and leaves the run's other sectors alone, as the batches of one call do: a sector's lists are computed whole from
    the placed systems, and a system merged into the lists of the sectors around is the same whichever batch merges it, so
    the stored links do not depend on the order the units run in. A stage with nothing to link is one empty unit.
    The units take the neighbor lock one batch at a time (`store.link_sector_neighbors`), so they queue for it rather than
    run side by side; the cut bounds a unit's length, it does not speed the stage up.
    """
    created = _sectors_since(params)
    ordered = store.link_order(_mysql_config_of(params), created)
    chunks, decision = splitter.cut("link-neighbors", ordered, LINK_UNIT_SECTORS, LINK_UNITS_MAX)       # OPS.243: the engine's cut (the suggested size when the profile has nothing usable)
    run = {key: params[key] for key in ("since", "sector_ids") if params.get(key) is not None}
    units = [({"database": params["database"], "chunk": chunk, **run}, float(len(chunk) * store.LINK_PHASES)) for chunk in chunks]
    return commands.Expansion(units or [({"database": params["database"], "chunk": [], **run}, 1.0)],
                              {"sectors": len(ordered), **({} if ordered else {"skip": SAVED_NO_SECTOR})}, split=decision)


def link_neighbors_pieces(params, cursor):
    """
    The `link-neighbors` command's pieces (OPS.202; PERF.45, PERF.107, PERF.113): the unit's chunk of the sectors a `galaxy` run created, in the order
    `store.link_order` gives (consecutive sectors sit near each other), cut into batches of `store.LINK_BATCH_SECTORS`, each a transaction under the neighbor lock
    (the batch size is the unit's own, so the unit's count moves every batch). An empty chunk has no piece.
    """
    ordered = store.link_order(_mysql_config_of(params), params["chunk"])
    batches = [ordered[start:start + store.LINK_BATCH_SECTORS] for start in range(0, len(ordered), store.LINK_BATCH_SECTORS)]
    return [{"sectors": batch, "weight": len(batch)} for batch in batches][cursor:]       # OPS.243: a piece weighs its sectors, the item the profile and the cut count in


def link_neighbors_do(params, piece, ctx):
    """
    One batch of the `link-neighbors` command (`store.link_sector_neighbors`, which saves the batch in one transaction of its own under the neighbor lock and retries it
    on a deadlock): containment, nearest systems and quadrants, and the new systems merged into the lists of the sectors around. The run's other sectors (found again
    from `params["since"]` or `params["sector_ids"]`, once for the unit) are left to their own units.

    Returns:
        int: How many sectors were linked.
    """
    if "skip" not in ctx.state:
        ctx.state["skip"] = _sectors_since(params)
    return store.link_sector_neighbors(_mysql_config_of(params), piece["sectors"], skip=ctx.state["skip"])


def link_neighbors_gather(params, results, ctx):
    """
    The `link-neighbors` unit's result.

    Returns:
        dict: `linked`, how many sectors were linked.
    """
    return {"linked": sum(results)}


class LinkFollower(followed.Follower):
    """
    The link stage of a run on the new queue (PERF.113): the wrapper selects the `link-neighbors` command from this run's
    steps, finds the sectors to link once and cuts them into units (`expand_link_neighbors`), this process follows the
    units with a bar of the sectors they link, and the unit that completes the stage stores the stage's row.

    Attributes:
        linked (int): How many sectors were linked, summed over the units.
    """

    key = "link"
    label = "Neighbors"

    def __init__(self, args, started_at):
        """`started_at` is the database's clock when the run started (or the deferred clock of the sectors stage): the
        sectors saved since are the ones linked."""
        super().__init__(args)
        self.started_at = started_at
        self.linked = 0
        self.bar = None

    def params(self):
        """The stage's parameters: `since`, the start as `since_param` gives it."""
        return {"since": since_param(self.started_at)}

    def on_plan(self, plan):
        """Says what the stage links (or why it links nothing) and opens the bar of the sectors to link."""
        if plan["detail"].get("skip"):
            log.normal(f"Nothing to link: {plan['detail']['skip']}.")
            return
        stages.note(sectors=plan["detail"]["sectors"])
        log.normal("Linking the new sectors to their neighbors...")
        self.bar = self.hold(steps.Step("Neighbors", "link", 1, args=self.args, progress=self.progress,
                                        workers=self.workers))
        self.bar.update(total=max(plan["detail"]["sectors"], 1))

    def on_result(self, unit, result):
        """Adds a unit's linked sectors to the count and the bar."""
        self.linked += result["linked"]
        if self.bar is not None:
            self.bar.update(advance=result["linked"])

    def on_done(self, conclusion):
        """Says how many sectors were linked, when there was anything to link."""
        if self.bar is not None:
            log.normal(f"Linked {self.linked:,} sectors to their neighbors.")


def _link_on_queue(args, started_at):
    """The link stage as a run of its own (`LinkFollower`). Returns how many sectors were linked."""
    return followed.run_planned(args, planned_link(args, started_at))


def planned_link(args, started_at):
    """The link stage as a `followed.Planned`; its result is how many sectors were linked."""
    follower = LinkFollower(args, started_at)
    return followed.Planned([follower], "Neighbors", lambda: follower.linked)


def expand_refresh_run_blocks(params):
    """The `refresh-run-blocks` command's stage: one unit."""
    return commands.Expansion([(params, 1.0)], {})


def refresh_run_blocks_pieces(params, cursor):
    """The two pieces of the `refresh-run-blocks` unit (OPS.202): the nebulae the block totals lack, then the sectors saved since the run started."""
    return [{"run": "nebulae"}, {"run": "sectors"}][cursor:]


def refresh_run_blocks_do(params, piece, ctx):
    """
    One piece of the `refresh-run-blocks` command's unit (MAP.172, PERF.172, OPS.202): brings the Galaxy Map's block totals up to what a `galaxy` run stored, once at the end of the run so its
    workers never queue on the same top-level blocks. The `nebulae` piece adds the nebulae the `nebula_field` table does not hold (emission and reflection nebulae around a star, a class P or Q cloud;
    `db.nebula_blocks.catch_up`); the `sectors` piece brings in the generated totals of the sectors saved since the run started (`db.block_stats.refresh_sectors`, which a sector save does not do)
    and the light of the pre-placed objects, which a saved sector builds into its own sums (`db.block_lights.refresh_sectors`). A failure only warns: `planetgen fill-nebula-blocks` and
    `planetgen fill-block-totals` make the totals again. Each count is the work the function names (`on_progress`).

    Returns:
        dict: `nebulae` (added) or `sectors` (brought in), and `warnings` (the failure, as text).
    """
    conn = ctx.db
    if piece["run"] == "nebulae":
        try:
            added = nebula_blocks.catch_up(conn, query.galaxy_edge_pc(conn), on_progress=_progress_into(ctx, "Nebulae")) or 0
            return {"nebulae": added, "warnings": []}
        except Exception as exc:  # noqa: BLE001 -- the nebulae are saved; the totals can be made again
            conn.rollback()
            log.swallowed("generation/run_galaxy", "refresh_run_blocks_do", exc)
            return {"nebulae": 0, "warnings": [f"adding the new nebulae to the block totals failed: {exc}"]}
    try:
        addresses = sector_paths.sector_addresses_since(conn, params["since"])
        if addresses:
            block_stats.refresh_sectors(conn, addresses, on_progress=_progress_into(ctx, "Block statistics"))
            block_lights.refresh_sectors(conn, addresses, on_progress=_progress_into(ctx, "Block lights"))
            conn.commit()
        return {"sectors": len(addresses), "warnings": []}
    except Exception as exc:  # noqa: BLE001 -- the sectors are saved; the totals can be made again
        conn.rollback()
        log.swallowed("generation/run_galaxy", "refresh_run_blocks_do", exc)
        return {"sectors": 0, "warnings": [f"adding the new sectors to the block totals failed: {exc}"]}


def refresh_run_blocks_gather(params, results, ctx):
    """The unit's result: `nebulae` (added), `sectors` (brought in) and `warnings` (the failures, in the order of the pieces)."""
    return {"nebulae": sum(result.get("nebulae", 0) for result in results), "sectors": sum(result.get("sectors", 0) for result in results),
            "warnings": [warning for result in results for warning in result["warnings"]]}


class RunBlocksFollower(followed.Follower):
    """The Galaxy Map's block totals brought up to date at the end of a run (`refresh_run_blocks_do`)."""

    key = "run-blocks"
    label = "Update the map's block totals"

    def __init__(self, args, started_at):
        """`started_at`: the sectors saved since are the run's, the ones the totals are brought up to."""
        super().__init__(args)
        self.started_at = started_at

    def params(self):
        """The stage's parameters: `since`, the start as `since_param` gives it."""
        return {"since": since_param(self.started_at)}

    def on_result(self, unit, result):
        """Says the nebulae the unit added to the totals, and each failure as a warning."""
        if result["nebulae"]:
            log.normal(f"Added {result['nebulae']:,} nebulae to the block totals.")
        for warning in result["warnings"]:
            log.warning(warning)


SETTLE_UNIT_SECTORS = 100
"""int: Sectors in a unit of the `settle-sector-paths` stage (PERF.115). A sector takes about 0.18 s to settle at the default
galaxy size, so a unit is about 18 s and a long settle is many short units (PERF.155)."""

SETTLE_UNITS_MAX = 1000
"""int: Most units the `settle-sector-paths` stage is cut into; a larger stage has bigger units."""


def expand_save_sector_paths(params):
    """
    The `settle-sector-paths` command's stage (PERF.107, PERF.115): the sectors to settle (those saved since `params["since"]`,
    or `params["sector_ids"]`, and with `params["expand"]` (the default) the sectors around them,
    `sector_paths.sectors_to_settle`) are found once, here, and cut in order into chunks by the queue engine (`splitter.cut`, OPS.243: the stage is flagged byte identical, so the cut
    comes from the profile and the free resources; `SETTLE_UNIT_SECTORS` is the suggested size it keeps when the profile has nothing usable, in at most `SETTLE_UNITS_MAX` chunks) in the order of the sectors' cell keys (GEN.1477: a chunk is a block of sectors that sit together and read the point masses around them once), the same at any worker count. Each sector's paths depend only on the final
    sectors around it and are saved with the sector, so the chunks cannot collide. A stage with nothing to settle is one
    empty unit, so the stage still stores its row.
    """
    created = _sectors_since(params)
    sectors = sorted(set(created))
    if sectors or params.get("expand", True):
        conn = store.get_connection(_mysql_config_of(params))
        try:
            if params.get("expand", True):
                sectors = sector_paths.sectors_to_settle(conn, created)
            # In cell-key order a chunk is a block of sectors that sit together and reads its neighborhoods once (GEN.1477).
            sectors = sector_paths.sectors_in_cell_order(conn, sectors)
        finally:
            conn.close()
    chunks, decision = splitter.cut("settle-sector-paths", sectors, SETTLE_UNIT_SECTORS, SETTLE_UNITS_MAX)       # OPS.243: the engine's cut (the suggested size when the profile has nothing usable)
    # One unit may spread a crowded sector's bodies over processes; a stage of many units already fills the workers.
    workers = params["workers"] if len(chunks) <= 1 else 1
    units = [({"database": params["database"], "sector_ids": chunk, "workers": workers}, float(len(chunk))) for chunk in chunks]
    return commands.Expansion(units or [({"database": params["database"], "sector_ids": [], "workers": 1}, 1.0)],
                              {"sectors": len(sectors), **({"skip": SAVED_NO_SECTOR} if not created and params.get("sector_ids") is None else {})}, split=decision)


def save_sector_paths_pieces(params, cursor):
    """
    The `settle-sector-paths` command's pieces (OPS.202): the unit's chunk of sectors (those that still exist; the stage's expansion already added the sectors around
    the run's) in batches of `sector_paths.SETTLE_BATCH` that sit together, the neighborhoods around a batch read once.
    """
    reader = engine.Context("settle-sector-paths", params, None)
    try:
        sectors = sector_paths.sectors_to_settle_in(reader.db, params["sector_ids"], expand=False)
    finally:
        reader.close()
    batches = [sectors[start:start + sector_paths.SETTLE_BATCH] for start in range(0, len(sectors), sector_paths.SETTLE_BATCH)]
    return [{"sectors": batch, "weight": len(batch)} for batch in batches][cursor:]       # OPS.243: a piece weighs its sectors, the item the profile and the cut count in


def save_sector_paths_do(params, batch, ctx):
    """
    One batch of the `settle-sector-paths` command (GEN.126, PERF.107, PERF.115): saves the path of every body in the batch (`sector_paths.settle_batch`), each sector
    committed through `ctx.commit()` as it finishes, so each path sees the final set of neighbors whatever order the workers filled sectors in. A crowded sector's
    bodies are integrated in `params["workers"]` processes, a pool the first batch opens and the unit's end shuts down (`ctx.on_close`).

    Returns:
        int: How many paths were saved.
    """
    if "pool" not in ctx.state:
        ctx.state["pool"] = sector_paths.settle_pool(params["workers"])
        if ctx.state["pool"] is not None:
            ctx.on_close(ctx.state["pool"].shutdown)
    return sector_paths.settle_batch(ctx.db, batch["sectors"], ctx.state["pool"], ctx.commit)


def save_sector_paths_gather(params, results, ctx):
    """
    The unit's result.

    Returns:
        dict: `saved`, how many paths were saved, and `visited`, the chunk's sectors.
    """
    return {"saved": sum(results), "visited": len(params["sector_ids"])}


class SettleFollower(followed.Follower):
    """
    The settle stage of a run on the new queue (PERF.115): the wrapper selects the `settle-sector-paths` command from this
    run's steps, finds the sectors to settle once and cuts them into units (`expand_save_sector_paths`), this process
    follows the units with a bar of the sectors they settle, and the unit that completes the stage stores the stage's row.

    Args:
        started_at: The sectors saved since this (the database's clock when the run started) are the run's, unless
            `extra["sector_ids"]` names them.
        extra (dict, optional): More params for the stage: `sector_ids` and `expand`.

    Attributes:
        saved (int): How many paths were saved, summed over the units.
    """

    key = "settle"
    label = "Sector paths"

    def __init__(self, args, started_at, extra=None):
        """Nothing is counted yet; `extra` goes into the stage's parameters."""
        super().__init__(args)
        self.started_at, self.extra = started_at, extra or {}
        self.saved = 0
        self.bar = None

    def params(self):
        """The stage's parameters: `since`, and what `extra` holds (`sector_ids`, `expand`)."""
        return {"since": since_param(self.started_at), **self.extra}

    def on_plan(self, plan):
        """Says what the stage settles (or why it settles nothing) and opens the bar of the sectors to settle."""
        if plan["detail"].get("skip"):
            log.normal(f"Nothing to settle: {plan['detail']['skip']}.")
            return
        stages.note(sectors=plan["detail"]["sectors"])
        log.normal("Saving the sector paths...")
        self.bar = self.hold(steps.Step("Sector paths", "paths", 1, args=self.args, progress=self.progress,
                                        workers=self.workers))
        self.bar.update(total=max(plan["detail"]["sectors"], 1))

    def on_result(self, unit, result):
        """Adds a unit's saved paths to the count, and its sectors to the bar."""
        self.saved += result["saved"]
        if self.bar is not None:
            self.bar.update(advance=result["visited"])

    def on_done(self, conclusion):
        """Says how many paths were saved, when there was anything to settle."""
        if self.bar is not None:
            log.normal(f"Saved {self.saved:,} sector paths.")


def _settle_on_queue(args, started_at, extra=None):
    """The settle stage as a run of its own (`SettleFollower`). Returns how many paths were saved."""
    return followed.run_planned(args, planned_settle(args, started_at, extra))


def planned_settle(args, started_at, extra=None):
    """The settle stage as a `followed.Planned`; its result is how many paths were saved."""
    follower = SettleFollower(args, started_at, extra)
    return followed.Planned([follower], "Sector paths", lambda: follower.saved)


def generate_and_save_sector_at(args, address, position_pc, edge_pc, channel=None):
    """
    Generates one sector via `generate_sector` inside its real grid cell
    and saves it -- the per-sector unit of work every `galaxy` mode
    repeats. The bright-star backfill runs once the whole run is done
    (the `backfill` stage, GEN.30), not per sector.

    Args:
        args (argparse.Namespace): Parsed arguments (see `add_galaxy_arguments`).
        address (tuple): This sector's `(shell, band, wedge)`.
        position_pc (tuple): Its `(x, y, z)` center, parsecs.
        edge_pc (float): The sector edge length, parsecs.
        channel (optional): Where a worker reports the save's progress
            (`steps.worker_step`, PERF.50); with `None` (what the sector
            stages pass) the save counts on the unit's own second-level
            count instead (`bodybeat.SaveStep`).

    Returns:
        tuple: `(sector_id, sector_name, sector)` of the newly saved sector
            -- `sector_name` is read back after saving, since name
            uniqueness (v22) may rename it on save.
    """
    shell_index, band_index, wedge_index = address
    x, y, z = position_pc
    radius_pc = galactic_radius_pc(position_pc)
    cell = SectorCell.for_address(shell_index, band_index, wedge_index, pc_to_ly(edge_pc))

    fill = _fill_context(args, address)
    galaxy_position = {
        "center_x_pc": x, "center_y_pc": y, "center_z_pc": z,
        "galactic_radius_pc": radius_pc,
        "shell_index": shell_index, "band_index": band_index, "wedge_index": wedge_index,
    }
    galaxy_seed = _galaxy_seed(args)
    # GEN.47: the galaxy's molecular clouds that reach this sector.
    cloud_field = None
    if fill is not None:
        cloud_field = (galaxy_seed, fill.shape, tuple(position_pc), edge_pc * math.sqrt(3) / 2)
    # GEN.39: every draw for this sector, its save included, comes from
    # its own seed, so the run's order and worker count don't matter.
    address_key = ",".join(str(part) for part in address)
    with galaxySeed.seeded(galaxy_seed, "sector", address,
                           disk_scale_length_pc=fill.shape.disk_scale_length_pc if fill is not None else None,
                           shape=fill.shape if fill is not None else None
                           ), object_timing.unit(address_key) as timings:
        _sector_name, sector = run_sector.generate_directed_sector(
            args, galaxy_seed=galaxy_seed, address=address,
            galactic_center_dist_ly=pc_to_ly(radius_pc), cell=cell, fill=fill, cloud_field=cloud_field)
        if address == run_sector.NUCLEUS_ADDRESS and not (fill is not None and fill.phenomena_scattered):
            run_sector.add_galactic_nucleus(
                sector, args, pc_to_ly(radius_pc),
                mass_solar=None if fill is None else density.central_black_hole_mass_solar(fill.shape))
        sector.place_in_galaxy(tuple(pc_to_ly(c) for c in position_pc))
        # PERF.45: a run links its sectors to their neighbors once, at its end
        # (the `link` stage), instead of one at a time under a lock.
        units = len(sector.entries) + len(sector.phenomena)
        with steps.worker_step(channel, "save:" + address_key,
                               f"Saving sector {provisional_sector_designation(*address)}", "save", units,
                               workers=run_common._worker_count(args)) as save_step:
            sector_id = store.save_sector(sector, config=store.mysql_config_from_args(args),
                                        galaxy_position=galaxy_position,
                                        link_neighbors=not getattr(args, "link_later", False),
                                        progress=save_step if channel is not None else bodybeat.SaveStep(units), run_id=getattr(args, "generation_run_id", None))
    run_common._count_sector(sector)
    _save_object_timing(args, timings, sector_id)
    return sector_id, sector.name, sector


def _save_object_timing(args, timings, sector_id):
    """Writes the sector's per-object timings (PERF.92) under the run that
    made it; never fails the run."""
    run_id = getattr(args, "generation_run_id", None)
    if run_id is None or not object_timing.stats_enabled():
        return
    try:
        conn = store.get_connection(store.mysql_config_from_args(args))
        try:
            object_timing.save(conn, run_id, timings, sector_id)
            conn.commit()
        finally:
            conn.close()
    except Exception as exc:  # noqa: BLE001 -- the timings never fail a run
        log.debug(f"Object timings: can't save them for sector {sector_id} ({exc}).")


def _galaxy_seed(args):
    """The galaxy's stored 16-byte seed (GEN.39), or `None` when it has
    none (never planned, or planned before schema v51)."""
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        return store.get_galaxy_seed(conn)
    finally:
        conn.close()


def _default_generation_args(config=None):
    """
    Builds a minimal `argparse.Namespace`, shaped exactly like the
    `sector` subcommand's own parsed output, for a caller with no actual
    command line to parse -- `regenerate_sector_cell` in particular,
    which runs for an API job.

    Built by feeding an empty argument list through
    `add_shared_generation_options`/`validate_shared_generation_args`
    (rather than hand-listing every field here) so this can never
    silently drift from whatever options those functions actually
    declare.

    Args:
        config (MySQLConfig, optional): Connection parameters, copied
            onto the returned namespace's `mysql_*` attributes. Defaults
            to `DEFAULT_MYSQL_CONFIG`.

    Returns:
        argparse.Namespace: Every shared generation option at its
            documented default (`num_systems` resolved to `10`) -- a caller
            driving generation by density should set `args.density` and
            clear `args.num_systems` back to `None` first.
    """
    # The command line imports this module, so its options are imported
    # here, when a visit first needs them.
    from planetgen.cli.generate import add_shared_generation_options, validate_shared_generation_args

    parser = argparse.ArgumentParser(prefix_chars='-+')
    add_shared_generation_options(parser)
    args = parser.parse_args([])
    validate_shared_generation_args(args, parser)

    args.sector_name = None
    args.system_file = None
    args.num_orbits = None
    args.name = None

    config = config or store.MySQLConfig()
    args.mysql_host = config.host
    args.mysql_port = config.port
    args.mysql_user = config.user
    args.mysql_password = config.password
    args.mysql_database = config.database
    return args


def _since_text(moment):
    """The text of a start time as `--since` takes it (the one place that spells it, so a message never words a value of its own)."""
    return moment.strftime("%Y-%m-%d %H:%M:%S")


def _resolve_since(args):
    """Fills in `args.since` when `--since` was not given: the start of the newest `sectors` or `galaxy` run.

    Raises:
        SystemExit: No such run is recorded, so there is no start to work from.
    """
    if args.since is not None:
        return
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        args.since = store.newest_sectors_run_start(conn)
    finally:
        conn.close()
    if args.since is None:
        log.error("No 'sectors' or 'galaxy' run is recorded, so there is no start time: give --since TIME.")
        raise SystemExit(1)
    log.normal(f"Working on the sectors saved since {_since_text(args.since)}, the start of the newest "
               f"'sectors' or 'galaxy' run.")


def _sectors_made_since(args):
    """The ids of the galaxy sectors saved at or after `args.since` (the database's clock, `--since`)."""
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        return sector_paths.sector_ids_since(conn, args.since)
    finally:
        conn.close()


def run_link(args):
    """
    `planetgen link --since TIME` (PERF.123): links the sectors saved since `TIME` to their neighbors (the
    `link-neighbors` command, one unit): containment, nearest systems and quadrants, and the new systems merged into the
    lists of the sectors around them. Nothing else; a failure ends the run.
    """
    _resolve_since(args)
    stages.begin(stages.for_command("link", args), args, "link")
    created = _sectors_made_since(args)
    if not created:
        stages.skip("link", "no sector was saved since then")
        log.normal(f"No sector was saved since {args.since}: nothing to link.")
        stages.finish()
        return
    stages.enter("link")
    _link_on_queue(args, args.since)
    stages.finish()


def run_backfill(args):
    """
    `planetgen backfill --since TIME` (PERF.123): the bright-star backfill out from the sectors saved since `TIME`
    (`scatter-backfill`, GEN.30): the sectors a face away from them get the stars born from 1, 2, 5 and 8 solar masses
    up, each only where it is not drawn yet. Nothing else.
    """
    _resolve_since(args)
    stages.begin(stages.for_command("backfill", args), args, "backfill")
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        any_made = bool(store.sector_centers_since(conn, args.since))
    finally:
        conn.close()
    if not any_made:
        stages.skip("backfill", "no sector was saved since then")
        log.normal(f"No sector was saved since {args.since}: nothing to backfill.")
        stages.finish()
        return
    stages.enter("backfill")
    _backfill_on_queue(args, args.since)
    stages.finish()


def run_settle(args):
    """
    `planetgen settle --since TIME` (PERF.123, GEN.126): saves the path of every body in the sectors saved since `TIME` and
    in the sectors around them (`settle-sector-paths`), so each path sees the final set of neighbors. Nothing else.
    """
    if args.sector_id:
        _settle_named(args)
        return
    _resolve_since(args)
    stages.begin(stages.for_command("settle", args), args, "settle")
    created = _sectors_made_since(args)
    if not created:
        stages.skip("settle", "no sector was saved since then")
        log.normal(f"No sector was saved since {args.since}: nothing to settle.")
        stages.finish()
        return
    stages.enter("settle")
    _settle_on_queue(args, args.since)
    stages.finish()


def _settle_named(args):
    """`planetgen settle --sector-id ID...`: the settle stage over the sectors named (and the sectors around them), for a
    sector a `phenomenon --sector-id` run or an edit changed, which no `--since` time finds (PERF.124)."""
    ids = sorted(set(args.sector_id))
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        known = {row["id"] for row in conn.execute(
            f"SELECT id FROM sectors WHERE id IN ({', '.join('?' * len(ids))})", ids).fetchall()}
        started_at = store.database_now(conn)
    finally:
        conn.close()
    unknown = [sector_id for sector_id in ids if sector_id not in known]
    if unknown:
        log.error(f"No such sector for --sector-id: {', '.join(str(sector_id) for sector_id in unknown)}")
        raise SystemExit(1)
    stages.begin(stages.for_command("settle", args), args, "settle")
    stages.enter("settle")
    _settle_on_queue(args, started_at, extra={"sector_ids": ids})
    stages.finish()


def settle_named_sectors(sector_ids, config, expand=True):
    """
    Saves the sector paths of `sector_ids` (and, with `expand`, of the sectors around them) as a run of
    `settle-sector-paths` (GEN.126; PERF.119: the settle of a regenerate or a filled sector, and of `planetgen settle`).

    Args:
        sector_ids (iterable): The sectors to settle; none settles nothing.
        config (MySQLConfig): The database.
        expand (bool): Settle the sectors around them too (the default).

    Returns:
        int: How many paths were saved.
    """
    sector_ids = sorted(sector_ids)
    if not sector_ids:
        return 0
    args = _default_generation_args(config=config)
    args.workers = 1
    return _settle_on_queue(args, _database_now(config), extra={"sector_ids": sector_ids, "expand": expand})


def _cell_to_generate(address, config, link=True, directive=None):
    """
    What generating the sector of grid cell `address` takes (`regenerate_sector_cell`): the
    answer already when there is nothing to generate, else the arguments, the center and the sector edge to generate with.

    Args:
        address (tuple): The cell's `(shell, band, wedge)`.
        config (MySQLConfig): The database.
        link (bool): Whether the sector is linked to its neighbors as it is saved (the default); `False` leaves the
            link to a stage after it (`args.link_later`).
        directive (list, optional): The `--directive` texts the sector is drawn under.

    Returns:
        tuple: `(early, args, position_pc, qualifies, edge_pc)`. `early` is the answer
            for a cell that already holds a sector or lies past the grid's reach, else `None` (and the rest is set).

    Raises:
        RuntimeError: The galaxy's skeleton has never been built.
    """
    conn = store.get_connection(config)
    try:
        existing_id = store.get_sector_id_at(conn, *address)
        if existing_id is not None:
            return ({"created": False, "qualifies": True, "in_reach": True, "sector_id": existing_id,
                     "sector_name": None}, None, None, None, None)

        skeleton = store.get_galaxy_shape(conn)
        if skeleton is None:
            raise RuntimeError(
                "The galaxy's skeleton has never been built (no galaxy_shape row) -- run "
                "'planetgen plan' first."
            )

        bounds = store.get_galaxy_bounds(conn)
    finally:
        conn.close()

    if not bounds.contains(address[0], address[1]):
        # Past the grid's reach: the cell has no address (the object ID cannot name it).
        return ({"created": False, "qualifies": False, "in_reach": False, "sector_id": None, "sector_name": None},
                None, None, None, None)

    position_pc = sector_position_pc(*address, skeleton.edge_pc)
    qualifies = bounds.qualifies(address[0], address[1])

    # Every address in the reach generates, however sparse (GEN.76): the
    # profile's density sets the draw's expected count, never whether the
    # draw happens.
    args = _default_generation_args(config=config)
    args.density = sector_profile(address, skeleton).density
    args.num_systems = None
    args.link_later = not link
    if directive:
        args.directive = list(directive)
    return None, args, position_pc, qualifies, skeleton.edge_pc


def _refresh_block_totals(config, address):
    """
    Brings the Galaxy Map's block totals up to the sector just saved at `address` (DB.83): the generated totals
    (`db.block_stats.refresh_chain`, which a sector save does not do) and the light of the pre-placed objects
    (`db.block_lights.refresh_chain`). A failure only warns: `planetgen fill-block-totals` makes them again.
    """
    try:
        conn = store.get_connection(config)
        try:
            block_stats.refresh_chain(conn, address)
            block_lights.refresh_chain(conn, address)
            conn.commit()
        finally:
            conn.close()
    except Exception as exc:  # noqa: BLE001 -- the sector is saved; the totals can be made again
        log.warning(f"Adding the sector at {_format_address(address)} to the block totals failed: {exc}")


def regenerate_sector_cell(address, config, directive=None):
    """
    Generates the sector of grid cell `address` again as the runs of an API job (PERF.119; the new sector of
    `api_jobs.regenerate_sector`, whose old one is deleted): the sector as a run of `generate-sectors` and the bright-star
    backfill around it as a run of `scatter-backfill`. The caller settles the paths. `directive` (`--directive` texts) draws the sector
    under the directive a stored record names (DB.17: a sector that was drawn under one is drawn again under it).

    Returns:
        dict: `sector_id` and `sector_name` of the new sector (`None` when the cell is beyond the grid's reach).
    """
    early, args, position_pc, _qualifies, edge_pc = _cell_to_generate(address, config, directive=directive)
    if early is not None:
        return {"sector_id": early["sector_id"], "sector_name": early["sector_name"]}
    args.workers = 1
    started_at = _database_now(config)
    [saved] = _submit_batch(args, [(address, position_pc, args, "")], f"Sector ({_format_address(address)})", edge_pc,
                            count=1, collect=True)
    _backfill_on_queue(args, started_at, center_pc=position_pc)
    _refresh_block_totals(config, address)
    return {"sector_id": saved["sector_id"], "sector_name": saved["name"]}


SECTOR_STAGE_KEYS = ("start", "neighborhood", "sectors")
"""tuple: The stages of a `galaxy` run that generate sectors; each is a command of its own (`commands.KIND_OF_STAGE`)."""


def _sector_args_json(args):
    """
    The arguments a sector's generation reads, as plain JSON: every value of the run's namespace that is a number,
    a string, a boolean, `None` or a list of those, without the password (a worker reads that from its own settings)
    or the connection (`database` carries it) or a value a stage worked out for itself (names that start with `_`).
    """
    def plain(value):
        """Whether `value` goes into JSON as it is: a number, a string, a boolean, `None`, or a list of those."""
        if isinstance(value, (list, tuple)):
            return all(plain(item) for item in value)
        return value is None or isinstance(value, (str, int, float, bool))

    skipped = {"mysql_password", "mysql_host", "mysql_port", "mysql_user", "mysql_database"}
    return {name: list(value) if isinstance(value, tuple) else value for name, value in vars(args).items()
            if name not in skipped and not name.startswith("_") and plain(value)}


def _sector_args_of(unit_args):
    """The namespace a unit generates with: the run's arguments and the database the unit names, the password
    from this process's settings (`store.MySQLConfig`). A unit that names none (`system --output`, which touches no database) leaves the connection fields unset."""
    named = unit_args["database"] or {"host": None, "port": None, "user": None, "database": None}
    return argparse.Namespace(**unit_args["args"], mysql_host=named["host"], mysql_port=named["port"],
                              mysql_user=named["user"], mysql_password=None, mysql_database=named["database"])


def _planned_around_centers(args, centers, edge_pc, config, batch_density):
    """
    The sectors of a "neighborhood" stage that follows the stage that makes the sectors at `centers` (addresses): those
    within `args.radius_pc` of each, in the order the centers are listed, as `(items, suffixes)` (`planned_items`). The
    stage before has saved the centers by the time this is asked, so each one's id is read here for the words after its
    sectors; its place is the one the plan was made for (`sector_position_pc`).
    """
    conn = store.get_connection(config)
    try:
        ids = [store.get_sector_id_at(conn, *address) for address in centers]
    finally:
        conn.close()
    located = []
    for address, sector_id in zip(centers, ids):
        if sector_id is None:
            raise RuntimeError(f"the sector at {_format_address(address)} was not saved, so there is no neighborhood to "
                               f"generate around it")
        candidates, occupied, _outside = _neighborhood_candidates(
            sector_position_pc(*address, edge_pc), args.radius_pc, edge_pc, config, batch_density.bounds)
        located.extend(_Pending.of_candidates(args, candidates, occupied, batch_density,
                                              f", {{distance:.2f}} pc from sector_id={sector_id}").located())
    return _flat_located(located)


def _flat_located(located):
    """`(items, suffixes)` of `_Pending.located` pairs: the addresses as flat `shell, band, wedge` triples and the words after each."""
    located = list(located)
    return [index for address, _suffix in located for index in address], [suffix for _address, suffix in located]


def _planned_single(address, config, batch_density):
    """The sector of a "single" stage (PERF.214), `[shell, band, wedge]`, or `[]` when it exists: the `address` `--shell --band --wedge` names
    (the stage's own arguments are the defaults of `sector`, not the run's), anywhere in the grid's reach (GEN.235). The part of
    `_plan_single_sector` that reads the database, at the time the stage opens."""
    _require_in_reach(batch_density.bounds, address[0], address[1], _format_address(address))
    return [] if _sector_id_at(config, address) is not None else list(address)


def _planned_starts(args, edge_pc, config, batch_density, run_seed):
    """The starts of a "random-start" stage (PERF.214), as flat `shell, band, wedge` triples: the places `_plan_random_start` picks, from the
    run seed the starter drew, so the same seed gives the same starts wherever it is asked. Fewer than `--neighborhoods` is said; none
    fails the stage."""
    starts = _draw_starts(args, edge_pc, config, batch_density, _random_start_radius(args), run_seed)
    if not starts:
        raise RuntimeError(f"no unoccupied sector address was found after {program_constants.RANDOM_START_MAX_PLACEMENT_ATTEMPTS} attempts "
                           f"(this galaxy may already be almost entirely generated within the range asked, or hold too little stellar density)")
    return [index for address, _position, _args in starts for index in address]


def _draw_starts(args, edge_pc, config, batch_density, radius_pc, run_seed, drawn=None):
    """
    The `--neighborhoods` starts of a random-start run, each `_pick_random_start`'s `(address, position_pc, sector_args)`, drawn from
    `run_seed` and the start's index, on one connection; fewer than asked when the attempts run out (said here when there is at least one;
    none is the caller's to refuse). `drawn`, when given, counts the centers examined and dropped as `_pick_random_start` does.
    """
    conn = store.get_connection(config)
    starts = []
    try:
        for index in range(args.neighborhoods):
            start = _pick_random_start(args, edge_pc, batch_density, conn, radius_pc, [position for _address, position, _args in starts],
                                       drawn, run_seed=run_seed, index=index)
            if start is None:
                break
            starts.append(start)
    finally:
        conn.close()
    if starts and len(starts) < args.neighborhoods:
        log.normal(f"Found room for only {len(starts)} of {args.neighborhoods} neighborhoods (each whole inside the galaxy, at least "
                   f"{2 * radius_pc:g} pc apart).")
    return starts


def planned_items(params):
    """
    The sectors a `planned` sector stage generates (PERF.123), as `(items, suffixes)`: `items` are flat `shell, band,
    wedge` triples in the order to generate them, `suffixes` what the log says after each address (none for a stage
    whose sectors need none). The stage's mode says where they are: "addresses", the shell, band, span or course the
    arguments name (`_address_plan`); "neighborhood", the sectors within `--radius-pc` of `--center-sector` in the fill
    order (`_neighborhood_candidates`), or around the `centers` the stage before it made (`_planned_around_centers`). Either way, less
    the sectors that exist now, up to `--limit`. The starter has
    counted, estimated and asked about them already; a run planned with `_plan_sectors(deferred=True)` (PERF.214) has not, and two more
    modes are for it: "single", the one sector `--shell --band --wedge` names (none when it exists), and "random-start", the starts
    drawn from `params["run_seed"]` (the neighborhood after them reads their addresses from this stage's plan, `centers`).
    """
    args = _sector_args_of(params)
    edge_pc = params["edge_pc"]
    config = store.mysql_config_from_args(args)
    batch_density = _BatchDensity(config)
    if params["planned"] == "single":
        return _planned_single(tuple(params["address"]), config, batch_density), []
    if params["planned"] == "random-start":
        return _planned_starts(args, edge_pc, config, batch_density, params["run_seed"]), []
    if params["planned"] == "neighborhood" and params.get("centers") is not None:
        return _planned_around_centers(args, params["centers"], edge_pc, config, batch_density)
    if params["planned"] == "neighborhood":
        candidates, occupied, _outside = _neighborhood_candidates(
            _neighborhood_center(args), args.radius_pc, edge_pc, config, batch_density.bounds)
        pending = _Pending.of_candidates(args, candidates, occupied, batch_density, _neighborhood_suffix(args))
        return _flat_located(pending.located())
    plan = _address_plan(args, edge_pc, batch_density, say=_quiet)
    if plan is None:
        return [], []
    pending = _pending_of_plan(args, plan, edge_pc, batch_density)
    return [index for address in pending.addresses() for index in address], []


def sector_weights(batch_density, args, items, edge_pc):
    """
    How much work each sector of `items` (flat `shell, band, wedge` triples) is expected to be (PERF.268): the systems its density expects, at least 1, as whole numbers, because a sector's time
    follows its systems and a dense one costs several sparse ones (Boss's run: 5.9 times the local density, 23 s a system). The unit's pieces carry them as their `weight` (`queue/engine.py`), and
    a unit's cost is their sum, so the bar, the stuck judge's expected rate and the job profile all count expected systems and not sectors.

    Args:
        batch_density (_BatchDensity): Resolves each sector's own density.
        args (argparse.Namespace): The run's arguments.
        items (list): The sectors, three numbers each.
        edge_pc (float): The sector edge, parsecs.

    Returns:
        list[int]: One weight a sector, in order; 1 for a sector beyond the grid's reach.
    """
    weights = []
    for place in range(0, len(items), 3):
        address = tuple(items[place:place + 3])
        resolved = batch_density.resolve(args, address, sector_position_pc(*address, edge_pc))
        weights.append(1 if resolved is None else max(1, round(run_common._expected_systems(resolved))))
    return weights


def _chunk_weights(batch_density, args, chunk, edge_pc):
    """`sector_weights`, or `None` when the density cannot be read (no skeleton yet): the unit then weighs a sector as 1, as it did before PERF.268, and the log says why."""
    try:
        return sector_weights(batch_density, args, chunk, edge_pc)
    except Exception as exc:        # noqa: BLE001 -- an estimate of the work is not worth the stage
        log.swallowed("queue", "weighing the sectors of a unit by their expected systems", exc)
        return None


def _sector_unit(shared, record, with_suffix):
    """The `(args, cost)` of the unit of one sector: the stage's shared arguments (`database`, `args`, `edge_pc`) and the sector's address, weight and, when the stage has any, suffix; its cost is its weight."""
    shell, band, wedge, weight, suffix = record
    unit = {**shared, "items": [shell, band, wedge], "weights": [weight]}
    if with_suffix:
        unit["suffixes"] = [suffix]
    return unit, float(weight)


def sector_window(later, start, count):
    """
    Units `start` up to `start + count` of a sector stage that was cut into windows (OPS.240, `CommandSpec.window`): the sectors the stage's item file holds at those places, each as the unit
    `expand_generate_sectors` gave the first window's. The file fails loudly when it is missing or torn (`itemfile.ItemFileError`).
    """
    with itemfile.Reader(later["items"]) as reader:
        records = reader.window(start, count)
        with_suffix = reader.has_suffixes
    return [_sector_unit(later["shared"], record, with_suffix) for record in records]


def expand_generate_sectors(params):
    """
    The sector stages' cut (PERF.107; `generate-start-sector`, `generate-neighborhood` and `generate-sectors`): one unit for each sector of `params["items"]` (the run's sectors to generate, flat `shell, band, wedge`
    triples, in the order to generate them; for a stage that is `planned`, the ones `planned_items` works out when the stage opens), whatever the galaxy's size (OPS.240). A unit's cost is the sector's expected systems
    (PERF.268, `sector_weights`), one a sector where the density is not known.

    The stage is cut into windows: `params["window"]` units are the expansion's `units` and the sectors of the rest are written to the stage's item file (`itemfile`, named by `params["run_id"]` and
    `params["stage"]`) for the stage's spawner to write as rows when the first window is nearly done (`planrows.spawn_window`); a stage given no window, or with no more sectors than one, has no file.
    """
    if getattr(_sector_args_of(params), "around", None) is not None:
        return _expand_region(params)
    warning = None
    if params.get("check_plan"):        # the stage of a run that plans the galaxy first (PERF.203) finds the plan when it opens
        problem, warning = _plan_check(store.mysql_config_from_args(_sector_args_of(params)), params["edge_pc"])
        if problem:
            raise RuntimeError(problem)
    items, suffixes = planned_items(params) if params.get("planned") else (params["items"], [])
    count = len(items) // 3
    weights_of = _chunk_weights(_BatchDensity(store.mysql_config_from_args(_sector_args_of(params))), _sector_args_of(params), items, params["edge_pc"])
    records = [(*items[3 * place:3 * place + 3], int(weights_of[place]) if weights_of is not None else 1, suffixes[place] if suffixes else "") for place in range(count)]
    window = int(params.get("window") or count)
    shared = {"database": params["database"], "args": params["args"], "edge_pc": params["edge_pc"]}
    with_suffix = any(record[4] for record in records)
    units = [_sector_unit(shared, record, with_suffix) for record in records[:window]]
    later = None
    if count > window:
        path = itemfile.path_of(params["run_id"], params["stage"])
        itemfile.write(path, records)
        later = {"items": path, "shared": shared}
    detail = {"sectors": count}
    if warning:
        detail["warning"] = warning
    if params.get("planned") == "random-start":
        detail["centers"] = [list(items[place:place + 3]) for place in range(0, len(items), 3)]       # the neighborhood stage reads them
    return commands.Expansion(units, detail, total=count, cost=float(sum(record[3] for record in records)), later=later)


def _saved_addresses(args):
    """The `(shell, band, wedge)` of every galaxy sector saved now: a stage run again after it stopped (PERF.182) leaves them
    alone, for each was saved whole in a transaction of its own."""
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        return store.filled_sector_addresses(conn)
    finally:
        conn.close()


def generate_sectors_pieces(unit_args, cursor):
    """
    The pieces of one unit of the sector stages (PERF.107, OPS.202), after `cursor`: one for each sector of the chunk, in order, as `{"address", "suffix", "weight"}` (what the log says after the address, and the expected systems the cut worked out, `sector_weights`, which the bar and the profile count). A unit of a
    stage run again after it stopped (`again`, PERF.182) has no piece for the sectors already saved.
    """
    items = unit_args["items"]
    suffixes = unit_args.get("suffixes", [])
    saved = _saved_addresses(_sector_args_of(unit_args)) if unit_args.get("again") else ()
    weights = unit_args.get("weights")
    pieces = []
    for place in range(0, len(items), 3):
        address = tuple(items[place:place + 3])
        if address not in saved:
            pieces.append({"address": list(address), "suffix": suffixes[place // 3] if suffixes else "",
                           "weight": weights[place // 3] if weights else 1})       # by place: a run again skips some
    return pieces[cursor:]


def _charted_report(args, address):
    """`store.saved_sector_report` of the cell `address`: what the sector holds when the chart ledger says it is charted, `None` when it is not."""
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        return store.saved_sector_report(conn, address)
    finally:
        conn.close()


def generate_sectors_do(unit_args, piece, ctx):
    """
    One piece of the sector stages' unit (PERF.107, OPS.202): generates and saves one sector (`generate_and_save_sector_at`, one transaction) in its own grid cell, its density resolved from its sector
    profile as `_BatchDensity` does for the run (a density or count the run was given is used for every sector). Every draw for a sector comes from its own seed (GEN.39), so the stars are the
    same at any worker count.

    A cell the chart ledger already says is charted is not filled again (DB.131): a unit the job engine runs again after its first try saved the sector but was lost before its piece was marked done (a connection
    dropped at the commit, a worker killed just after it) would insert the sector's systems a second time, and the second `INSERT` stops on the object IDs the first gave them. The piece reports what the cell holds
    (`store.saved_sector_report`, with `stored` true so the run's speed figures leave it out).

    Returns:
        dict: What the sector reported: `address`, `sector_id`, `name`, `systems`, `stars`, `planets`, `density`, `phenomena`, `summary` (`sector_generation_summary_lines`), `memory_mb` (what the worker holds, MB), `seconds` and `suffix`.
    """
    args = _sector_args_of(unit_args)
    edge_pc = unit_args["edge_pc"]
    batch_density = ctx.kept("batch-density", lambda: _BatchDensity(store.mysql_config_from_args(args)))
    address = tuple(piece["address"])
    position_pc = sector_position_pc(*address, edge_pc)
    sector_args = batch_density.resolve(args, address, position_pc)
    started = time.monotonic()
    stored = _charted_report(args, address)
    if stored is not None:      # DB.131: a cell charted already is not filled twice (its systems hold the IDs a second fill would issue again)
        return {"address": list(address), **stored, "density": run_common._sector_density(sector_args), "summary": [],
                "memory_mb": queueUnits.resident_mb(), "seconds": time.monotonic() - started, "suffix": piece["suffix"], "stored": True}
    sector_id, sector_name, sector = generate_and_save_sector_at(sector_args, address, position_pc, edge_pc)
    return {
        "address": list(address), "sector_id": sector_id, "name": sector_name, "systems": len(sector.entries),
        "stars": run_sector.sector_star_count(sector), "density": run_common._sector_density(sector_args),
        "phenomena": len(sector.phenomena), "summary": run_sector.sector_generation_summary_lines(sector, sector_args),
        "planets": run_sector.sector_planet_count(sector), "memory_mb": queueUnits.resident_mb(),
        "seconds": time.monotonic() - started, "suffix": piece["suffix"]}


def generate_sectors_gather(unit_args, results, ctx):
    """
    The unit's result: `pid` (this process: a unit run by the process that started the run has counted its sectors there already) and `sectors`, what each sector reported, in order.
    """
    return {"sectors": results, "pid": os.getpid()}


SECTOR_TIMING_LINES_MAX = 2000
"""int: A stage of this many sectors or fewer says each sector's time on its own line in the run log (PERF.270); a bigger one keeps the line in the debug log, as its ticker carries the progress. (a setting of the run, defined by the work and the log it writes, not by physics)"""


def timing_line(saved, address):
    """The line that says what one sector cost (PERF.270): its designation, systems, planets, the worked seconds and what the worker held, so a stage that ran long says which sectors took the time."""
    return (f"Sector [{provisional_sector_designation(*address)}] {_format_address(address)}: {saved['systems']:,} systems, {saved.get('planets', 0):,} planets in "
            f"{format_duration_seconds(saved['seconds'])}, the worker at {format_megabytes(saved.get('memory_mb', 0.0))}.")


def _log_saved(saved, address, suffix=""):
    """One sector of a bulk stage as it is saved: a debug line (a stage of thousands would bury its own lines at normal; the stage's ticker carries the progress, OPS.172)."""
    designation = provisional_sector_designation(*address)
    log.debug(
        f"Saved sector '{saved['name']}' [{designation}] at {_format_address(address)}{suffix} "
        f"(sector_id={saved['sector_id']})."
    )
    run_sector._log_summary(saved["summary"], log.debug)


class SectorsFollower(followed.Follower):
    """
    The sectors of a stage of a run on the new queue (PERF.107): the wrapper selects the stage's command
    (`generate-start-sector`, `generate-neighborhood` or `generate-sectors`, by the stage's key) from the run's steps, cuts
    the sectors into units (`expand_generate_sectors`) and queues them, and this process follows the units' results: it
    logs each sector as it is saved, counts it and adds its time to the speed stats, and advances the stage's bar. The unit
    that completes the stage stores the stage's row.

    Args:
        args (argparse.Namespace): The run's arguments.
        key (str): The stage: `start`, `neighborhood` or `sectors`.
        label (str): What the stage is called.
        edge_pc (float): The sector edge, parsecs.
        batch (iterable): The sectors as `(address, position_pc, sector_args, suffix)` items, when the stage is given them
            (a stage that is `planned` works them out when it opens, and `batch` is empty).
        count (int, optional): How many sectors the stage generates (default `len(batch)`).
        bar_description (str, optional): The words of the stage's bar of sectors; none draws no bar.
        base_args (argparse.Namespace, optional): What the units generate with when it is not the run's own `args`
            (a single sector of `galaxy --wedge` is drawn from its profile with the defaults of `sector`).
        collect (bool): Whether to keep what each sector reported (`reported`) instead of logging it, for a stage of few
            sectors whose caller says it in its own words (`announce`).
        planned (str): The way the stage's cut works the sectors out from the run's arguments (`planned_items`:
            "addresses" or "neighborhood", and in a deferred plan also "single" or "random-start") instead of taking
            them from `batch`; empty when `batch` holds them.
        extra (dict, optional): More for the stage's parameters (what the cut needs: `centers` for a "neighborhood"
            around the sectors of the stage before, `address` for "single", `run_seed` for "random-start").
        announce (callable, optional): `announce(saved, address, suffix)` says one sector as it is saved (default
            `_log_saved`); not called for a stage that `collect`s.
        finish (callable, optional): `finish(follower)` when the stage is done, for the lines that sum it up.

    Attributes:
        reported (list): What each sector reported, in the order it was saved (`generate_sectors_do`), when `collect`.
    """

    def __init__(self, args, key, label, edge_pc, batch=(), count=None, bar_description=None, base_args=None,
                 collect=False, planned="", extra=None, announce=None, finish=None):
        """Takes the stage's settings (the class's Args) and lists the sectors of `batch` as flat triples, with the
        words after each that has any."""
        super().__init__(args)
        self.key, self.label, self.edge_pc = key, label, edge_pc
        self.batch = batch
        self.count = len(batch) if count is None else count
        self.bar_description, self.base_args, self.collect = bar_description, base_args, collect
        self.planned, self.extra = planned, extra or {}
        self.announce, self.finish = announce or _log_saved, finish
        self.reported = []
        self.generated = 0
        self.timed = False      # whether each sector says its time on a line of its own (`SECTOR_TIMING_LINES_MAX`); known when the plan says how many sectors
        self._ticker = Ticker(self.label)       # replaced with a total when the plan says how many
        self.bar = None
        self.items = []
        self.suffixes = {}
        for address, _position_pc, _sector_args, suffix in batch:
            self.items.extend(address)
            if suffix:
                self.suffixes[tuple(address)] = suffix

    def params(self):
        """The stage's parameters: the arguments its units generate with, as plain JSON (`_sector_args_json`), the
        sector edge, the sectors it was given (flat triples), how its cut plans the rest, and `extra`."""
        return {"args": _sector_args_json(self.base_args or self.args), "edge_pc": self.edge_pc, "items": self.items,
                "planned": self.planned, **self.extra}

    def on_plan(self, plan):
        """Says how many sectors the stage generates and where their times go (`SECTOR_TIMING_LINES_MAX`), gives the
        ticker its total, and opens the bar of sectors when the stage has one."""
        sectors = plan["detail"]["sectors"]
        if plan["detail"].get("warning"):
            log.warning(plan["detail"]["warning"])
        self.timed = not self.collect and sectors <= SECTOR_TIMING_LINES_MAX
        if not self.collect:
            log.normal(f"Generating {sectors:,} sector(s) with {self.workers} worker(s); progress is said every "
                       f"{format_duration_seconds(program_constants.PROGRESS_LOG_SECONDS)} and "
                       + ("each sector says its time on a line of its own." if self.timed else "each sector's own line is in the debug log."))
        self._ticker = Ticker(self.label, total=sectors or None)
        if self.bar_description is not None:
            self.bar = self.hold(run_common.sector_bar(self.progress, self.args, self.bar_description, sectors))

    def on_result(self, unit, result):
        """Counts each sector a unit saved (`run_common._count_reported`; `elsewhere` when another process generated it, so
        its numbers are added here), advances the bar, and keeps what the sector reported or says it (and its time, when
        `timed`)."""
        elsewhere = result["pid"] != os.getpid()
        sector_args = self.base_args or self.args
        for saved in result["sectors"]:
            address = tuple(saved["address"])
            run_common._count_reported(sector_args, saved, elsewhere)
            self.generated += 1
            if self.bar is not None:
                self.bar.update(advance=1)
            if self.collect:
                self.reported.append(saved)
            else:
                self.announce(saved, address, saved.get("suffix") or self.suffixes.get(address, ""))
                if self.timed:
                    log.normal(timing_line(saved, address))
                self._ticker.tick(self.generated)

    def on_done(self, conclusion):
        """Ends the ticker's lines for a stage that said its sectors as debug lines, then calls `finish`."""
        if self.generated and not self.collect and self.announce is _log_saved:
            self._ticker.finish(self.generated)
        if self.finish is not None:
            self.finish(self)


def _submit_batch(args, batch, title, edge_pc, count=None, base_args=None, collect=False, planned="", extra=None,
                  bar_description=None, key="sectors"):
    """
    Generates every `(address, position_pc, sector_args, suffix)` of `batch` as a run of its own (`SectorsFollower`);
    `batch` may be a generator (PERF.36), and `count` says how many it holds.

    Returns:
        list: What each sector reported, in the order it was saved (`generate_sectors_do`), when `collect`; else `[]`.
    """
    follower = SectorsFollower(args, key, title, edge_pc, batch, count, bar_description, base_args, collect, planned,
                               extra)
    followed.run_followed(args, [follower], title)
    return follower.reported


def _require_in_reach(bounds, shell_index, band_index, what):
    """
    Stops the run before anything is generated when `(shell_index, band_index)`
    is not a cell of the grid's reach (GEN.235): the only refusal. A cell outside
    the outline but inside the reach is generated from its profile like any other.

    Raises:
        SystemExit: Beyond the reach.
    """
    if bounds.contains(shell_index, band_index):
        return
    log.error(f"{what} -- {bounds.describe_beyond_reach(shell_index, band_index)}.")
    raise SystemExit(1)


def _region_text(args):
    """The fill's size in words, for logs and the estimate."""
    return f"within {args.radius_pc:g} pc"


class _ReachOnly:
    """Stands for a `GalaxyBounds` where only the grid's reach limits a request (`Region` asks `qualifies`)."""

    def __init__(self, bounds):
        """`qualifies` asks the grid's reach (`bounds.contains`) instead of the outline."""
        self.qualifies = bounds.contains


def _is_far(center, edge_pc, bounds):
    """
    Whether the cell at `center` lies outside the galaxy's outline: the pull from a
    cell inside it stays in the galactic region (`qualifies`), and one from a cell
    outside, a halo sector someone asked for, takes every cell of the reach
    (`contains`), each generated from its own profile (GEN.235).
    """
    shell, band, _wedge = sector_address_at(center, edge_pc)
    return not bounds.qualifies(shell, band)


def _report_far_neighborhood(args, center, radius_pc, edge_pc, bounds, skeleton):
    """
    A neighborhood request centered outside the outline says, before anything is
    enumerated, how many sectors it holds and how many systems they expect at
    the center's profile (a cubic kiloparsec of empty halo is 1.6e7 cells), and
    warns (`--strict` stops) over `LARGE_RUN_WARNING_THRESHOLD`.
    """
    address = sector_address_at(center, edge_pc)
    count = Region(center, radius_pc, edge_pc).count(_ReachOnly(bounds))
    expected = count * profile_at(center, skeleton.shape, edge_pc, skeleton.expected_system_count_at_density_1).expected_systems
    log.normal(f"{count:,} sector(s) lie within {radius_pc:g} pc of {_format_address(address)}, outside the "
               f"galaxy's outline; at its profile they expect about {expected:,.3g} systems in all.")
    if count > LARGE_RUN_WARNING_THRESHOLD and args is not None and not getattr(args, "yes", False):
        run_common._refuse_or_warn(args, f"That is {count:,} sectors, a very large run (--yes goes ahead without asking).")


class EnumerationTooLarge(Exception):
    """PERF.36: a web request asked for a ball of more sectors than it may list (`run_common.WEB_ENUMERATION_LIMIT`);
    the message says how many and what to do."""


def _neighborhood_candidates(center, radius_pc, edge_pc, config, bounds, args=None, skeleton=None, ordered=True,
                             limit=None):
    """
    Every address within `radius_pc` of `center` that the neighborhood
    takes (inside the galaxy's outline, `bounds.qualifies`, for a center
    inside it; anywhere in the reach, `bounds.contains`, for one outside), the set of those
    already occupied, and how many addresses in the sphere were left out --
    the sphere is trimmed to the galaxy before anything is generated.
    A center outside the outline reports the size of the request first
    (`_report_far_neighborhood`, once per run) when `args` and `skeleton` are given.

    The candidates come in the order the fill generates them (GEN.101,
    `fill_order.fill_order`): the center's sector first, then outward in blocks of
    four sectors a side along a Hilbert curve; a caller that only wants the set
    passes `ordered=False` and gets the enumeration's order. With `args` given, the
    steps that are not between neighbors are counted in a line of the log, once
    per run.

    Args:
        center (tuple): The `(x, y, z)` center, parsecs.
        radius_pc (float): The radius, parsecs (trimmed to the farthest shell that can hold a sector).
        edge_pc (float): The sector edge, parsecs.
        config (MySQLConfig): The database that says which addresses are generated.
        bounds (GalaxyBounds): The stored outline and the grid's reach.
        args (argparse.Namespace, optional): The run's arguments, which also remember that a line was said.
        skeleton (GalaxySkeletonInfo, optional): With `args`, what a far request's size is worked out from.
        ordered (bool): Put the candidates in fill order (the default).
        limit (int, optional): The most sectors the ball may hold.

    Returns:
        tuple: `(candidates, occupied, outside)`: each candidate as `enumerate_sectors_within_radius` gives it (its
            address, its center in parsecs and its distance from `center`), the generated addresses of the
            candidates' shells (`store.get_occupied_addresses`), and how many addresses of the sphere were left out.

    Raises:
        EnumerationTooLarge: The ball holds more than `limit` sectors (PERF.36: a web request is not to enumerate more than
            `run_common.WEB_ENUMERATION_LIMIT`); nothing was enumerated.
    """
    far = _is_far(center, edge_pc, bounds)
    keep = bounds.contains if far else bounds.qualifies
    if bounds:
        # Nothing in the galaxy lies farther from `center` than this, so a
        # larger radius only enumerates (and discards) empty space --
        # `--radius-pc 1e300` used to walk ~1e300 shells before trimming.
        farthest = bounds.reach_shell_index if far else bounds.outer_shell_index
        reach_pc = math.sqrt(sum(c * c for c in center)) + (farthest + 2) * edge_pc
        radius_pc = min(radius_pc, reach_pc)
    if limit is not None:
        held = Region(center, radius_pc, edge_pc).count(_ReachOnly(bounds) if far else bounds)
        if held > limit:
            raise EnumerationTooLarge(f"That ball holds {held:,} sectors, more than the {limit:,} a web request may list. "
                             f"Choose a smaller radius, or run the fill from the command line.")
    if far and skeleton is not None and not getattr(args, "_far_reported", False):
        if args is not None:
            args._far_reported = True
        _report_far_neighborhood(args, center, radius_pc, edge_pc, bounds, skeleton)
    candidates = []
    outside = 0
    for candidate in enumerate_sectors_within_radius(center, radius_pc, edge_pc):
        if keep(candidate[0], candidate[1]):
            candidates.append(candidate)
        else:
            outside += 1
    if ordered:
        candidates = fill_order.fill_order(candidates, center, edge_pc)
        if args is not None and not getattr(args, "_order_reported", False):
            args._order_reported = True
            _report_fill_order(candidates, edge_pc)
    conn = store.get_connection(config)
    try:
        occupied = store.get_occupied_addresses(conn, {c[0] for c in candidates})
    finally:
        conn.close()
    return candidates, occupied, outside


def _report_fill_order(candidates, edge_pc):
    """One line on how well the fill order walks (GEN.101): the sectors, the steps between neighbors and the jumps
    where the ball cuts the curve, with their mean and longest length in sector edges; nothing for a run of one."""
    steps, jumps, mean, longest = fill_order.step_statistics(candidates, edge_pc)
    if not steps:
        return
    log.normal(f"Fill order: {len(candidates):,} sector(s), {steps - jumps:,} of {steps:,} steps ({(steps - jumps) / steps:.1%}) "
               f"between neighboring sectors; {jumps:,} jump(s) where the ball cuts the curve"
               + (f", {mean:.1f} sector edges on average and {longest:.1f} at most." if jumps else "."))


def _neighborhood_center(args):
    """The stored center, in parsecs, of `args.center_sector`.

    Raises:
        SystemExit: The sector does not exist, or has never been placed in a galaxy.
    """
    conn = store.get_connection(store.mysql_config_from_args(args))
    try:
        try:
            center_position = store.get_sector_galaxy_position(conn, args.center_sector)
        except ValueError as exc:
            log.error(str(exc))
            raise SystemExit(1) from exc
    finally:
        conn.close()

    if center_position is None:
        log.error(f"Sector {args.center_sector} has never been placed in a galaxy, and --center-sector needs one that was (made by 'planetgen galaxy'). Use --shell instead.")
        raise SystemExit(1)
    return _center_pc(center_position)


def _center_pc(position):
    """The `(x, y, z)` center, pc, of a stored sector's galaxy position (`store.get_sector_galaxy_position`)."""
    return (position["center_x_pc"], position["center_y_pc"], position["center_z_pc"])


def _neighborhood_suffix(args):
    """What the log says after a neighborhood sector's address; `{distance}` is its distance from the center, in pc."""
    return f", {{distance:.2f}} pc from sector_id={args.center_sector}"


def _plan_neighborhood(args, edge_pc, progress):
    """
    Local-neighborhood mode: generates every not-yet-generated
    sector within `args.radius_pc` parsecs of `args.center_sector`'s own
    stored center -- see `_BatchDensity.resolve` for how each sector's density is set. The plan is made here (counted,
    estimated, confirmed); the stage that generates the sectors cuts them again when it opens (`planned_items`).

    Args:
        args (argparse.Namespace): Parsed arguments;
            `args.center_sector`/`args.radius_pc` must not be `None`.
        edge_pc (float): The sector edge length, in parsecs (`_edge_pc`).
        progress (rich.progress.Progress): The display the plan's questions are asked on (see `_plan_sectors`).

    Returns:
        list[SectorsFollower]: The stage.

    Raises:
        SystemExit: If `args.center_sector` doesn't exist, or has never
                   been placed in a galaxy.
    """
    center = _neighborhood_center(args)
    mysql_config = store.mysql_config_from_args(args)
    batch_density = _BatchDensity(mysql_config)
    center_shell, center_band, _wedge = sector_address_at(center, edge_pc)
    _require_in_reach(batch_density.bounds, center_shell, center_band,
                      f"sector_id={args.center_sector} sits at {_format_address(sector_address_at(center, edge_pc))}")
    estimating = getattr(args, "estimate_only", False)   # the Generate page's web request (PERF.36)
    try:
        candidates, occupied, outside = _neighborhood_candidates(
            center, args.radius_pc, edge_pc, mysql_config, batch_density.bounds, args, batch_density.skeleton,
            ordered=not estimating, limit=run_common.WEB_ENUMERATION_LIMIT if estimating else None,
        )
    except EnumerationTooLarge as exc:
        log.error(str(exc))
        raise SystemExit(1) from exc
    region = _region_text(args)

    pending = _Pending.of_candidates(args, candidates, occupied, batch_density, _neighborhood_suffix(args))
    batch, estimate_args, total = _plan_pending(pending)
    already_existed, skipped = pending.existed, pending.skipped
    run_common._check_estimate(args, estimate_args,
                    f"the sectors {region} of sector {args.center_sector}", progress, total=total)

    def finished(_follower):
        """Says what the neighborhood generated, once its stage is done."""
        skip_note = f", {skipped} skipped (beyond the grid's reach)" if skipped else ""
        outside_note = f", {outside} beyond the galaxy's edge left out" if outside else ""
        log.normal(
            f"Generated {pending.count} new sector(s) {region} of sector_id={args.center_sector} "
            f"({len(candidates)} candidate sector(s) inside the galaxy{outside_note}, {already_existed} already "
            f"existed{skip_note})."
        )

    return [SectorsFollower(args, "sectors", f"Sectors ({region} of sector {args.center_sector})", edge_pc,
                            count=pending.count, bar_description="Sectors (local neighborhood)",
                            planned="neighborhood", finish=finished)]


def _neighborhood_after(args, edge_pc, config, batch_density, places, radius_pc):
    """
    The plan of the neighborhoods that follow stages that make sectors at `places` (`(address, position_pc)` each): the
    sectors within `radius_pc` of each, less the center itself, which the stage before makes. Returns `(estimate_args,
    count, existed, skipped)`: the arguments of every sector of them, for the estimate, how many there are, and how many
    were left out as already generated or beyond the grid's reach.
    """
    estimate_args, count, existed, skipped = [], 0, 0, 0
    for address, position_pc in places:
        candidates, occupied, _outside = _neighborhood_candidates(position_pc, radius_pc, edge_pc, config,
                                                                  batch_density.bounds)
        pending = _Pending.of_candidates(args, candidates, occupied, batch_density, skip={address})
        batch = list(pending.items())
        estimate_args += [item[2] for item in batch]
        count += len(batch)
        existed, skipped = existed + pending.existed, skipped + pending.skipped
    return estimate_args, count, existed, skipped


def _neighborhood_follower(args, edge_pc, centers, count, existed, skipped):
    """The "neighborhood" stage that follows the stage that makes the sectors at `centers`: their `args.radius_pc`
    neighborhoods, cut when the stage opens (`_planned_around_centers`)."""
    def finished(_follower):
        """Says what the neighborhoods generated, once their stage is done."""
        skip_note = f", {skipped} skipped (beyond the grid's reach)" if skipped else ""
        log.normal(f"Generated {count} new sector(s) within {args.radius_pc:g} pc of "
                   f"{'the starting sector' if len(centers) == 1 else f'{len(centers)} starting sectors'} "
                   f"({existed} already existed{skip_note}).")

    return SectorsFollower(args, "neighborhood", "Neighborhood", edge_pc, count=count,
                           bar_description="Sectors (local neighborhood)", planned="neighborhood",
                           extra={"centers": [list(address) for address in centers]}, finish=finished)


class GenerationRefused(RuntimeError):
    """PERF.3: a bulk generation the database disk can't hold; the
    message says why and how much it needs."""


class DatasetsMissing(RuntimeError):
    """GEN.590: a file the generator reads was never downloaded (`planetgen.datasets`), so a bulk generation was refused
    before writing anything; the message names the datasets."""


def require_datasets(disregard=None):
    """
    The second gate in front of every bulk generation (GEN.590, Boss's "Require the data"): the data files star composition
    reads (isochrones, white-dwarf sequences, neutron-star tables) must be in the cache folder that setup fills. Nothing is
    downloaded here (setup does that); the files are looked at and hashed once per process.

    A run told to disregard missing data (GEN.599) is not refused: the datasets that are missing are returned, so the run
    can say that it takes each one's labeled fallback.

    Args:
        disregard (bool, optional): Whether the run was told to disregard missing data. Default: what this process was told
            (`fetch.disregarding_missing_data`).

    Returns:
        list: The `fetch.Located` of each dataset that is missing and will be replaced by its fallback (empty when every
            file is there).

    Raises:
        DatasetsMissing: Naming each dataset that is missing and why, each file's URL and the setup command.
    """
    disregard = fetch.disregarding_missing_data() if disregard is None else disregard
    missing = datasetCatalogue.missing()
    if not missing or (disregard and all(located.dataset.fallback for located in missing)):
        return missing
    raise DatasetsMissing(
        "the downloaded data is missing, so nothing was generated: " + "; ".join(located.describe() for located in missing)
        + ". Setup downloads it ('python3 -m planetgen.cli.datasets fetch'); to generate anyway with a labeled fallback "
        "for each missing dataset, say so with --disregard-missing-data.")


def disregard_notice(missing):
    """The lines a run that disregards missing data prints at its start: that it does, and each missing dataset with
    the fallback it takes (GEN.599). Empty when nothing is missing."""
    if not missing:
        return []
    return (["Missing data is disregarded (--disregard-missing-data): a labeled fallback stands in for each missing dataset."]
            + [f"  {located.dataset.key} ({located.dataset.fill}) is missing ({located.reason}); fallback: {located.dataset.fallback}"
               for located in missing])


def estimate_cell(density, systems, config=None):
    """
    The size and time of filling one cell (UX.113), from the server's own stored speeds and sizes
    (`generationStats.estimate`; the defaults before any run is recorded). Reads, writes nothing, and does not check the
    disk: the Generate page's estimate does that when a run is asked for.

    Args:
        density (float): The cell's `relative_density` (picks the speed bucket).
        systems (float): The systems the fill makes (`CellResolution.resolved_systems`).
        config (MySQLConfig, optional): The galaxy's database.

    Returns:
        dict: `systems`, `stars`, `bytes`, `seconds` and `measured` (whether the speed is this server's own).
    """
    config = config or store.DEFAULT_MYSQL_CONFIG
    try:
        result = run_common.generationStats.estimate([(density, systems)], run_common._stats_for_config(config),
                                                     config.database, workers=1)
    finally:
        run_common._RUN_STATS.clear()
    return {"systems": round(result.systems), "stars": round(result.stars), "bytes": result.bytes,
            "seconds": round(result.seconds, 1), "measured": result.measured}


def _generate_batch_as_runs(args, batch, title, edge_pc, config):
    """
    The runs of an API job that generates sectors (PERF.119): the sectors of `batch` as one run of `generate-sectors`,
    then, when any were made, the bright-star backfill out from every sector made (GEN.2022: the way `planetgen galaxy` and `generate_block` do it,
    whichever door the fill came through) as a run of `scatter-backfill` and the paths of the new sectors and their neighbors as a run of `settle-sector-paths`
    (GEN.126), each through the wrapper like the stages of `planetgen galaxy`. A run that finds the machine taken waits in
    line for it (PERF.153).

    Args:
        args (argparse.Namespace): What the sectors generate with (`_api_fill_args`).
        batch (list): The sectors, `(address, position_pc, sector_args, suffix)` each.
        title (str): What the run of the sectors is called.
        edge_pc (float): The sector edge, parsecs.
        config (MySQLConfig): The database.

    Returns:
        tuple: `(created_ids, generated)`: the ids of the sectors made, in the order they were saved, and how many.
    """
    started_at = _database_now(config)
    saved = _submit_batch(args, batch, title, edge_pc, count=len(batch), collect=True)
    created_ids = [item["sector_id"] for item in saved]
    if created_ids:
        _backfill_on_queue(args, started_at)
        _settle_on_queue(args, started_at, extra={"sector_ids": sorted(created_ids)})
    return created_ids, len(created_ids)


def generate_sector_neighborhood(center_sector_id, radius_ly=None, config=None, estimate_only=False):
    """
    Non-CLI counterpart to `_plan_neighborhood` -- for the admin web
    UI's "generate more sectors around this one" action
    (`planetgen/api/routes.py`'s `generate_sector_neighborhood_route`). Same
    work, a plain result dict instead of prints, and a catchable
    `ValueError` instead of `SystemExit` for an invalid/unplaced sector.

    The default radius is `program_constants.DEFAULT_GENERATE_RADIUS_PC`
    (12 pc, about 100 candidate addresses; GEN.23). Once they are all
    generated, the sectors around every sector the fill made get their bright
    stars (the `scatter-backfill` stage, GEN.30, as `planetgen galaxy
    --center-sector` and `generate_block` do it, GEN.2022): the four steps of
    `BRIGHT_STAR_BACKFILL_RING_MASSES_SOL` out from each new sector, a face
    apart each (`backfill_targets`), less the sectors filled.
    A larger `radius_ly` (100 ly holds roughly 1,500-2,000 addresses) can
    take minutes to hours.

    Args:
        center_sector_id (int): The already galaxy-placed sector to
            generate a neighborhood around.
        radius_ly (float, optional): Defaults to
            `program_constants.DEFAULT_GENERATE_RADIUS_PC` (12 pc).
        config (MySQLConfig, optional): Connection parameters.
        estimate_only (bool): Only work out the size and time (PERF.3);
            nothing is written.

    Returns:
        dict: `generated`, `already_existed`, `skipped`, `candidates`
            (addresses inside the galaxy), `outside_galaxy` (addresses in
            the sphere past the galaxy's edge, left out) -- all int --
            and `estimate` (`generationStats.Estimate.as_dict`).

    Raises:
        ValueError: If `center_sector_id` doesn't exist, has never been
                   placed in a galaxy, or lies beyond the grid's reach.
        EnumerationTooLarge: The radius holds more sectors than a web request may list (PERF.36).
        GenerationRefused: The database disk can't hold it (nothing was
                   written).
        RuntimeError: If the galaxy's skeleton has never been built.
        DatasetsMissing: If a downloaded data file is missing (a real run only);
            nothing is written.
    """
    edge_pc = run_common._edge_pc()
    radius_pc = (
        ly_to_pc(radius_ly) if radius_ly is not None
        else program_constants.DEFAULT_GENERATE_RADIUS_PC
    )
    config = config or store.DEFAULT_MYSQL_CONFIG
    if not estimate_only:
        require_datasets()

    conn = store.get_connection(config)
    try:
        center_position = store.get_sector_galaxy_position(conn, center_sector_id)
    finally:
        conn.close()

    if center_position is None:
        raise ValueError(
            f"sector_id={center_sector_id} has never been placed in a galaxy (its galaxy-position "
            f"columns are NULL) -- generating a neighborhood requires an already galaxy-placed sector "
            f"(one generated via 'planetgen galaxy', not 'planetgen sector')."
        )

    center = _center_pc(center_position)
    batch_density = _BatchDensity(config)
    center_shell, center_band, _wedge = sector_address_at(center, edge_pc)
    if not batch_density.bounds.contains(center_shell, center_band):
        raise ValueError(
            f"sector_id={center_sector_id} lies outside the grid: "
            f"{batch_density.bounds.describe_beyond_reach(center_shell, center_band)}."
        )
    candidates, occupied, outside = _neighborhood_candidates(
        center, radius_pc, edge_pc, config, batch_density.bounds,
        ordered=not estimate_only, limit=run_common.WEB_ENUMERATION_LIMIT,
    )

    args = _api_fill_args(config)
    pending = _Pending.of_candidates(args, candidates, occupied, batch_density)
    return _api_fill(args, pending, len(candidates), outside, f"Sectors (around sector {center_sector_id})", edge_pc, config, estimate_only)


def _api_fill_args(config):
    """The arguments an API job's fill generates with: the defaults of `sector`, density-driven from the skeleton
    (`_BatchDensity`) rather than the flat `num_systems=10` default, one worker generating the run's sectors one at a time."""
    args = _default_generation_args(config=config)
    args.density = None
    args.num_systems = None
    args.workers = 1
    return args


def _api_fill(args, pending, candidates, outside, title, edge_pc, config, estimate_only):
    """The end of an API job's fill (`generate_sector_neighborhood`, `generate_block`): the sectors of `pending` counted and estimated
    (PERF.3, PERF.36), the estimate alone when `estimate_only`, a refusal when the disk cannot hold them, else the runs
    (`_generate_batch_as_runs`). Returns the result dict both callers give."""
    batch, estimate_args, total = _plan_pending(pending)
    counts = {"already_existed": pending.existed, "skipped": pending.skipped, "candidates": candidates,
              "outside_galaxy": outside}
    estimate = run_common._estimate_sectors(args, estimate_args, total)
    if estimate_only:
        run_common._RUN_STATS.clear()
        return {"generated": 0, "estimate": estimate.as_dict(), **counts}
    if estimate.refusal:
        run_common._RUN_STATS.clear()
        raise GenerationRefused(estimate.refusal)
    _created_ids, generated = _generate_batch_as_runs(args, batch, title, edge_pc, config)
    return {"generated": generated, "estimate": estimate.as_dict(), **counts}


def _block_addresses_inside(block, bounds):
    """A callable giving, each time, the addresses of `block` (`drill.block_addresses`) that the outline `bounds` holds."""
    def addresses():
        """A fresh generator of the block's addresses inside the outline."""
        return ((shell, band, wedge) for shell, band, wedge in drill.block_addresses(block) if bounds.qualifies(shell, band))
    return addresses


def _occupied_in_shells(config, shells):
    """The set of generated addresses in `shells` (`store.get_occupied_addresses`), on a connection of its own."""
    conn = store.get_connection(config)
    try:
        return set(store.get_occupied_addresses(conn, set(shells)))
    finally:
        conn.close()


def _sector_id_at(config, address):
    """The id of the sector saved at `address`, or `None` (`store.get_sector_id_at`), on a connection of its own."""
    conn = store.get_connection(config)
    try:
        return store.get_sector_id_at(conn, *address)
    finally:
        conn.close()


def generate_block(block_key, config=None, estimate_only=False):
    """
    Non-CLI counterpart to `planetgen sectors --block` (GEN.310) -- for the Galaxy Map's "generate this block" action
    (`planetgen/api/routes.py`'s `generate_block_route`). The same work as the command: every not-yet-generated
    sector the stored outline holds inside the block `block_key` names (`drill.block_addresses`), shell by shell
    outward, as runs through the wrapper (`_generate_batch_as_runs`), with the bright-star backfill and the settle
    after them for the sectors made. A plain result dict instead of prints, and a catchable `ValueError` for a key that
    names no block.

    Args:
        block_key (str): `m.shell.band.wedge` of a block of a stage level (`drill.parse_stage_key`).
        config (MySQLConfig, optional): Connection parameters.
        estimate_only (bool): Only work out the size and time (PERF.3); nothing is written.

    Returns:
        dict: `generated`, `already_existed`, `skipped`, `candidates` (the block's addresses inside the outline) and
            `outside_galaxy` (its addresses past the outline, left out) -- all int -- and `estimate`
            (`generationStats.Estimate.as_dict`).

    Raises:
        ValueError: `block_key` names no block of a stage level.
        EnumerationTooLarge: The block holds more sectors than a web request may list (PERF.36).
        GenerationRefused: The database disk can't hold it (nothing was written).
        RuntimeError: The galaxy's skeleton has never been built.
        DatasetsMissing: A downloaded data file is missing (a real run only); nothing is written.
    """
    block = drill.parse_stage_key(block_key)
    edge_pc = run_common._edge_pc()
    config = config or store.DEFAULT_MYSQL_CONFIG
    if not estimate_only:
        require_datasets()
    batch_density = _BatchDensity(config)
    bounds = batch_density.bounds

    inside, outside, shells = 0, 0, set()
    for shell, band, _wedge in drill.block_addresses(block):
        if bounds.qualifies(shell, band):
            inside += 1
            shells.add(shell)
            if inside > run_common.WEB_ENUMERATION_LIMIT:
                raise EnumerationTooLarge(
                    f"Block {drill.format_drill_key(block)} holds more than {run_common.WEB_ENUMERATION_LIMIT:,} sectors, "
                    f"too many to list in one request: fill a smaller block, or run 'planetgen sectors --block' with --limit.")
        else:
            outside += 1

    args = _api_fill_args(config)
    pending = _Pending.of_addresses(args, _block_addresses_inside(block, bounds), _occupied_in_shells(config, shells),
                                    batch_density, edge_pc)
    return _api_fill(args, pending, inside, outside, f"Sectors (block {drill.format_drill_key(block)})", edge_pc, config, estimate_only)


def _whole_neighborhood_inside(bounds, position_pc, radius_pc, edge_pc):
    """Whether the center and the six points `radius_pc` out along the axes
    all lie inside the outline: a cheap test that the neighborhood is not
    cut by the galaxy's edge (GEN.97)."""
    x, y, z = position_pc
    for dx, dy, dz in ((0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
        shell, band, _wedge = sector_address_at((x + dx * radius_pc, y + dy * radius_pc, z + dz * radius_pc), edge_pc)
        if not bounds.qualifies(shell, band):
            return False
    return True


def _touches_filled_space(args, position_pc, radius_pc, edge_pc, batch_density):
    """Whether any sector within `radius_pc` of `position_pc` is already generated (GEN.186)."""
    candidates, occupied, _outside = _neighborhood_candidates(
        position_pc, radius_pc, edge_pc, store.mysql_config_from_args(args), batch_density.bounds, ordered=False)
    return bool(occupied)


def _pick_random_start(args, edge_pc, batch_density, conn, radius_pc, taken, drawn=None, run_seed=None, index=0):
    """
    One random start for random-start mode: the anchor sector of an uncharted region (GEN.826: a 9-block with no generated
    sector), the region found by drawing an address
    inside the outline by volume (`GalaxyBounds.random_address`); where the anchor is outside the outline's reach, or beyond
    `--max-shell`, the drawn address itself starts the fill. An address is retried up
    to `RANDOM_START_MAX_PLACEMENT_ATTEMPTS` times until its density expects at least one system (the outline is a
    superset of the sectors that do, GEN.627, and a start in an empty sector is no start; skipped when the density is given
    explicitly), until it meets `--min-start-density`, and, for `--neighborhoods` (GEN.97), until its
    whole neighborhood lies inside the outline, it is at least twice the
    radius from every start in `taken`, and it passes the
    `--neighborhood-gamma` draw (accepted with probability
    `min(1, density) ** gamma`; gamma 0, the default, accepts every one).
    With `--avoid-filled-space` (GEN.186) a center whose neighborhood
    touches an already generated sector is retried too; `drawn`, when
    given, is a dict that gets `centers` (examined) and `filled` (dropped
    for touching filled space) counted up. With `run_seed` the start is drawn from the stream of that seed and
    `index` (the same seed and index give the same start at any worker count, PERF.123); without it, from the
    run's own stream.

    Returns:
        tuple or None: `(address, position_pc, sector_args)`; `None` when
            the attempt budget ran out.
    """
    if run_seed is not None:
        from planetgen.queue import work
        with draw.bound(work.task_seed(run_seed, f"random-start-{index}")):
            return _pick_random_start(args, edge_pc, batch_density, conn, radius_pc, taken, drawn)
    many = args.neighborhoods > 1
    gamma = args.neighborhood_gamma
    for _ in range(program_constants.RANDOM_START_MAX_PLACEMENT_ATTEMPTS):
        address = batch_density.bounds.random_address(draw, max_shell=args.max_shell)
        region = named_regions.region_of(address)
        if region_stats.region_row(conn, region) is not None:
            continue                # GEN.826: a start is in a region nothing is generated in yet ...
        anchor = named_regions.anchor_address(region, edge_pc)
        if batch_density.bounds.contains(anchor[0], anchor[1]) and (args.max_shell is None or anchor[0] <= args.max_shell):
            address = anchor        # ... at its anchor, so the fill of the start's sphere charts the whole region
        if store.get_sector_id_at(conn, *address) is not None:
            continue
        position_pc = sector_position_pc(*address, edge_pc)
        if many and (
                any(detmath.dist(position_pc, other) < 2 * radius_pc for other in taken)
                or not _whole_neighborhood_inside(batch_density.bounds, position_pc, radius_pc, edge_pc)):
            continue
        if args.avoid_filled_space:
            if drawn is not None:
                drawn["centers"] = drawn.get("centers", 0) + 1
            if _touches_filled_space(args, position_pc, radius_pc, edge_pc, batch_density):
                if drawn is not None:
                    drawn["filled"] = drawn.get("filled", 0) + 1
                continue
        sector_args = batch_density.resolve(args, address, position_pc)
        if sector_args is None:
            continue
        if (sector_args is not args
                and sector_args.density * batch_density.skeleton.expected_system_count_at_density_1 < 1.0):
            continue
        if args.min_start_density is not None and sector_args.density < args.min_start_density:
            continue
        if gamma and many and draw.random() >= min(1.0, sector_args.density) ** gamma:
            continue
        return address, position_pc, sector_args
    return None


def _random_start_radius(args):
    """The radius of a random start's neighborhood: `--radius-pc`, or the default."""
    return args.radius_pc if args.radius_pc is not None else program_constants.DEFAULT_GENERATE_RADIUS_PC


def pinned_start_arguments(address, radius_pc):
    """The `sectors` arguments that start a run at `address` and chart the sectors within `radius_pc` of it: what a random start
    would be if it were named (OPS.292). A spec that gives these in place of an empty `sectors` entry has the same stages, the
    same starting sector and the same neighbors, so two runs of one seed can be compared digest to digest."""
    shell, band, wedge = address
    return f"--shell {shell} --band {band} --wedge {wedge} --radius-pc {radius_pc:g}"


def _start_announcer(radius_pc):
    """`announce` for the stage of a random start: says the sector as it is saved and, in a line of its own, the arguments that
    name the same start again (`pinned_start_arguments`, OPS.292)."""
    def log_start(saved, address, _suffix):
        """Says the saved starting sector, the arguments that start a run there again, and the sector's summary."""
        designation = provisional_sector_designation(*address)
        log.normal(
            f"Saved random starting sector '{saved['name']}' [{designation}] at {_format_address(address)} "
            f"(sector_id={saved['sector_id']})."
        )
        log.normal(f"To start another run at this same sector, give its sectors entry: {pinned_start_arguments(address, radius_pc)}")
        run_sector._log_summary(saved["summary"])
    return log_start


def _plan_random_start(args, edge_pc, progress):
    """
    Random-start mode (no `--shell`/`--center-sector` given): picks a
    random, not-yet-occupied sector address -- drawn only from
    inside the galaxy's stored outline (`GalaxyBounds.random_address`,
    every sector equally likely, optionally only out to `--max-shell`), so
    the start and the neighborhood around it are always in the galaxy --
    retried up to `program_constants.RANDOM_START_MAX_PLACEMENT_ATTEMPTS`
    times, generates it, then generates every not-yet-generated sector
    within `args.radius_pc` of it (default
    `program_constants.DEFAULT_GENERATE_RADIUS_PC`, 12 pc). `--min-start-density` tightens the retry:
    an address below it is retried too.

    With `--neighborhoods N` (GEN.97) it makes N of them: all N starts are
    chosen first (see `_pick_random_start`) and the estimate covers all of
    them; the starts are one stage and their neighborhoods the next (PERF.172). Too few places for N is a
    warning when at least one was found.

    Returns:
        list[SectorsFollower]: The stage of the starts and the stage of their neighborhoods.

    Raises:
        SystemExit: If no suitable address was found within the attempt
                   budget.
    """
    radius_pc = _random_start_radius(args)
    run_seed = _run_seed()

    mysql_config = store.mysql_config_from_args(args)
    batch_density = _BatchDensity(mysql_config)
    drawn = {}
    starts = _draw_starts(args, edge_pc, mysql_config, batch_density, radius_pc, run_seed, drawn)
    if args.avoid_filled_space:
        log.normal(f"Keeping away from filled space: {drawn.get('filled', 0):,} of {drawn.get('centers', 0):,} "
                   f"candidate centers touched sectors that are already generated and were dropped, "
                   f"{drawn.get('centers', 0) - drawn.get('filled', 0):,} qualified.")
    if not starts:
        density_note = (
            f", meeting --min-start-density {args.min_start_density} (try lowering it or --max-shell "
            f"-- most volume-weighted draws land in the galaxy's own sparser outskirts)"
            if args.min_start_density is not None else ""
        )
        within = f"within {args.max_shell} shells" if args.max_shell is not None else "in the galaxy"
        log.error(f"No unoccupied sector address {within} after {program_constants.RANDOM_START_MAX_PLACEMENT_ATTEMPTS} attempts{density_note}. Try a larger --max-shell.")
        raise SystemExit(1)

    # The estimate covers every start and its whole neighborhood, before any is written.
    around, count, existed, skipped = _neighborhood_after(
        args, edge_pc, mysql_config, batch_density, [(address, position) for address, position, _args in starts],
        radius_pc)
    estimate_args = [sector_args for _address, _position, sector_args in starts] + around
    first_address = starts[0][0]
    what = (f"a random start at {_format_address(first_address)} and the sectors within {radius_pc:g} pc of it"
            if len(starts) == 1 else f"{len(starts)} random neighborhoods of {radius_pc:g} pc")
    run_common._check_estimate(args, estimate_args, what, progress)

    args.radius_pc = radius_pc
    addresses = [address for address, _position, _args in starts]
    return [SectorsFollower(args, "start", "Starting sector", edge_pc,
                            [(address, position, sector_args, "") for address, position, sector_args in starts],
                            announce=_start_announcer(radius_pc),
                            bar_description="Starting sector" if len(starts) == 1 else "Starting sectors"),
            _neighborhood_follower(args, edge_pc, addresses, count, existed, skipped)]


def _single_address(args):
    """The `(shell, band, wedge)` of a single-address run (`--shell --band --wedge`), its wedge checked against the band.

    Raises:
        SystemExit: The wedge is out of range for the band (said), or the band for the shell.
    """
    address = (args.shell, args.band, args.wedge)
    try:
        total_wedges = spherical.wedge_count(args.shell, args.band)
    except ValueError as error:
        log.error(f"{_format_address(address)} -- {error}.")
        raise SystemExit(1) from error
    if not (0 <= args.wedge < total_wedges):
        log.error(
            f"--wedge {args.wedge} is out of range for shell {args.shell} band {args.band} (holds {total_wedges} "
            f"wedges, 0..{total_wedges - 1})."
        )
        raise SystemExit(1)
    return address


def _single_sector_args(mysql_config):
    """The arguments a single sector of `galaxy --wedge` is drawn with: the defaults of `sector`, density-driven from the address's own
    profile, linked at the end of the run."""
    single = _default_generation_args(config=mysql_config)
    single.density = single.num_systems = None
    single.link_later = True            # the run links its sectors at its end
    return single


def _single_saved_line(address, existing_id=None):
    """The `finish` of a single sector's stage: says the sector saved (`_log_saved`), or that it already existed (with its id when the
    starter read it)."""
    def saved_line(follower):
        """Says the sector the stage saved, or that it already existed."""
        if not follower.reported:
            known = "" if existing_id is None else f" (sector_id={existing_id})"
            log.normal(f"Sector [{provisional_sector_designation(*address)}] at {_format_address(address)} already existed{known}.")
            return
        [saved] = follower.reported
        _log_saved(saved, address)
    return saved_line


def _run_seed():
    """The one draw the starter's plan makes for the random starts (PERF.123): the seed their draws come from, said in the debug log."""
    run_seed = draw.getrandbits(128)
    log.debug(f"Random starts are drawn from the run seed {run_seed}.")
    return run_seed


def _plan_single_sector(args, edge_pc, progress):
    """
    Single-address mode: generates exactly the one sector at `(--shell I,
    --band J, --wedge K)` -- the direct route from
    an address copied out of the interactive 3D Galaxy Map. With
    `--radius-pc`, then generates that sector's neighborhood
    (the Sector Map's "Generate neighborhood"), as the stage after it.

    Returns:
        list[SectorsFollower]: The stage of the sector (none when it exists) and, with `--radius-pc`, of its neighborhood.

    Raises:
        SystemExit: If the address is out of range for the band, or is beyond
                   the grid's reach.
    """
    address = _single_address(args)
    mysql_config = store.mysql_config_from_args(args)
    batch_density = _BatchDensity(mysql_config)
    # Named outright, so generated from its profile anywhere in the reach (GEN.235).
    _require_in_reach(batch_density.bounds, args.shell, args.band, _format_address(address))
    position_pc = sector_position_pc(*address, edge_pc)
    existing_id = _sector_id_at(mysql_config, address)
    sector_args = single = None
    if existing_id is None:
        single = _single_sector_args(mysql_config)
        sector_args = batch_density.resolve(single, address, position_pc)
    sectors = [sector_args] if sector_args is not None else []
    what = _format_address(address)
    around = None
    if args.radius_pc is not None:
        around = _neighborhood_after(args, edge_pc, mysql_config, batch_density, [(address, position_pc)], args.radius_pc)
        sectors += around[0]
        what += f" and the sectors {_region_text(args)} of it"
    run_common._check_estimate(args, sectors, what, progress)
    # The backfill waits for the end of the run, with its own bar, instead of stalling this one at 0 of 1 (PERF.28).
    label = f"Sector ({_format_address(address)})"
    batch = [(address, position_pc, sector_args, "")] if single is not None else []
    followers = [SectorsFollower(args, "sectors", label, edge_pc, batch, bar_description=label if batch else None,
                                 base_args=single, collect=True, finish=_single_saved_line(address, existing_id))]
    if around is not None:
        followers.append(_neighborhood_follower(args, edge_pc, [address], *around[1:]))
    return followers


AddressPlan = collections.namedtuple("AddressPlan", "what total shells addresses")
"""The sectors of a shell, band, span, block, region or course run: `what` (the words for them), `total` (how many addresses),
`shells` (the shells they lie in, to look up what is generated there) and `addresses` (a callable giving a fresh
iterable of `(shell, band, wedge)` each time, in order)."""


def _quiet(_text):
    """The `say` of a cut that leaves the telling to the run's starter."""


def _span_of(args):
    """The `Span` of a span run: the one the command line built, or one rebuilt from `--shells/--bands/--wedges` (a
    cut reads its arguments back from plain JSON)."""
    span = getattr(args, "span", None)
    if span is None:
        ranges = {name: None if getattr(args, name, None) is None else parse_range(getattr(args, name), f"--{name}")
                  for name in ("shells", "bands", "wedges")}
        span = Span(**ranges)
    return span


def _address_plan(args, edge_pc, batch_density, say=log.normal):
    """
    The sectors of the shell, band, span, block (GEN.310), region (GEN.1128) or course mode the arguments ask for (GEN.81,
    ADM.29, NAV.48), checked as the run checks them (`_require_in_reach`, the size and confirmation rules) and described:
    the part of `_plan_addresses` that decides where the sectors are, which the run's cut (`expand_generate_sectors`)
    shares with the starter (a region run's cut is `_expand_region`).

    Args:
        args (argparse.Namespace): The run's arguments.
        edge_pc (float): The sector edge, parsecs.
        batch_density (_BatchDensity): The stored outline.
        say (callable): Where the notes go (`log.normal`, or `_quiet` for a cut whose starter has said them).

    Returns:
        AddressPlan or None: None when there is nothing to generate (said).

    Raises:
        SystemExit: A shell beyond the grid's reach, a course that cannot be plotted, or a run too large that was not
            confirmed.
    """
    if getattr(args, "course", None) is not None:
        return _course_plan(args, say)
    bounds = batch_density.bounds
    if getattr(args, "around", None) is not None:
        return _region_plan(args, edge_pc, bounds, say)
    if getattr(args, "block", None) is not None:
        return _block_plan(args, bounds, say)
    if getattr(args, "span", None) is not None or any(
            getattr(args, name, None) is not None for name in ("shells", "bands", "wedges")):
        span = _span_of(args)
        total = span.count(bounds)
        what = span.describe()
        if total == 0:
            say(f"{what.capitalize()} holds no sector inside the galaxy's outline: nothing to generate.")
            return None
        _refuse_if_very_large(args, what, total, "(--limit N generates only the first N).")
        return AddressPlan(what, total, span._shells(bounds), lambda: span.addresses(bounds))
    shell_index = args.shell
    if args.band is not None:
        band = args.band
        what = f"shell {shell_index} band {band}"
        _require_in_reach(bounds, shell_index, band, what)
        total = spherical.wedge_count(shell_index, band)
        addresses = lambda: ((shell_index, band, wedge) for wedge in range(total))
    else:
        what = f"shell {shell_index}"
        _require_in_reach(bounds, shell_index, 0, what)
        if shell_index not in bounds.high_band:
            say(f"No band of the outline reaches shell {shell_index}: nothing to generate "
                f"(name a band with --band to generate its sectors from their profiles).")
            return None
        span = Span(shells=(shell_index, shell_index))
        total = span.count(bounds)
        addresses = lambda: span.addresses(bounds)
    _refuse_if_very_large(args, what, total, "(--limit N generates only the first N not-yet-generated sectors).")
    return AddressPlan(what, total, [shell_index], addresses)


def _block_plan(args, bounds, say):
    """
    `_address_plan` of block mode (GEN.310): the sectors the galaxy's outline holds inside the block `args.block` names
    (`drill.block_addresses`), shell by shell outward, so the inner sectors are generated first. A block the outline
    does not reach holds none. The key was checked by the command line; a key read back from a run's arguments is
    checked again.
    """
    try:
        block = drill.parse_stage_key(args.block)
    except ValueError as exc:
        log.error(f"--block: {exc}")
        raise SystemExit(1) from exc
    what = f"block {drill.format_drill_key(block)}"
    addresses = _block_addresses_inside(block, bounds)
    total = sum(1 for _address in addresses())
    if total == 0:
        say(f"{what.capitalize()} holds no sector inside the galaxy's outline: nothing to generate.")
        return None
    _refuse_if_very_large(args, what, total, "(--limit N generates only the first N not-yet-generated sectors).")
    shells = sorted({shell for shell, _band, _wedge in addresses()})
    return AddressPlan(what, total, shells, addresses)


def _refuse_if_very_large(args, what, total, hint):
    """Refuses (`--strict`) or warns about a run of more than `LARGE_RUN_WARNING_THRESHOLD` sectors that has neither
    `--limit` nor `--yes`."""
    if total > LARGE_RUN_WARNING_THRESHOLD and args.limit is None and not args.yes:
        run_common._refuse_or_warn(args, f"{what.capitalize()} holds {total:,} sectors, a very large run {hint}")


def _region_run_plan(args, edge_pc, bounds, skip=()):
    """The `region_run.Plan` of region mode (GEN.1128): the sphere of `--radius-pc` around `--around`, `--grow-shells` more shells, in units of
    `--unit-sectors` (default `region_run.BLOCK_SECTORS`), less the sectors in `skip`."""
    return region_run.plan(tuple(args.around), args.radius_pc, edge_pc, block_sectors=args.unit_sectors or region_run.BLOCK_SECTORS,
                           grow_shells=args.grow_shells or 0, skip=skip, bounds=bounds)


def _region_plan(args, edge_pc, bounds, say):
    """`_address_plan` of region mode (GEN.1128): the sectors of the region in the order of its units, nearest first, inside the galaxy's outline."""
    plan = _region_run_plan(args, edge_pc, bounds)
    x, y, z = args.around
    what = (f"the region of {args.radius_pc:g} pc around ({x:g}, {y:g}, {z:g})"
            + (f" grown by {args.grow_shells} shell(s)" if args.grow_shells else ""))
    if not plan.sectors:
        say(f"{what.capitalize()} holds no sector inside the galaxy's outline: nothing to generate.")
        return None
    _refuse_if_very_large(args, what, plan.sectors, "(--yes goes ahead).")
    def addresses():
        """The region's addresses, unit by unit, nearest unit first."""
        for unit in plan.units:
            items = region_run.unit_items(unit, spherical.wedge_count)
            for place in range(0, len(items), 3):
                yield tuple(items[place:place + 3])

    return AddressPlan(what, plan.sectors, sorted({unit.shell for unit in plan.units}), addresses)


def _expand_region(params):
    """The cut of a region run (GEN.1128): one unit of work per `region_run` unit, nearest first, less the sectors saved now (a rerun after a stop
    builds only what is missing). A unit's cost is its sectors' expected systems (`sector_weights`)."""
    args = _sector_args_of(params)
    edge_pc = params["edge_pc"]
    bounds = _BatchDensity(store.mysql_config_from_args(args)).bounds
    plan = _region_run_plan(args, edge_pc, bounds, skip=_saved_addresses(args))
    unit_items = [region_run.unit_items(unit, spherical.wedge_count) for unit in plan.units]
    weights_of = _chunk_weights(_BatchDensity(store.mysql_config_from_args(args)), args, [number for items in unit_items for number in items], edge_pc)
    units = []
    taken = 0
    for unit, items in zip(plan.units, unit_items):
        found = {"database": params["database"], "args": params["args"], "edge_pc": edge_pc, "items": items, "again": True}
        weights = None if weights_of is None else weights_of[taken:taken + len(items) // 3]
        taken += len(items) // 3
        if weights is not None:
            found["weights"] = weights
        units.append((found, float(sum(weights)) if weights is not None else float(unit.count)))
    return commands.Expansion(units, {"sectors": plan.sectors, "units": len(units), "skipped": plan.skipped})


def _course_plan(args, say):
    """`_address_plan` of course mode (NAV.48): the uncharted cells on the hops through unknown space of the NAV course
    between two objects (`course_cells`), inside the galaxy's outline. Past `program_constants.NAV_CHART_CONFIRM_SECTORS`
    sectors it needs `--yes`."""
    config = store.mysql_config_from_args(args)
    try:
        plan = course_cells(config, args.course[0], args.course[1], border=getattr(args, "course_border", False))
    except ValueError as exc:
        log.error(str(exc))
        raise SystemExit(1) from exc
    cells = plan["cells"]
    what = f"the uncharted sectors on the course {args.course[0]} to {args.course[1]}"
    if not cells:
        why = ("the course crosses no uncharted sector" if not plan["unknown_hops"]
               else "the uncharted sectors on the course all lie outside the galaxy")
        say(f"Nothing to chart: {why}.")
        return None
    bypass = plan.get("bypass")
    if bypass and bypass["found"]:
        say(f"Note: a route through charted space exists ({bypass['distance_ly']:,.1f} ly against "
            f"{plan['route_distance_ly']:,.1f} ly); charting is optional.")
    if len(cells) > program_constants.NAV_CHART_CONFIRM_SECTORS and not args.yes:
        log.error(f"Charting this course takes {len(cells):,} sectors, more than the {program_constants.NAV_CHART_CONFIRM_SECTORS:,} "
                  f"that need confirming. Run it again with --yes.")
        raise SystemExit(1)
    if plan["outside_galaxy"]:
        say(f"{plan['outside_galaxy']} uncharted cell(s) lie outside the galaxy and are left out.")
    return AddressPlan(what, len(cells), {cell[0] for cell in cells}, lambda: cells)


def _pending_of_plan(args, plan, edge_pc, batch_density):
    """The `_Pending` of an `AddressPlan`: its addresses that are not generated yet, up to `--limit`."""
    occupied = _occupied_in_shells(store.mysql_config_from_args(args), plan.shells)
    return _Pending.of_addresses(args, plan.addresses, occupied, batch_density, edge_pc,
                                 limit=getattr(args, "limit", None))


def _plan_addresses(args, edge_pc, progress):
    """
    The shell, band, span, block, region and course modes (GEN.81, ADM.29, GEN.310, GEN.1128, NAV.48): every
    not-yet-generated sector of the addresses `_address_plan` names -- a shell of the galaxy's outline, one band (named
    outright, so generated even outside the outline), a range of shells, bands and wedges, a block of the Galaxy Map's
    ladder, the region of `--radius-pc` around `--around`, or the uncharted cells of a NAV course, up to `args.limit` when set; see
    `_BatchDensity.resolve` for how each sector's density is set. A run of more than `generationStats.SAMPLE_ABOVE`
    sectors is estimated from a sample (`_Pending`, PERF.36). A run of more than `LARGE_RUN_WARNING_THRESHOLD` sectors needs
    `--limit` or `--yes` (a course, `NAV_CHART_CONFIRM_SECTORS` and `--yes`). The stage's cut enumerates the same sectors
    again (`expand_generate_sectors`) when it opens, so they are handed on as the arguments that name them, not as a list.
    A region run tops up its charted sectors with rogue planets once its stage is done (`_topup_region`, GEN.1120).

    Returns:
        list[SectorsFollower]: The stage.

    Raises:
        SystemExit: A shell beyond the grid's reach, a course NAV cannot plot, or a run too large that was neither
            limited nor confirmed.
    """
    batch_density = _BatchDensity(store.mysql_config_from_args(args))
    plan = _address_plan(args, edge_pc, batch_density)
    if plan is None:
        if getattr(args, "estimate_only", False):       # ADM.142: nothing to generate is still an estimate (of nothing), not a run
            run_common._check_estimate(args, [], "the sectors asked for", progress)
        return [SectorsFollower(args, "sectors", "Sectors", edge_pc, count=0)]
    what, total = plan.what, plan.total
    limit = getattr(args, "limit", None)
    pending = _pending_of_plan(args, plan, edge_pc, batch_density)
    batch, estimate_args, sampled_total = _plan_pending(pending)
    skipped, existed = pending.skipped, pending.existed
    run_common._check_estimate(args, estimate_args, what, progress, total=sampled_total)

    def finished(_follower):
        """Says what the stage generated, and runs a region's rogue top-up after it."""
        skip_note = f", {skipped} skipped (beyond the grid's reach)" if skipped else ""
        already = f"{total - pending.count - skipped} already existed" if limit is None else f"{existed} already existed"
        log.normal(f"Generated {pending.count} new sector(s) in {what} ({total} total, {already}{skip_note}).")
        if getattr(args, "around", None) is not None:
            _topup_region(args, plan, edge_pc)

    return [SectorsFollower(args, "sectors", f"Sectors ({what})", edge_pc, count=pending.count,
                            bar_description=f"Sectors ({what})", planned="addresses", finish=finished)]


def _topup_region(args, plan, edge_pc):
    """Stage 3 of a region run (GEN.1120): once every sector of the region is built and saved, the rogue top-up of the charted ones, at the Rogues level of the
    run (`--rogues`) or else of the galaxy's plan (`topup_stage.galaxy_level`)."""
    from planetgen.generation import topup_stage
    from planetgen.physics import unit_registry

    totals = topup_stage.topup_region(store.mysql_config_from_args(args), plan.addresses(), edge_pc, level=getattr(args, "rogues", None))
    field_earth = unit_registry.convert(totals["field_kg"], "kg", "Mearth")
    log.normal(f"Rogue top-up (stage 3): {totals['rogues']:,} rogue planet(s) and {totals['fields']:,} light asteroid field(s) added to {totals['sectors']:,} sector(s).")
    log.normal(f"Rogue top-up (stage 3): the fields hold {field_earth:,.3g} Earth masses of the debris the systems threw out, {totals['standin_sectors']:,} sector(s) on the stand-in.")


def course_cells(config, from_ref, to_ref, border=False):
    """
    The uncharted cells that block the NAV course between two systems (NAV.48), the plan
    `db.query.nav_chart_plan` works out from the stored galaxy as it is now.

    Args:
        config (MySQLConfig): The database.
        from_ref (str): The first object: a system's object ID, or `<kind>:<ID>`.
        to_ref (str): The last object, same forms.
        border (bool): Also the uncharted cells sharing a face with those on the course.

    Returns:
        dict: `nav_chart_plan`'s answer.

    Raises:
        ValueError: A system that does not exist, or a course NAV cannot plot.
    """
    from planetgen.api import ids

    conn = store.get_connection(config)
    try:
        refs = []
        for text in (from_ref, to_ref):
            resolved = ids.resolve_ref(conn, text)
            if resolved is None:
                raise ValueError(f"nothing has the ID {text}")
            refs.append(resolved)
        try:
            return query.nav_chart_plan(conn, refs[0], refs[1], border=border)
        except query.NavUnavailable as exc:
            raise ValueError(str(exc)) from exc
    finally:
        conn.close()


def _plan_check(config, edge_pc, compute_battery=True):
    """What the stored plan says to a run of sectors: `(problem, warning)`, the words that refuse a galaxy that was never planned (at
    the standard sector edge, with shells) or `None`, and the heads-up about extending a mixed-version galaxy (DB.7) or `None`.
    `compute_battery` is `version_check.galaxy_check`'s: the generator battery is compared too (half a minute and more, ADM.141)."""
    conn = store.get_connection(config)
    try:
        bounds = store.get_galaxy_bounds(conn)
        warning = version_check.galaxy_warning(conn, compute_battery=compute_battery)
    finally:
        conn.close()
    if bounds is None:
        return ("The galaxy has never been planned -- run 'planetgen plan' first, so every sector "
                "can be checked against the galaxy's bounds before it is generated."), warning
    if not math.isclose(bounds.edge_pc, edge_pc):
        return (f"The stored plan was built with {bounds.edge_pc:g} pc sectors, not the standard "
                f"{edge_pc:g} pc -- re-run 'planetgen plan'."), warning
    if not bounds:
        return ("The stored plan has no shells at all (nothing in this galaxy shape expects a star "
                "per sector) -- re-run 'planetgen plan' with a different shape."), warning
    return None, warning


def _check_plan(args, edge_pc):
    """Refuses a run of a galaxy that was never planned (at the standard sector edge, with shells); warns when it would
    extend a mixed-version galaxy. A run that only estimates (`--estimate-only`, the Generate page's size line) writes nothing, so
    it does not work out the generator battery to compare it (ADM.141: that was most of the two minutes the page waited)."""
    problem, warning = _plan_check(store.mysql_config_from_args(args), edge_pc,
                                   compute_battery=not getattr(args, "estimate_only", False))
    if warning:
        log.warning(warning)  # DB.7: a heads-up before it extends a mixed-version galaxy
    if problem:
        log.error(problem)
        raise SystemExit(1)


def _start_clock(args):
    """The database's clock now (`store.database_now`), the start time of a run: the sectors saved since are the run's.
    Says it for the stages that take it as `--since`, unless the run only estimates."""
    started_at = _database_now(store.mysql_config_from_args(args))
    if not getattr(args, "estimate_only", False):
        log.normal(f"Run started at {_since_text(started_at)} on the database's clock (the --since of "
                   f"'planetgen link', 'backfill' and 'settle' for this run's sectors).")
    return started_at


def _deferred_sectors(args, edge_pc):
    """
    The sector stages of a run whose plan cannot be made yet (PERF.214): the same stages `_plan_sectors` gives (`stages.sectors_stages`), each
    told only the arguments that name its sectors. Nothing is read from the database, counted, estimated or asked: the stage works its
    sectors out when it opens, in a worker (`planned_items`), and a stage after it reads what it planned (`wrapper.plan_detail`). The sectors
    are the ones the starter's plan makes. A run built this way is for a caller that has its own estimate (the Generate page's job).

    Returns:
        list[SectorsFollower]: One for each of `stages.sectors_stages`.

    Raises:
        SystemExit: A wedge out of range for its band (said).
    """
    def generated_in(what):
        """The `finish` of a stage: says how many sectors it generated in `what`."""
        def finished(follower):
            """Says how many sectors the stage generated."""
            log.normal(f"Generated {follower.generated} new sector(s) in {what}.")
        return finished

    if any(getattr(args, name, None) is not None for name in ("span", "course", "block", "around")) or (
            args.wedge is None and args.shell is not None):
        return [SectorsFollower(args, "sectors", "Sectors", edge_pc, count=0, bar_description="Sectors", planned="addresses",
                                finish=generated_in("the sectors asked for"))]
    if args.wedge is not None:
        address = _single_address(args)
        single = _single_sector_args(store.mysql_config_from_args(args))
        label = f"Sector ({_format_address(address)})"
        followers = [SectorsFollower(args, "sectors", label, edge_pc, count=0, bar_description=label, base_args=single, collect=True,
                                     planned="single", extra={"address": list(address)}, finish=_single_saved_line(address))]
        if args.radius_pc is not None:
            followers.append(_deferred_neighborhood(args, edge_pc, [list(address)]))
        return followers
    if args.center_sector is not None:
        region = _region_text(args)
        return [SectorsFollower(args, "sectors", f"Sectors ({region} of sector {args.center_sector})", edge_pc, count=0,
                                bar_description="Sectors (local neighborhood)", planned="neighborhood",
                                finish=generated_in(f"{region} of sector_id={args.center_sector}"))]
    radius_pc = _random_start_radius(args)
    args.radius_pc = radius_pc
    run_seed = _run_seed()        # the one draw the starter's plan makes, so the draws after it are the same
    return [SectorsFollower(args, "start", "Starting sector", edge_pc, count=0, planned="random-start", extra={"run_seed": run_seed},
                            announce=_start_announcer(radius_pc)),
            _deferred_neighborhood(args, edge_pc, wrapper.plan_detail("start", "centers"))]


def _deferred_neighborhood(args, edge_pc, centers):
    """The "neighborhood" stage after the stage that makes the sectors at `centers` (a list of addresses, or the deferred parameter that
    reads them from the plan of the stage before it): their `args.radius_pc` neighborhoods, cut when the stage opens."""
    def finished(follower):
        """Says how many sectors the neighborhoods generated."""
        log.normal(f"Generated {follower.generated} new sector(s) within {args.radius_pc:g} pc of the starting sector(s).")

    return SectorsFollower(args, "neighborhood", "Neighborhood", edge_pc, count=0, bar_description="Sectors (local neighborhood)",
                           planned="neighborhood", extra={"centers": centers}, finish=finished)


def _plan_sectors(args, edge_pc, deferred=False):
    """
    The sector stages of a `galaxy` or `sectors` run, in the mode the arguments ask for (span, course, block, region,
    single address, shell, local neighborhood or random start), as followers: the plan is made, counted, estimated and
    asked about here, under a short display of its own, and nothing is generated.

    Args:
        args (argparse.Namespace): The run's arguments.
        edge_pc (float): The sector edge, parsecs.
        deferred (bool): Plan nothing here (PERF.214): the stages work their sectors out when they open (`_deferred_sectors`), for a run
            that is built before the galaxy it reads is, or that has its own estimate. It cannot be only estimated.

    Returns:
        list[SectorsFollower]: One for each of `stages.sectors_stages`.

    Raises:
        run_common._EstimateOnly: The run was asked only for its estimate (`--estimate-only`).
        ValueError: A deferred plan was asked only for its estimate.
        SystemExit: The plan was refused (an address beyond the grid's reach, a wedge out of range, a run too large
            that was not confirmed; said).
    """
    if deferred:
        if getattr(args, "estimate_only", False):
            raise ValueError("a run whose sectors are planned when its stage opens cannot be estimated beforehand")
        return _deferred_sectors(args, edge_pc)
    with run_common._generation_progress(disable=getattr(args, "estimate_only", False)) as progress:
        log.set_console(progress.console)
        try:
            if any(getattr(args, name, None) is not None for name in ("span", "course", "block", "around")):
                return _plan_addresses(args, edge_pc, progress)
            if args.wedge is not None:
                return _plan_single_sector(args, edge_pc, progress)
            if args.shell is not None:
                return _plan_addresses(args, edge_pc, progress)
            if args.center_sector is not None:
                return _plan_neighborhood(args, edge_pc, progress)
            return _plan_random_start(args, edge_pc, progress)
        finally:
            log.reset_console()


def _snap_to_region(args, edge_pc):
    """
    `--region` (GEN.826): moves the center of a single-address or local-neighborhood run to the anchor sector of the region
    (9-block) that holds it and sets the radius to the standard fill sphere (`named_regions.REGION_RADIUS_PC`), so the run is the
    fill of one anchor sphere and charts the whole region. `--center-sector` becomes the anchor's `--shell --band --wedge`
    (generated first when it is empty, as that mode does), so both ways run the same.

    Raises:
        SystemExit: The sector of `--center-sector` does not exist or has never been placed in a galaxy.
    """
    if not getattr(args, "region", False):
        return
    if args.center_sector is not None:
        conn = store.get_connection(store.mysql_config_from_args(args))
        try:
            row = conn.execute("SELECT shell_index, band_index, wedge_index FROM sectors WHERE id = ?",
                               (args.center_sector,)).fetchone()
        finally:
            conn.close()
        if row is None or row["shell_index"] is None:
            log.error(f"Sector {args.center_sector} " + ("does not exist." if row is None else
                      "has never been placed in a galaxy, and --region needs a sector with a grid address."))
            raise SystemExit(1)
        address = (row["shell_index"], row["band_index"], row["wedge_index"])
    else:
        address = (args.shell, args.band, args.wedge)
    anchor = named_regions.snap_to_anchor(address, edge_pc)
    args.center_sector = None
    args.shell, args.band, args.wedge = anchor
    args.radius_pc = named_regions.REGION_RADIUS_PC
    log.normal(f"The region of {_format_address(address)} is filled about its anchor sector {_format_address(anchor)}, "
               f"{args.radius_pc:g} pc around it.")


def _run_stages(args, title, tail):
    """
    One `galaxy` or `sectors` run: the sector stages (`_plan_sectors`) and the stages of `tail(since)` (followers),
    all as one run in the queue (PERF.172), numbered as `stages.begin` is told.

    Args:
        args (argparse.Namespace): Validated arguments.
        title (str): What the run is called.
        tail (callable): `tail(since)` gives the followers that come after the sectors; `since` is the deferred
            `wrapper.opened_by` parameter of the first sectors stage (PERF.213): the stages that work on the run's sectors
            take the database's clock when it opens, not the moment the run was built.

    Returns:
        datetime: The database's clock when the run started, or `None` when the run only estimated.
    """
    edge_pc = run_common._edge_pc()
    _check_plan(args, edge_pc)
    _snap_to_region(args, edge_pc)
    estimate_only = getattr(args, "estimate_only", False)
    args.link_later = not estimate_only
    started_at = _start_clock(args)
    try:
        sectors = _plan_sectors(args, edge_pc)
    except run_common._EstimateOnly as exc:
        run_common._print_estimate(exc)
        run_common._finish_stats(args)
        return None
    if title == "galaxy":
        _skip_block_lights(args, sectors)
    followers = sectors + tail(wrapper.opened_by(sectors[0].key))
    listed = stages.galaxy_stages(args) if title == "galaxy" else stages.sectors_command_stages(args)
    assert [f.key for f in followers] == [stage.key for stage in listed if not stage.skip], "the followers are the stage list less the stages that stand"
    stages.begin(listed, args, title)
    followed.run_followed(args, followers, f"{title.capitalize()}")
    stages.finish()
    return started_at


def _skip_block_lights(args, sectors):
    """
    Adds the block light stage to the stages that stand (`args.stage_skips`) when the run generates no sector and every scatter stands (PERF.256,
    `run_plan.block_lights_skip`): with a sector to make, the backfill or a fill can still change a light, and a stage that plans its sectors when it
    opens (a neighborhood) is not known to make none.
    """
    skips = getattr(args, "stage_skips", None) or {}
    if skips and all(follower.key == "sectors" and getattr(follower, "count", None) == 0 for follower in sectors):
        reason = run_plan.block_lights_skip(args, skips)
        if reason is not None:
            args.stage_skips = {**skips, stages.BLOCK_LIGHTS_STAGE.key: reason}


def run_sectors(args):
    """
    `planetgen sectors` (PERF.123): generates sectors in the mode the arguments ask for (span, course, block, region, single address,
    shell, local neighborhood or random start) and the Galaxy Map's block totals brought up to the sectors it saved (OPS.304: a stage after them that makes block lights needs them). The sectors are
    saved unlinked: `planetgen link`, `backfill` and `settle` do the stages after them, for the sectors saved since the start time the run says.

    Args:
        args (argparse.Namespace): Validated arguments (`command == "sectors"`).
    """
    started_at = _run_stages(args, "sectors", lambda since: [RunBlocksFollower(args, since)])      # OPS.304: the block totals are brought up to the sectors it saved
    if started_at is not None:
        log.normal(f"The sectors are saved. 'planetgen link --since \"{_since_text(started_at)}\"' links them to "
                   f"their neighbors.")


def run_galaxy(args):
    """
    `planetgen galaxy`: the sectors in the mode the arguments ask for (span, course, block, region, single-address, shell,
    local-neighborhood, or random-start), then the link, the clearing of the earlier bright stars and the stage that stores
    the scatter's limits (OPS.257), the backfill out from the filled sectors (before the scatters, so the scatters draw everything past it),
    the scatters of the bright stars and phenomena (GEN.30: they come after the sectors, so neither the scatter nor the
    backfill draws stars for a sector the run filled), the population and territories, the sector paths (GEN.126), the block totals
    and last the block lights (PERF.251) -- every one a stage of the one run
    (PERF.172), so one estimate covers it and it is one entry in the queue. A stage whose work is stored and current, or a
    clear with nothing to clear, is not planned (PERF.256, OPS.257: `args.stage_skips`). First checks the galaxy has been planned at the
    standard sector edge, since every mode validates its addresses against that plan's stored outline before generating
    anything.

    Args:
        args (argparse.Namespace): Validated arguments (`command == "galaxy"`).
    """
    # PERF.256: a scatter that is stored and current is not planned; OPS.257: nor a clear of a scatter that holds nothing (a wiped galaxy)
    args.stage_skips = {**run_plan.empty_clear_skips(args, ("mass", "phenomena")), **run_plan.stored_scatter_skips(args)}

    def tail(since):
        """The stages after the sectors, in their order, less the ones that are not planned (`args.stage_skips`); `since`
        is the deferred clock of the sectors stage."""
        stars, _book = run_plan.bright_star_followers(args, prepare=True)
        phenomena, _book = run_plan.phenomena_followers(args)
        before = (stages.BRIGHT_CLEAR_STAGE["mass"].key, stages.LIMITS_STAGE.key)
        clear, passes = [f for f in stars if f.key in before], [f for f in stars if f.key not in before]
        # the backfill goes out from the filled sectors before the scatters, so the scatters draw everything past it: the clear and the stage
        # that stores the scatter's limits (so the backfill draws only what the passes leave out) are the first things after the link
        planned = [LinkFollower(args, since), *clear, BackfillFollower(args, since), *passes, *phenomena,
                   *run_population.population_followers(args),
                   run_population.territories_follower(args), SettleFollower(args, since),
                   RunBlocksFollower(args, since), run_plan.BlockLightsFollower(args)]       # PERF.251: the block lights are the last thing a galaxy run makes
        for key, reason in args.stage_skips.items():
            log.normal(f"Not planned: the stage '{key}' ({reason}).")
        return [follower for follower in planned if follower.key not in args.stage_skips]

    _run_stages(args, "galaxy", tail)
