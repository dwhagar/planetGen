# planetgen/datasets/isochrones.py

"""
The main sequence of the MIST isochrone grid, against [Fe/H] (GEN.548), and the tracks after it (GEN.935).

Source: MESA Isochrones and Stellar Tracks (MIST) v1.2, the "basic" isochrones with rotation v/vcrit = 0.4, solar-scaled
([a/Fe] = 0), 15 values of [Fe/H] from -4.00 to +0.50 and 107 ages from 10^5 to 10^10.3 years ([R0773, R1150]; mist.science). The
archive is 220 MB and holds every phase; setup downloads it once, checks its sha256, keeps the main-sequence rows
(phase 0) of each isochrone (initial mass, log L, log Teff, log R and the present mass: about 340,000 rows, 5 MB) in
`main_sequence.npz` and, in `post_main_sequence.npz`, the tracks from the end of the main sequence on that
`evolved_tracks` builds from the rest of the rows (GEN.935), and removes the archive. The model choices (v/vcrit = 0.4, solar-scaled) are MIST's recommended grid and a default
of this build; the grid is the data, not a result tuned to any known star.

The readers interpolate: linearly in [Fe/H] between the two grid values around it (clamped at the ends of the grid),
linearly in log age between the two isochrone ages around the age, and linearly in initial mass along the isochrone.
They answer `None` when the star has left the main sequence at that age or is beyond the grid's ages, and raise
`fetch.DataMissing` when the file has not been downloaded.
"""

import functools
import io
import itertools
import math
import os
import re
import tarfile
import time
from dataclasses import dataclass

import numpy as np

from planetgen.datasets import axes, evolved_tracks, fetch

ARCHIVE = "MIST_v1.2_vvcrit0.4_basic_isos.txz"
DERIVED = "main_sequence.npz"
POST_DERIVED = "post_main_sequence.npz"

DATASET = fetch.Dataset(
    key="isochrones",
    page="https://waps.cfa.harvard.edu/MIST/model_grids.html",
    title="MIST v1.2 isochrones, main sequence (v/vcrit 0.4, solar-scaled)",
    source="[R0773, R1150], MIST v1.2, mist.science",
    pieces=(fetch.Piece(ARCHIVE, "https://mist.science/data/tarballs_v1.2/" + ARCHIVE,
                        "bb3f42743f75676fa8bf6ca63c4cb2723a0839b77204efebcae39fa4610a92c8", 221507784, transient=True),),
    replaces="the [R0254] track at solar metallicity and the fitted relations of the stellar-composition note",
    fill="SC1",
    fallback="no MIST point, so no luminosity, temperature, radius or lifetime for a star (an open item on the star)",
    derived=(DERIVED, POST_DERIVED),
    derive=lambda folder: derive(folder),
    derive_version=4,
)

_COLUMNS = {"log_age": 1, "initial_mass": 2, "star_mass": 3, "log_l": 7, "log_teff": 10, "log_r": 11, "h1": 13, "he3": 14, "he4": 15, "c12": 16,
            "phase": 24}
_ABUNDANCES = re.compile(rb"^#\s+([0-9.]+)\s+([0-9.Ee+-]+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s+([0-9.]+)\s*$")
FIRST_POST_EEP = 454
"""int: The first equivalent evolutionary point after the main sequence (MIST's terminal-age main sequence): a row from it on
belongs to `post_main_sequence.npz`."""


def surface_change_dex(y_init, z_init, h1, he3, he4):
    """
    How far a MIST star's surface metals-to-hydrogen ratio has moved from its birth composition, in dex: `log10((Z/X)_surface / (Z/X)_birth)`,
    the surface Z being what its hydrogen and helium leave (`1 - h1 - he3 - he4`). MIST's atomic diffusion settles the metals out of the surface of a
    low-mass star as it ages (the 1 solar mass track at [Fe/H] 0 loses 0.05 dex of surface iron by 4.6 Gy, read from its track file), so its surface [Fe/H]
    is lower than the [Fe/H] the grid is labelled with. The basic isochrones hold no surface iron: the change of the metals together stands for it
    (the track's iron falls 0.006 dex more than its metals together at 1 solar mass). A row with no surface abundances (a fixture) has no change.
    """
    metals = 1.0 - h1 - he3 - he4
    if h1 <= 0.0 or metals <= 0.0:
        return 0.0
    return math.log10((metals / h1) / (z_init / (1.0 - y_init - z_init)))


def parse_isochrone_file(lines):
    """Reads one MIST `.iso` file (an iterable of byte lines): returns `(y_init, z_init, fe_h, rows, post_rows, pre_edge)` where
    `rows` is a float32 array of the main-sequence rows with columns log age, initial mass, log L, log Teff, log R,
    present mass and the change of the surface's metals-to-hydrogen ratio from the birth composition, in dex (`surface_change_dex`:
    MIST's atomic diffusion settles metals out of the surface, GEN.1623), and `post_rows` a float64 array of the rows from `FIRST_POST_EEP` on with the columns of
    `evolved_tracks.ROW_COLUMNS` (equivalent evolutionary point, log age, initial mass, present mass, log L, log Teff,
    log R, surface hydrogen and carbon fractions, phase), and `pre_edge` the heaviest star still contracting at each age (GEN.947: the
    rows of phase -1), a float64 array of `(log age, initial mass)` from the youngest age to the oldest."""
    y_init = z_init = fe_h = None
    rows, post = [], []
    contracting = {}
    previous_was_header = False
    for line in lines:
        text = line.strip()
        if not text:
            continue
        if text.startswith(b"#"):
            if previous_was_header and y_init is None:
                match = _ABUNDANCES.match(text)
                if match:
                    y_init, z_init, fe_h = float(match.group(1)), float(match.group(2)), float(match.group(3))
            previous_was_header = b"Yinit" in text
            continue
        previous_was_header = False
        parts = text.split()
        if len(parts) <= _COLUMNS["phase"]:
            raise ValueError(f"not a MIST isochrone row: {len(parts)} columns, expected 25")
        phase = float(parts[_COLUMNS["phase"]])
        if phase == -1.0:
            age, mass = float(parts[_COLUMNS["log_age"]]), float(parts[_COLUMNS["initial_mass"]])
            contracting[age] = max(contracting.get(age, 0.0), mass)
        elif phase == 0.0:
            rows.append([float(parts[_COLUMNS[name]])
                         for name in ("log_age", "initial_mass", "log_l", "log_teff", "log_r", "star_mass")]
                        + [surface_change_dex(y_init, z_init, *(float(parts[_COLUMNS[name]]) for name in ("h1", "he3", "he4")))])
        elif float(parts[0]) >= FIRST_POST_EEP:
            post.append([float(parts[0])] + [float(parts[_COLUMNS[name]]) for name in (
                "log_age", "initial_mass", "star_mass", "log_l", "log_teff", "log_r", "h1", "c12", "phase")])
    if y_init is None or not rows:
        raise ValueError("not a MIST isochrone file: no abundance line or no main-sequence rows")
    pre_edge = np.asarray(sorted(contracting.items()), dtype=np.float64).reshape(-1, 2)
    return (y_init, z_init, fe_h, np.asarray(rows, dtype=np.float32), np.asarray(post, dtype=np.float64).reshape(-1, 10),
            pre_edge)


def derive(folder):
    """The compact files from the downloaded archive: `{DERIVED: npz bytes, POST_DERIVED: npz bytes}`."""
    found = []
    with tarfile.open(f"{folder}/{ARCHIVE}") as archive:
        for member in archive:
            if member.isfile() and member.name.endswith(".iso"):
                found.append(parse_isochrone_file(archive.extractfile(member)))
    if not found:
        raise ValueError("the archive holds no .iso file")
    found.sort(key=lambda entry: entry[2])
    arrays = {"fe_h": np.array([entry[2] for entry in found]), "y_init": np.array([entry[0] for entry in found]),
              "z_init": np.array([entry[1] for entry in found])}
    for i, entry in enumerate(found):
        arrays[f"rows_{i}"] = entry[3]
        arrays[f"pre_edge_{i}"] = entry[5]
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    post = {"fe_h": arrays["fe_h"]}
    for i, entry in enumerate(found):
        post[f"tracks_{i}"], post[f"ms_age_gy_{i}"] = evolved_tracks.build(entry[4])
        post[f"ms_age_gy_{i}"] = post[f"ms_age_gy_{i}"] / 1.0e9
    post_buffer = io.BytesIO()
    np.savez_compressed(post_buffer, **post)
    return {DERIVED: buffer.getvalue(), POST_DERIVED: post_buffer.getvalue()}


DIFFUSION_MASS_LIMIT_SOL = 2.0
"""float: The heaviest initial mass (solar) whose surface the grid's atomic diffusion changes (GEN.1623): above it the surface's metals-to-hydrogen ratio
moves by under 0.005 dex at every age of the grid (0.016 dex at 1.5 solar masses, 0.005 at 2, 0.001 from 3), and what moves it is the mixing and the winds of
a heavy star, not diffusion, which is not a difference between the star's surface and its birth [Fe/H] that this reads. A star above it is read at its [Fe/H]
as it is. [Part of stand-in 6.295 SD1, tier T6, tweak L0.]"""

_STATE = slice(1, 5)
"""slice: The columns of a block that make a main-sequence point: log L, log Teff, log R and the present mass."""

_CHANGE = slice(5, 6)
"""slice: The column of a block that holds the change of the surface's metals-to-hydrogen ratio from birth, in dex (`surface_change_dex`)."""


@dataclass(frozen=True)
class _Isochrone:
    """One [Fe/H]: its main-sequence blocks, one per age."""

    fe_h: float
    y_init: float
    z_init: float
    log_ages: np.ndarray
    blocks: tuple
    pre_edge: np.ndarray = None
    """`(log age, heaviest initial mass still contracting)` rows, youngest first (GEN.947); empty when the file holds none."""

    @staticmethod
    def _on_block(block, mass, columns=_STATE):
        masses = block[:, 0]
        if mass < masses[0] or mass > masses[-1]:
            return None
        upper = int(masses.searchsorted(mass))
        # The block is float32 and the mass a float64: a mass a hair past the last (or before the first) row compares
        # equal to it in float32 and the search puts it just outside, so it takes that row.
        if upper >= len(masses):
            return block[-1, columns]
        if upper == 0 or masses[upper] == mass:
            return block[upper, columns]
        weight = (mass - masses[upper - 1]) / (masses[upper] - masses[upper - 1])
        return block[upper - 1, columns] * (1.0 - weight) + block[upper, columns] * weight

    def point(self, mass, log_age, columns=_STATE):
        """`(log L, log Teff, log R, present mass)` on this metallicity's isochrone at `log_age`, or None if off the main
        sequence (`columns` reads other columns of the rows in the same way)."""
        ages = self.log_ages
        if log_age < ages[0] or log_age > ages[-1]:
            return None
        upper = int(np.searchsorted(ages, log_age))
        if ages[upper] == log_age:
            found = self._on_block(self.blocks[upper], mass, columns)
            return None if found is None else tuple(found)
        younger, older = self._on_block(self.blocks[upper - 1], mass, columns), self._on_block(self.blocks[upper], mass, columns)
        if younger is None or older is None:
            return None
        weight = (log_age - ages[upper - 1]) / (ages[upper] - ages[upper - 1])
        return tuple(younger * (1 - weight) + older * weight)

    def surface_change(self, mass, log_age):
        """The change of the surface's metals-to-hydrogen ratio from the birth composition (dex, 0 or below on the main sequence: diffusion lowers it) of
        `mass` at `log_age` on this isochrone, the age held to the mass's own span as `clamped_point` holds it; 0 for a mass the grid does not hold or one above `DIFFUSION_MASS_LIMIT_SOL`."""
        span = self.span(mass)
        if span is None or mass > DIFFUSION_MASS_LIMIT_SOL:
            return 0.0
        found = self.point(mass, min(max(log_age, span[0]), span[1]), _CHANGE)
        return 0.0 if found is None else min(float(found[0]), 0.0)       # diffusion only lowers the surface metals

    def span(self, mass):
        """`(first, last)` log10 age (years) of the isochrones this mass has a main-sequence row on: from the age it
        reaches the main sequence to the age it leaves it (the oldest isochrone for a mass that does not leave in
        the grid); None when no isochrone holds it (lighter than the grid's lowest mass or heavier than its highest)."""
        memo = self._memo("span")
        if mass in memo:
            return memo[mass]
        low, high = self._mass_limits()
        held = np.nonzero((low <= mass) & (mass <= high))[0]
        found = None if not len(held) else (float(self.log_ages[held[0]]), float(self.log_ages[held[-1]]))
        if len(memo) >= _MEMO_LIMIT:
            memo.clear()
        memo[mass] = found
        return found

    def _memo(self, name):
        """The dict this isochrone keeps what it worked out for `name`, by mass (the same mass is asked at many ages, PERF.232)."""
        memos = self.__dict__.setdefault("_memos", {})
        found = memos.get(name)
        if found is None:
            found = memos[name] = {}
        return found

    def clamped_point(self, mass, log_age):
        """
        `(log L, log Teff, log R, present mass)` of `mass` at `log_age`, held to the mass's own span (GEN.652): an age before the first
        isochrone it is on takes that row, and one past the last takes that row carried on in age at the slope of the
        two last rows, up to the age the mass leaves the main sequence between isochrones (`lifetime_log_age`), then
        held. The isochrones come 0.05 dex of age apart, so the last row alone would step with the mass; carried on,
        the end of the main sequence is as smooth in the mass as the rows are. None for a mass the grid does not hold.
        """
        span = self.span(mass)
        if span is None:
            return None
        first, last = span
        if log_age <= last:
            return self.point(mass, max(log_age, first))
        end = self.point(mass, last)
        earlier = self.point(mass, last - _END_SLOPE_STEP_DEX) if last - _END_SLOPE_STEP_DEX >= first else None
        leaves = self.lifetime_log_age(mass)
        if earlier is None or leaves is None or leaves <= last:
            return end
        reach = min(log_age, leaves) - last
        return tuple(float(e + (e - o) / _END_SLOPE_STEP_DEX * reach) for e, o in zip(end, earlier))

    def _mass_limits(self):
        cached = _LIMITS.get(id(self))
        if cached is None:
            cached = (np.array([block[0, 0] for block in self.blocks]), np.array([block[-1, 0] for block in self.blocks]))
            _LIMITS[id(self)] = cached
        return cached

    def lifetime_log_age(self, mass):
        """log10 of the age (years) at which a star of `mass` leaves the main sequence, or None outside the grid."""
        memo = self._memo("lifetime")
        if mass in memo:
            return memo[mass]
        tables = self.__dict__.get("_lifetime_tables")
        if tables is None:
            ends = np.array([block[-1, 0] for block in self.blocks])
            order = np.argsort(ends)
            tables = self.__dict__["_lifetime_tables"] = (ends[order], self.log_ages[order])
        ends, ages = tables
        found = None if mass < ends[0] or mass > ends[-1] else float(np.interp(mass, ends, ages))
        if len(memo) >= _MEMO_LIMIT:
            memo.clear()
        memo[mass] = found
        return found


_END_SLOPE_STEP_DEX = 0.05
"""float: How far back in log age the second row is read for the slope the end of the main sequence is carried on at
(the isochrones' own spacing)."""

_MEMO_LIMIT = 1 << 17
"""int: How many masses an isochrone remembers the span and lifetime of (`_Isochrone._memo`) before it starts over."""

_LIMITS = {}
"""dict: Each isochrone's lightest and heaviest main-sequence mass at each age (`_Isochrone._mass_limits`), by `id`."""


@functools.lru_cache(maxsize=4)
def _load(path):
    with np.load(path) as data:
        grid = []
        for i, fe_h in enumerate(data["fe_h"]):
            rows = data[f"rows_{i}"]
            ages = np.unique(rows[:, 0])
            blocks = tuple(rows[rows[:, 0] == age][:, 1:] for age in ages)
            grid.append(_Isochrone(float(fe_h), float(data["y_init"][i]), float(data["z_init"][i]), ages.astype(float), blocks,
                                   data[f"pre_edge_{i}"]))
    return tuple(grid)


_SEEN = {}
"""dict: The grid last read (`_grid`): `{"stamp", "grid", "dataset", "env", "checked", "token"}`."""

RECHECK_SECONDS = 2.0
"""float: How long `_grid` trusts the file it read before it looks at the file's stamp again (a reader in a loop, GEN.652:
every main-sequence star's state, asks millions of times, and the files change only when a download replaces them)."""

_TOKENS = itertools.count(1)


def forget():
    """Drops the grid read so far; the next reader checks the dataset and reads it again."""
    _SEEN.clear()


def grid_token():
    """A number that changes whenever `_grid` reads a different grid, for a caller that remembers what it worked out
    from the grid (`physics.main_sequence`)."""
    seen = _SEEN
    if seen and seen["dataset"] is DATASET and time.monotonic() - seen["checked"] < RECHECK_SECONDS:
        return seen["token"]
    _grid()
    return _SEEN["token"]


def _grid():
    """The grid. The dataset is checked against the catalogue (`fetch.locate`: sizes and hashes) when the derived file is
    first read or has changed on disk; a reader in a loop only compares the dataset it read from and, every
    `RECHECK_SECONDS`, looks at the cache folder and stats the file (a test that moves the folder calls `forget`)."""
    seen = _SEEN
    now = time.monotonic()
    if seen and seen["dataset"] is DATASET:
        if now - seen["checked"] < RECHECK_SECONDS:
            return seen["grid"]
        try:
            stat = os.stat(seen["path"])
        except OSError:
            stat = None
        if (stat is not None and seen["env"] == os.environ.get(fetch.CACHE_DIR_ENV)
                and (stat.st_mtime_ns, stat.st_size) == seen["stamp"]):
            seen["checked"] = now
            return seen["grid"]
    located = fetch.locate(DATASET).require()
    path = located.path(DERIVED)
    grid = _load(path)
    stat = os.stat(path)
    _SEEN.clear()
    _EDGES.clear()
    _EDGE_BRACKETS.clear()
    _LIMITS.clear()
    _SEEN.update(grid=grid, dataset=DATASET, env=os.environ.get(fetch.CACHE_DIR_ENV), path=path, checked=now,
                 stamp=(stat.st_mtime_ns, stat.st_size), token=next(_TOKENS))
    return grid


def metallicities():
    """The [Fe/H] values of the grid, ascending."""
    return tuple(isochrone.fe_h for isochrone in _grid())


def _bracket(grid, fe_h):
    """`(below, above, weight)`: the two isochrones of `grid` around `fe_h` (held to the grid's ends) and the share of the upper one."""
    lower, upper, weight = axes.bracket([isochrone.fe_h for isochrone in grid], fe_h)
    return grid[lower], grid[upper], weight


EDGE_MASS_RANGE_SOL = (0.1, 250.0)
"""tuple: The masses (solar) `edge_point` tabulates its main-sequence arrival and departure rows over."""

EDGE_MASS_STEPS = 3000
"""int: How many log-spaced masses `edge_point`'s tables hold across `EDGE_MASS_RANGE_SOL` (0.3% of mass apart)."""

_EDGE_LOW_LOG = math.log10(EDGE_MASS_RANGE_SOL[0])
_EDGE_STEPS_PER_DEX = EDGE_MASS_STEPS / (math.log10(EDGE_MASS_RANGE_SOL[1]) - _EDGE_LOW_LOG)

_EDGES = {}
"""dict: Each isochrone's arrival and departure rows over the mass grid (`_edge_table`), by `id`."""


def _edge_table(isochrone):
    """`(arrival, departure)`, each a list over the mass grid of `(log L, log Teff, log R, present mass)` or None where the grid holds
    no main-sequence row of that mass, of one isochrone (`_Isochrone.clamped_point` at its first and last age)."""
    cached = _EDGES.get(id(isochrone))
    if cached is None:
        low, high = (np.log10(m) for m in EDGE_MASS_RANGE_SOL)
        arrival, departure = [], []
        for log_mass in np.linspace(low, high, EDGE_MASS_STEPS + 1):
            mass = float(10.0 ** log_mass)
            span = isochrone.span(mass)
            arrival.append(None if span is None else tuple(float(v) for v in isochrone.clamped_point(mass, span[0])))
            departure.append(None if span is None else tuple(float(v) for v in isochrone.clamped_point(mass, 99.0)))
        cached = _EDGES[id(isochrone)] = (arrival, departure)
    return cached


_EDGE_BRACKETS = {}
"""dict: For a birth [Fe/H] already asked about, the arrival and departure tables of the two isochrones that bracket it and the weight between them
(`_edge_bracket`), by [Fe/H]. Cleared with `_EDGES` when `_grid` reads a different grid, and when it holds `_EDGE_BRACKETS_LIMIT` values."""

_EDGE_BRACKETS_LIMIT = 4096
"""int: How many birth [Fe/H] values `_EDGE_BRACKETS` holds before it starts over (a million stars each ask for their own)."""


def _edge_bracket(grid, fe_h):
    """`(arrival below, departure below, arrival above, departure above, weight, below is above)`: the tables of the isochrones that bracket `fe_h`
    (`_bracket`, `_edge_table`) and the weight of the upper one, kept for the next star of the same [Fe/H]."""
    found = _EDGE_BRACKETS.get(fe_h)
    if found is None:
        if len(_EDGE_BRACKETS) >= _EDGE_BRACKETS_LIMIT:
            _EDGE_BRACKETS.clear()
        below, above, weight = _bracket(grid, fe_h)
        low, high = _edge_table(below), (_edge_table(above) if above is not below else None)
        found = _EDGE_BRACKETS[fe_h] = (low[0], low[1], low[0] if high is None else high[0], low[1] if high is None else high[1], weight,
                                        high is None)
    return found


def _along_rows(near, far, along):
    """The row `along` of the way from `near` to `far` (each component `n + (f - n) * along`)."""
    n0, n1, n2, n3 = near
    f0, f1, f2, f3 = far
    return (n0 + (f0 - n0) * along, n1 + (f1 - n1) * along, n2 + (f2 - n2) * along, n3 + (f3 - n3) * along)


def edge_point(mass_sol, fe_h, departure):
    """
    `(log10 L/Lsun, log10 Teff/K, log10 R/Rsun, present mass in Msun)` of a star of initial mass `mass_sol` and `fe_h` as it arrives on the
    main sequence (`departure` False) or leaves it (True): `main_sequence_point(..., clamp=True)` at its first and last
    age, read from a table of 3000 masses, interpolated in log mass and in [Fe/H] (GEN.652: a table build and every
    star's record read these a million times; the rows themselves cost a few hundred microseconds each). None for a mass
    off the table or between two the grid holds no row for. The two isochrones' tables and the weight are kept for each [Fe/H]
    asked (PERF.230), and the interpolation is written out component by component with the same arithmetic.
    """
    low, high = EDGE_MASS_RANGE_SOL
    if not low <= mass_sol <= high:
        return None
    position = (math.log10(mass_sol) - _EDGE_LOW_LOG) * _EDGE_STEPS_PER_DEX
    index = min(int(position), EDGE_MASS_STEPS - 1)
    along = position - index
    arrival_below, departure_below, arrival_above, departure_above, weight, single = _edge_bracket(_grid(), fe_h)
    rows = departure_below if departure else arrival_below
    near, far = rows[index], rows[index + 1]
    if near is None or far is None:
        return None
    first = _along_rows(near, far, along)
    if single:
        second = first
    else:
        rows = departure_above if departure else arrival_above
        near, far = rows[index], rows[index + 1]
        if near is None or far is None:
            return None
        second = _along_rows(near, far, along)
    return (first[0] + (second[0] - first[0]) * weight, first[1] + (second[1] - first[1]) * weight,
            first[2] + (second[2] - first[2]) * weight, first[3] + (second[3] - first[3]) * weight)


def _arrival_log_age(isochrone, log_mass):
    """The log age at which `isochrone`'s heaviest contracting star has fallen to the mass (log10), interpolated, or None outside
    the masses the rows hold."""
    edge = isochrone.pre_edge
    if edge is None or len(edge) < 2:
        return None
    ages, log_masses = edge[:, 0], np.log10(edge[:, 1])
    if log_mass > log_masses.max() or log_mass < log_masses.min():
        return None
    # The heaviest contracting mass falls with age; np.interp wants rising x, so the masses are read from the oldest age down.
    order = np.argsort(log_masses, kind="stable")
    return float(np.interp(log_mass, log_masses[order], ages[order]))


def pre_main_sequence_arrival_yr(mass_sol, fe_h):
    """
    The age in years at which a star of initial mass `mass_sol` and birth `fe_h` has finished contracting onto the main sequence
    in MIST (GEN.947): the age at which the heaviest star still in phase -1 of the isochrones (equivalent evolutionary points
    before 202) has fallen to that mass, interpolated between the isochrone ages (0.05 dex apart) and between the two nearest
    [Fe/H]. None when the mass is outside the rows (heavier than the contracting stars of the youngest isochrone, or lighter than
    those of the oldest). Raises `fetch.DataMissing` when the isochrones were not downloaded.
    """
    log_mass = math.log10(mass_sol)
    below, above, weight = _bracket(_grid(), fe_h)
    found = [_arrival_log_age(isochrone, log_mass) for isochrone in (below, above)]
    if found[0] is None or found[1] is None:
        return None
    return 10.0 ** (found[0] + (found[1] - found[0]) * weight)


INITIAL_FE_H_PASSES = 2
"""int: How many times `initial_fe_h` reads the surface change at the [Fe/H] it has found (the change depends only slightly on the birth [Fe/H], so the second read settles it to a few thousandths of a dex)."""


def initial_fe_h(mass_sol, age_gy, surface_fe_h):
    """
    The [Fe/H] the grid is labelled with (the birth composition) of a star of initial mass `mass_sol` solar masses that is `age_gy` Gy old on the main
    sequence and has `surface_fe_h` at its surface now (GEN.1623). MIST includes atomic diffusion, so a star's surface metals fall as it ages (the Sun's
    surface is about 0.07 dex under its birth value): the grid's label is the birth value and the [Fe/H] a generated star carries, drawn on the scale of
    observed stars (spectroscopic, so a surface value), is the present one. The birth value is the surface one less the grid's own change of surface
    [Fe/H] for the mass and age (`surface_change_dex`, read from MIST's surface hydrogen and helium), found by reading that change at the birth value the
    first pass gives. The same star in a younger or lighter place changes less: a star at its arrival on the main sequence has its birth value.
    """
    log_age = float(np.log10(max(age_gy, 1e-300) * 1e9))
    grid = _grid()
    fe_h = surface_fe_h
    for _ in range(INITIAL_FE_H_PASSES):
        low, high, weight = _bracket(grid, fe_h)
        change = low.surface_change(mass_sol, log_age) * (1 - weight) + high.surface_change(mass_sol, log_age) * weight
        fe_h = surface_fe_h - change
    return fe_h


def main_sequence_point(mass_sol, age_gy, fe_h, clamp=False):
    """`(log10 L/Lsun, log10 Teff/K, log10 R/Rsun, present mass in Msun)` of a main-sequence star of initial mass `mass_sol` solar masses
    and `age_gy` Gy at the grid's `fe_h` (a star's birth value: `initial_fe_h` finds it from the surface value a star carries, GEN.1623), or None when it has left the main sequence, is not yet on it, or its age is outside
    the grid (10^5 to about 10^10.3 years). With `clamp` the age is held to the mass's own span on each isochrone, the
    first row it has on the main sequence to the last (GEN.652): a star that the generator's phase times keep on the
    main sequence a little past or before MIST's own edge of it takes the row at that edge; None then only for a
    mass the grid does not hold."""
    log_age = float(np.log10(max(age_gy, 1e-300) * 1e9))
    low, high, weight = _bracket(_grid(), fe_h)
    if clamp:
        first, second = (isochrone.clamped_point(mass_sol, log_age) for isochrone in (low, high))
    else:
        first, second = low.point(mass_sol, log_age), high.point(mass_sol, log_age)
    if first is None or second is None:
        return None
    return tuple(float(a * (1 - weight) + b * weight) for a, b in zip(first, second))


def main_sequence_lifetime_gy(mass_sol, fe_h):
    """The main-sequence lifetime in Gy of a star of initial mass `mass_sol` at `fe_h`, or None when the grid does
    not reach it (below about 0.8 solar masses the lifetime is longer than the oldest isochrone)."""
    low, high, weight = _bracket(_grid(), fe_h)
    first, second = low.lifetime_log_age(mass_sol), high.lifetime_log_age(mass_sol)
    if first is None or second is None:
        return None
    return float(10 ** (first * (1 - weight) + second * weight) / 1e9)


def abundances(fe_h):
    """`(Y, Z)` the grid starts with at `fe_h`, interpolated between the two grid values around it."""
    low, high, weight = _bracket(_grid(), fe_h)
    return (low.y_init * (1 - weight) + high.y_init * weight, low.z_init * (1 - weight) + high.z_init * weight)


_POST = {}
"""dict: The tracks last read (`post_main_sequence_grid`): `{"token", "grid"}`."""


def post_main_sequence_grid():
    """The `evolved_tracks.Grid` of the post-main-sequence tracks (GEN.935), read from the derived file once for the grid
    `_grid` has read: it follows the main sequence's checks of the dataset and the cache folder, and is read again when
    that grid is. Raises `fetch.DataMissing` when the isochrones were not downloaded."""
    _grid()
    token = _SEEN["token"]
    if _POST.get("token") != token:
        path = fetch.locate(DATASET).require().path(POST_DERIVED)
        with np.load(path) as data:
            fe_h = data["fe_h"]
            grid = evolved_tracks.Grid(fe_h, [data[f"tracks_{i}"] for i in range(len(fe_h))],
                                       [data[f"ms_age_gy_{i}"] for i in range(len(fe_h))])
        _POST.clear()
        _POST.update(token=token, grid=grid)
    return _POST["grid"]


def post_main_sequence_track(mass_sol, fe_h):
    """The `evolved_tracks.Track` of a star of initial mass `mass_sol` and birth `fe_h` from the end of its main sequence on
    (the four nearest tracks blended, GEN.935), or None when no track of the grid reaches the thermal pulses."""
    return post_main_sequence_grid().track(mass_sol, fe_h)


def post_main_sequence_light(mass_sol, fe_h):
    """`(frac, log_l)` of the track of `post_main_sequence_track`, for the readers that need only those two columns."""
    return post_main_sequence_grid().light(mass_sol, fe_h)


def helium_star_relation():
    """`(intercept, slope, sigma)` of the luminosity of a Wolf-Rayet star against its present mass in MIST
    (`evolved_tracks.Grid.helium_star_relation`, GEN.939); None when the tracks hold none. Raises `fetch.DataMissing` when the
    isochrones were not downloaded."""
    return post_main_sequence_grid().helium_star_relation()
