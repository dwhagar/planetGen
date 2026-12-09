"""
Phenomenon pre-placement (GEN.100): the black holes, neutron stars,
planetary nebulae and supernova remnants of the whole galaxy, its
hypervelocity stars and the nucleus at its center are drawn and placed
by a scatter of their own, into `phenomenon_scatter`: `planetgen scatter
--phenomena`, and the phenomena stages of a `planetgen galaxy` run, which
come after its two bright-star scatters (`stages.galaxy_stages`). The
scatter fills no sector, and a cell its caller names as filled already
takes no row (`skip_addresses`, `filled`). A sector's fill
later builds each of its rows into the object it stands for (from the
row's own `seed`) at the stored point, and no longer rolls those kinds
itself: what was placed stays where it was put, whichever sectors are
filled and in whatever order.

The walk is the bright-star scatter's (`bright_stars`): shell by shell,
band by band, each band's density averaged over longitude bins, a Poisson
count per kind, each object landing in a wedge of a bin picked in proportion
to the density there. A kind's mean is its rate per star
(`class_rate_per_star`) times the stars the same walk expects.
A shell's bands are drawn as numpy arrays (PERF.63, `_band_rows`), about
seven times faster than walking the objects one by one; the random numbers
still come from the shell's `draw.Stream`, in bulk.

The mass cut (GEN.167, docs/design/systems/phenomenon-scatter-mass-cut.md): only
the neutron stars and black holes at or above `--phenomenon-min-mass`
(`tuning.PHENOMENON_MIN_MASS_SOLAR`, 14 solar masses) are scattered, each
kind's mean times its share above the cut (`share_above`), and each built
with its mass drawn above the cut. A sector draws the share below it when
it is filled (`below_cut_draws`, GEN.168), from its own stream, so the two
add up to the whole population. Stellar-mass and intermediate-mass black
holes are separate classes (GEN.166). The stellar-mass black holes follow the stars' metallicity
(`galaxy.remnant_density`, GEN.563) and the intermediate-mass ones have a rate of their own. Every class draws from
a random stream of its own, so a change to one class's counts moves no other class's rows.

Not scattered: rogue planets, interstellar comets, asteroid fields and
brown dwarfs (a sector rolls them as before), runaway stars (a flag set at
fill time, since they would be about 1.3 billion rows), emission and
reflection nebulae (they grow around a sector's own hot stars), and
molecular clouds (the galaxy's seeded cloud field already places those
galaxy-wide, `nebula_field`).
"""

import math

import numpy as np

from planetgen import tuning
from planetgen.galaxy import remnant_density, density, nebula_field, profile, remnant_distribution
from planetgen.galaxy import spherical
from planetgen.galaxy.spherical import sector_address_at
from planetgen.galaxy.sector import _sample_poisson_count
from planetgen.generation import bright_stars, cluster_compact_binaries, multistar
from planetgen.generation.phenomenon_cuts import as_cuts
from planetgen.generation.bright_stars import MPC_PER_PC
from planetgen.generation.phenomena import registry
from planetgen.physics import remnant_mass
from planetgen.physics import stellar_evolution as stellarEvolution
from planetgen.util import draw
from planetgen.util.poisson import poisson_count
from planetgen.util.random import log_uniform

SCATTERED_KINDS = registry.kinds(scatter_pass="band-density")
"""tuple: The kinds drawn per band from the density (the phenomena registry's
`scatter_pass == "band-density"` rows, GEN.250)."""

MAGNETAR_SUBTYPE = "magnetar"
"""str: The `subtype` of a scattered magnetar (GEN.278), a class of `neutron-star`."""

PAIR_SUBTYPES = {("neutron-star", "pair"): None, ("black-hole", "stellar-pair"): "stellar"}
"""dict: The promoted compact pairs (GEN.263, multi-star-systems.md 4.5): `(kind, subtype)` of a pair class -> the subtype of the
class whose objects it is made of. A row of one is a bound pair of compact objects keyed by its placed object, drawn BELOW the mass
cut (above it the class's own rows already carry their companions): the sector's fill leaves those objects out (`fill_share`)."""

SCATTER_CLASSES = (
    ("black-hole", "stellar"), ("neutron-star", None), ("planetary-nebula", None),
    ("supernova-remnant", None), ("black-hole", "intermediate"),
    ("neutron-star", "pair"), ("black-hole", "stellar-pair"), ("neutron-star", MAGNETAR_SUBTYPE),
)
"""tuple: `(kind, subtype)` in the order the classes are listed (each draws from a stream of its own, so the order moves
no class's draws). A black hole's
subtype is its mass class (GEN.166); a neutron star's, when it has one, is
`magnetar` (GEN.278)."""

FILL_STREAM = "phenomena-fill"
"""str: The per-sector stream name of the below-cut draw (GEN.168)."""

HYPERVELOCITY_KIND = "hypervelocity-star"
"""str: A star ejected by the central black hole, placed with its speed."""

NUCLEUS_KINDS = ("quasar", "black-hole")
"""tuple: What the one nucleus row can be: an active quasar, else the
quiescent supermassive black hole every galaxy has."""

NUCLEUS_ADDRESS = (0, 0, 0)
"""tuple: The `(shell, band, wedge)` the nucleus row sits in (the one cell
per galaxy that rolls for an active nucleus)."""

NUCLEUS_SUBTYPE = "supermassive"
"""str: The `subtype` of a nucleus black hole."""

PHENOMENON_SCATTER_COLUMNS = (
    "shell_index", "band_index", "wedge_index", "kind", "subtype",
    "position_x_mpc", "position_y_mpc", "position_z_mpc",
    "velocity_x_kms", "velocity_y_kms", "velocity_z_kms", "seed", "mass_solar", "map_luminosity_sol",
    "cluster_id",
)
"""tuple: The `phenomenon_scatter` columns a scatter writes, in the order
every row below carries them."""

HYPERVELOCITY_STREAM = "hypervelocity"
"""str: The stream name of the hypervelocity stars' draw (`hypervelocity_rows`), one per scatter."""
NUCLEUS_STREAM = "nucleus"
"""str: The stream name of the nucleus's draw (`nucleus_row`), one per scatter."""


def class_stream(prefix, kind, subtype):
    """The random stream one class draws a shell, a reach or a component from: `prefix` and the class, so every class has
    its own and a change to one moves no other's rows (GEN.563)."""
    return draw.Stream(f"{prefix}:{kind}:{subtype}")


def _row(shell_index, band_index, wedge, kind, point, rng, subtype=None, velocity=(None, None, None),
         mass_solar=None):
    """One object in `PHENOMENON_SCATTER_COLUMNS` order."""
    return (shell_index, band_index, wedge, kind, subtype, point[0], point[1], point[2],
            velocity[0], velocity[1], velocity[2], rng.getrandbits(63), mass_solar, map_luminosity(mass_solar), None)


def map_luminosity(mass_solar):
    """The map luminosity (DB.23, GEN.200) stored with a row of `mass_solar`: the luminosity of a main-sequence star
    of that mass by the map's relation; `None` for a row with no mass."""
    return None if mass_solar is None else stellarEvolution.map_luminosity_sol(mass_solar)


def class_label(kind, subtype):
    """What a log line calls a class: a black hole's mass class in front ("stellar black-hole"), else its kind."""
    return f"{subtype} {kind}" if subtype else kind


def split_label(label):
    """`(kind, subtype)` of a `class_label`; the subtype is `""` for a class without one."""
    subtype, _space, kind = label.rpartition(" ")
    return kind, subtype


EXPECTED_LABELS = tuple(class_label(kind, subtype) for kind, subtype in SCATTER_CLASSES) + (
    HYPERVELOCITY_KIND, class_label("black-hole", NUCLEUS_SUBTYPE), "quasar")
"""tuple: Every class a phenomena scatter can place, so a summary lists the ones that drew none too."""


def is_pair(kind, subtype):
    """Whether `(kind, subtype)` is a promoted compact pair class (`PAIR_SUBTYPES`)."""
    return (kind, subtype) in PAIR_SUBTYPES


def base_subtype(kind, subtype):
    """The subtype of the class a row's object is of: a pair class's is that of the class it is made of (`PAIR_SUBTYPES`), any other's its own.
    A pair row builds the body of the base class (`BlackHole(mass_class=...)`)."""
    return PAIR_SUBTYPES.get((kind, subtype), subtype)


def mass_law(kind, subtype):
    """`((low, high), logarithmic)`: the solar-mass range a class draws
    from and whether the draw is log-uniform; `None` for a kind not drawn
    by mass (planetary nebulae, supernova remnants)."""
    subtype = base_subtype(kind, subtype)
    if kind == "neutron-star":
        return remnant_mass.mass_range_sol(kind), False
    if kind == "black-hole" and subtype == "intermediate":
        return tuning.BLACK_HOLE_INTERMEDIATE_MASS_RANGE_SOLAR, True
    if kind == "black-hole" and subtype == "stellar":
        return remnant_mass.mass_range_sol(kind), False
    return None


def class_rate_per_star(kind, subtype):
    """A class's expected count per star. The stellar-mass black holes' and the neutron stars' is
    `remnant_density.base_rate_per_star` (the place's metallicity then scales it, GEN.563 and GEN.554), the intermediate-mass black holes' a rate of their own
    (`tuning.BLACK_HOLE_INTERMEDIATE_RATE_PER_STAR`: they are not remnants of failed supernovae). The magnetars' (GEN.278)
    is `MAGNETAR_PER_NEUTRON_STAR` of the neutron stars', per star of the young population they follow
    (`MAGNETAR_YOUNG_STAR_SHARE`). A pair class (GEN.263) has the rate of the class it is made of; `_scattered_rates` takes the share of it that is a pair."""
    subtype = base_subtype(kind, subtype)
    if kind == "black-hole":
        return (tuning.BLACK_HOLE_INTERMEDIATE_RATE_PER_STAR if subtype == "intermediate"
                else remnant_density.base_rate_per_star())
    if remnant_density.follows_metals(kind, subtype):
        return remnant_density.base_rate_per_star(kind)
    rate = tuning.phenomenon_rate_per_star(kind)
    if subtype == MAGNETAR_SUBTYPE:
        return rate * tuning.MAGNETAR_PER_NEUTRON_STAR / tuning.MAGNETAR_YOUNG_STAR_SHARE
    return rate


def share_above(kind, subtype, min_mass_solar):
    """S_k(c): the share of a class's mass law at or above `min_mass_solar`
    (1 for a kind not drawn by mass). Neutron stars the Gaussian's
    (`remnant_mass.share_above`), stellar-mass black holes `(20 - c) / 15`, intermediate-mass
    `ln(1e5 / c) / ln(1e3)`, clamped to 0 to 1. The magnetars are all
    scattered whatever the cut (1): the fill never draws one (GEN.278). A pair class is the share BELOW the cut of the class it is made of (GEN.263)."""
    if is_pair(kind, subtype):
        return 1.0 - share_above(kind, base_subtype(kind, subtype), min_mass_solar)
    law = mass_law(kind, subtype)
    if law is None or subtype == MAGNETAR_SUBTYPE:
        return 1.0
    (low, high), logarithmic = law
    if min_mass_solar <= low:
        return 1.0
    if min_mass_solar >= high:
        return 0.0
    if logarithmic:
        return math.log(high / min_mass_solar) / math.log(high / low)
    return remnant_mass.share_above(kind, min_mass_solar)


def mass_range(kind, subtype, min_mass_solar, above):
    """The `(low, high)` a class's mass is drawn from on one side of the
    cut: `above` for a scattered object, below for a sector's own. `None`
    for a kind not drawn by mass, or with no cut. A pair class (GEN.263) is drawn below the cut, so the side its callers ask for ("above", the scatter's
    own) is the class's below-cut range."""
    if is_pair(kind, subtype):
        subtype, above = base_subtype(kind, subtype), not above
    law = mass_law(kind, subtype)
    if law is None or min_mass_solar is None:
        return None
    low, high = law[0]
    if subtype == MAGNETAR_SUBTYPE:
        return (low, high) if above else None      # the cut does not touch them (share_above)
    return (max(min_mass_solar, low), high) if above else (low, min(min_mass_solar, high))


PLACED_KINDS = {
    ("black-hole", "stellar"): "black-hole", ("black-hole", "intermediate"): "intermediate-mass-black-hole",
    ("neutron-star", None): "neutron-star", ("planetary-nebula", None): "white-dwarf",
}
"""dict: `(kind, subtype)` of a scattered class that carries a member tree -> the `multistar.Placed` kind of its
placed object (the central star of a planetary nebula is a white dwarf). A supernova remnant, a quasar, a
hypervelocity star and the nucleus carry none (multi-star-systems.md 4.3)."""

NEUTRON_STAR_RECYCLED_SHARE = tuning.PULSAR_RECYCLED_CHANCE * tuning.PULSAR_RATE_SCALE
"""float: The share of scattered neutron stars that are recycled millisecond pulsars (pulsing, then recycled)."""


def recycled_share(cluster=None):
    """The share of scattered neutron stars that are millisecond pulsars: `NEUTRON_STAR_RECYCLED_SHARE` in the field, the cluster's (`cluster_compact_binaries.recycled_share`, GEN.1844: the encounters of its dense core
    recycle more of them, in proportion to its stellar encounter rate) in a globular cluster."""
    if cluster is None:
        return NEUTRON_STAR_RECYCLED_SHARE
    return cluster_compact_binaries.recycled_share(NEUTRON_STAR_RECYCLED_SHARE, cluster)


def row_density_divisor(kind, subtype, cluster=None):
    """
    `1 + p_placed`, the divisor of a class's object rate for the scatter (multi-star-systems.md 6.4): a row is a
    system keyed by its placed object, and the same-class companions of the placed objects are objects of the class
    too, so the rows' rate is the object rate over one plus the expected same-class companions per row. 1 for a
    class with no tree or no same-class companion (the whole of the intermediate-mass black holes).
    """
    placed = PLACED_KINDS.get((kind, subtype))
    if placed is None or kind == "planetary-nebula":      # a white dwarf companion is not a planetary nebula
        return 1.0
    return 1.0 + multistar.same_class_companions(placed, recycled_share(cluster) if placed == "neutron-star" else 0.0, cluster_compact_binaries.tables(cluster))


PAIR_COMPANIONS = {"neutron-star": ("neutron-star",), "black-hole": ("black-hole", "neutron-star")}
"""dict: The companion states that make a compact pair keyed by a placed object of this `multistar.Placed` kind (GEN.263): a neutron star's neutron star; a black hole's
black hole or neutron star. A black hole with a neutron star is keyed by the black hole (the heavier), so a neutron star's `black-hole` state of the table
(`MEMBER_STATE_BY_PLACED`) is not a pair row of its own."""


def _pair_table(placed_kind, recycled, cluster=None):
    """`{state: odds}` of the compact companions a placed object of `placed_kind` has (`PAIR_COMPANIONS`); a millisecond pulsar's table when `recycled`; the cluster's odds for a `cluster` (GEN.330)."""
    table = cluster_compact_binaries.tables(cluster)["recycled-pulsar" if recycled else placed_kind]
    return {state: table[state][0] for state in PAIR_COMPANIONS[placed_kind]}


def pair_odds(kind, subtype, cluster=None):
    """The expected number of compact pairs per object of the class a pair class is made of, below the cut: the odds of each compact companion of the placed object,
    young and recycled neutron stars weighted by `NEUTRON_STAR_RECYCLED_SHARE` (the rows of the class are systems keyed by their placed object, so this is the rows
    per object, multi-star-systems.md 6.4)."""
    placed = PLACED_KINDS[(kind, base_subtype(kind, subtype))]
    if placed != "neutron-star":
        return sum(_pair_table(placed, False, cluster).values())
    share = recycled_share(cluster)
    return (1.0 - share) * sum(_pair_table(placed, False, cluster).values()) + share * sum(_pair_table(placed, True, cluster).values())


def pair_recycled_share(kind, subtype, cluster=None):
    """The share of the pair rows of a neutron-star class that are millisecond pulsars: the recycled share times the recycled pulsar's odds of a compact companion, over the
    pair rows' odds (a pair row has a companion, so the recycled share of the rows is not the share of the neutron stars). 0 for a class that is not neutron stars."""
    placed = PLACED_KINDS[(kind, base_subtype(kind, subtype))]
    if placed != "neutron-star":
        return 0.0
    return recycled_share(cluster) * sum(_pair_table(placed, True, cluster).values()) / pair_odds(kind, subtype, cluster)


def cluster_rate_ratio(kind, subtype, cluster):
    """
    What a globular cluster's compact-binary odds (GEN.330, `cluster_compact_binaries`) do to a class's rate of rows per system: the field's row divisor over the cluster's (a row is a system keyed by its placed object, so
    the more of a class's objects are companions the fewer rows there are) and, for a promoted pair class, the cluster's odds of a compact companion over the field's (`pair_odds`). 1 for a class with neither.
    """
    ratio = row_density_divisor(kind, subtype) / row_density_divisor(kind, subtype, cluster)
    if is_pair(kind, subtype):
        ratio *= pair_odds(kind, subtype, cluster) / pair_odds(kind, subtype)
    return ratio


def fill_share(kind, subtype):
    """
    The share of a class's below-cut objects that a sector's fill still draws (GEN.263): the objects that are members of a promoted pair row are the scatter's, so the fill
    leaves them out (multi-star-systems.md 6.4). A black hole is in a pair of black holes (two of them to a row) or with a neutron star (one); a neutron star is in a pair of neutron
    stars (two to a row) or with a black hole (the black holes' rows over the neutron stars', by the classes' own rates per star, the places' own factors left out). 1 for every other class.
    """
    if kind == "black-hole" and subtype == "stellar":
        table = _pair_table("black-hole", False)
        return 1.0 - (2.0 * table["black-hole"] + table["neutron-star"])
    if kind == "neutron-star" and subtype is None:
        in_neutron_pairs = 2.0 * (1.0 - NEUTRON_STAR_RECYCLED_SHARE) * _pair_table("neutron-star", False)["neutron-star"]
        in_neutron_pairs += 2.0 * NEUTRON_STAR_RECYCLED_SHARE * _pair_table("neutron-star", True)["neutron-star"]
        with_holes = _pair_table("black-hole", False)["neutron-star"] * class_rate_per_star("black-hole", "stellar") / class_rate_per_star("neutron-star", None)
        return 1.0 - in_neutron_pairs - with_holes
    return 1.0


def tier_shares(kind, subtype, cuts):
    """
    `[core, baseline, halo]`: each tier's share of the class a scatter drawn at the lowest cut (`cuts.lowest`) keeps at the tier's own
    cut (GEN.377): `share_above` at the tier's cut over `share_above` at the lowest, 1 for a tier at the lowest. A class with nothing above the lowest cut has no
    tier that keeps any (0).
    """
    top = share_above(kind, subtype, cuts.highest if is_pair(kind, subtype) else cuts.lowest)      # GEN.263: a pair class is the share BELOW the cut, so its most is at the highest cut
    if top <= 0.0:
        return [0.0, 0.0, 0.0]
    return [min(1.0, share_above(kind, subtype, cut) / top) for cut in cuts.tiers]


def _scattered_rates(min_mass_solar, highest=None):
    """`(kind, subtype, rate per star above the cut)` for each class with
    anything above it, in `SCATTER_CLASSES` order. The rate is of rows, that is of systems keyed by their
    placed object (`row_density_divisor`). With cuts that differ by place (GEN.377) `min_mass_solar` is the lowest cut, where the classes' own rows are drawn
    and each tier keeps its share, and `highest` the highest, where the promoted compact pairs are drawn (they lie below the cut, so the highest cut leaves the most);
    `None` is the one cut."""
    rates = []
    for kind, subtype in SCATTER_CLASSES:
        pair = is_pair(kind, subtype)
        cut = min_mass_solar if highest is None or not pair else highest
        rate = (class_rate_per_star(kind, subtype) * share_above(kind, subtype, cut)
                / row_density_divisor(kind, subtype))
        if pair:
            rate *= pair_odds(kind, subtype)      # GEN.263: the below-cut objects that are the placed object of a compact pair, one row to a pair
        if rate > 0.0:
            rates.append((kind, subtype, rate))
    return rates


def cut_summary(min_mass_solar):
    """
    `_cut_summary` for one cut, and for cuts that differ by tier (`phenomenon_cuts.Cuts`, GEN.377) the baseline's followed by the tiers that take
    another (the core's and the halo's).
    """
    cuts = as_cuts(min_mass_solar)
    text = _cut_summary(cuts.baseline)
    others = [f"the {name}'s is {cuts.tiers[tier]:g} solar masses" for tier, name in ((0, "core"), (2, "halo"))
              if cuts.tiers[tier] != cuts.baseline]
    return text if not others else f"{text}; {' and '.join(others)} (each band takes the cut of its place)"


def _cut_summary(min_mass_solar):
    """
    What the scatter places and what it leaves to the sectors at this cut, as the phrase the stage's log line gives
    (GEN.677). A class is scattered only above the cut (`share_above`), the sectors draw the rest when they are filled
    (`below_cut_draws`), so at a cut over the neutron stars' heaviest (2.2 solar masses) no ordinary neutron star is
    scattered while the stellar black holes above the cut are: the run's log read that as an inverted ratio. The magnetars
    are scattered at every cut.
    """
    scattered, left = [], []
    for kind, subtype, label in (("black-hole", "stellar", "stellar black holes"), ("neutron-star", None, "neutron stars")):
        low, high = mass_law(kind, subtype)[0]
        share = share_above(kind, subtype, min_mass_solar)
        if share >= 1.0:
            scattered.append(f"all {label}")
        elif share > 0.0:
            scattered.append(f"{label} from {min_mass_solar:g} solar masses")
        else:
            left.append(f"the {label} (all under {high:g} solar masses)")
    head = f"{' and '.join(scattered)}; " if scattered else ""
    if not left:
        return head[:-2]
    note = f"the sectors draw {' and '.join(left)} when they are filled"
    if any(part.startswith("the neutron") for part in left):
        note += ", but the magnetars are scattered at every cut"
    return head + note


def scatter_shell(shape, shell_index, high_band, edge_pc, expected_at_density_1, seed, skip_addresses=None,
                  min_mass_solar=None):
    """
    One shell of the scatter: every black hole and neutron star at or
    above `min_mass_solar` (default `tuning.PHENOMENON_MIN_MASS_SOLAR`; a number, or `phenomenon_cuts.Cuts`, the cut of each band's tier, GEN.377),
    and every planetary nebula and supernova remnant, in the bands
    `-high_band .. high_band` of shell `shell_index`. Each shell draws from its
    own stream (the seed and the shell index), so shells can be drawn in any
    order, or in worker processes, and give the same objects.

    The shell is drawn as arrays (PERF.63, `_band_rows`): one Poisson count per
    band and class, then the bins, wedges, points and masses of all the
    shell's objects at once, from the shell's stream in bulk.

    Yields:
        tuple: One row per object, in `PHENOMENON_SCATTER_COLUMNS` order.
    """
    cuts = as_cuts(min_mass_solar)
    rates = _scattered_rates(cuts.lowest, cuts.highest)
    if not rates or high_band < 0:
        return
    yield from _band_rows(shape, shell_index, high_band, edge_pc, expected_at_density_1,
                          lambda kind, subtype: class_stream(f"{seed}:phenomena:shell:{shell_index}", kind, subtype), rates,
                          skip_addresses or set(), cuts)


GAS_WEIGHTED_KINDS = ("supernova-remnant",)
"""tuple: The scatter kinds whose bin weight also carries the gas fraction (GEN.236): a remnant shines only where its
shell meets gas, so none lies in the halo or a cluster. The sector profile's `kind_factors` holds the same factor for
the fill."""


OLD_STAR_KIND = "planetary-nebula"
"""str: The scatter kind whose bin weight also carries the old stars' share against the solar circle's (GEN.528):
a planetary nebula comes from a star that has had time to leave the asymptotic giant branch, so a place of mostly young
stars makes fewer. The sector profile's `kind_factors` holds the same factor for the fill."""


def _gas_weight(x, y, z, shape):
    """The gas fraction (`nebula_field.gas_factor_array` capped at 1, as `SectorProfile.kind_factors` has it) times the
    share of the stars that are not a cluster's, at arrays of points: the weight a gas-born kind carries on top of the
    stars'."""
    gas = np.minimum(1.0, np.maximum(nebula_field.gas_factor_array(x, y, z, shape), 0.0))
    mix = density.population_densities_array(x, y, z, shape)
    total = sum(np.maximum(value, 0.0) for value in mix.values())
    cluster = np.where(total > 0.0, np.maximum(mix["cluster"], 0.0) / np.where(total > 0.0, total, 1.0), 0.0)
    return gas * (1.0 - cluster)


def points_mpc(radius, cos_colat, lon):
    """Points at spherical `radius` (pc), cosine of colatitude `cos_colat` and longitude `lon` (arrays) as three rows of whole
    milliparsecs (int64)."""
    in_plane = radius * np.sqrt(np.maximum(0.0, 1.0 - cos_colat * cos_colat))
    return np.stack([np.rint(in_plane * np.cos(lon) * MPC_PER_PC), np.rint(in_plane * np.sin(lon) * MPC_PER_PC),
                     np.rint(radius * cos_colat * MPC_PER_PC)]).astype(np.int64)


def _band_rows(shape, shell_index, high_band, edge_pc, expected_at_density_1, streams, rates, skip_addresses,
               min_mass_solar):
    """
    Bands `-high_band .. high_band` of a shell, all at once. Per class each band's Poisson count
    has mean `rate * e * wedges * volume / bins * sum(bin weights)` (the volume in edge cubes); the shell's
    objects then get a longitude bin in proportion to the band's weights (one `searchsorted` over the bands'
    cumulative sums), a wedge under the bin's angle, a uniform point in the wedge's cell, and a mass; a point
    that rounding carried out of its cell is dropped. `streams(kind, subtype)` gives the random stream of a class.

    `min_mass_solar` is the cut, a number or `phenomenon_cuts.Cuts` (GEN.377): with a cut that differs by tier, each band takes the share of
    each class above its own tier's cut (`tier_shares` times `rates`, which are at the lowest cut) and its objects' masses are drawn above it.
    """
    cuts = as_cuts(min_mass_solar)
    tier_of_band = None if cuts.is_uniform else cuts.tiers_in(shell_index, high_band)
    bins = bright_stars.ANGLE_BINS
    bands = np.arange(-high_band, high_band + 1)
    band_count = len(bands)
    wedges = np.array([spherical.wedge_count(shell_index, int(band)) for band in bands], dtype=np.int64)
    volume = np.array([bright_stars.volume_ratio(shell_index, int(band), edge_pc) for band in bands])
    centers = [spherical.band_center_pc(shell_index, int(band), edge_pc) for band in bands]
    plane, z_mid = np.array([c[0] for c in centers]), np.array([c[1] for c in centers])
    colat = [spherical.band_colatitude_bounds(shell_index, int(band)) for band in bands]
    cos_north, cos_south = np.cos([c[0] for c in colat]), np.cos([c[1] for c in colat])
    bin_angle = (np.arange(bins) + 0.5) * (2.0 * math.pi / bins)
    x_bins, y_bins = plane[:, None] * np.cos(bin_angle)[None, :], plane[:, None] * np.sin(bin_angle)[None, :]
    # a gas structure acts on the young stars only (Boss, 2026-10-16): every class reads the bubble-free density, and a young class is thinned to the bubbles' factor below
    plain = density.bubble_free(shape)
    base = density.total_density_array(x_bins, y_bins, z_mid[:, None], plain)
    r_low, r_high = spherical.shell_bounds_pc(shell_index, edge_pc)
    row_of_band = np.arange(band_count)
    tables = {}
    thinned_by = _young_bound_of_bands(shape, plane, z_mid, edge_pc)
    for kind, subtype, rate in rates:
        rng = streams(kind, subtype)
        young = registry.scatter_class_gate(kind, subtype) == "young stars"
        metals = remnant_density.follows_metals(kind, subtype)
        table = (kind, subtype) if young or metals else kind
        if table not in tables:
            if young:
                # The young population and its arm contrast, none in the halo or a cluster (GEN.278); a magnetar is
                # too young to have drifted, so no remnant thickening.
                weights = density.population_densities_array(x_bins, y_bins, z_mid[:, None], plain)["young"]
                if thinned_by is not None:
                    # GEN.394: counted at the bubble-free density times each band's certified factor, thinned below to the factor at the place
                    weights = weights * thinned_by[:, None]
            else:
                factor = np.full(band_count, 1.0)
                if kind in tuning.REMNANT_SCALE_HEIGHT_RATIO:
                    factor = (remnant_distribution.vertical_factor_array(kind, z_mid, shape.disk_scale_height_pc)
                              * remnant_distribution.radial_factor_array(kind, plane))
                weights = (remnant_density.weights_array(x_bins, y_bins, z_mid[:, None], plain, kind) if metals
                           else base) * factor[:, None]
                if kind in GAS_WEIGHTED_KINDS:
                    weights = weights * _gas_weight(x_bins, y_bins, z_mid[:, None], plain)
                if kind == OLD_STAR_KIND:
                    weights = weights * profile.planetary_nebula_factor_array(x_bins, y_bins, z_mid[:, None], plain)
            cumulative = np.cumsum(weights, axis=1)
            top = cumulative[:, -1]
            # Rows are offset by 2 each, so one sorted array holds every band's cumulative shares.
            shares = cumulative / np.where(top > 0.0, top, 1.0)[:, None] + 2.0 * row_of_band[:, None]
            tables[table] = (top, shares.ravel())
        top, shares = tables[table]
        band_rate = rate if tier_of_band is None else rate * np.array(tier_shares(kind, subtype, cuts))[tier_of_band]
        means = band_rate * expected_at_density_1 * (wedges * volume / bins) * top
        counts = np.array([poisson_count(float(mean), rng) if mean > 0.0 else 0 for mean in means], dtype=np.int64)
        total = int(counts.sum())
        if not total:
            continue
        band_row = np.repeat(row_of_band, counts)
        # Six uniform draws per object, one row each: 0 the longitude bin, 1 the wedge under the bin, 2 the longitude
        # in the wedge, 3 the radius, 4 the cosine of the colatitude, 5 the mass.
        uniform = rng.random_array(6 * total).reshape(6, total)
        angle_bin = np.minimum(np.searchsorted(shares, 2.0 * band_row + uniform[0], side="right")
                               - band_row * bins, bins - 1)
        wedge_count = wedges[band_row]
        wedge_width = 2.0 * math.pi / wedge_count
        wedge = np.minimum(((angle_bin + uniform[1]) * (2.0 * math.pi / bins) / wedge_width).astype(np.int64),
                           wedge_count - 1)
        lon = (wedge + uniform[2]) * wedge_width
        # Uniform over the cell's volume: the cube of the radius and the cosine of the colatitude are uniform.
        radius = np.cbrt(r_low ** 3 + uniform[3] * (r_high ** 3 - r_low ** 3))
        cos_colat = cos_south[band_row] + uniform[4] * (cos_north[band_row] - cos_south[band_row])
        mpc = points_mpc(radius, cos_colat, lon)
        band_index = bands[band_row]
        kept = _stored_in_cells(mpc, shell_index, band_index, wedge, wedge_count, edge_pc)
        if young and thinned_by is not None:
            # GEN.394: a young object lies by the bubbles' factor at its place: each is kept with the chance `factor / bound` of its band
            kept = kept & (rng.random_array(total) * thinned_by[band_row]
                           < shape.bubbles.young_factor_array(shape, *(mpc / MPC_PER_PC)))
        masses = _masses(kind, subtype, cuts.tiers[0] if tier_of_band is None else np.array(cuts.tiers)[tier_of_band][band_row], uniform[5],
                         remnant_density.stretch_array(*(mpc / MPC_PER_PC), plain) if _stretched(kind, subtype) else None)
        seeds = rng.randbits_list(63, total)
        columns = [band_index.tolist(), wedge.tolist(), kept.tolist(), seeds, *mpc.tolist(),
                   masses.tolist() if masses is not None else [None] * total]
        for band, wedge_here, in_cell, seed, x, y, z, mass in zip(*columns):
            if in_cell and (shell_index, band, wedge_here) not in skip_addresses:
                yield (shell_index, band, wedge_here, kind, subtype, x, y, z, None, None, None, seed, mass,
                       map_luminosity(mass), None)


def _young_bound_of_bands(shape, plane, z_mid, edge_pc):
    """
    A bound the bubbles' young factor never exceeds in each band of a shell (certified, `BubbleField.region_bounds`; the cells' reach is two edges
    either side of the band's center), or `None` for a shape with no handle and for a shell no bubble reaches: the scatter counts the young
    classes at the bubble-free density times it and thins each object to the factor at its place, a bin's weight no longer being read at one
    point of a place that the shell cuts across.
    """
    if getattr(shape, "bubbles", None) is None:
        return None
    margin = 2.0 * edge_pc
    bound = shape.bubbles.region_bounds(shape, np.maximum(plane - margin, 0.0), np.maximum(np.abs(z_mid) - margin, 0.0),
                                        np.abs(z_mid) + margin, plane + margin)
    return bound if np.any(bound > 1.0) else None


def _stretched(kind, subtype):
    """Whether a class's mass follows the place's metals: the stellar-mass black holes' (GEN.554, `remnant_mass.black_hole_stretch`)."""
    return kind == "black-hole" and subtype == "stellar"


def _masses(kind, subtype, min_mass_solar, uniform, stretch=None):
    """The solar masses the uniform draws `uniform` (one per object) give, log-uniform or uniform by the class's `mass_law`
    between the scatter's cut and the class's top; `None` for a kind not drawn by mass. `min_mass_solar` is a number, or an array with
    the cut of each object (GEN.377: its band's tier's). `stretch`, one per object, is the span of the black holes' law at the object's
    place (`remnant_density.stretch_array`): the cut is in the anchor law's masses, so each hole keeps its rank in the law and its mass is
    stretched (`remnant_mass.stretched_mass_sol`, GEN.554)."""
    if np.ndim(min_mass_solar):
        masses = _masses_at(kind, subtype, np.asarray(min_mass_solar, dtype=float), uniform)
    else:
        bounds = mass_range(kind, subtype, min_mass_solar, True)
        if bounds is None:
            return None
        low, high = bounds
        if low >= high:
            masses = np.full(len(uniform), low)
        elif mass_law(kind, subtype)[1]:
            masses = np.exp(math.log(low) + uniform * (math.log(high) - math.log(low)))
        else:
            masses = low + uniform * (high - low)
    return masses if stretch is None or masses is None else remnant_mass.stretched_mass_sol(masses, stretch)


def _masses_at(kind, subtype, cuts, uniform):
    """`_masses` for objects that each have their own cut (`cuts`, an array the length of `uniform`): the same law between each object's cut and the class's top."""
    law = mass_law(kind, subtype)
    if law is None:
        return None
    (low, high), logarithmic = law
    if is_pair(kind, subtype):      # GEN.263: a pair is drawn between the class's lightest and each object's own cut
        lows = np.full(len(uniform), float(low))
        highs = np.minimum(cuts, float(high))
    else:
        lows = np.full(len(uniform), float(low)) if subtype == MAGNETAR_SUBTYPE else np.maximum(cuts, low)
        highs = np.full(len(uniform), float(high))
    span = np.maximum(highs - lows, 0.0)
    if logarithmic:
        grown = np.where(lows < highs, np.exp(np.log(lows) + uniform * (np.log(highs) - np.log(lows))), lows)
    else:
        grown = np.where(lows < highs, lows + uniform * span, lows)
    return grown


def _stored_in_cells(mpc, shell_index, band_index, wedge, wedge_count, edge_pc):
    """Whether each stored point (whole milliparsecs, one column each of `mpc`) is still in its cell after
    rounding: a float test with a margin of a few milliparsecs, and the exact `sector_address_at` for the
    few points within the margin of a face."""
    x, y, z = mpc / MPC_PER_PC
    margin = 4.0 / MPC_PER_PC
    in_plane = np.sqrt(x * x + y * y)
    radius = np.sqrt(in_plane * in_plane + z * z)
    r_low, r_high = spherical.shell_bounds_pc(shell_index, edge_pc)
    colat = np.arctan2(in_plane, z)
    bounds = {int(band): spherical.band_colatitude_bounds(shell_index, int(band)) for band in np.unique(band_index)}
    north = np.array([bounds[int(band)][0] for band in band_index])
    south = np.array([bounds[int(band)][1] for band in band_index])
    width = 2.0 * math.pi / wedge_count
    lon = np.arctan2(y, x) % (2.0 * math.pi)
    reach = np.maximum(radius, 1e-9)
    colat_margin = margin / reach
    lon_margin = margin / np.maximum(in_plane, 1e-9)
    inside = ((radius > r_low + margin) & (radius < r_high - margin)
              & (colat > north + colat_margin) & (colat < south - colat_margin)
              & ((wedge_count == 1) | ((lon > wedge * width + lon_margin) & (lon < (wedge + 1) * width - lon_margin))))
    # A cap (or the core) has one wedge and its margin at the pole is the whole circle; its colatitude test above
    # still holds: only the poles' own edge can fall to the exact test.
    for i in np.nonzero(~inside)[0].tolist():
        inside[i] = (spherical.sector_address_at((x[i], y[i], z[i]), edge_pc)
                     == (shell_index, int(band_index[i]), int(wedge[i])))
    return inside


def below_cut_draws(address, center_pc, shape, expected_stars, min_mass_solar, seed):
    """
    The neutron stars and black holes a sector draws itself when the
    scatter placed only those at or above `min_mass_solar` (GEN.168): per
    class, a Poisson count with mean the class's rate times the sector's
    expected stars (`expected_stars`, the density the scatter used, not
    the sector's rolled star count) times its regional factor at the
    sector's center (the stellar-mass black holes' and neutron stars' times the metallicity factor of the place), times the share below the cut. Drawn from the
    sector's own stream (`FILL_STREAM`), so a sector's objects do not
    depend on which other sectors are filled, or in what order.

    Returns:
        tuple: `(draws, rng)`: `draws` lists `(kind, subtype, mass_range,
            count)` for each class with a count; `rng` is the stream, for
            building them.
    """
    rng = draw.Stream(f"{seed}:{FILL_STREAM}:{address[0]}:{address[1]}:{address[2]}")
    draws = []
    for kind, subtype in SCATTER_CLASSES:
        if is_pair(kind, subtype):
            continue      # a promoted pair is the scatter's row (GEN.263), the sector draws none
        below = 1.0 - share_above(kind, subtype, min_mass_solar)
        if below <= 0.0:
            continue
        mean = class_rate_per_star(kind, subtype) * expected_stars * below * fill_share(kind, subtype)
        if remnant_density.follows_metals(kind, subtype):
            mean *= remnant_density.place_factor(center_pc, shape, kind)      # the place's metallicity (GEN.563, GEN.554)
        if kind in tuning.REMNANT_SCALE_HEIGHT_RATIO:
            mean *= remnant_distribution.placement_factor(kind, center_pc, shape.disk_scale_height_pc)
        count = _sample_poisson_count(mean, rng=rng)
        if count:
            draws.append((kind, subtype, mass_range(kind, subtype, min_mass_solar, above=False), count))
    return draws, rng


def ring_remnant_rows(address, center_pc, shape, expected_stars, min_mass_solar, seed, edge_pc):
    """
    The neutron stars and black holes below the scatter's mass cut that one sector of a backfill ring holds before it is filled (GEN.1682): the draws `below_cut_draws` counts for the sector (the same counts the
    fill would draw, from the same stream), each as a scatter row in `PHENOMENON_SCATTER_COLUMNS` order with a mass below the cut (the class's law, `mass_range` below), a point uniform in the sector's cell and a seed
    of its own, all from the sector's own stream (`FILL_STREAM`, after the counts). The sector's fill builds them like any other scattered row, from the row's seed at the row's point, so a ring sector that is
    later filled holds the same objects it held before (and the fill draws none of its own: `run_sector.add_below_cut_remnants` skips a sector that has them).

    Returns:
        list: The rows, none when the sector draws no remnant (a neutron star is 0.7 percent of the stars of a sector, so most sectors draw none).
    """
    draws, rng = below_cut_draws(address, center_pc, shape, expected_stars, min_mass_solar, seed)
    shell_index, band_index, wedge = address
    rows = []
    for kind, subtype, bounds, count in draws:
        if bounds is None:
            continue
        low, high = bounds
        logarithmic = mass_law(kind, subtype)[1]
        stretch = remnant_density.place_stretch(center_pc, shape) if _stretched(kind, subtype) else None
        for _ in range(count):
            point = None
            for _redraw in range(bright_stars.SLOT_REDRAWS):
                point = bright_stars._point_in_cell(rng, shell_index, band_index, wedge, edge_pc)
                if point is not None:
                    break
            uniform = rng.random()
            mass = low if low >= high else (math.exp(math.log(low) + uniform * (math.log(high) - math.log(low))) if logarithmic else low + uniform * (high - low))
            if stretch is not None:
                mass = float(remnant_mass.stretched_mass_sol(mass, stretch))
            if point is None:
                continue       # every point rounded out of the cell: the sector's own draw skips such an object the same way
            rows.append(_row(shell_index, band_index, wedge, kind, point, rng, subtype=subtype, mass_solar=mass))
    return rows


def shell_expected(shape, shell_index, high_band, edge_pc, expected_at_density_1, min_mass_solar=None):
    """About how many objects `scatter_shell` places in one shell (the
    progress bar's weight): the same per-band means on evenly spaced
    sample bands, as `bright_stars.shell_expected_stars` does for stars."""
    return sum(shell_expected_by_class(shape, shell_index, high_band, edge_pc, expected_at_density_1,
                                       min_mass_solar).values())


def shell_expected_by_class(shape, shell_index, high_band, edge_pc, expected_at_density_1, min_mass_solar=None):
    """`shell_expected` per class: `{(kind, subtype): about how many}` for each class with anything above the cut."""
    cuts = as_cuts(min_mass_solar)
    fractions = {population: 1.0 for population in bright_stars.POPULATIONS}
    rates = _scattered_rates(cuts.lowest, cuts.highest)
    totals = {(kind, subtype): 0.0 for kind, subtype, _rate in rates}
    shares = {} if cuts.is_uniform else {(kind, subtype): tier_shares(kind, subtype, cuts) for kind, subtype, _rate in rates}
    for band, plane, z, stars in bright_stars.sampled_band_expectations(
            shape, shell_index, high_band, edge_pc, expected_at_density_1, fractions):
        tier = None if cuts.is_uniform else cuts.limits.tier_at(shell_index, band)      # GEN.377: a band keeps its tier's share
        for kind, subtype, rate in rates:
            share = 1.0 if tier is None else shares[(kind, subtype)][tier]
            totals[(kind, subtype)] += stars * rate * share * _expectation_factor(shape, kind, subtype, plane, z)
    return totals


def _expectation_factor(shape, kind, subtype, plane, z):
    """What a class's rate per star is multiplied by at a band center `plane` and `z` parsecs out (the progress bar's
    estimate of `_band_rows`): the remnant factors of a neutron star or black hole, the gas fraction of a supernova
    remnant (GEN.236), the old stars' share of a planetary nebula (GEN.528), the young population's share of the stars
    for a class that follows it (GEN.278)."""
    if registry.scatter_class_gate(kind, subtype) == "young stars":
        shares = density.population_densities((plane, 0.0, z), shape)
        total = sum(shares.values())
        return shares["young"] / total if total > 0.0 else 0.0
    factor = (remnant_distribution.vertical_factor(kind, z, shape.disk_scale_height_pc)
              * remnant_distribution.radial_factor(kind, plane))
    if remnant_density.follows_metals(kind, subtype):
        factor *= remnant_density.place_factor((plane, 0.0, z), shape, kind)
    if kind in GAS_WEIGHTED_KINDS:
        factor *= min(1.0, max(nebula_field.gas_factor((plane, 0.0, z), shape), 0.0))
    if kind == OLD_STAR_KIND:
        factor *= float(profile.planetary_nebula_factor_array(plane, 0.0, z, shape))
    return factor


def nucleus_row(seed, shape):
    """
    The galaxy's nucleus: an active quasar with
    `tuning.QUASAR_ACTIVE_NUCLEUS_CHANCE`, else the quiescent supermassive
    black hole every galaxy has, at the galactic origin in `NUCLEUS_ADDRESS`'s
    cell, either way the black hole the galaxy's bulge and stellar mass give
    (`density.central_black_hole_mass_solar`, GEN.402). Drawn once per scatter, from its own stream.
    """
    rng = draw.Stream(f"{seed}:phenomena:{NUCLEUS_STREAM}")
    mass_solar = density.central_black_hole_mass_solar(shape)
    if rng.random() < tuning.QUASAR_ACTIVE_NUCLEUS_CHANCE:
        return _row(*NUCLEUS_ADDRESS, "quasar", (0, 0, 0), rng, mass_solar=mass_solar)
    return _row(*NUCLEUS_ADDRESS, "black-hole", (0, 0, 0), rng, subtype=NUCLEUS_SUBTYPE, mass_solar=mass_solar)


def hypervelocity_rows(extents, edge_pc, seed, reach_shell=None):
    """
    The galaxy's hypervelocity stars (GEN.238): `tuning.HYPERVELOCITY_STARS_PER_GALAXY` (log-uniform between its two
    ends, read as the number out to `HYPERVELOCITY_COUNT_RADIUS_KPC`) stars out to the grid's reach, each ejected from
    the central black hole in a random direction at `HYPERVELOCITY_STAR_SPEED_RANGE_KMS`, at a distance uniform to
    the reach (a density that falls as r^-2) and moving outward. None is redrawn for landing outside the disk's
    outline: they are wanderers, and every cell of the sphere is a place for one.

    Args:
        extents (list): `(shell_index, high_band)` per shell of the outline.
        edge_pc (float): The sector edge.
        seed (int): The scatter's seed.
        reach_shell (int, optional): The grid's outermost shell; the outline's when not given.

    Yields:
        tuple: One row per star, in `PHENOMENON_SCATTER_COLUMNS` order.
    """
    if reach_shell is None:
        if not extents:
            return
        reach_shell = max(shell for shell, _band in extents)
    rng = draw.Stream(f"{seed}:phenomena:{HYPERVELOCITY_STREAM}")
    low, high = tuning.HYPERVELOCITY_STARS_PER_GALAXY
    reach_pc = (reach_shell + 0.5) * edge_pc
    wanted = int(round(log_uniform(low, high, rng=rng) * reach_pc / (tuning.HYPERVELOCITY_COUNT_RADIUS_KPC * 1000.0)))
    for _ in range(wanted):
        z = rng.uniform(-1.0, 1.0)
        phi = rng.uniform(0.0, 2.0 * math.pi)
        planar = math.sqrt(1.0 - z * z)
        direction = (planar * math.cos(phi), planar * math.sin(phi), z)
        distance = reach_pc * rng.random()
        point = tuple(round(component * distance * MPC_PER_PC) for component in direction)
        address = sector_address_at(tuple(value / MPC_PER_PC for value in point), edge_pc)
        speed = log_uniform(*tuning.HYPERVELOCITY_STAR_SPEED_RANGE_KMS, rng=rng)
        yield _row(*address, HYPERVELOCITY_KIND, point, rng,
                   velocity=tuple(speed * component for component in direction))


def special_rows(extents, edge_pc, seed, shape, filled=(), reach_shell=None):
    """The nucleus and the hypervelocity stars (to the grid's `reach_shell`), minus any in a cell
    already `filled`: the rows no shell draws."""
    rows = [nucleus_row(seed, shape)] + list(hypervelocity_rows(extents, edge_pc, seed, reach_shell))
    return [row for row in rows if tuple(row[:3]) not in filled]

