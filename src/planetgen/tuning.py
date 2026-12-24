# planetgen/tuning.py

"""
Program and Procedural-Generation Constants
==============================================

This module holds constants that are specific to this program's design
rather than physical fact: generation-tuning knobs and probabilities,
display/rounding/formatting thresholds, and the large data tables that
drive procedural content — planet class definitions, life chemistry,
evolutionary timelines and narrative text, asteroid belt components, and
flavor text pools. See `physical_constants` for real physical/astronomical
constants. Nothing in this module has side effects; it is imported wherever
these values or tables are needed.

Rules for a new constant (`tests/test_fuzz_utils_and_config.py` checks them, so
a breach shows as a red test): a number is finite; a pair is written
`(low, high)` and `low <= high`; a `_MIN`/`_MAX`, `_LOW`/`_HIGH` or
`_INNER`/`_OUTER` pair of names is ordered the same way; and a scalar at the
top level of the module is positive. A value that can be negative is kept in a
dict or a list, not as a bare module constant; is named for what it is
(`EXPONENT`, `ROUND_`, `_OFFSET`, `_DELTA`, `_SLOPE` and `_INTERCEPT` are the
names the test lets through); or is stored as a positive "fall" (how far
down, not minus how far) and subtracted where it is used.
"""

import math as _math

from planetgen.generation.phenomena import registry as _phenomena_registry
from planetgen.physics import constants as _physical_constants
from planetgen.physics import mass_boundaries as _boundaries
from planetgen.physics import unit_registry as units

_myr_to_gyr = units.converter("Myr", "Gyr")
_mearth_to_kg = units.converter("Mearth", "kg")
_kg_to_mjup = units.converter("kg", "Mjup")

# --- Generation directives (GEN.96, GEN.180) ---
DIRECTIVE_ATTEMPTS = 200
"""int: K, the draws made at most for a sector that must meet a directive's minimums (`--directive`); a habitable-worlds
minimum still missed after K draws takes the forced fill (`generation.directives`, status `met_forced`)."""

PEAK_RELATIVE_DENSITY = 160.0
"""float: A bound above the densest relative stellar density the galaxy model gives (154.2 at the center, measured with
`density.relative_density`), for judging up front what a `galaxy` or `sectors` run's densest sector could hold."""

DIRECTIVE_IMPOSSIBLE_BELOW = 1e-9
"""float: A directive whose minimum a sector reaches with a probability below this, and that the forced fill cannot reach
either, is refused before any drawing (`generation.directives.impossible`)."""

# --- Planet Generation Parameters ---
# Giant masses are drawn from dN/dlogM ~ M^-GIANT_MASS_FUNCTION_SLOPE inside
# their class's range: [R0960] (PASP 120:531) measured about
# 0.31 for radial-velocity giants, so lighter giants are commoner but a
# third of class J giants are still past a Jupiter mass.
GIANT_MASS_FUNCTION_SLOPE = 0.31

# A giant drawn around a star is at most this fraction of the star's mass
# (but never below its class's floor): a disk holds about 1% of its star's
# mass, so a red dwarf can't build a 10 Jupiter-mass planet (the Sun's
# limit is about 10 Jupiter masses).
GIANT_MAX_STAR_MASS_RATIO = 0.01

# The planet mass law once no class supplies the mass (GEN.650, `physics/planet_mass.py`) is the planet architecture's law for one
# oligarch (GEN.728, GEN.730, `physics/planet_architecture.py`): the isolation mass of the feeding zone, `OLIGARCH_SEPARATION_MEDIAN`
# mutual Hill radii wide, in a disk scattered by `DISK_SOLIDS_SCATTER_DEX`. Each value is a planetGen stand-in (registry section 6.36),
# tuned against the observed occurrence (`physics/data/planet_occurrence.json`).
# A core that reaches this many Earth masses before the gas disk is gone can run away into a gas giant (core accretion:
# [R3565, R3645] give 5 to 20 Earth masses, recalled). Nudged from 10 to 9 inside that range with the lower jump of the solids at the
# snow line (GEN.1396, 1.967 for 2.17), which a higher `GIANT_GAS_SURVIVAL_SHARE` alone could not make up (stand-in 6.20 PM5).
GIANT_CORE_CRITICAL_MASS_EARTH = 9.0
# The share of runaway-capable cores that still find gas left in the disk around a star of the disk's metallicity (scaled for [Fe/H] by
# `metallicity.giant_occurrence_factor` and `GIANT_GAS_SURVIVAL_METALLICITY_EXPONENT`); the rest stay ice giants. Tuned (tier T6, tweak L3)
# to the giants at 2 to 8 AU round a Sun-like star ([R1479], read: 0.14), their fall with the star's mass
# ([R2172], read) and the fall of the hot Jupiters round M dwarfs ([R1504], read).
GIANT_GAS_SURVIVAL_SHARE = 0.79
# Beyond this distance the share falls as the square of the ratio: the cores of the outer disk grow slowly, so few reach
# the critical mass before the gas is gone (direct imaging finds giants beyond 10 AU around about 1 percent of stars).
GIANT_GAS_SURVIVAL_CUT_AU = 9.022
# A core that finds no gas stops growing near an ice giant's mass (Uranus and Neptune are 14.5 and 17.1 Earth masses): the
# late solids are not all added to it, and a heavier core binds gas and runs away or is rare (the hot-Neptune desert; the
# mass function of close-in planets falls above 15 to 30 Earth masses, registry row PM8). Earth masses. It holds inside the snow
# line too since GEN.1861, which retired the tuned 12 Earth masses that piled 0.08 planets a star at 11.5 to 12.
GIANT_NO_GAS_CORE_MAX_EARTH = 20.0
# How sharply a core is pressed under its cap (`planet_mass.saturate_kg`): the larger, the closer to its own mass until the cap.
PLANET_CORE_SATURATION_SHARPNESS = 4.0
# A runaway giant is at least this heavy: below it the envelope has not yet outweighed the core (Earth masses).
GIANT_RUNAWAY_MIN_MASS_EARTH = 30.0
# How many times the minimum-mass nebula's solids the mass law assumes: below one, because the oligarchs are spaced wide and the
# isolation mass goes as the spacing to the 3/2 (`OLIGARCH_SEPARATION_MEDIAN`); the Kepler systems need several times the nebula
# in all ([R0771], recalled). A planetGen stand-in (tier T6, tweak L2), tuned to the published share of Sun-like stars with a giant at 2 to 8 AU [R1479]: 0.4647 gave 0.105 after
# the inner systems lost mass (GEN.1406), 0.58 gives 0.127 against 0.141 +-0.019 (registry row PA1).
PLANET_DISK_SOLIDS_ENHANCEMENT = 0.58
# How the solids the planets are built from scale with the star's mass, as a power of the mass in suns. Shallower than the
# dust mass of the disk (`DISK_MASS_STELLAR_MASS_EXPONENT`, which sets how many objects a disk can hold): the planets of M dwarfs
# are about as many as those of Sun-like stars ([R1156, R2021], recalled), as pebble drift
# concentrates solids close to a cool star. A planetGen stand-in (tier L3), tuned to that occurrence.
PLANET_SOLIDS_STELLAR_MASS_EXPONENT = 1.2
# Inside 1 AU the solids rise faster than the nebula's -1.5 power: the Kepler systems' minimum-mass extrasolar nebula falls as
# about the -1.6 to -2 power ([R0771], recalled), and solids drifting in feed the inner disk. The surface density
# is multiplied by (distance / 1 AU) to the minus this power inside 1 AU. Tuned (tier L3) with `PLANET_DISK_SOLIDS_ENHANCEMENT`
# so that a Sun-like star has about 0.8 planets of 1 to 20 Earth masses inside 0.45 AU and an M dwarf about 1 (Petigura et al.
# 2018; [R1156]: about 2.5 planets of 0.5 to 4 Earth radii within 50 days; recalled).
PLANET_INNER_DISK_STEEPENING = 0.75
# The terrestrial zone (GEN.1560): from this distance to the star's snow line the solids the oligarchs are built from are this many times the rest of the disk's (`planet_mass.solids_surface_density_gcm2`).
# `PLANET_DISK_SOLIDS_ENHANCEMENT` is fitted to the giants beyond the snow line; the Kepler systems' extrasolar nebula needs several times the minimum-mass solids at 1 AU ([R0771], recalled),
# and the giant-impact stage below then merges the oligarchs it builds. A planetGen stand-in (tier T6, tweak L3) fitted with `GIANT_IMPACT_SPACING` to the share of Sun-like stars with an Earth-sized
# planet in the habitable zone ([R0572]: 0.37 to 0.60 for 0.5 to 1.5 Earth radii).
PLANET_ROCKY_ZONE_SOLIDS_BOOST = 4.0
PLANET_ROCKY_ZONE_START_AU = 0.45
# Beyond this distance the cores of the outer disk have not had time to assemble before the gas and the planetesimals are gone:
# orbits are slow and the disk is thin (Uranus and Neptune grow in a few Myr only by pebble accretion,
# recalled), so the assembled solids fall as (this distance / the distance) to `PLANET_OUTER_GROWTH_EXPONENT`. A planetGen
# stand-in (tier T6, tweak L3) tuned with the giants' occurrence (`GIANT_GAS_SURVIVAL_SHARE`) and the count of the Neptune-mass planets beyond the
# snow line ([R4271]: about 0.5 per star, recalled). This is the distance at one solar mass: `planet_mass.growth_limit_au` scales it with the star's mass (GEN.1539, registered in PA1).
PLANET_OUTER_GROWTH_AU = 11.36
PLANET_OUTER_GROWTH_EXPONENT = 2.889
# A planet's solids are never more than this fraction of its star's mass (a disk holds about 1% of its star).
PLANET_MAX_STAR_MASS_RATIO = GIANT_MAX_STAR_MASS_RATIO

# How much more a heavier-metal star's cores find gas, as 10 to this power times [Fe/H], beside `metallicity.giant_occurrence_factor`: with the
# solids the giants' occurrence goes as 10 to 1.2 times [Fe/H] ([R2172], read). A stand-in (tier T6, tweak L3).
GIANT_GAS_SURVIVAL_METALLICITY_EXPONENT = 0.6498
# Gas also survives less in the disk of a lighter star (GEN.1336): the disk's gas mass goes with the star's mass, so the share above falls as (star mass / the Sun's) to this
# power for a star lighter than the Sun (a heavier star is not raised: [R4897] note that the heavy stars of [R2172] are retired A stars whose masses are overestimated). Without it
# an M dwarf had giants within 2.5 AU for 7 percent of stars (the survey: 3.5 percent at 0.5 solar masses, [R2172]) and hot Jupiters for 0.5 percent against 0.27 percent
# [R1504], because its snow line lies close in and its cores reach the critical mass as often as a Sun-like star's. A stand-in (tier T2, tweak L0): the rate goes in proportion to the star's mass, as [R2172] find.
GIANT_GAS_SURVIVAL_STAR_MASS_EXPONENT = 1.0

# Planet architecture (GEN.728, GEN.729, GEN.730, `physics/planet_architecture.py`, docs/design/composition/planet-architecture.md):
# how a disk builds a chain of oligarchs, how dynamical instability thins it and what is left, from the star and its disk alone.
# The solids of a disk scatter about the median of its star's mass with a root-mean-square 0.7 dex ([R0114],
# read: the dispersion of the dust mass about the host-mass relation). A disk light by one dex builds no planet of an Earth radius or more
# inside 1 AU; a heavy one builds a chain of sub-Neptunes and, with the metallicity, the giants. Whether a star has a Kepler-like inner system at all is the sourced draw below.
DISK_SOLIDS_SCATTER_DEX = 0.7
# The spacing at which oligarchs form, in mutual Hill radii: Pu and Wu 2015 ([R3621], read) find the observed spacings of high
# multiples clustered near 12 and propose that systems formed with an effective spacing of 8.1 or more and were thinned by instability. The
# median and the width (a log-normal) are planetGen stand-ins (tier T6, tweak L3), tuned with the sculpting below so that the spacing of the survivors
# peaks near 20 mutual Hill radii and 93 percent of pairs are over 10 apart ([R4660], read).
OLIGARCH_SEPARATION_MEDIAN = 15.07
OLIGARCH_SEPARATION_SIGMA_LN = 0.2
OLIGARCH_SEPARATION_MIN = 4.0
# The inner edge of the chain, as an orbital period in days: the occurrence of planets falls inward of a 10-day period at every spectral
# type ([R3193, R3196], [R3196], read), the edge a disk truncates at being the co-rotation radius. The first oligarch sits
# at a period drawn log-normally about this median with this width in dex. A planetGen stand-in (tier T6, tweak L3) tuned to the rise of the
# Kepler occurrence with period ([R4897], read).
OLIGARCH_INNER_EDGE_PERIOD_DAYS = 5.0
# The dust sublimation temperature, kelvin: no solid body builds where a blackbody at its distance would be hotter than the silicates
# evaporate, so the chain of a luminous star starts no closer than the distance of this temperature (a = (278.3 K / T)^2 sqrt(L / Lsun) AU).
# About 1500 K ([R1180, R2858], secondary). A planetGen stand-in (tier T3, tweak L1).
DUST_SUBLIMATION_K = 1500.0
OLIGARCH_INNER_EDGE_SIGMA_DEX = 0.2
# The age, in Gy, at which the luminosity a star's disk saw is read (GEN.1611, `formation_snow_line`, `birth_luminosity`): the disk is gone in 3 to 10 Myr
# (the longest of them, so a massive star is read on its main sequence and a Sun-like one just onto it). A planetGen stand-in (tier T6, tweak L0).
FORMATION_DISK_AGE_GY = 0.01
# The viscous-disk snow line the water of a rocky body is read against (GEN.1678, `formation_snow_line.viscous_snow_line_au`): [R3193: Eq. 2]
# with the accretion rate of Eq. 4, Mdot = 3e-8 (M / Msun)^1.81 (t / Myr)^-1.5 Msun/yr (the exponents and the 3e-8 are read; Eq. 4 holds for times well past the viscous time),
# the age they set the line at (1 Myr, section 2.5), the gas-to-dust ratio 66 (section 2.3), alpha 0.01 (section 2.5) and the ice sublimation temperature 160 K (section 2).
VISCOUS_DISK_AGE_MYR = 1.0  # [R3193], read
VISCOUS_DISK_MDOT_PREFACTOR_SOL_YR = 3.0e-8  # [R3193], read
VISCOUS_DISK_MDOT_MASS_EXPONENT = 1.81  # [R3193], read
VISCOUS_DISK_MDOT_TIME_EXPONENT = -1.5  # [R3193], read
VISCOUS_DISK_GAS_TO_DUST = 66.0  # [R3193], read
VISCOUS_DISK_ALPHA = 0.01  # [R3193], read
VISCOUS_DISK_ICE_K = 160.0  # [R3193], read
# The Rosseland opacity of the disk's dust, cm2/g: the paper gives 570 for small (interstellar) grains and 20 for large ones (section 2.3) and the grain size of a disk is not known; this is
# the geometric mean of the two, the center of their range (sqrt(570 x 20) = 107): a Sun-like star's line is 2.4 au (3.5 au with small grains, 1.6 with large). A planetGen stand-in
# (tier T6, tweak L1: inside the range of the source).
VISCOUS_DISK_OPACITY_CM2_G = 107.0
# The age to which the chain is thinned by instability, years. Pu and Wu's survival law ([R3621], read) loses 0.7 in spacing
# per decade of time, so a factor of ten in age matters little; the chain is thinned to this age whatever the star's, and the later
# change of orbits is the orbital update (GEN.105). A planetGen stand-in (tier T6, tweak L0).
SCULPT_AGE_YR = 1.0e9
# The inner system (a planet of an Earth radius or more with a period under 400 days). Whether a star has one: the share of stars with
# Kepler-like planets, 30 percent of Sun-like stars ([R4898], read), about 75 percent of stars under 5000 K and 35
# percent over 6500 K ([R4812], read): the masses (in suns) and the shares at them, log-linear in the mass between.
INNER_SYSTEM_FRACTION_MASSES = (0.15, 0.6, 1.0, 1.4)
INNER_SYSTEM_FRACTION_SHARES = (0.85, 0.75, 0.30, 0.30)
# How many planets it starts with before the thinning: 1 + a Poisson draw of this mean. A planetGen stand-in (tier T6, tweak L3), tuned so the
# survivors average 3.0 per Sun-like system and 2.8 per M dwarf [R4812, R4898]. GEN.1709: 9.0 (5.619 before), as the chain now ends at the snow line or 400 days and the wider
# first period (below) puts more of its oligarchs past that end.
INNER_INITIAL_COUNT_EXTRA = 9.0
# The spread of that mean between systems (the width in ln of a log-normal factor), so the counts are broader than a Poisson: the survey's
# many single transiting planets need systems that start with few. A planetGen stand-in (tier T6, tweak L3), tuned to the transit multiplicity.
INNER_COUNT_SIGMA_LN = 0.8
# The mass of a planet of the inner system, Earth masses, for a Sun-like star and a median disk: the planets Kepler counts are 1 to 4 Earth
# radii, 1 to 10 Earth masses ([R4897], read). The scale goes as the star's mass to the exponent (a planet-to-star
# mass ratio about constant: [R3193, R3196]), as the disk's scatter to the exponent (a heavy disk builds heavy planets and giants:
# Zhu and Wu 2018) and as 10 to the exponent times [Fe/H] (the occurrence of sub-Neptunes doubles over 0.8 dex, [R3499],
# [R3499], read). Planetgen stand-ins (tier T6, tweak L3). GEN.1406: the median scale 3.631 put the rocky peak of the radius histogram at 1.5 to 1.75 Earth radii where the
# California-Kepler Survey finds it, 1.3 and 2.4 Earth radii [R1478: Abstract], and left only 5.5 percent of Sun-like stars an Earth-size planet; 2.5 Earth masses puts a
# rocky 1.35 Earth-radius core at its median and gives 15 percent of FGK stars one against 16.5 +-3.6 [R1459: Abstract] (registry row PA4).
INNER_PLANET_MASS_EARTH = 2.5
INNER_PLANET_MASS_STELLAR_EXPONENT = 0.6357
INNER_PLANET_MASS_DISK_EXPONENT = 0.01653
INNER_PLANET_MASS_METALLICITY_EXPONENT = 0.7565
# Neighbours of a system are alike in mass: the spread of the log10 of a planet's mass about its system's scale, and how much heavier each next
# planet is (the outer planet is the larger in 65 percent of pairs: [R4660], read). Stand-ins (tier T6, tweak L3).
INNER_SYSTEM_SCALE_SIGMA_DEX = 0.4
# The spread of the mass scale between systems: log10 of a system's scale about the median `INNER_PLANET_MASS_EARTH` gives (stellar mass, disk and [Fe/H] aside), a draw of the
# inner chain (GEN.1335). Planets of a system are alike (`INNER_NEIGHBOUR_SIGMA_DEX`, [R4660]) but systems differ from each other: with none, every Sun-like inner system
# came out at the same 3.6 Earth masses, and the Earth-size planets the surveys count were missing. A planetGen stand-in (registry row PA7).
INNER_NEIGHBOUR_SIGMA_DEX = 0.15
INNER_OUTWARD_MASS_DEX_PER_PLANET = 0.04
# The spacing at which the inner planets start, in mutual Hill radii, before the thinning: Pu and Wu's effective 8.1 or more
# ([R3621], read), and the spread of one pair about its system's. A stand-in (tier T6, tweak L3).
INNER_SEPARATION_MEDIAN = 5.983
INNER_SPACING_SIGMA_LN = 0.25
# The period of the first planet of an inner system, days: log-normal about this median with this width in dex (GEN.1709). The occurrence of small planets
# is flat per logarithm of period from 8 to 128 days ([R2020: Table 2], read), so the first planet of the Kepler-like systems sits anywhere in
# that range and its neighbours follow outward at the spacing above; a first planet at 5 days with a width of 0.2 dex put every inner planet inside 30 days. A planetGen
# stand-in (tier T6, tweak L2: tuned to that flat shape and to the planets inside 400 days per star), registry row PA19. The period is the same for every star on purpose (GEN.1793): the
# edge the first planet sits outside is the co-rotation radius, whose distance goes as the cube root of the stellar mass, which is one orbital period ([R3196], abstract read).
INNER_FIRST_PERIOD_MEDIAN_DAYS = 25.0
INNER_FIRST_PERIOD_SIGMA_DEX = 0.7
# The inner system ends at this period (days); the outer chain starts this many times beyond it (as a period) or past the last inner planet (as a distance).
INNER_SYSTEM_PERIOD_LIMIT_DAYS = 400.0
OUTER_CHAIN_START_RATIO = 1.3

# The lightest body that is a planet, Earth masses; lighter oligarchs are the debris of a belt (Mercury is 0.055). A stand-in (tier T6, tweak L0).
PLANET_MIN_MASS_EARTH = 0.1
# Beyond the snow line a body this light is a dwarf planet of the belt beyond, not a planet: the ice makes the planets there heavier (Earth
# masses). A stand-in (tier T6, tweak L3).
PLANET_MIN_MASS_OUTER_EARTH = 0.6016
# The share of the mass of two oligarchs that collide which stays in the planet; the rest is debris (Pu and Wu 2015 expect a destructive
# collision at the relative speeds of the compact systems and cannot predict the outcome). A planetGen stand-in (tier T4, tweak L0).
COLLISION_MASS_RETENTION = 0.9
# The spacing, in mutual Hill radii of the pair, the planets of the terrestrial zone are left at by the giant-impact stage (`planet_architecture.giant_impacts`, GEN.1560). 0 turns the stage off.
# N-body runs of protoplanets 10 Hill radii apart end in a few planets, two of them Earth-sized, after 100 Myr [R2431]. A planetGen stand-in (tier T6, tweak L3) fitted with the boost above to [R0572].
GIANT_IMPACT_SPACING = 25.0
# The giant-impact stage ends at this distance, AU, or the snow line when that is nearer: protoplanets farther out, round A stars whose snow line lies at 10 AU and more, do not finish merging in the
# age of the disk (the timescale grows steeply with distance, [R2431]), and merging them pulled the outermost planet in, which moved the outer disk and the debris disks of A stars from 10 to 27 of 40.
# A planetGen stand-in (tier T6, tweak L3), registry PA17.
GIANT_IMPACT_END_AU = 3.0
# The share of giants that migrate in to a hot Jupiter orbit, and how its rate rises with [Fe/H] beyond the giants' (10 to the 3.4
# for hot [R3499], read, against 1.2 for giants, [R2172], read):
# a giant formed beyond the snow line migrates in with this probability at solar metallicity. Tuned (tier T6, tweak L2) to 0.6 percent of Sun-like stars
# ([R4897], read) and 0.27 percent of early M dwarfs ([R1504], read).
GIANT_MIGRATION_SHARE = 0.0092
GIANT_MIGRATION_METALLICITY_EXTRA_EXPONENT = 2.2
# Where a migrated giant ends, as an orbital period in days: log-uniform between these (the hot Jupiters pile up near 3 days).
GIANT_MIGRATION_PERIOD_RANGE_DAYS = (1.0, 10.0)
# A giant that does not become a hot Jupiter still moves in from where it formed: the occurrence of giants rises at 1 AU by a factor of 4 and
# peaks at 1 to 3 AU, inside the snow line ([R1479], read; [R0960], read). It
# moves in by the factor e to minus the absolute value of a normal of this width in ln. A planetGen stand-in (tier T6, tweak L3).
GIANT_INWARD_MIGRATION_SIGMA_LN = 0.7212
# A giant that moved in scatters the planets this close, in mutual Hill radii, and a hot Jupiter every planet inside its orbit up to this
# distance in AU (planets inside a hot orbit are gone). Stand-ins (tier T6, tweak L0).
GIANT_CLEARING_SPACING = 8.0
GIANT_HOT_ORBIT_AU = 0.1

# The kind of body a caller's mass or radius alone names (GEN.681, `physics/planet_kind.kind_of_given`), when the formation law
# was not asked: a radius from this many km up is a giant (the smallest radius a Neptune-like envelope body reaches; the old
# lowest giant class radius). Tier "from needed output", level L1.
GIANT_MIN_RADIUS_KM = 15000.0
# The mean density a given mass and radius may imply for a giant, g/cm3: a hot Saturn-mass giant swells to under 0.1, thirteen Jupiter masses
# at 0.8 of Jupiter's radius is about 40. A terrestrial body's bounds are `bulk_draw.DENSITY_BOUNDS_G_CM3`.
GIANT_DENSITY_BOUNDS_G_CM3 = (0.05, 60.0)
# The mass (kg) and radius (km) a caller may give a planet: the lightest body bulk_draw builds (1e12 kg) to the deuterium-burning limit,
# 13 Jupiter masses (a heavier body is a brown dwarf), and from half a kilometre to the largest inflated giant.
GIVEN_MASS_KG_BOUNDS = (1.0e12, 2.47e28)
GIVEN_RADIUS_KM_BOUNDS = (0.5, 200000.0)

# How well a body must match the class it was given for the class to count as an outcome (GEN.1315): a requested class is met, and a Class M world is counted, only by a body whose stored
# `class_match` (1 for a full fit, `1 - total / (values * largest cap)` for a fudged one, `class_fit.match_of`) is at least this. Below it the class is shown with its match but is not an outcome.
CLASS_MATCH_THRESHOLD = 0.5
# How many planets a request for conditions draws at one place before it keeps the last: a slot's `conditions` (`StarSystem.build_planet`, GEN.688) and a request for a habitable
# world (`StarSystem._planet_in_ecosphere`, `habitable_request`). A draw that meets the conditions stands, any other one time in `REQUEST_ODDS`.
REQUEST_MAX_PLANET_ATTEMPTS = 40
# What a request for a habitable world asks of a finished planet or moon (GEN.916, `generation/habitable_request.py`): conditions, not a
# class letter. The surface temperature range is the liquid-water range, the water a surface ocean, and (GEN.1702, Boss's card "Yes, add land and
# pressure", 11:18 PM EST 2026-11-13) the ocean covers 20 to 95 percent of the surface, so there is land and there is sea, under an air of 50 to 250 kPa.
REQUEST_TEMPERATURE_K = (273.15, 323.15)
REQUEST_WATER_COVER = (0.20, 0.95)
"""tuple[float]: The share of the surface (`ocean_fraction`, the liquid sea) a world that meets a request for a habitable world has under water: some land and
some sea. A planetGen stand-in (tier "from needed output", tweak L3; registry row CC11)."""
REQUEST_PRESSURE_PA = (50000.0, 250000.0)
"""tuple[float]: The total air pressure range, in pascals, of a world that meets a request for a habitable world (50 to 250 kPa: Earth's 101 kPa to about 2.5 times it;
replaces the floor of 10 kPa). A planetGen stand-in (tier "from needed output", tweak L3; registry row CC12)."""
REQUEST_HYDROSPHERES = ("surface ocean",)
REQUEST_PLANET_DRAW_BUDGET = 60
"""int: How many planets a request for a habitable world may draw again in all, over every try of one system (`StarSystem._planet_in_ecosphere`):
a star that rarely or never gives a world with a surface ocean (a hot one's ecosphere) would draw ten for each planet it places. A planetGen
stand-in, a time limit and not physics (tier "from needed output", tweak L3; registry row CC10)."""
REQUEST_MAX_TIMELINE_TRIES = 200
"""int: How many timelines a request for a technological civilization draws before the last stands (`life_timeline.raised_waits`)."""
REQUEST_ODDS = 10.0
"""float: What `+habitable_world` and `+intelligent_life` do (GEN.1130): they multiply the odds of the wanted outcome by this and never force it
(`util.request_odds`). A host star too young to hold life or a white dwarf, a planet in the ecosphere without a surface ocean, a system with no such
planet, a timeline that does not reach a civilization within the star's age and a world that has no civilization now are each kept one time
in this many when a request asks against them. A planetGen stand-in (tier "from needed output", tweak L3; registry row CC10)."""

ABUNDANCE_TIER_DIALS = {
    "abundant": (1.0, 1.0, 1.0, 0.2, 1.0, 1.0),
}
"""dict: Class M abundance tier -> `(water_share, bare_share, request_share, dry_part, quiet_share, cycle_share)`, the six dials of `generation.abundance_tier` (GEN.1704: the share of
rocky planets in the ecosphere whose water class the tier gives, the share of them whose starting hydrogen envelope is taken as lost, and the share of
systems given the request for a habitable world; GEN.1721: the part of the planets the water dial reaches that take the dry class, the water of a desert
world, the rest taking Earth's, so the temperate world stays in front, and the share of the candidates whose interior is quiet, `ABUNDANCE_QUIET_SINK_FACTOR`; GEN.1720: the share of the candidates whose carbon-cycle constants are drawn from the part of their published ranges that holds the balance nearest the Earth's, `ABUNDANCE_CYCLE_OUTGASSING_RANGE` and `ABUNDANCE_CYCLE_LAMBDA_RANGE`). `science`, the default, is not a row: it moves nothing. FIRST-PASS values from the estimates of
reports/class-m-blue-levers-2026-11-14.md section 8, not yet calibrated by census (GEN.1706): the target is 1 Class M world per 10
Sun-like systems (Boss, 9:30 PM EST 2026-11-14). GEN.1832 (Boss, 3:26 PM EST 2026-11-22) took out the Sparse, Scattered and Plentiful rows: the Generate page's box "More Habitable Worlds" is `abundant` ticked and science unticked. A planetGen stand-in past known science (tier T9 "from needed output", tweak L4; registry rows 6.289:AT1 to AT3 and AT5 to AT8)."""

ABUNDANCE_DESERT_WATER_RANGE = (4.0e-6, 3.0e-5)
"""tuple: The water mass fraction a desert world of a Class M abundance tier is given (the dry part of the water dial, `delivered_water.sample_fraction`), drawn log-uniform: the
part of the dry class in which the water measured on 400 Sun-like systems covers about 5 to 20 percent of the surface, a few small seas (below it the cover is under 5 percent,
above it over 20: reports/class-m-tiers-build/meter-gen1721-dry-part-2026-11-14.md). A planetGen stand-in (tier T9 "from needed output", tweak L4; registry row 6.289:AT7)."""

ABUNDANCE_QUIET_SINK_FACTOR = 1.0 / 3.0
"""float: The oxygen that the volcanic and metamorphic gases of a quiet interior take, against a body of the same heat (`biogenic_oxygen.reductant_flux`), on the share of a
tier's candidates that `quiet_share` names: a third, which is Earth's own published range (1e12 against the 3e12 mol a year of row BO2, whose range is 1e12 to 5e12). A planetGen
stand-in (tier T9 "from needed output", tweak L4; registry row 6.289:AT6)."""

ABUNDANCE_CYCLE_OUTGASSING_RANGE = (1.0, 1.25, "uniform")
"""tuple: The exponent `m` of the heat flow in the volcanic outgassing flux (`surface_pressure.OUTGASSING_EXPONENT`, 1 to 2 over [R2628: Table 1]) for the rocky planets in the ecosphere that a Class M abundance tier's
`cycle_share` reaches (GEN.1720): the lowest quarter of the published range, where a world whose heat flow is within a factor of two of the Earth's holds a CO2 between 2 Pa and 1 kPa at an Earth-like temperature
(the carbon balance goes as the outgassing to about the fifth power, so the upper half of the range, 1.5 to 2, puts a world at 0.6 of the Earth's heat flow under 2 Pa). Inside the source range: tier T9 "from needed output", tweak L1; registry row 6.289:AT8."""

ABUNDANCE_CYCLE_LAMBDA_RANGE = (0.1, 1.0, "log")
"""tuple: The factor of the thermodynamic limit `Lambda` of the weathering law (`continental_weathering.LAMBDA_SCALE`, a tenth to ten times [R1660: Table 1], the range that paper tested) for the planets a tier's `cycle_share`
reaches (GEN.1720): the lower half of the published range, where the weathering saturates at the Earth's rate and the balance stays within an order of the Earth's CO2 for a heat flow up to twice the Earth's. Inside the source range:
tier T9 "from needed output", tweak L1; registry row 6.289:AT8."""

# The lightest planet the formation law may give (GEN.646): the heaviest a heap of ice and rock can be before its own gravity rounds it
# (`bulk_structure.SMALL_BODY_MASS_KG`, about 540 km radius); the old lowest class radius was 500 km. Lighter bodies are the small bodies
# (belts, comets), not planets. Tier "from needed output", level L1.
PLANET_MIN_MASS_KG = 1.0e21

# The moon size law once no class supplies the radius (GEN.646, `physics/planet_kind.draw_moon_mass_kg`). All four values are
# planetGen stand-ins (tier "educated guess from physics", level L3) until a moon-formation law is wired:
# moon masses follow dN/dlogM ~ M^-MOON_MASS_FUNCTION_SLOPE between the lightest moon the generator makes and a share of the
# parent's mass. Regular satellites of the giants are at most a few 1e-4 of the parent (Titan 2.4e-4 of Saturn; Ganymede 7.8e-5
# of Jupiter), so the giants' cap is the most a circumplanetary disk can hold of its parent, 6.4e-4 (`physics/planet_moons.DISK_TOTAL_RATIO_MAX`, [R0643]; GEN.1157; a capture moon of planet size is drawn apart);
# a rocky parent can hold a moon of a tenth of its mass (the Moon 0.012, Charon 0.12 of
# Pluto), which is also the largest `physics/planets.moon_size_limits` allows.
MOON_MASS_FUNCTION_SLOPE = 0.5
# The lightest moon generated (about an Enceladus, 250 km across): the generator leaves the swarm of smaller captured rocks to the belts and
# rings. A planetGen stand-in (tier L3): the old class draw built moons of 500 km and more, 1.1 per planet.
MOON_MIN_MASS_KG = 1.0e20
SMALL_BODY_MOON_MIN_MASS_RATIO = 1.0e-3
"""float: The lightest satellite a small body (a population of the hosting gate's `satellite-share` table) is given, as a share of its own mass (GEN.1996): a tenth of its width, about the least a lightcurve or radar
survey sees round a small body. The fixed `MOON_MIN_MASS_KG` is over a tenth of the mass of every body under about 1e21 kg, so the table's draw ended in no moon (0 of 322 bodies). [Stand-in 6.344 SBM1, tier T6, tweak L3,
until GEN.1997 gives the size ratio of real small-body binaries.]"""
IMPACT_SATELLITE_MASS_RATIO_RANGE = (1.0e-6, 1.0e-2)
"""tuple: The range of the satellite-to-primary mass ratio of a large small body (an inner or belt small body of 13 km across and over, `physics/impact_satellites`, GEN.2002), drawn log-uniform: the satellites of the large main-belt
asteroids, Antiope excepted, run from 1e-6 to 1e-2 [R2874]; the impact simulations give size ratios of 10 to 25 [R5414]. The low end is a floor of what is detected. Replaces the SBM1 draw for these bodies. [Stand-in 6.347 IM1, tier T2, tweak L1.]"""
IMPACT_SATELLITE_ORBIT_RADII_RANGE = (3.0, 14.0)
"""tuple: The range of the orbit of such a satellite, in primary radii, drawn log-uniform: the observed satellites orbit at about 3 to 14 radii, the debris disks' circular orbits at 4 to 6 [R5415], bound clumps outside 2 to 3 radii [R5414].
[Stand-in 6.347 IM2, tier T2, tweak L1.]"""
IMPACT_SATELLITE_SPIN_PERIOD_HOURS = (4.0, 7.0)
"""tuple: The spin period of the primary of such a satellite, in hours, drawn uniform: "the primaries of most known binary and triple asteroids greater than 20 km have spin periods in the range of 4 h to 7 h" [R2874] Sec 5; satellites form
in impacts that leave a post-impact spin of 10 hours or less [R5415]. Replaces the body's accretion spin (days) at birth when it draws a satellite. [Stand-in 6.347 IM3, tier T2, tweak L1.]"""
MOON_TERRESTRIAL_PARENT_MAX_MASS_RATIO = 0.1

# GEN.962: a rocky planet's moons come from giant impacts (its regular moons) and capture (the small irregular ones of `captured_moons`), and a planet with no
# row in the hosting gate's `satellite-share` table holds a massive moon, one of at least ROCKY_MASSIVE_MOON_MASS_RATIO of its mass, in about 1 planet in 12
# [R5127]. That chance is drawn once for the planet and again after each moon (a further impact), so the count of moons per rocky planet is geometric with this
# chance; the planet's room and Hill sphere still limit it. Stand-ins of registry section 6.186.
ROCKY_IMPACT_MOON_CHANCE = 1.0 / 12.0
ROCKY_MASSIVE_MOON_MASS_RATIO = 0.006

# GEN.2049: the large bodies of the trans-Neptunian belt are not rocky planets of a disk like the Sun's, and the giant-impact chance above (a result for terrestrial planets) does not describe them: 6 of the 6
# trans-Neptunian objects over about 1,000 km across have a known satellite (Pluto 5, Haumea 2, Eris, Makemake, Gonggong and Quaoar 1 each; Sedna, at the size cut, none: 6 of 7; [R5411, R5412, R5413]), reports/gen1998-large-tno-moon-rate-2026-12-10/REPORT.md.
# A body from the gate's `HOSTING_SMALL_BODY_MAX_RADIUS_KM` up to LARGE_TNO_MAX_RADIUS_KM past `HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES` snow lines of its star takes the first moon with LARGE_TNO_MOON_CHANCE and
# each further one with LARGE_TNO_FURTHER_MOON_CHANCE (2 of the 6 hosts have more than one). Stand-ins of registry section 6.346.
LARGE_TNO_MOON_CHANCE = 0.85
LARGE_TNO_FURTHER_MOON_CHANCE = 1.0 / 3.0
LARGE_TNO_MAX_RADIUS_KM = 1500.0
LARGE_TNO_MOON_RATIO_MEDIAN = 5.0e-3
LARGE_TNO_MOON_RATIO_SIGMA_DEX = 0.8
LARGE_TNO_MOON_MIN_MASS_RATIO = 1.0e-4
LARGE_TNO_MOON_BIRTH_RADII_RANGE = (3.0, 4.0)
LARGE_TNO_MOON_OUTER_RADII = 65.0
# GEN.2051: no moon of these bodies is measured past about 61 host radii (Haumea's Hi'iaka at 49,880 km [R5419] over the 816 km radius of [R5416]; Pluto's Hydra at 65,186 km [R5418] over 1,187 km: 55 radii), while the generator's stable limit [R1138] is 0.4895 of the Hill sphere, hundreds to thousands of radii. The orbits of these bodies' moons are held to this many host radii. Stand-in row LT7 of 6.346.
# GEN.2050: the moons of these bodies are as massive as measured, not the terrestrial law's. The mass ratios of the six (Pluto 0.12, Eris 0.005, Haumea 4.5e-3, Gonggong 1e-2, Makemake 2e-3, Quaoar 4e-4;
# [R5416, R5417]) have a median of 5e-3 and a spread of 0.8 dex; the ratio is drawn log-normal with them (clipped to LARGE_TNO_MOON_MIN_MASS_RATIO and `MOON_TERRESTRIAL_PARENT_MAX_MASS_RATIO`, the tenth a
# host can hold). Giant impacts onto large trans-Neptunian bodies leave moons at 3 to 4 host radii, which the tide then carries out [R5416]; the measured orbits are 16 to 61 radii. Stand-ins of registry section 6.346 (LT4 to LT6).

# The water a rocky terrestrial body is born with (GEN.849; `physics/delivered_water`): its class (dry, low, high, rich) comes from the Bern
# population synthesis law the atmosphere recipes already read (`data/ngpps_formation_water.json`), by its mass and the snow lines it formed
# at; inside a class the share of its whole mass is log-uniform. The class edges are the model's. The dry class reaches down to
# `DELIVERED_WATER_DRY_MIN` (Venus and Mercury hold far less than Earth's 2.3e-4 in the oceans), the rich class up to
# `DELIVERED_WATER_RICH_MAX`, the largest water share a rocky body keeps and still has the rock to be a planet ([R4335]
# find at most about 0.5 for the bodies the model formed). Both ends are stand-ins (registry rows DW2 and DW3, tier "educated guess
# from physics", level L1). A body that formed beyond the snow line of a class that is not rocky is ice and rock: its share is
# drawn from `ICY_WATER_MASS_FRACTION_FLOOR` up to the water share of the solids that the disk temperature at its formation distance condenses (`condensate_shares`, [R2726: Table 11]: 0.54 to 0.38, GEN.950; Europa 8 percent water, Ganymede about 45, [R2865]: 5 to 50 percent).
DELIVERED_WATER_DRY_MIN = 1.0e-6
DELIVERED_WATER_RICH_MAX = 0.5
ICY_WATER_MASS_FRACTION_FLOOR = 0.05

# A terrestrial body's Bond albedo, drawn before its air is solved so it can only read what the body is made of and the starlight
# it gets (GEN.684; `physics/climate_draws.albedo_range`): dry rock takes the albedo of its ground (`physics/ground_albedo`, rows GA1 to GA3); a body with surface water
# (a water mass fraction of at least `ALBEDO_WET_MIN_WATER_FRACTION`) draws the albedo of its ice-free state, ocean and cloud. The ice is not drawn: the
# temperature raises the albedo along the ice law of `physics/climate_branches` (GEN.972; rows CC15 and CC16). A Venus-like
# cloud deck (albedo 0.75 to 0.9) is not reached until the clouds are drawn before the temperature (GEN.414 is drawn after).
# Stand-ins, tier "educated guess from physics", level L3 (hand-tuned against the old class albedo ranges).
# GEN.1836 (Boss's yes of 11:24 PM EST 11-22 on the GEN.1835 report): the range was (0.25, 0.40), center 0.325, over the Earth's 0.30; an Earth copy drew a
# median 5.6 K too cold and a third of the draws were too cold to oxygenate. Each edge moved 0.025, inside the 0.05 the row allows, so the center is the Earth's.
ALBEDO_WET_RANGE = (0.225, 0.375)
ALBEDO_WET_MIN_WATER_FRACTION = 1.0e-4

# --- Star System Generation Parameters ---
BELT_PLANETS_PER_BELT = 10
"""int: How many of a belt's round members become planets (GEN.1510, Boss 2026-11-10: the heaviest ten of each belt). The rest stay members, with the status `dwarf planet` or `minor body`. A planet
costs about a tenth of a second to make, so the cap bounds the generation time of a system (about +30 percent at ten, `reports/belt-bodies-as-planets-2026-11-09.md` section 3)."""
BELT_PLANETS_OVER_CAP_MAX = 30
"""int: The most members of one belt that become planets for standing over the oligarch mass (GEN.1561), when more do. A metal-poor star's belt (a low-Z disk has a tiny isolation mass, while the belt was drawn heavy) had 78 to 194 members over it, so one system held 194 planets of a fifth of Ceres' mass.
A cost and sanity bound, not a physical one: a stand-in, tier educated guess from needed output, tweak level L3 (hand-set, about one and a half times the most an ordinary belt promotes). Not below `BELT_PLANETS_PER_BELT`."""

ASTEROID_BELT_MAX_DISTANCE_FACTOR_MIN = 1.1
ASTEROID_BELT_MAX_DISTANCE_FACTOR_MAX = 2
ABSOLUTE_MAX_SYSTEM_OBJECTS = 500
MIN_ASTEROID_BELT_SEPARATION = 0.05

# Minimum stable orbital separation between two adjacent planets, in units
# of their *mutual* Hill radius (orbits.mutual_hill_radius_m -- the pair's
# combined mass and average distance, not either body's own individual
# Hill radius alone). The analytically rigorous minimum for guaranteed
# two-planet Hill stability in the circular, coplanar case is 2*sqrt(3)
# ~= 3.46 mutual Hill radii [R1583]; long-term (10^8-10^9 orbit)
# N-body integrations of systems with more than two planets recommend a
# larger safety margin, commonly cited around 8-10 mutual Hill radii.
# This generator uses the upper/safer end of that range -- see
# `StarSystem.validate_system`'s planet-planet spacing check, which is
# the only place this applies (a moon's own orbital limit around its
# parent is a single-body Hill-sphere question, not a mutual one -- see
# `Planet.min_orbit_distance`/`physics.planets.generate_moons`).
MUTUAL_HILL_RADII_SEPARATION = 10

# Chains of planets need more than the pairwise floor (GEN.1521). Lane 04's N-body spot-check (GEN.1468, reports/gen1468-nbody-screens-2026-11-09.md)
# found the pairwise screen holds for pairs but three chains of four or more small planets, every pair at 10.0 to 11.4 mutual Hill radii, scattered within
# 2e4 years. Pu and Wu 2015 ([R5231]; ApJ 807, 44) integrate seven-planet systems and find the minimum spacing for 1e9 years of stability is about 10 mutual Hill
# radii on circular orbits and about 12 on orbits of eccentricity about 0.02, and that a system with gaps of mean K and spread sigma survives like one of
# equal gaps K_eff = K - 0.5 sigma (their Eq. 10). A planet that would be the fourth in a run of `CHAIN_WINDOW` planets is held to
# `CHAIN_K_EFF` for K_eff over the gaps of its window, measured as the pairwise floor is (the inner body's apoapsis to the outer body's periapsis).
# A value of 0 turns the chain test off. [Stand-ins CH1 to CH3, GEN.725 section 6.277.]
CHAIN_WINDOW = 4
CHAIN_K_EFF = 12.0

# Real protoplanetary disks are observed (sub-mm/ALMA continuum surveys)
# to carry more solid mass around more massive stars, and steeply so --
# not a flat "1 + log10(solar_masses)" scaling. Disk dust-mass-vs-
# stellar-mass surveys ([R0114], Taurus; [R3444],
# multi-region) find M_dust ~ M_star^1.8 in young (~1-3 Myr) star-forming
# regions, steepening further (~M_star^2.7) in older ones. This scales
# `physical_constants.MMSN_SOLID_SURFACE_DENSITY_SOL_GCM2` for any given
# star relative to the Sun -- see `formation.disk_surface_density_scale`,
# used by `planet_mass.solids_surface_density_gcm2`. The
# younger-region exponent is used since this generator has no notion of a
# system's disk-formation age (only its current, post-formation age).
DISK_MASS_STELLAR_MASS_EXPONENT = 1.8

# Real disks are truncated far short of a star's own galactic-tidal Hill
# sphere (`Star.system_perimeter`, tens to hundreds of thousands of AU): the
# gas disk's outer edge is drawn per star from its mass at formation
# (`physics/disk_size.py`, GEN.1520: 100 au for the Sun, M^0.5, a factor of 2
# of scatter), and `StarSystem._disk_outer_edge_au` places the planets to it.

# The scatter of a star's own snow line around the blackbody position for its
# luminosity (`formation.draw_snow_line_au`, GEN.458): 0.2 dex in log10, the
# 0.4 dex scatter of accretion rates carried through the steady-disk snow-line
# law ([R3193, R3196], [R3193: abstract]; row SNL1). The draw is cut at
# `SNOW_LINE_SCATTER_MAX_SIGMA` sigma: 2, the plus and minus 2 sigma (a factor of 2.5
# either way) over which [R3193: Fig. 3] works its snow lines (GEN.1611; it was 3, a
# factor of 4, which put the line inside the habitable zone's inner edge; row SNL2).
SNOW_LINE_SCATTER_DEX = 0.2
SNOW_LINE_SCATTER_MAX_SIGMA = 2.0

# The farthest a planet zone in a hierarchy of stars reaches (GEN.314,
# `physics.planet_zones`): a protoplanetary disk around a star or a pair is
# not larger than this, whatever the stability limit allows.
PLANET_ZONE_DISK_CAP_AU = 100.0

# How many times StarSystem.__init__ retries its whole placement loop (fresh
# object count, positions, and validate_system pass, same star) before
# giving up when HABITABLE_WORLD=True/ASTEROID_BELT=True still isn't
# satisfied afterward. Needed because validate_system's own orbital-overlap
# correction can, in rare cases, push a deliberately-placed guaranteed body
# (e.g. the forced Class M world) into a zone its class no longer supports --
# physics.planets.reconcile_zone correctly redraws it away
# rather than reporting a physically inconsistent class, which can undo the
# very guarantee that placement was satisfying. Retrying with a fresh
# placement is simpler and more robust than trying to reshuffle every
# neighbor's spacing to protect one body's zone in place.
MAX_SYSTEM_GENERATION_ATTEMPTS = 8

# How many trees of stars a system draws (GEN.631) while looking for one that is what its directives and its place need: the
# kind of pair `WIDE_BINARY` or a `wide_binary` prevalence asks for, a pair at all under `BINARY_SYSTEM`, a close pair whose
# circumbinary limit leaves room for the habitable world `HABITABLE_WORLD` forces. After this many a forced pair keeps the
# last tree and any other system is its star alone. A forced close pair is the rare draw (about 1 in 14 pairs has an axis
# under 0.25 AU), so the count is large; the first draw is kept whenever nothing is asked.
COMPANION_DRAW_ATTEMPTS = 200

# How many whole systems (star and all) `planetgen system` builds while
# looking for one that meets every forced option (`StarSystem.
# unmet_requirements`) before it gives up with an error and saves nothing.
# Some stars rarely allow a forced body: around an O5V star a habitable
# world fails about two systems in five.
SINGLE_SYSTEM_GENERATION_ATTEMPTS = 5

# --- Binary System Generation Parameters ---

# [R1990], AJ 117:621 -- their P-type (circumbinary) fit,
# for a planet orbiting both stars of a close pair
# (orbits.holman_wiegert_circumbinary_a_crit_au), was tested over mu (the
# lighter star's mass fraction) in [0.1, 0.5] and e in [0.0, 0.7]; inputs
# are clamped to this range rather than extrapolated.
HOLMAN_WIEGERT_P_TYPE_MU_RANGE = (0.1, 0.5)
HOLMAN_WIEGERT_P_TYPE_ECCENTRICITY_RANGE = (0.0, 0.7)

# The companions of a star by orbital period, for a primary of each mass ([R3108]:15, Table 13,
# [R3108], "after correcting for observational selection effects"): the companions per decade of log10 of the
# period in days (mass ratios above 0.1) at log P 1, 3, 5 and 7 (each across a decade centered there, a = 0.1 to 10^3
# AU for a pair of two solar masses), for the five mass bins the table has: solar-type (0.8 to 1.2 Msun), A and
# late B (2 to 5), mid-B (5 to 9), early-B (9 to 16) and O (above 16). `generation.companion_law` draws the
# period of a pair of the tree from the straight lines between the four points (GEN.448, GEN.1869), carried on past log P 7 while they fall (stand-in MS9). The bins' centers are the
# geometric means of their edges, and 25 Msun for the open-ended O bin (a design default: the IMF-weighted middle
# of 16 to 150 Msun). The 1 sigma errors (0.009 to 0.11) are reference values for TEST.196, not inputs.
COMPANION_LOG_PERIODS_DAYS = (1.0, 3.0, 5.0, 7.0)
COMPANIONS_PER_DECADE_BY_PRIMARY_MASS = (
    (1.0, (0.027, 0.057, 0.095, 0.075)),
    (3.16, (0.07, 0.12, 0.13, 0.09)),
    (6.71, (0.14, 0.22, 0.20, 0.11)),
    (12.0, (0.19, 0.26, 0.23, 0.13)),
    (25.0, (0.29, 0.32, 0.30, 0.18)),
)

# The lower bound of an S-type pair's axis: the top of the close/P-type `PairHost` separation range (0.05-0.25 AU), so the two
# configurations' axes never overlap. The tree draws the axis from the companions-per-decade lines above (GEN.448, GEN.1869).
# The upper bound is not a constant: a pair survives only inside the
# widest axis its place allows (GEN.103, `generation.place_terms.
# wide_axis_limit_au`: passing stars and the galactic tide, from the place's
# density, velocity dispersion and the pair's age), and a place that allows
# none under this lower bound keeps no wide pair.
WIDE_BINARY_SEPARATION_MIN_AU = 0.25

HOSTING_SMALL_BODY_MAX_RADIUS_KM = 500.0
"""float: A body under this radius is a small body to the hosting gate (`planets.hosting_population`, GEN.761); the old smallest-class
(class D) ceiling. A planet starts at `PLANET_MIN_MASS_KG`, so few bodies are under it."""

HOSTING_TRANS_NEPTUNIAN_MIN_SNOW_LINES = 10.0
"""float: A small body in the cold zone farther than this many snow lines from its star is a trans-neptunian body to the
hosting gate (`planets.hosting_population`, GEN.761); nearer, a belt body. STAND-IN [P]: the Solar System's main belt lies at
about 1 snow line (2.2 to 3.3 AU against 2.7) and the Kuiper belt starts at Neptune's 30 AU, about 11; bracket 5 to 15."""

HOSTING_COLD_MAX_INCLINATION_DEG = 5.0
"""float: A trans-neptunian body under this inclination is `trans-neptunian-cold`, the others `trans-neptunian-hot` (the cut of
[R4207] behind the gate's binary fractions, 22 and 5.5 percent; GEN.761)."""

# Cap on the sampled binary orbital eccentricity for an S-type pair (see
# binary.WideBinaryPair.generate's thermal-distribution sampling).
# Wide binaries never tidally circularize the way the close/P-type pair
# does, and real wide pairs are broadly consistent with a "thermal"
# eccentricity distribution (f(e) = 2e) -- but this is capped short of the
# full [0, 1) thermal range at physical_constants.HOLMAN_WIEGERT_ECCENTRICITY_RANGE's
# own upper bound, since the [R1990] stability fit this
# eccentricity feeds isn't validated past there.
WIDE_BINARY_ECCENTRICITY_MAX = 0.8

# Asteroid Belt Configuration
ASTEROID_COMPONENTS = [
    "carbon", "silicon", "magnesium", "aluminum", "calcium",
    "sulfur", "phosphorus", "iron", "nickel",
    "iridium", "palladium", "platinum", "gold", "osmium", "ruthenium",
    "rhodium", "olivine", "pyroxene", "plagioclase feldspars", "kamacite",
    "taenite", "troilite", "schreibersite", "cohenite", "serpentine",
    "magnetite", "hematite", "chromite", "silicon carbide",
    # Rare earth element compounds
    "bastnasite", "monazite", "xenotime", "cerite", "gadolinite", "samarskite",
    "fergusonite", "euxenite",
    # Platinum-group metal compounds
    "osmiridium", "sperrylite", "cooperite", "braggite",
    "laurite", "vysotskite",
    # Naturally occurring radioactive material compounds
    "uraninite", "thorianite", "carnotite", "autunite", "brannerite",
    "torbernite", "coffinite",
    # Titanium and titanium compounds
    "titanium", "rutile", "ilmenite", "titanite", "perovskite",
    "brookite", "anatase",
    # Rock, crystal, and gem compounds
    "silicon dioxide", # Quartz, amethyst, citrine
    "aluminum oxide", # Corundum, ruby, sapphire
    "beryllium aluminum cyclosilicate", # Beryl, emerald, aquamarine
    "aluminum silicate fluoride hydroxide", # Topaz
    "magnesium aluminum oxide", # Spinel
    "zirconium silicate", # Zircon
    "borosilicate", # Tourmaline
    "potassium aluminum silicate", # Orthoclase
    "calcium carbonate", # Calcite, aragonite
    "sodium chloride", # Halite
    "calcium fluoride", # Fluorite
    "calcium fluorophosphate", # Apatite
    "hydrated copper aluminum phosphate", # Turquoise
    "copper carbonate hydroxide", # Malachite
    "almandine", # Iron aluminum silicate (garnet)
    "pyrope", # Magnesium aluminum silicate (garnet)
    "spessartine", # Manganese aluminum silicate (garnet)
    "grossular", # Calcium aluminum silicate (garnet)
    "muscovite", # Hydrated potassium aluminum silicate (mica)
    "biotite", # Iron magnesium potassium aluminum silicate (mica)
    "chrysoberyl", # Beryllium aluminum oxide
    # Solid Hydrocarbons (Polycyclic Aromatic Hydrocarbons)
    "naphthalene", "anthracene", "phenanthrene", "pyrene",
    "coronene", "fluoranthene"
]
"""
list: A comprehensive list of various components that can be found in asteroids.
This is a vocabulary of names the materials table resolves (a belt's or field's composition is drawn from asteroid taxa, GEN.442 and GEN.477).
"""

# --- The effect ledger (GEN.1465) ---
# The share of the largest source, under which a source is not written as its own ledger row but added to its (body, effect)
# summary row (every source is computed whatever this is; it limits storage only). A value under 1e-37 stores every source
# (a FLOAT cannot hold less); Boss can change it here, and the stored galaxy keeps the floor it was made with in the summary.
# Boss chose 0.1 percent (8:37 PM EST 11-08): the sources of light and UV that give a thousandth or more of the largest are stored. The five gravity
# effects (`effect_ledger.ON_DEMAND_EFFECTS`) ignore it: they store only the largest source and a summary and compute the rest on demand.
EFFECT_LEDGER_FLOOR = 1e-3

# --- Space Sector Generation Parameters ---

# The standard sector edge length, in whole parsecs: the galaxy grid's
# ring width, layer height and (near enough) slot arc, and the cube edge of
# a standalone sector. A design choice, not a physical constant. 4 pc
# (~13.05 ly, ~2,220 ly^3 of volume, ~6.3 systems at local density -- see
# `physical_constants.LOCAL_STELLAR_DENSITY_LY3`) puts the default Milky
# Way shape's one-star-per-sector edge at ~50,000 ly, the real disk's
# radius; see `docs/design/galaxy/galaxy-coordinate-system.md`, "Sector size".
DEFAULT_SECTOR_EDGE_PC = 4

# `DEFAULT_SECTOR_EDGE_PC` in light-years (~13.046), for the code that
# sizes sectors in light-years.
DEFAULT_SECTOR_EDGE_LY = DEFAULT_SECTOR_EDGE_PC * _physical_constants.AU_PER_PARSEC / _physical_constants.LY_TO_AU

# Maximum offset (on each axis) from dead-center when placing a sector's
# "home" system -- see `spaceSector.SpaceSector.add_home_system`.
DEFAULT_HOME_JITTER_LY = 1.0

# Retry cap for rejection-sampling a new system's random position against
# every existing system's minimum-separation requirement before giving up.
SECTOR_MAX_PLACEMENT_ATTEMPTS = 100

SECTOR_HILL_SEPARATION_SHARE = 0.05
"""float: The share of the two systems' summed galactic Hill radii that random placement keeps between them (GEN.1284, stand-in 6.192 SEP1 in 6.192, fitted to Gaia in GEN.1534). A galactic Hill
sphere (the Jacobi radius, a median 1.3 pc at the solar circle of the audit galaxy) is the edge of what a star can hold bound, and the real solar neighbourhood overlaps them freely:
in the Gaia DR3 sample within 25 pc (`datasets/gaia_nearby.py`, 958 systems within 15 pc, 0.074 systems per cubic parsec) 30 percent of the systems have a neighbour nearer than 1 pc and the
median nearest neighbour is 1.33 pc, which is what no exclusion at all gives (1.31 pc, 27 percent), while the old half of the sum (1.3 pc between two median systems) forbade every
neighbour under 1 pc and moved the median to 1.65 pc. `scripts/fit_sector_separation.py` places systems at that density by the galaxy's own rejection and compares the nearest-neighbour
distribution with the sample's: the Kolmogorov-Smirnov distance is inside the 95 percent band (0.044) for shares up to 0.075, 0.045 at 0.1 and past it from 0.15 (0.086 at 0.2, 0.38 at 0.5).
0.05 is the middle of the shares the data allow and keeps a mild exclusion; the nearby clustering of real wide pairs and moving groups is not reproduced by any share. Every sector keeps
every system it is asked for (GEN.1284 found 424 of 424 at the old half, and a smaller share has more room)."""

# --- Space Sector Growth Parameters (Poisson-disk placement) ---

# Candidate attempts tried around an active point (Bridson's Fast Poisson
# Disk Sampling active-list scheme -- "Fast Poisson Disk Sampling in
# Arbitrary Dimensions", SIGGRAPH 2007 sketch) before giving up on it and
# removing it from the active list -- see
# `spaceSector.SpaceSector.grow_from_seed`. This program's own tuning
# choice, not a physical constant; Bridson's own sketch uses k=30 for its
# 2D/3D examples, kept as-is here since nothing about this sector's scale
# (a handful to a few dozen systems) argues for a different value.
SECTOR_GROWTH_POISSON_DISK_K = 30

# Maximum number of "push away from whichever star turned out to be
# nearest" nudges `SpaceSector.grow_from_seed`'s fine-tuning step will try
# for a single candidate position before giving up on it (moving away from
# one violating neighbor can bring the candidate closer to a different one,
# so this can take more than one nudge to converge). This program's own
# tuning choice; the sector's realistic scale (a handful of systems) means
# this should converge in only one or two nudges the vast majority of the
# time, so this cap is generous headroom rather than an expected typical
# count.
SECTOR_GROWTH_FINE_TUNE_MAX_ITERATIONS = 20

# Floating-point slack, in light-years, below which a fine-tuning deficit
# (required separation minus actual distance) is treated as "resolved"
# rather than a real violation -- see
# `spaceSector.SpaceSector._fine_tune_position`. Without this, nudging a
# position to exactly its required distance can leave a residual
# floating-point error (sqrt/division noise) of a few parts in 1e-15, which
# would otherwise register as a still-positive deficit forever and nudge
# the same point back to the same place every remaining iteration instead
# of ever converging. A numerical-precision safety margin, not a physical
# or generation-design choice -- 1e-9 ly is still astronomically negligible
# next to any Hill-sphere-scale distance this module works with.
SECTOR_GROWTH_FLOATING_POINT_TOLERANCE_LY = 1e-9

# Roman-numeral Octant (see `spaceSector.classify_octant`) labels for the
# 8 sign-combinations of an (x, y, z) position relative to a sector's
# center -- displayed as "Octant" (not "Quadrant") specifically to stay
# distinct from planetgen/web/maps/galaxymap.py's own, unrelated galaxy-scale
# Quadrant concept (4 azimuthal regions spanning many sectors); see
# spaceSector.py's module docstring, "Named locations (octants)". NOT a
# universal mathematical standard -- unlike the 2D I-IV quadrant
# convention, there is no single authoritative numbering for 3D octants
# (Wikipedia's "Octant (solid geometry)" article recommends explicit
# sign-tuple notation instead, precisely because no such standard exists).
# This table adopts a
# commonly *taught* (not ISO-standardized) extension of the 2D pattern:
# octants with z >= 0 are numbered I-IV in the same counterclockwise sign
# pattern as the 2D quadrants, then z < 0 continues the same x/y pattern as
# V-VIII. Each tuple is (roman_numeral, x_is_non_negative,
# y_is_non_negative, z_is_non_negative); a coordinate of exactly 0.0 is
# treated as non-negative (an arbitrary but consistent tie-break).
SECTOR_OCTANT_LABELS = [
    ("I",    True,  True,  True),
    ("II",   False, True,  True),
    ("III",  False, False, True),
    ("IV",   True,  False, True),
    ("V",    True,  True,  False),
    ("VI",   False, True,  False),
    ("VII",  False, False, False),
    ("VIII", True,  False, False),
]

# Decimal places used when formatting a named location's magnitudes -- see
# `spaceSector.format_named_location`.
SECTOR_LOCATION_DECIMAL_PLACES = 2

# --- Display / Formatting Parameters ---
SCIENTIFIC_NOTATION_DECIMAL_PLACES = 2
ROUND_TEMPERATURE_NEAREST_HUNDRED = -2

# --- Star Generation Parameters ---
# The current age of the universe (~13.8 Gy, standard cosmological
# consensus) -- an absolute ceiling on any star's age: no star is older, however
# long its own track could keep it shining (an M dwarf's runs to trillions of years).
UNIVERSE_AGE_GY = 13.8
OLD_STAR_AGE_LIFESPAN_RATIO = 1/3
YOUNG_STAR_AGE_LIFESPAN_RATIO = 1/3
# The heavy-element mass fraction the lifetime's [Fe/H] is measured from:
# the proto-solar Z of the composition scale, [R0168] (stellar-
# composition.md D1). A solar mass lasts 10.2 Gy at it.
MS_LIFETIME_REFERENCE_Z = 0.0154
MS_LIFETIME_Z_RANGE = (1.0e-4, 0.03)
"""tuple: The metallicities (mass fraction of metals, Z) [R2055] fitted their formulae over (the
paper's abstract: 0.0001 to 0.03); `ms_lifetime.zeta` holds a star's to it (GEN.651)."""
# The spectral types hotter than O3, which the Pecaut and Mamajek sequence does not hold (GEN.943): the
# effective temperatures of O2, O1 and O0 (stand-ins, an extrapolation of the sequence's step of about 2,000 K a
# type to 5,000 K, the hot end of the observed O2 stars near 50,000 K, [R2915, R4592]).
HOT_O_SUBCLASS_TEMPERATURES_K = {0: 60000.0, 1: 55000.0, 2: 50000.0}
# A main-sequence star this far below the luminosity of a solar-metallicity dwarf of its temperature (log10 of the
# luminosity) is a subdwarf, Yerkes VI (GEN.943). Subdwarfs lie one to two magnitudes below the dwarf sequence in
# visual magnitude ([R1582]; Yerkes/MK class sd); in bolometric terms the model's metal-poor stars are 0.4 dex dimmer
# (F and G), 0.6 (K) and 1.0 (M) at [Fe/H] -1.5, while a solar-metallicity M dwarf of the model sits 0.17 dex under the
# sequence (95 percent within 0.23), so 0.3 labels the first and not the second.
SUBDWARF_LUMINOSITY_DEFICIT_DEX = 0.3
# A subdwarf is a metal-poor dwarf (GEN.1635): the sd classes of M dwarfs are [Fe/H] about -0.5 to -1 (sdM), -1 to -1.5 (esdM) and
# lower (usdM) [R1582]. The model's M dwarfs are under-luminous at their temperature already from [Fe/H] -0.1 (0.3 to 0.5 dex at -0.2, the
# red dwarfs of the thin disk), so the deficit alone labelled 13 of 270 ordinary M dwarfs Subdwarf; a star is labelled VI only at or
# below this birth [Fe/H] as well.
SUBDWARF_MAX_FE_H = -0.5
# The coronal wind of a cool dwarf (GEN.1625, `physics.stellar_wind.coronal_mass_loss_solar`). The mass loss of an A to K dwarf per unit surface area rises with its
# X-ray surface flux to the 1.29 power [R5303] (1.34 +- 0.18 in [R5304]; the fit holds below an X-ray flux of 1e6 erg/cm^2/s, the "dividing line"
# above which the winds measured are weak [R5303]), so the flux is held at the line. The measured winds of M dwarfs do not follow their flux (two orders of
# magnitude of scatter at one flux, [R5302]); their mass loss per unit area, in the Sun's, is the median of the six single M dwarfs of its Table 3 that have
# a value (0.37, 0.86, 2.3, 4.3, 9.8 and 275 from GJ 436, GJ 205, GJ 887, GJ 173, EV Lac and YZ CMi: mass loss over the squared radius).
CORONAL_WIND_X_RAY_EXPONENT = 1.29
CORONAL_WIND_X_RAY_FLUX_CAP_ERG_CM2_S = 1.0e6
M_DWARF_WIND_PER_AREA_SOLAR = 3.3
# A forced star type (GEN.941, generation/forced_star.py) is a star the model
# makes. A subdwarf (Yerkes VI) is a main-sequence star under-luminous for its
# temperature (SUBDWARF_LUMINOSITY_DEFICIT_DEX), which a metal-poor star of the
# halo is: [R1582] define the sd classes as metal-poor dwarfs, [Fe/H] below
# about -1; the range runs to the halo's lower edge. For the hot letters it is
# also a hot horizontal-branch star (sdB and sdO stars are helium-burning cores,
# [R1875]) from SUBDWARF_HOT_MIN_TEMPERATURE_K, the extreme horizontal
# branch's floor (HORIZONTAL_BRANCH_COLOUR_TEMPERATURE_RANGE_K).
SUBDWARF_FE_H_RANGE = (-2.0, -1.0)
SUBDWARF_HOT_MIN_TEMPERATURE_K = 20000.0
# The scan the forced-type table is built from: masses log-spaced across the
# mass function, and per mass the ages of the main sequence, of the stretch
# after it and the white dwarf cooling (log-spaced), each count a resolution of
# the scan, not a physical value. A cell is jittered by up to half its size
# before the star is evolved, tried FORCED_STAR_JITTER_TRIES times before the
# cell's own star is taken. A type the model never makes takes the nearest
# model star of its Yerkes class by temperature, among those within
# FORCED_STAR_NEAREST_SLACK (in ln T) of the nearest. The mass steps must be
# finer than a spectral subclass is wide in mass: a G2 dwarf is 50 K wide, 2
# percent in mass, and at 140 steps (5 percent) one grid mass or the other
# held all of the type, by where its track crossed the bin (GEN.1623: the
# cooler birth-label tracks moved the whole of G2 to the young cells, a median
# age of 1.6 Gyr and a Sun 12 percent too faint, instead of 7 Gyr); at 420 the
# median age and the mean luminosity of G2 agree before and after that change.
FORCED_STAR_MASS_STEPS = 420
FORCED_STAR_AGE_STEPS = (60, 300, 80)
FORCED_STAR_JITTER_TRIES = 40
FORCED_STAR_NEAREST_SLACK = 0.03

# Real stellar-multiplicity surveys consistently find binary/multiple
# companionship rising with primary mass, not a single flat rate: low-mass
# M dwarfs are the *least* likely to have a companion, while the most
# massive O stars are very nearly certain to. Keyed by spectral letter
# (`Star.type[0]`) the same way SPECTRAL_PROBABILITIES_NORMAL above is,
# and used the same way when `SystemConfig.BINARY_SYSTEM` is left at its
# default `None` -- see `StarSystem._companion`. Anchor
# points, in solar-mass order:
#   M: 0.26  -- [R1175] (Annual Review of Astronomy and
#               Astrophysics 51:269-310), low-mass-star multiplicity
#               fraction 26 +/- 3%.
#   G: 0.44  -- [R3646] (ApJS 190:1), solar-type (F6-K3)
#               multiplicity fraction 46% (Duchene & Kraus's own review
#               cites this population as 44 +/- 2%; G anchors the middle
#               of that same F/G/K grouping here).
#   F, K: 0.47/0.40 -- interpolated either side of the G anchor along the
#               same "solar-type" grouping (F/G/K aren't broken out
#               separately in the literature above), consistent with the
#               broader monotonic-with-mass trend every other anchor here
#               shows.
#   A, B: 0.55/0.65 -- [R1175] describe intermediate-mass
#               (A/B) multiplicity as ">=50%"; split across the two
#               letters along the same mass trend, both comfortably at or
#               above that floor. [R3108: Table 13] puts the
#               A / late-B bin (2 to 5 solar masses) at 0.59 +/- 0.11, so the
#               letter's 0.65 stands for late B (9 to 16 and 5 to 9 solar
#               masses are the two rows below).
#   B-mid, B-early: 0.76/0.84 -- Table 13's mid-B (5 to 9 solar masses) and
#               early-B (9 to 16 solar masses) single-star fractions, 0.24
#               and 0.16 (`MULTIPLICITY_BY_PRIMARY_MASS_BIN`), taken from
#               the primary's birth mass (GEN.449).
#   O: 0.90  -- [R3108] (ApJS 230:15) revise O-star
#               multiplicity up to 94 +/- 14%; kept just under certainty
#               given that real uncertainty rather than treating O stars
#               as *always* binary.
MULTIPLICITY_BY_PRIMARY_MASS_BIN = {
    "solar": {"masses": (0.8, 1.2), "multiplicity": 0.50, "close": 0.15, "single": 0.60, "binary": 0.30, "multiple": 0.10},
    "A / late B": {"masses": (2.0, 5.0), "multiplicity": 0.84, "close": 0.37, "single": 0.41, "binary": 0.37, "multiple": 0.22},
    "mid B": {"masses": (5.0, 9.0), "multiplicity": 1.3, "close": 0.63, "single": 0.24, "binary": 0.36, "multiple": 0.40},
    "early B": {"masses": (9.0, 16.0), "multiplicity": 1.6, "close": 0.8, "single": 0.16, "binary": 0.32, "multiple": 0.52},
    "O": {"masses": (16.0, 40.0), "multiplicity": 2.1, "close": 1.0, "single": 0.06, "binary": 0.21, "multiple": 0.73},
}
"""dict: [R3108: Table 13], multiplicity statistics after correction for selection effects,
by primary mass bin (solar masses). `multiplicity`: companions per primary with q above 0.1; `close`: companions
per primary inside log P (days) 3.7; `single`, `binary`, `multiple`: the fractions of primaries with no companion, one,
and two or more (triples and quadruples). The chance of a companion is 1 - `single`. The rows of
`generation.phenomena.hosts.STAR_COUNT_PROBABILITIES` for mid and early B stars are rederived from these (GEN.449)."""

# --- Star population model (stellarEvolution.py) ---
# A random star is drawn as physics, not from a letter table: a mass from
# the initial mass function, an age from the star-formation history, and
# the star's present state (main sequence, subgiant, giant, supergiant or
# white dwarf) from how far that age is into its own lifetime. Its letter,
# subclass and Yerkes class follow from the resulting temperature and
# luminosity. SPECTRAL_PROBABILITIES_NORMAL above is kept as the census the
# model is tested against, not as a draw.

# The single-star initial mass function (GEN.927): [R0705], PASP 115:763, Table 2, the Galactic disk, individual stars:
# a log-normal in log mass below 1 Msun and a power law above it, joined continuously. All four are recalled, not read in the
# paper (tier Confident Unverified; docs/design/galaxy/stellar-mass-function.md). The center is the published 0.079 nudged to 0.092 (GEN.922, level L1).
IMF_BELL_CENTER_SOL = 0.092
"""float: The solar mass at which the log-normal part of the single-star mass function peaks per logarithm of mass (Chabrier
2003, disk, individual stars: `m_c` = 0.079, +0.021 and -0.016 as the paper's Eq. 17 states it, so 0.063 to 0.100). GEN.922 sets it to 0.092
(registered stand-in MF1, tweak level L1, inside the paper's own uncertainty): at 0.079 the primaries of 0.6 to 0.8 solar masses were 7.1 percent of
those of 0.08 to 0.8, under the 7.3 percent floor of the system function's band, and no companion count (x0.5 to x3) or mass-ratio law moves that bin by more than 0.5 point;
the systems' own function, 0.22, is derived here, not set."""
IMF_BELL_WIDTH_DEX = 0.69
"""float: The width of that log-normal in dex of mass ([R0705]: `sigma` = 0.69)."""
IMF_BELL_TOP_SOL = 1.0
"""float: The mass at which the log-normal gives way to the power law above it ([R0705]: 1 solar mass)."""
IMF_HIGH_SLOPE = 2.3
"""float: The power law above `IMF_BELL_TOP_SOL`, `dN/dM ~ M^-2.3` ([R0705]: `x` = 1.3 per logarithm of mass; [R2498]:
2.3 above 0.5). A birth function: the steeper 2.7 of the field [R2499] counts stars still alive and
is what the disk history reproduces from this and the ages (docs/design/galaxy/stellar-mass-function.md)."""
IMF_NODE_SPACING_DEX = 0.05
"""float: The spacing of the nodes the log-normal is cut into, each pair joined by a power law through the function at both
(the function is kept as a continuous piecewise power law, `physics/imf.py`); at 0.05 dex the chord is within 0.07% of
the log-normal."""


def _bell_rows():
    """`(breaks, slopes)` of the log-normal below `IMF_BELL_TOP_SOL` cut into power-law segments at `IMF_NODE_SPACING_DEX`
    (a segment's slope is the chord of `ln dN/dM` against `ln M` between its nodes), then the high power law up to 150 Msun."""
    low = _boundaries.sol("hydrogen_burning_limit")
    cells = int(_math.ceil(_math.log10(IMF_BELL_TOP_SOL / low) / IMF_NODE_SPACING_DEX))
    breaks = [low * (IMF_BELL_TOP_SOL / low) ** (i / cells) for i in range(cells + 1)]

    def log_density(mass):
        return -(_math.log10(mass) - _math.log10(IMF_BELL_CENTER_SOL)) ** 2 / (2.0 * IMF_BELL_WIDTH_DEX ** 2) - _math.log(mass)

    slopes = [-(log_density(b) - log_density(a)) / _math.log(b / a) for a, b in zip(breaks, breaks[1:])]
    return tuple(breaks) + (150.0,), tuple(slopes) + (IMF_HIGH_SLOPE,)


IMF_BREAKS_SOL, IMF_SLOPES = _bell_rows()
"""tuple: The segment edges (solar masses) and each segment's `alpha` (`dN/dM ~ M^-alpha`) of the single-star function."""

# The default star-formation history: ages uniform over the thin disk's
# 0-10 Gy. Population-dependent ages by position come on top of this (the
# sector fill passes an age instead of letting the star draw one).
STAR_FORMATION_AGE_RANGE_GY = (0.0, 10.0)

# Post-main-sequence phases (physics/post_main_sequence.py, GEN.935). The main-sequence lifetime is
# physics/ms_lifetime.py's. A star lighter than HELIUM_FLASH_MASS_SOL burns helium in its core after the red giant branch
# (the horizontal branch) and then climbs the asymptotic giant branch before it becomes a white dwarf (GEN.286). For it
# the subgiant phase ends at, and the red giant branch ends at, the times of physics/giant_branch.py (GEN.502, Hurley,
# [R2055]: 1.05 and 1.12 of the main-sequence lifetime at a solar mass, from the core-mass-luminosity
# relation of the branch), and HORIZONTAL_BRANCH_DURATION_GY and AGB_MS_FRACTION are added for it. A star from
# HELIUM_FLASH_MASS_SOL up to SUPERGIANT_MIN_MASS_SOL has the same two times (0.6 and 1.2% of the main-sequence
# lifetime at 3 solar masses), then burns helium in its core and climbs the asymptotic giant branch for as long as the
# MIST track [R0773] does, as a share of the main-sequence lifetime (24% and 2% at 3 solar masses, 14% and 1%
# at 5); a star of SUPERGIANT_MIN_MASS_SOL or more has one supergiant phase as long as the MIST track's, from the end
# of the main sequence to the end of core helium burning (about 11% at 15 solar masses). The luminosity, temperature and
# radius in every phase are the MIST track's. [V]
HELIUM_FLASH_MASS_SOL = 2.2
# Core helium burning lasts the same 100 Myr in every star that ignites it in a
# flash, since the degenerate core is about 0.5 solar masses whatever the star's
# mass ([R3879], the 1.44 +- 0.06 horizontal-branch stars to each red
# giant brighter than the branch in globular clusters, against the 69 Myr the
# giant branch of physics/giant_branch.py spends there) [R].
HORIZONTAL_BRANCH_DURATION_GY = 0.100
AGB_MS_FRACTION = 0.002

# Stars at or above this initial mass end as supergiants and then neutron
# stars or black holes (core collapse); below it, as giants and white dwarfs.
SUPERGIANT_MIN_MASS_SOL = _boundaries.sol("core_collapse_limit")
# Giants at or above this initial mass are bright giants (II), not III.
BRIGHT_GIANT_MIN_MASS_SOL = 4.0
# A giant or supergiant on its track is a classical Cepheid inside the instability strip (a luminous star between a red
# edge near 5,000 K and a blue edge near 7,000 K), at least this luminous (the shortest-period classical Cepheids,
# about one day, are M_V near -2, a few hundred to a thousand Lsun) and born with at most this mass (classical Cepheids
# are 3 to 13 solar masses; the yellow stars of 20 to 45 are supergiants and hypergiants, not pulsators of that kind)
# [R, recalled, unconfirmed: the instability strip; the star class audit of
# 2026-10-29 section 1, H1]. The horizontal branch's own RR Lyrae stars have their colour
# (HORIZONTAL_BRANCH_COLOUR_TEMPERATURE_RANGE_K).
CEPHEID_TEMPERATURE_RANGE_K = (5000.0, 7000.0)
CEPHEID_MIN_LUMINOSITY_SOL = 500.0
CEPHEID_MAX_INITIAL_MASS_SOL = 13.0
# The mass a star has lost by a point on its track (GEN.940). MIST ([R0773], section 3.7.1) takes Reimers
# mass loss on the red giant branch with eta_R = 0.1, tuned to the white dwarf initial-final mass relation, and a star
# that loses that little is 0.954 solar masses at the tip from 1; globular clusters want a horizontal branch of 0.55 to
# 0.7. [R2980] fit eta_R = 0.477 +- 0.070 to the horizontal-branch morphology of 22
# clusters, so the loss of the first ascent is the track's times their eta over MIST's. Above SUPERGIANT_MIN_MASS_SOL the
# track's winds (Vink et al., Nugis and Lamers) are kept as they are.
RED_GIANT_BRANCH_REIMERS_ETA = 0.477
MIST_REIMERS_ETA = 0.1
# The horizontal branch (core helium burning): one luminosity range, whatever
# the colour; the colour (temperature) is drawn from [Fe/H] and age
# (HORIZONTAL_BRANCH_COLOURS below). Red clump and red horizontal-branch stars
# are the metal-rich, RR Lyrae the middle, blue horizontal-branch the
# metal-poor and extreme horizontal-branch (hot subdwarfs) a few percent of
# old stars (docs/design/galaxy/realistic-galactic-core.md 5.3) [R, recalled, unconfirmed:
# [R0686, R2619]]. The luminosity is the RR Lyrae
# level, 36 to 47 Lsun (M_V 0.56 to 0.80 at [Fe/H] -1.6, [R0686]) and the red clump's 30 to 40 [P, stellar tables check]; a hot
# subdwarf is dimmer, 10 to 40 Lsun, and skips the AGB, which is not modelled
# (a few percent of old stars). The strip is 6,100 to 7,500 K (blue edge 7,400
# to 7,600 K, red edge 6,100 to 6,250 K); red horizontal-branch stars fill the
# 4,600 to 6,100 K below it; 20,000 K is the usual extreme boundary [P].
HORIZONTAL_BRANCH_LUMINOSITY_RANGE_SOL = (35.0, 50.0)
CLUSTER_BRIGHT_FLOOR_SOL = HORIZONTAL_BRANCH_LUMINOSITY_RANGE_SOL[0]
"""float: The luminosity floor of a globular cluster's own pre-placed stars, solar luminosities (GEN.161): the faint edge of the horizontal branch, 35. The
scatter's floor (18,000 by default) would leave every cluster entirely to its sectors' fill, which is 1e5 to 6e5 systems a sector; a floor at the horizontal branch places each
cluster's giants and its whole horizontal branch (about 150 giants and as many branch stars in a 2e5 solar mass cluster) at plan time for the cost of a few hundred rows,
and the fill takes them off its count and caps its own stars under it. Applies to the `cluster` population in a pass that has no upper limit and no mass range
(`star_population.population_floor`); no cluster star is brighter than the floor of a white dwarf (the oldest cluster's white dwarfs are far fainter than 35).
[Stand-in 6.336 HB1, tier T9, tweak L0]"""
HORIZONTAL_BRANCH_COLOUR_TEMPERATURE_RANGE_K = {
    "red": (4600.0, 6100.0), "rr-lyrae": (6100.0, 7500.0),
    "blue": (7500.0, 20000.0), "extreme": (20000.0, 35000.0),
}
# Colour shares (blue, RR Lyrae, red, extreme) at [Fe/H] anchors, linear
# between them and held beyond the ends: nearly all blue at -2.2, a mix at
# -1.5 (the intermediate halo), nearly all red above -0.5. The anchors are on
# the [R4909] scale, the one the 57 globular clusters of Salaris et
# al. 2004, table 2, are listed on: their mean HB type, (blue - red) / all, is
# +0.75 at -2.2, +0.50 at -1.5 and -0.92 at -0.7 (the [R0665]
# scale, 0.2 dex higher at -1.5, gives +0.72 there). The RR Lyrae and extreme
# shares and the -0.1 row are unverified [R].
HORIZONTAL_BRANCH_COLOURS = (
    (-2.2, (0.82, 0.07, 0.02, 0.09)),
    (-1.5, (0.55, 0.25, 0.13, 0.07)),
    (-0.7, (0.06, 0.06, 0.86, 0.02)),
    (-0.1, (0.0, 0.0, 0.98, 0.02)),
)
# The second parameter: a younger population has a redder branch, as if its
# [Fe/H] were higher by this many dex for each Gy it is younger than the
# reference age. No published figure was found; the papers imply 0.12 to 0.23
# dex per Gy indirectly ([R2620], 2001; [R0686]) [R].
HORIZONTAL_BRANCH_AGE_SHIFT_DEX_PER_GY = 0.1
HORIZONTAL_BRANCH_REFERENCE_AGE_GY = 12.0
# Supergiant Yerkes class by luminosity (Lsun, lowest first): below the
# first threshold IB, then IAB, IA, and 0 (hypergiant) at the top.
SUPERGIANT_YERKES_THRESHOLDS_SOL = {"IAB": 10000.0, "IA": 50000.0, "0": 500000.0}

# Wolf-Rayet stars (GEN.243, docs/design/galaxy/intergalactic-and-halo-contents.md 5.11): a very massive star
# stripped to its hot helium core in the last stretch of its life, in place of the end of its supergiant phase.
WR_MIN_INITIAL_MASS_SOL = 25.0
"""float: The least initial mass of a star that ends as a Wolf-Rayet star at the Sun's metallicity, solar masses
(the Galactic Wolf-Rayet census against the Galactic birth rate gives about 25 [R]; the count check in
`tests/test_wolf_rayet.py` is the test of it)."""
WR_THRESHOLD_METALLICITY_EXPONENT = 0.5
"""float: The threshold rises as Z^-0.5: the winds that strip the star weaken with metals [R], so 25 solar masses at
the Sun's metallicity is 35 at half and 56 at a fifth of it [I]."""
WR_BINARY_MIN_RATIO = 0.72
"""float: The least initial mass at which a close companion can strip a star into a Wolf-Rayet star, as a share of `WR_MIN_INITIAL_MASS_SOL` (the single-star threshold): 18 against 25 solar masses
at the Sun's metallicity, the least initial mass whose stripped helium star is as massive as a Wolf-Rayet spectrum needs (7.5 solar masses; [R4051: Table 1], section 3.2). The same metallicity law as
the single-star threshold carries it up (18, 24 and 37 solar masses at the Galaxy, the LMC and the SMC are close to it). Stand-in 6.184 WB1, tier T1, tweak level L0."""
WR_STRIPPING_FRACTION = 0.33
"""float: The share of stars in the band between the binary and single-star thresholds that a companion strips into a Wolf-Rayet star: the share of massive stars that exchange mass in a way that
removes the envelope, 0.33 ([R4051] section 5, below its Eq. 4, quoting the observed interacting fraction). Stand-in 6.184 WB2, tier T2, tweak level L0."""
WR_PHASE_MYR = 0.3
"""float: How long a Wolf-Rayet star stays one, Myr (the last stretch of its life) [R]."""
WR_MAX_SUPERGIANT_SHARE = 0.5
"""float: The phase never takes more than this share of the supergiant window it replaces, so the heaviest stars,
whose whole post-main-sequence life is short, still pass through a supergiant phase first."""
WR_SUBTYPE_PHASE_SHARES = (("WN", 0.6), ("WC", 0.3), ("WO", 0.1))
"""tuple: The subtype by the share of the phase gone: nitrogen-rich first, then carbon-rich, then the oxygen-rich last
tenth (only for stars of `WO_MIN_INITIAL_MASS_SOL` or more; lighter ones stay WC to the end)."""
WO_MIN_INITIAL_MASS_SOL = 40.0
"""float: The least initial mass that reaches the oxygen-rich WO stage [I]."""
WR_TEMPERATURE_RANGE_K = {"WN": (30000.0, 100000.0), "WC": (40000.0, 120000.0), "WO": (150000.0, 200000.0)}
"""dict: The effective temperature of each subtype, K, drawn uniformly: the whole 30,000 to 200,000 K of the design
note, split by subtype [R, I]."""
WR_SUBCLASS_RANGE = {"WN": (2, 9), "WC": (4, 9), "WO": (1, 4)}
"""dict: The subclass numbers of each subtype, hottest first (WN2 to WN9, WC4 to WC9, WO1 to WO4)."""
WR_LUMINOSITY_RANGE_SOL = (1.0e5, 3.0e6)
"""tuple: The range of the luminosity of a Wolf-Rayet star, solar luminosities: the helium-star relation of its present mass
(`wolf_rayet.state`, GEN.939) cut at both ends. It was 1e5 to 1e6 for a star of any mass; a present mass of 40 gives
2e6 [R]."""
WR_COMPANION_CHANCE = {"WN": 0.52, "WC": 0.90, "WO": 0.90}
"""dict: The share of Wolf-Rayet stars with a companion, by subtype (Dsilva et al., a spectroscopic multiplicity survey of
Galactic Wolf-Rayet stars: 52% of WN, 96% of WC, capped at 0.9 as in the phenomena catalogue; WO takes WC's)."""

# The mass range the MIST main-sequence grid holds (GEN.652): a mass outside it is carried out with the power laws at
# its edge (`physics/main_sequence.py`). The generator's own piecewise luminosity and radius laws that stood here are
# gone: a main-sequence star's luminosity, temperature and radius are the MIST row of its mass, age and [Fe/H].
MAIN_SEQUENCE_GRID_MASS_RANGE_SOL = (0.1, 240.0)
# The "map luminosity" relation (GEN.200): the luminosity a main-sequence star
# of a given mass would have, used to rank a faint but massive object (a
# neutron star, a black hole) for the Galaxy Map by the star of its mass
# (Astronomy Notes, "Mass-Luminosity Relation Explained"; Varsity Tutors,
# "Stellar Mass & Lifetime"). The star generators no longer
# read a piecewise law (GEN.652); this is the map's alone, with Boss's table's constants and
# breaks (1.5 M^3.5 from 2 to 20 Msun, not 1.4 M^3.5 to 55), and above 20 Msun
# L is proportional to M, its coefficient fixed by continuity with the band
# below (1.5 * 20^2.5, about 2,683 Lsun per Msun). So 20 Msun is about
# 53,700 Lsun and a 4 million Msun black hole about 1e10 Lsun.
MAP_MASS_LUMINOSITY_PIECES = (
    {"max_mass_sol": 0.43, "coeff": 0.23, "exponent": 2.3},
    {"max_mass_sol": 2.0, "coeff": 1.0, "exponent": 4.0},
    {"max_mass_sol": 20.0, "coeff": 1.5, "exponent": 3.5},
    {"max_mass_sol": None, "coeff": 1.5 * 20.0 ** 2.5, "exponent": 1.0},
)
# MAP.208: a black hole, neutron star or quasar is drawn on the maps as bright
# as a star of its mass (map_luminosity_sol), a black hole this share of it
# (a little dimmer, so its purple does not out-shine a star); an object with no
# mass on record is drawn as a star of this mass.
BLACK_HOLE_MAP_BRIGHTNESS = 0.8
MASSLESS_MARKER_MASS_SOL = 1.0
# The Sun's effective temperature (IAU 2015 nominal), anchoring
# Stefan-Boltzmann in solar units: T = T_sun * (L / R^2)^(1/4).
SUN_EFFECTIVE_TEMPERATURE_K = _physical_constants.SOLAR_TEMPERATURE_K

# White dwarfs: final mass from the initial-final mass relation of
# [R0961], ApJ 866:21 [R0961], the MIST-based fit, equations 4 to 6, read; luminosity from Mestel
# cooling, L = WD_COOLING_L0 * (M/0.6) * t_cool^-1.4 (Lsun, t_cool in Gy), clamped.
WD_IFMR_PIECES = (
    (0.83, 2.85, 0.080, 0.489),
    (2.85, 3.60, 0.187, 0.184),
    (3.60, 7.20, 0.107, 0.471),
)
"""tuple: The white dwarf initial-final mass relation, `(low, high, slope, intercept)` per piece: the final mass is
`intercept + slope * M_i` solar masses for an initial mass between `low` and `high` ([R0961], equations 4, 5
and 6, the fit to the MIST tracks; the pieces join at 2.85 and 3.60). The first piece is carried down to the lightest
progenitor (`WHITE_DWARF_PROGENITOR_SOL`) and the last up to the core collapse limit. Verified (read in the paper); one
relation, read by the star model, the member draw, the disk history and `mass_loss`. The relation of [R2230]
the generator used before runs 0.04 to 0.06 under it, and the disk history's, 0.1 to 0.16 under at 5 to 7
solar masses (the audit of the star classes, M2)."""
WD_MASS_RANGE_SOL = (0.5, 1.35)
WD_COOLING_L0_SOL = 1.0e-3
WD_COOLING_EXPONENT = -1.4
WD_LUMINOSITY_RANGE_SOL = (1.0e-5, 50.0)
WD_MIN_COOLING_AGE_GY = 1.0e-4

# `+large_star` draws from the same model with the IMF truncated below
# this mass, and an age inside the star's own lifetime so it's still alive.
LARGE_STAR_MIN_MASS_SOL = 1.4

# A random primary that has already collapsed (a neutron star or black
# hole) is redrawn: isolated remnants are generated as phenomena, so their
# rates stay in one place. Caps the redraws.
STAR_MODEL_MAX_REDRAWS = 1000

# Planets by the star's age and history. A star that still holds its own disk
# (its age under its own dispersal time, GEN.1551) holds no planets and no belts
# yet (GEN.1552); no habitable-class world is
# drawn around a star younger than LIFE_MIN_STAR_AGE_GY (a crust and
# oceans take ~0.1 Gy). A giant engulfs planets inside
# GIANT_ENGULFMENT_RADIUS_FACTOR times its present radius (tidal capture
# reaches a few stellar radii), and a white dwarf's progenitor, on its
# asymptotic giant branch, engulfed or drove off everything inside
# the distance a lookup through WD_ENGULFMENT_POINTS_AU gives for a progenitor
# of M solar masses (GEN.1012, GM1/GM2: the three Jovian-planet points of
# [R3225: Figure 7], with their Zahn tides:
# 2.7 AU for a solar-mass star, 3.8 AU at 2.5 and 10 AU at 5; straight lines
# between them, the last slope carried on to 8). A white dwarf without a
# model progenitor mass (a forced type, a planetary nebula's central star)
# takes the mass that leaves it
# (WHITE_DWARF_REMNANT_MASS_SOL inverted), kept inside
# WD_PROGENITOR_MASS_RANGE_SOL: nothing under a solar mass has had time to
# become one, and above 8 the relation hands over to neutron stars.
LIFE_MIN_STAR_AGE_GY = 0.1
GIANT_ENGULFMENT_RADIUS_FACTOR = 2.0
WD_ENGULFMENT_POINTS_AU = ((1.0, 2.7), (2.5, 3.8), (5.0, 10.0))
"""tuple: `(progenitor solar masses, AU)` points of the engulfment radius, [R3225] (Jovian planets). Source tier T3, tweak level L1 (GM1, GM2)."""
WD_PROGENITOR_MASS_RANGE_SOL = (1.0, _boundaries.sol("core_collapse_limit"))

# The helium-core white dwarf of a close binary (GEN.996, `physics/helium_core_white_dwarf.py`): a low-mass giant that fills
# its Roche lobe on the red giant branch loses its envelope with the helium core it had then, so the white dwarf is the core,
# 0.18 to 0.45 solar masses, and not the 0.55 or more the single-star relation gives.
HELIUM_FLASH_CORE_MASS_SOL = 0.45
"""float: The helium core mass at which a low-mass giant ignites helium with a flash (about 0.45 for all stars under 2.3 solar
masses; Tauris and van [R5079], section 16.2 of the review `astro-ph/0303456`). A star that loses its envelope with a
core under it leaves a helium white dwarf. Source tier T1, tweak level L0 (HC1)."""
HELIUM_CORE_PROGENITOR_MAX_SOL = 2.3
"""float: The heaviest star whose helium core is degenerate on the red giant branch (and so follows the core mass and radius
relation); a heavier star ignites helium quietly and leaves a carbon-oxygen white dwarf. Source tier T1, tweak level L0 (HC1)."""
HELIUM_CORE_MIN_MASS_SOL = 0.18
"""float: The lightest core the core mass and radius relation is used for ([R5078] fit the white dwarf mass and
orbital period for 0.18 to 0.45 solar masses; below it the giant is a subgiant and the relation is not the Rappaport one). A
pair that fills its lobe earlier than that is a contact or Algol pair (`classify_pair`), not a helium white dwarf. Source tier
T2, tweak level L1 (HC3)."""
GIANT_RADIUS_BY_CORE_MASS_RSUN = ((3.0, 3300.0), (1.699, 5500.0))
"""tuple: `(-log10 Z, R0)` points of the constant of [R5071]'s red giant radius, `R = R0 Mc^4.5 / (1 + 4 Mc^4) +
0.5` solar radii for a core of `Mc` solar masses: 5500 at Z 0.02 (Population I) and 3300 at Z 0.001 (Population II), read second
hand in Tauris and van [R5079] (the review `astro-ph/0303456`), [R5080] (`1203.3439`) and Li et al. 2024
(`2410.14151`). Between them the constant is straight in log Z (HC2) and held beyond. Source tier T2, tweak level L0 (HC2)."""

# A planetary nebula's central star is a close pair in PLANETARY_NEBULA_COMPANION_CHANCE of nebulae (a post-common-envelope
# pair); such a pair still inside its ejecta holds a circumbinary disk and no planets (GEN.318, design note 1.3). A white
# dwarf at least this hot (the coolest central star type, B0VII) belongs to such a pair; the disk's mass is a stand-in
# bracket, the two figures the note gives (a disk approaching 0.1 solar masses can trigger the streaming instability, one of 0.01
# cannot), and its outer edge the young stars' range, since these disks look like young protoplanetary ones.
PLANETARY_NEBULA_CENTRAL_MIN_TEMPERATURE_K = 30000.0
POST_AGB_DISK_MASS_RANGE_SOLAR = (0.01, 0.1)

# The pre-main-sequence state (GEN.242, GEN.529, physics/pre_main_sequence.py).
# A star below PRE_MAIN_SEQUENCE_MAX_MASS_SOL younger than its contraction time
# is a protostar (Class 0 and I, under PROTOSTAR_MAX_AGE_YR) or a
# pre-main-sequence star (Class II and III), however old that time is: the
# track takes 0.1 solar masses about a billion years, and a red dwarf still
# shrinking at 100 Myr keeps its pre-main-sequence class. The track is
# derived: a convective star (polytrope n = 3/2) holds 3/7 G M^2 / R of
# energy and a radiative one (n = 3) 3/4 G M^2 / R, it shrinks at the
# luminosity it radiates, and on its Hayashi line (convective) the effective
# temperature stays put, so R^-3 grows in step with time. Three numbers are
# read from the published tracks, not recalled (GEN.529): Baraffe, Homeier,
# [R0254] (A&A 577, A42, [R0254], the BHAC15 tracks
# table at perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir, solar metallicity,
# 0.1 to 1.4 solar masses, from 0.5 Myr) [V]. The Hayashi temperature is the
# effective temperature at 1 Myr, 4357 K at one solar mass and rising as
# m^0.1815 (18 masses, rms 0.004 dex); the birthline radius is the radius at
# the table's first age, 3.19 solar radii at one solar mass and rising as
# m^0.4335 (rms 0.03 dex); both are extended past 1.4 solar masses by their
# power law. The energy factor is the one number the table fixes only through
# its end: contraction alone, at the luminosity the star radiates, is too
# quick, and deuterium burning and the heat of the interior pay for part of
# the light, so the time is stretched by 2.0, the value at which the model
# reaches the main sequence at the age the table's radius settles to within
# 2% of its minimum, rms 0.12 dex over the 7 masses of the test (every one within
# 0.19 dex; 3.0 before GEN.652, when the model ended on the generator's own,
# brighter and larger main sequence). The model now ends on the MIST main
# sequence's first row at the star's mass and [Fe/H] (`physics/main_sequence.py`,
# GEN.652), the same table the star's own record reads, so the track and the star
# it becomes agree. At 1 to 10 Myr the luminosity is within 0.25 dex of the table up
# to 0.3 solar masses and up to 0.35 dex too bright from 0.5 to 1.4, where the
# derived Hayashi phase falls more slowly than the table's.
PRE_MAIN_SEQUENCE_MAX_MASS_SOL = _boundaries.sol("core_collapse_limit")
# No star contracts longer than this: the radius of the lightest star (0.074 solar masses, the hydrogen-burning limit at solar
# metallicity, GEN.936) settles in 0.94 Gyr (BHAC15, GEN.1174; MIST's nuclear arrival of such a star would be 4 Gyr or more). A shortcut for the
# old stars, which are nearly all of them; the test checks it against the track.
PRE_MAIN_SEQUENCE_LONGEST_YR = 1.1e9
PROTOSTAR_MAX_AGE_YR = 0.5e6
HAYASHI_TEMPERATURE_1_SOL_K = 4357.0
HAYASHI_TEMPERATURE_MASS_EXPONENT = 0.1815
BIRTHLINE_RADIUS_1_SOL_RSUN = 3.187
BIRTHLINE_RADIUS_MASS_EXPONENT = 0.4335
CONVECTIVE_BINDING_COEFFICIENT = 3.0 / 7.0
RADIATIVE_BINDING_COEFFICIENT = 3.0 / 4.0
PRE_MAIN_SEQUENCE_ENERGY_SOURCE_FACTOR = 2.0
# The disk (VANDAM and the TODO text, GEN.242): Class 0 under 0.15 Myr, I under
# 0.5, II until the star's own dispersal time (GEN.1551, `physics/disk_dispersal.py`), and none after; mass 0.01 to 0.3 of the star and outer
# radius 10 to 300 AU, each log-uniform; the inner edge is where a blackbody
# grain sublimates (DISK_DUST_SUBLIMATION_K).
DISK_CLASS_AGES_YR = (("0", 0.15e6), ("I", 0.5e6))
PLANET_HOST_MAX_MASS_SOLAR = 10.0
"""float: The birth mass of a star at and above which it holds no planets (GEN.1866, registry row PH1 of 6.338): 10 solar masses, the upper edge of the hosts seen. b Cen (AB) (6 to 10 solar masses, one giant at 556 AU) and mu2 Sco
(about 9) are the heaviest stars with a planet found, and the radial-velocity occurrence of giants falls off above about 2.5 to 3 solar masses, so a star at the cut holds none. The decline between 3 and 10 is not modelled
(the replacement row). A star at the cut keeps its belts, the debris of what was there. A config that asks for a class or lists its slots overrides it. Second-hand citations ([R2172, R5368, R5369, R5370]; the papers are not read). [Stand-in 6.338 PH1, tier T3, tweak L1.]"""
CLOUD_EDGE_SURVIVING_SHARE = 0.01
"""float: The share of a star's comet cloud that is left at its outer edge (GEN.1466, registry row TD1 of 6.341). Passing stars take a body of orbit size `a` out of a system at a rate that goes with `a` (a wide orbit is
disrupted in a time that goes with `1 / a`: Bahcall, Hut and Tremaine, [R2166]'s restatement, `place_terms.encounter_limit_au`, the size at which half the orbits of the star's age are left), so the share left at `a` is
`2^(-a / a_half)` and the cloud ends where it is this share: `a = a_half log2(1 / share)`, about 6.6 times the half-survival size. One in a hundred puts the edge of a Sun-like star's cloud at the 4e4 AU the Solar System's
Oort cloud is said to reach (recalled, not read). A star in a dense place has the edge nearer, one in a sparse place has it at the tide. A planetGen stand-in (tier T6, tweak L2)."""
CLUSTER_BLACK_HOLE_STAR_ODDS = 0.10
"""float: The share of the stellar-mass black holes of a globular cluster that have a star for a companion (GEN.330, registry row CB1 of 6.340): 10 percent, the design's default for the cluster rate that replaces the field's 1 percent
(`multistar.MEMBER_STATE_BY_PLACED`). The three detached black hole candidates of NGC 3201 among its roughly 100 black holes are the observed anchor (multi-star-systems.md 13.4), second hand. A cluster row draws its companion at this rate and a field row at the field's."""
CLUSTER_MILLISECOND_PULSAR_COMPANION_ODDS = 0.80
"""float: The share of the millisecond pulsars of a globular cluster that have a companion (GEN.330, registry row CB2 of 6.340): 80 percent, the design's default, against the field's 78 percent (the sum of `MEMBER_STATE_BY_PLACED["recycled-pulsar"]`). Two thirds of
the field's companions are white dwarfs, and the cluster keeps the field's proportions among its other states; only the neutron-star share is raised (`CLUSTER_MILLISECOND_PULSAR_NEUTRON_STAR_ODDS`)."""
CLUSTER_MILLISECOND_PULSAR_NEUTRON_STAR_ODDS = 0.025
"""float: The share of the millisecond pulsars of a globular cluster that have a neutron star for a companion (GEN.330, registry row CB3 of 6.340): 2.5 percent against the field's 0.2 percent. A cluster's pulsars are recycled in a binary and swapped by passing stars until a heavy
companion is left, so more of them end in a pair of neutron stars than in the field (a handful of the 100-odd binary pulsars of the clusters; educated guess, the catalogue not read)."""
CLUSTER_BLACK_HOLE_PAIR_MAX_ODDS = 0.05
"""float: The most black holes that have a black hole for a companion in a cluster, as a share of the cluster's black holes (GEN.330, registry row CB4 of 6.340): 5 percent, the dense-core limit of `cluster_compact_binaries.black_hole_pair_odds`. A hard pair of black holes
in a core is dynamical (it forms by three-body and exchange encounters, whose rate follows the density) and the cluster ejects most of them, so the share saturates; the field's 0.2 percent has no density to follow."""
CLUSTER_BLACK_HOLE_PAIR_DENSITY_REFERENCE_SOLAR_PC3 = 1000.0
"""float: The half-mass density, solar masses per cubic parsec, at which a cluster's share of black holes with a black hole is half its maximum (GEN.330, registry row CB5 of 6.340): 1,000, between the typical cluster (2e5 solar masses, 5 pc, 190) and a compact one (1e6, 3 pc, 4,400); the typical one reaches a sixth of the maximum. The form `x / (1 + x)` in the density over this is an educated guess; the dependence is on density, as the design says."""
CLUSTER_MILLISECOND_PULSAR_EXCESS = 30.0
"""float: How many times the field's share of neutron stars that are recycled millisecond pulsars (`PULSAR_RECYCLED_CHANCE`) a globular cluster holds, averaged over the cluster
system by mass (GEN.1844, registry row CB6 of 6.340): 30, calibrated to the Galactic cluster total: the generated system of 157 clusters then holds about 2,400 pulsars against 2,280 (790 to 5,000)
estimated for the Galactic clusters ([R5380], second hand). The design's rough "10 times the field rate per unit stellar mass" (globular-clusters.md) gives about 800, the low edge of that
range (TODO and Lane 05: physics wins, so 30). The excess of one cluster is `1 + (this - 1) (Gamma / Gamma_ref)^b`: the field's channel (primordial binaries recycled as in the field) always stays and the
encounters add to it (`CLUSTER_ENCOUNTER_RATE_REFERENCE`, `CLUSTER_MILLISECOND_PULSAR_ENCOUNTER_EXPONENT`)."""
CLUSTER_MILLISECOND_PULSAR_ENCOUNTER_EXPONENT = 0.651
"""float: The power of the stellar encounter rate Gamma that a cluster's millisecond pulsar count follows (GEN.1844, registry row CB7 of 6.340): 0.651 = 1.5 / ln 10, from the fit of
94 Galactic clusters in which the mean number of pulsars is proportional to `exp(1.5 log10 Gamma)` ([R5380], second hand; [R2046, R4980] find
the correlation with Gamma; a second analysis of 10 clusters finds none that is strong (second hand))."""
CLUSTER_ENCOUNTER_RATE_REFERENCE = 1.7e9
"""float: The stellar encounter rate Gamma, `rho_0^2 r_0^3 / sigma` with the cluster's King central density in solar masses per cubic parsec, King radius in parsecs and virial dispersion in km/s
(`cluster_compact_binaries.encounter_rate`), at which a cluster's encounter channel adds `CLUSTER_MILLISECOND_PULSAR_EXCESS - 1` times the field's pulsars (GEN.1844, registry row CB8 of 6.340):
1.7e9, set so the clusters' excess averaged by mass is `CLUSTER_MILLISECOND_PULSAR_EXCESS` over 471 generated clusters (a tuned value; their Gamma runs 1.8e5 to 3.6e9 from the 5th to the 95th percentile)."""
RUNAWAY_HISTORY_START_YR = 30.0e6
"""float: The age the water-loss history starts at (GEN.639): 30 Myr, when the last giant impacts of the rocky planets are
done (Earth's Moon-forming impact, 30 to 100 Myr after the disk; [R2132]) and a surface
with its water is bare to the star. A planet that was still growing earlier had no oceans to lose; the choice keeps the
Sun's own habitable zone dry-proof (the young Sun was past the runaway limit at 1 AU only until about 15 Myr). DESIGN."""

RUNAWAY_HISTORY_STEPS = 64
"""int: Log-spaced steps of the water-loss history integral from `RUNAWAY_HISTORY_START_YR` to the star's age."""

ENERGY_LIMITED_EFFICIENCY = 0.15
"""float: The share of the absorbed XUV that drives hydrogen away in the energy-limited escape,
Mdot = eps pi R^3 F_xuv / (G M) ([R2769, R4637] take 0.1, other estimates run from about 0.01 to
0.3). 0.15, the value the atmosphere escape model uses (`thermosphere.ENERGY_LIMITED_EFFICIENCY`, the grid of [R2512]: 0.10 to
0.20), so the water-loss history and the atmosphere's escape agree (Boss, 2026-11-07, replacing his 7:09 PM EDT 2026-10-23
choice of 0.01; GEN.639)."""

RUNAWAY_FLUX_REFERENCE_W_M2 = 1361.0
"""float: The Sun's flux at the Earth, W/m2: the unit `orbits.runaway_greenhouse_flux` is in (the planet's starlight over this is its effective flux)."""

RUNAWAY_START_TEMPERATURE_K = 1500.0
"""float: The temperature the air's fixed point starts from for a body with surface water under starlight past its runaway greenhouse limit (GEN.1238), so it
finds the steam air and not the cool one the table's greenhouse leaves standing (the molten surface radiates through its windows near 1500 to 1800 K). A start, not a result: the fixed point moves off it. DESIGN stand-in, tier educated guess from physics, tweak L0."""

ENVELOPE_START_PA = 1.0e8
"""float: The pressure, Pa, at which the steam air of a water-dominated body (`ENVELOPE_WATER_SHARE`) is the top of a supercritical water envelope and not an air over a ground (GEN.1910): 1,000 bar, the pressure a steam atmosphere is
connected to the hydrosphere at in [R5389], and the top of the pressure range the greenhouse table is fitted on (`greenhouse_table.PRESSURE_MAX_PA`; the radiative model does not converge above it). Water over its critical point
(647 K, 22 MPa) has no distinction between its gas and its liquid, so there is no ground to stand an air on and a waterworld's envelope has no distinct surface [R5388]: the stored air is the 1,000 bar level, and the water
under it is the envelope. DESIGN stand-in, tier marginal educated guess from physics, tweak L0. [Stand-in 6.6c IR23, tier T6, tweak L0.]"""

ENVELOPE_WATER_SHARE = 0.5
"""float: The share of the moles of an air that is steam, over which the air is a water envelope's when it stands over `ENVELOPE_START_PA` (GEN.1910): water miscible with the rest of its gases above the critical point, so the
mixture goes down with it. DESIGN stand-in, tier marginal educated guess from physics, tweak L0. [Stand-in 6.6c IR24, tier T6, tweak L0.]"""

STEAM_FALL_STARTS_K = (300.0, 550.0, 620.0, 350.0, 250.0)
"""tuple: The temperatures the air's fixed point is solved again from, tried in turn, when a body that began on the steam branch (`RUNAWAY_START_TEMPERATURE_K`) has no hot steady state, its air not settling (the answers cross the iterate at a
jump) (GEN.1864): the body has cooled through the critical temperature of water and its ocean has condensed, so the first cool air that settles is the answer (the same worlds' cool air settles from some of these starts and not from others, as it does
for the cold starts of `air_branches`: the iterate of an ocean world wanders across the boiling edge of its air before it settles, and a start that crosses it at a bad step ends unsettled). Starts, not results: the fixed point moves off them. DESIGN stand-in,
tier educated guess from physics, tweak L1 (of the seeded keys 0 to 399 of `tests/test_surface_air.py`, key 45 settles from 300 K and not from 250, 350 or 620 K, key 349 from 550 K and not from 300 K, key 228 from 620 K and from none of the others: the order tries the one that settled most of them first)."""

MANTLE_OUTGAS_SHARE = 0.3
"""float: The share of a planet's mantle water that volcanism brings to the surface after an early runaway has stripped the
surface reservoir, because escape reaches only the air and the oceans, not the mantle (GEN.639; DESIGN stand-in)."""

AQUIFER_CONDUCTIVITY_W_M_K = 2.0
"""float: The thermal conductivity of a world's crust, W/m/K, that turns its heat flow into a geotherm ([R0824], column average about 2; secondary source, DESIGN stand-in, GEN.654)."""

AQUIFER_POROSITY_SURFACE = 0.2
"""float: The pore share of the crust at the surface (the lunar and Martian megaregolith value; DESIGN stand-in, GEN.654)."""

AQUIFER_POROSITY_MIN = 0.01
"""float: The pore share under which the crust holds no usable water, so the water-bearing layer ends (DESIGN stand-in, GEN.654)."""

AQUIFER_POROSITY_SCALE_KM_MARS = 2.82
"""float: The e-folding depth of the crust's porosity, phi(z) = phi0 exp(-z/K), on Mars ([R0824]; secondary source). On
another world it scales with the inverse of the gravity (DESIGN stand-in, GEN.654)."""

AQUIFER_MARS_GRAVITY_M_S2 = 3.71
"""float: The gravity `AQUIFER_POROSITY_SCALE_KM_MARS` is for."""

AQUIFER_LIFE_MAX_K = 395.15
"""float: The hottest water life can use, 122 C ([R4295], PNAS 105, 10949, Methanopyrus kandleri); the water-bearing
layer stops where the geotherm reaches it."""

AQUIFER_MIN_THICKNESS_KM = 0.01
"""float: A water-bearing layer thinner than this (10 m) is none."""

AQUIFER_REACH_KM = 5.0
"""float: How deep a base can drill for water (the deepest mines are about 4 km; DESIGN stand-in, GEN.654): an aquifer with its
top above this depth is a water source for the Water and Suitability rungs, a deeper one only shelters microbes."""

WATER_PER_HYDROGEN_MASS = 8.94
"""float: Kilograms of water gone for each kilogram of hydrogen that escapes (H2O 18.015 g/mol over its two hydrogens
2.016 g/mol; the oxygen is dragged along or left behind to oxidise the crust, and neither returns the water)."""

DISK_MASS_FRACTION_RANGE = (0.01, 0.3)
DISK_OUTER_RADIUS_RANGE_AU = (10.0, 300.0)
DISK_DUST_SUBLIMATION_K = 1500.0
# Companions of a protostar: the multiplicity fraction of Perseus' Class 0
# (0.57) and Class I (0.23) protostars, [R4379] (ApJ 818:73,
# [R4379], abstract read 2026-10-17).
PROTOSTAR_MULTIPLICITY_BY_CLASS = {"0": 0.57, "I": 0.23}

# Stellar populations by age (galaxy.density.population_densities,
# star_population). Each has its own age range (uniform within it); the
# three disk populations share the disk's stars in proportion to the star
# formation that fell in their age range (GEN.469, galaxy.disk_history: the
# disk's own gas history; it was the range's length over
# STAR_FORMATION_AGE_RANGE_GY's when the history was flat). Young stars sit close to the plane and
# crowd the spiral arms; old stars are puffed up by billions of years of
# scattering and spread evenly in azimuth. Scale heights are relative to
# the galaxy's own thin-disk scale height, all exponential scale heights
# (`galaxy.density._vertical`): the old thin disk's ~300 pc in the Milky
# Way (BHG16), young ~50 pc (OB stars, [R3699]) and intermediate
# ~150 pc (A to F dwarfs, [R0497]). The bulge is old
# (8-12 Gy), and so is the thick disk, whose stars count as "old"
# (`galaxy.density.population_densities`). The halo and the globular clusters are older still, 10 to 13 Gy
# (GEN.234). A satellite galaxy's stars (GEN.237) are three populations, split by age like the disk's and by the same windows
# (GEN.526): `satellite_young` and `satellite_intermediate` are the shares its star formation history puts in the last
# 0.1 and 3 Gy (`galaxy.satellite_history`; 0 for a satellite that no longer forms stars and holds none in its
# history's last 3 Gy), and `satellite` is the rest, 3 Gy to the age of the Universe. The nuclear
# populations (GEN.280) are windows with the mean ages of the observed mixes (the cluster 80% 5 to 12 Gyr and 20%
# 0.1 to 5, a mean of 7.3 Gyr; the disk 70% 8 to 12 and 30% 0 to 8, a mean of 8.2) [recalled, to verify].
THIN_DISK_OLD_WINDOW_GY = (3.0, 10.0)
"""tuple: The thin disk's share of the `old` population's ages (GEN.1025): the thin disk's own history ends at 10 Gy, so its law, its
share of the disk, its heating and its arm contrast keep this window while `old` itself reaches the thick disk's 13."""
STELLAR_POPULATION_AGE_RANGES_GY = {
    "young": (0.0, 0.1), "intermediate": (0.1, 3.0), "old": (3.0, 13.0), "bulge": (8.0, 12.0),
    "halo": (10.0, 13.0), "cluster": (10.0, 13.0), "satellite": (3.0, 13.0),
    "nuclear_cluster": (3.0, 12.0), "nuclear_disk": (4.0, 12.0),
    "satellite_young": (0.0, 0.1), "satellite_intermediate": (0.1, 3.0),
}
# The young open clusters (GEN.244, `generation/open_clusters.py`) are coeval, so their stars cannot share one age
# window: a cluster's stars belong to the population of the quarter-decade of age it falls in, 1 Myr to 1 Gyr
# (`open_cluster_00` is 1 to 1.78 Myr, `open_cluster_11` 562 Myr to 1 Gyr), and a star's age is drawn from that window.
OPEN_CLUSTER_AGE_EDGES_MYR = tuple(10.0 ** (k / 4.0) for k in range(13))
OPEN_CLUSTER_POPULATIONS = tuple(f"open_cluster_{k:02d}" for k in range(len(OPEN_CLUSTER_AGE_EDGES_MYR) - 1))
STELLAR_POPULATION_AGE_RANGES_GY.update({
    name: (_myr_to_gyr(OPEN_CLUSTER_AGE_EDGES_MYR[k]), _myr_to_gyr(OPEN_CLUSTER_AGE_EDGES_MYR[k + 1]))
    for k, name in enumerate(OPEN_CLUSTER_POPULATIONS)})
# The three thin-disk populations' scale heights over the old one's come from the galaxy's own dispersions
# (`galaxy.structure.population_height_ratios`, GEN.532), not from a table here.
DISK_AGE_LAW_POPULATIONS = ("young", "intermediate", "old")
"""tuple: The populations whose ages inside their window follow the disk's star formation rate (GEN.546,
`galaxy.disk_history.population_age_laws`). The others (bulge, halo, clusters, satellites) draw uniformly: their history
is not the disk's."""
AGE_LAW_POINTS = 33
"""int: Points of the rate curve an age law keeps across a window (the curve is smooth, and 33 points hold a window's
cumulative to better than 1e-3 of the window)."""

# How much of the thin disk's recent star formation a place holds (GEN.134, `galaxy.star_formation`): derived from the
# galaxy's shape, with the Milky Way's profile only as a test target.
STAR_FORMATION_LAW_EXPONENT = 1.4
"""float: The Kennicutt-Schmidt exponent: the rate per area goes as the gas per area to this power ([R2321]:
1.4 +/- 0.15 over 61 spirals and 36 starbursts; other fits run from 1.3 to 1.65)."""
ARM_GAS_TO_INTERARM_RATIO = 4.0
"""float: The molecular gas on a spiral arm's crest over the gas midway between arms (CO arm to interarm contrasts run about 2
to 5; [R2412]:L132). `NEBULA_FIELD_ARM_AMPLITUDE` is this ratio's amplitude, `(r - 1) / (r + 1)` (GEN.931)."""
ARM_CONTRAST_OLD_DISK = 0.10
"""float: The arm contrast, `1 + A cos(arm phase)`, of the old disk's stars: the surface mass density contrast between arm and
inter-arm is about +-10% at the solar radius ([R1231]:186, red giants, abstract), 14% in Siebert et al.
2012, and the near-infrared arm to inter-arm ratio is 1.2 in J and 1.32 in K ([R1158]:181, section
4.3), amplitudes 0.09 to 0.14 (GEN.931)."""
ARM_CONTRAST_AGE_YOUNG_GY = 0.05
"""float: The age the young population's arm contrast belongs to: the middle of its window, 0 to 0.1 Gy (GEN.931)."""


def _arm_amplitude(ratio):
    return (ratio - 1.0) / (ratio + 1.0)


def _stellar_population_arm_amplitudes():
    """The arm contrast of each thin-disk population (GEN.931). Young stars (under 0.1 Gy) are where they were born, so they
    follow the star formation, which goes as the gas to the Kennicutt-Schmidt index: the gas ratio to that power. The old
    disk is the observed one. Between, the contrast falls with the log of the age from the young value to the old one,
    at each population's geometric mean age (a stand-in: stars leave their arm in a few hundred Myr, and the observed
    contrasts of A and F stars, between the two, are not published as a number)."""
    young = _arm_amplitude(ARM_GAS_TO_INTERARM_RATIO ** STAR_FORMATION_LAW_EXPONENT)
    old = ARM_CONTRAST_OLD_DISK
    windows = {"intermediate": STELLAR_POPULATION_AGE_RANGES_GY["intermediate"], "old": THIN_DISK_OLD_WINDOW_GY}
    ages = {name: _math.sqrt(window[0] * window[1]) for name, window in windows.items()}
    span = _math.log(ages["old"] / ARM_CONTRAST_AGE_YOUNG_GY)
    fraction = _math.log(ages["intermediate"] / ARM_CONTRAST_AGE_YOUNG_GY) / span
    return {"young": young, "intermediate": young + (old - young) * fraction, "old": old}


STELLAR_POPULATION_ARM_AMPLITUDE = _stellar_population_arm_amplitudes()
"""dict: Each thin-disk population's arm contrast `A` in `1 + A cos(arm phase)`: about 0.75, 0.42 and 0.10 for the young,
intermediate and old (GEN.931). Derived from `ARM_GAS_TO_INTERARM_RATIO`, `STAR_FORMATION_LAW_EXPONENT` and
`ARM_CONTRAST_OLD_DISK`; the shares of a place's mix shift, never its total density."""
STAR_FORMATION_LOW_DENSITY_EXPONENT = 2.1
"""float: The index the star-formation law steepens to where the gas thins (GEN.450): resolved observations give 1.5 to 2.7 for
the total gas (Kennicutt and Evans), and 2.1 is the middle of that range. Open: no source gives the index of the outer
disks of a single galaxy ([R0392] find the total-gas relation weak where atomic gas dominates)."""
STAR_FORMATION_SATURATION_GAS_MSUN_PC2 = 9.0
"""float: The gas surface density, solar masses per pc2, below which the index rises (GEN.450): atomic gas saturates near
9 solar masses per pc2 [R0392], so the gas that forms stars at a constant efficiency, the molecular gas,
is what lies above it; read as a 'half-way' scale of the smooth rise, not a step."""
GAS_TO_STELLAR_SCALE_LENGTH_RATIO = 1.0
"""float: The gas disk's scale length over the stellar disk's. An assumption, not a measurement: the observed gas
disk is more extended, which would make the outer disk younger; 1 is the plain reading, and the profile test shows
what it gives against the observed fall."""
BAR_GAP_RADIUS_RATIO = 2.2
"""float: The radius inside which the bar has depleted the star-forming gas, over the bulge's scale radius (the bar's
length scale). The molecular gas has a gap from 0.5 to 3.5 kpc in a 2026 reconstruction whose outer edge is taken to match the
bar's half-length ([R0215], read; another estimate of the half-length is 5.0 kpc), against the bulge's 1.58 kpc scale radius:
2.2 (a model constant of the shape, like `BULGE_AXIS_RATIO_Y`, not derived)."""
BAR_GAP_STAR_FORMATION_FLOOR = 0.03
"""float: What is left of the star formation at the center of the bar gap, as a share of the unbarred rate. The
simulations remove the gas "on 1 Gyr timescales" after the bar forms ([R1142], read), so 0.03 is what 3.5 Gyr
leaves (`exp(-3.5)`); the observed deficit depends on the reconstruction (design note, 'the bar gap'), so this is a default [open]: below about 0.05
the rate per area peaks at the gap's edge, the ring a bar leaves."""
BAR_GAP_EDGE_POWER = 4.0
"""float: How sharp the gap's edge is: the rate rises as `u^p / (1 + u^p)` with `u` the radius over the gap radius.
The bar's gas is swept in over its length and what lies beyond is untouched, so the edge is steep; 2 gives a ramp
that never leaves a ring, 4 a ring at the bar's end [a model default, open]."""

# The thin disk's star formation history over time (GEN.469, `galaxy.disk_history`,
# docs/design/galaxy/disk-star-formation-history.md): gas continuity per ring, an exponential infall whose time scale grows
# outward (inside-out formation, GEN.1230, GEN.1242), the Kennicutt-Schmidt law above as the depletion. The Milky Way's own
# history is only a test target.
DISK_INFALL_SLOPE_GY_PER_KPC = 1.033
"""float: How the thin disk's infall time scale grows with the radius, Gy per kpc: `tau(R) = 1.033 R - 1.267` Gy (Chiappini, Matteucci and Romano, [R5095], section 3, the linear fit
to the Milky Way's abundance gradients, the time scale of 7 Gy at the Sun). Source tier T2 (a model fit to the Milky Way's gradients, not a measurement of other galaxies)."""
DISK_INFALL_OFFSET_GY = 1.267
"""float: The intercept of that line, Gy ([R5095], section 3)."""
DISK_INFALL_MIN_GY = 2.0
"""float: The shortest infall time scale, Gy: the line is negative inside 1.2 kpc, and the model of [R5094] takes 2 Gy for the inner disk (section 2.4, the bulge and the disk at 2 kpc). Source tier T2."""
DISK_INFALL_MAX_GY = 8.0
"""float: The longest infall time scale, Gy: [R5094] reaches 8 Gy at 20 kpc (section 2.4) where the line of [R5095] would reach 13 Gy at 14 kpc, so the line is stopped at the later model's longest. Source tier T2, level L1 (the choice of the stop between two models)."""
DISK_INFALL_REFERENCE_SCALE_LENGTH_KPC = 2.6
"""float: The disk scale length the line is a fit to, kpc: the thin disk of the Milky Way ([R5095] takes 2.5 kpc, [R5094] 2.7). The line is applied to any galaxy in scale lengths, so a ring at x scale lengths has the time scale of the Milky Way's ring
at `x` times this: a stand-in for how the infall time scales with a galaxy's size (no source gives it; row GI1 of GEN.725, level L0)."""
DISK_INFALL_MASS_TERM_PER_GY = 0.4
"""float: How much the infall rate of a disk of another mass differs from the Milky Way's, per Gy: the inflow is multiplied by `exp(0.4 t (1 - V_C / 220 km/s))` ([R5121]
equation 21, read from the paper's text through an extraction, the typeset equation not seen): a disk slower than the Milky Way's 220 km/s is fed ever more slowly, a faster one
ever faster, so lighter spirals form their stars later ([R5122] section 4.1: a disk of 100 km/s has a rising star formation, one of 360 km/s a falling one). Source tier T2."""
DISK_INFALL_REFERENCE_SPEED_KMS = 220.0
"""float: The Milky Way's circular speed in that equation, km/s ([R5121] section 2)."""
DISK_INFALL_REFERENCE_MASS_SOLAR = 5.0e10
"""float: The mass of the Milky Way's disk in that model, solar masses ([R5121] section 2, `M_d` proportional to `V_C^3`, so a disk of mass `M` has the speed `220 (M / 5e10)^(1/3)` km/s). Source tier T2."""
NEUTRON_STAR_RETURN_REMNANT_SOL = 1.4
"""float: The remnant of a star of 8 to `BLACK_HOLE_RETURN_MASS_SOL` solar masses (the same source's choice)."""
BLACK_HOLE_RETURN_MASS_SOL = 40.0
"""float: Above this birth mass a star keeps all its mass, collapsing to a black hole (the same source's choice; few
stars form above it)."""
RECYCLING_MASS_SOL = 1.0
"""float: Stars above this mass return their gas within the history's step, stars below it never (the instantaneous
recycling approximation, [R2798], who take 1 solar mass; it fails only between 0.9 and 2.5)."""
DISK_HISTORY_RINGS = 40
"""int: The rings, over 0 to `DISK_HISTORY_MAX_RADIUS_SCALE_LENGTHS` scale lengths, each with its own gas history."""
DISK_HISTORY_MAX_RADIUS_SCALE_LENGTHS = 10.0
"""float: The outermost ring, in disk scale lengths (the disk holds 0.05% of its stars beyond)."""
DISK_HISTORY_TIME_STEPS = 800
"""int: Steps of the gas history over the disk's age (12.5 Myr each at 10 Gyr)."""

# Metallicity ([Fe/H], dex; GEN.158, docs/design/galaxy/globular-clusters.md 5). The
# disk populations follow a mild radial gradient of -0.06 dex per kpc [recalled,
# to verify; written as a fall, so positive] that is zero at the Sun's distance from the center; each population
# has its own offset and scatter (the young disk is the most uniform, the bulge
# the widest). The halo is -1.6 inside 25 kpc and -2.2 outside, scatter 0.5
# (docs/design/galaxy/intergalactic-and-halo-contents.md 5.3). A cluster carries its own
# value. `METALLICITY_RANGE_FE_H` clamps every draw.
METALLICITY_DISK_FALL_DEX_PER_KPC = 0.06
METALLICITY_BY_POPULATION = {
    "young": {"offset": 0.0, "sigma": 0.10, "gradient": True},
    "intermediate": {"offset": 0.0, "sigma": 0.15, "gradient": True},
    # GEN.1025: the old population's ages run 3 to 13 Gyr now (the thick disk's 8 to 13 Gy added), and the relation's mix over that window averages 0.125 dex
    # lower than over 3 to 10 Gy (-0.255 against -0.130, `age_metallicity`); the offset was -0.2 and is -0.325 so the population's [Fe/H] is still the
    # relation's mix over its window and the age tilt does not crowd it toward the young. (tier T6, tweak L2: tuned to the relation.)
    "old": {"offset": -0.325, "sigma": 0.25, "gradient": True},
    "bulge": {"offset": -0.05, "sigma": 0.40, "gradient": False},
    # The nuclear cluster and disk are metal rich, +0.1 to +0.3 [recalled, GEN.280], and the cluster's spread is broad.
    "nuclear_cluster": {"offset": 0.20, "sigma": 0.40, "gradient": False},
    "nuclear_disk": {"offset": 0.20, "sigma": 0.30, "gradient": False},
}
METALLICITY_HALO = {"inner": -1.6, "outer": -2.2, "break_kpc": 25.0, "sigma": 0.5}
METALLICITY_RANGE_FE_H = (-3.5, 0.6)
# Solid surface density of a protoplanetary disk scales as 10^[Fe/H] (solids are
# a fixed share of the metals), and giant-planet occurrence as 10^(2 [Fe/H]),
# capped at 1 ([R1377] form, recalled).
GIANT_PLANET_METALLICITY_EXPONENT = 2.0
# GEN.236: the planet cull. The generator's planet counts are those of a disk-population star ([Fe/H] about -0.2 to 0),
# so occurrence is left alone at and above the floor (`PLANET_OCCURRENCE_FLOOR_DEX_BELOW_SOLAR` below the Sun) and falls
# below it: planets of any kind as
# `10^(PLANET_OCCURRENCE_METALLICITY_EXPONENT ([Fe/H] - floor))` (small planets keep a weak dependence, so a gentler
# slope than the giants'), giants as the Fischer and Valenti form above, taken from the floor too. So a metal-poor
# halo or cluster star hosts a system of one or two small planets at most and almost never a giant (the floor of -0.5
# is recalled as where Kepler's small-planet occurrence starts to fall; not looked up this session).
PLANET_OCCURRENCE_FLOOR_DEX_BELOW_SOLAR = 0.5
"""float: Dex below the Sun's [Fe/H] where planet occurrence starts to fall (the floor is [Fe/H] -0.5), kept as a
positive depth."""
PLANET_OCCURRENCE_METALLICITY_EXPONENT = 1.0

# Stellar abundances (GEN.439, `physics/stellar_abundances.py`, docs/design/composition/stellar-composition.md and part A of
# docs/design/composition/body-composition-research.md). The reference scale is [R0168] ([R0168: Table 2]
# log eps on H = 12; Boss 2026-10-17 1:24 AM EDT), moved to proto-solar by A21's diffusion correction of +0.064 dex for the
# metals and +0.070 dex for helium; it is a scale and never a preset. Verification states are in `STELLAR_RELATION_STATES`.
STELLAR_SOLAR_LOG_EPS = {
    "C": 8.46, "N": 7.83, "O": 8.69, "Ne": 8.06, "Na": 6.22, "Mg": 7.55, "Al": 6.43, "Si": 7.51, "S": 7.12, "Ar": 6.38,
    "K": 5.07, "Ca": 6.30, "Fe": 7.46, "Ni": 6.20, "Eu": 0.52, "Th": 0.03, "U": -0.54,
    # GEN.1360: Li (the CI-chondrite value, the photosphere's 0.96 being depleted by burning), P, Ti, V, Cr, Mn, Co, Cu, Zn (A21 Table 2, the photosphere)
    "Li": 3.25, "P": 5.41, "Ti": 4.97, "V": 3.90, "Cr": 5.62, "Mn": 5.42, "Co": 4.94, "Cu": 4.18, "Zn": 4.56}
"""dict: Element symbol to A21 log eps (H = 12); the 14 elements that make 99.7 percent of Z, the nine of GEN.1360 (Li, P, Ti, V, Cr, Mn, Co,
Cu, Zn; Li is the CI-chondrite value, the others the photosphere), and Eu, Th and U."""
STELLAR_HEAVY_LOG_EPS = {
    "Sr": 2.83, "Y": 2.21, "Zr": 2.59, "Ba": 2.27, "La": 1.11, "Ce": 1.58, "Pr": 0.75, "Nd": 1.42, "Sm": 0.95, "Gd": 1.08, "Tb": 0.31, "Dy": 1.10,
    "Ho": 0.48, "Er": 0.93, "Tm": 0.11, "Yb": 0.85, "Lu": 0.10, "Os": 1.35, "Ir": 1.32, "Pt": 1.61, "Au": 0.91, "Pb": 1.95}
"""dict: GEN.1371: the heavy elements of the s- and r-process split, A21 Table 2 log eps (H = 12; Ir and Pt are the CI-chondrite value the table adopts, the rest the photosphere); Eu, Th and U are above.
Tier T1 (read), tweak L0."""
STELLAR_HEAVY_R_FRACTION = {
    "Sr": 0.11, "Y": 0.08, "Zr": 0.18, "Ba": 0.15, "La": 0.25, "Ce": 0.18, "Pr": 0.49, "Nd": 0.42, "Sm": 0.67, "Gd": 0.85, "Tb": 0.93, "Dy": 0.88,
    "Ho": 0.92, "Er": 0.83, "Tm": 0.83, "Yb": 0.68, "Lu": 0.79, "Os": 0.91, "Ir": 0.99, "Pt": 0.95, "Au": 0.94, "Pb": 0.19}
"""dict: GEN.1371: the share of each element's solar abundance made by the r-process, as recalled from [R5228] (Table 10) and the papers that quote it (the Eu 0.97 and Ba 0.15 of the research
note agree); the rest is the s-process. Tier T3 (Marginal Unverified, second hand), tweak L0; each value is flagged for upgrade if the table is supplied."""
STELLAR_S_PROCESS_XFE = (0.030, -0.076, 0.149)
"""tuple: `(a, b, sigma)`: [s/Fe] = a + b [Fe/H] with scatter sigma (dex), the s-process proxy, the [R0535] fit of [Y/Fe] against [Fe/H] for all 1,615 dwarfs (`research/real-material-data-1`
section 1.2); the one trend in hand for the s-process, taken for Ba and every other s-process element. Tier T5, tweak L1."""
STELLAR_PROTO_NO_OFFSET = ("Li",)
"""tuple: The elements whose log eps is already proto-solar, not photospheric, so the diffusion offset (`STELLAR_PROTO_METAL_OFFSET_DEX`) is not
added: Li, taken from the CI chondrites (meteorites hold the unmixed, undepleted material)."""
STELLAR_PROTO_METAL_OFFSET_DEX = 0.064
STELLAR_PROTO_X = 0.7121
STELLAR_PROTO_Z = 0.0154
STELLAR_PRIMORDIAL_Y = 0.24672
"""float: Primordial helium mass fraction, [R3544] VI eq. 72a [R3544]. The proto-solar X, Z and Y (0.2725 by
difference) are A21 re-summed with the offsets above."""
STELLAR_THICK_START_GY = 8.0
"""float: Stars younger than this are thin-disk; older ones draw the branch from the logistic. [R1863] (the
thick disk formed from about 13 to about 8 Gy ago, the age scale uncertain by 1 to 1.5 Gy; Boss's papers); range 6.5 to
9.5. The first draft's 3.0 was the project's intermediate/old boundary and the paper contradicts it (Boss approved
8.0, 2026-10-17)."""

THICK_DISK_AGE_RANGE_GY = (STELLAR_THICK_START_GY, 13.0)
"""tuple: The ages, Gy, over which the thick disk formed its stars: from where its branch starts (`STELLAR_THICK_START_GY`) to the oldest the old
population holds (GEN.1025, `galaxy.thick_ages`). [Stand-in 6.146 TD1, tier T3, tweak L0: [R1863] (the thick disk formed from about 13 to
about 8 Gy ago).]"""

STELLAR_HIGH_ALPHA_LOGISTIC = (-0.350, 0.132)
"""tuple: `(f0, w)`: P(high-alpha) = 1 / (1 + exp(([Fe/H] - f0) / w)) for a star old enough to be thick-disk ([R0349], fit to the chemically high-alpha fraction; their paper is not in the repository's papers, so partly verified)."""
STELLAR_FE_H_FIT_RANGE = {"thin": (-0.9, 0.5), "high-alpha": (-1.6, 0.1)}
"""dict: The [Fe/H] each branch's [X/Fe] fits were made over; outside it the fit is held at its edge (flagged)."""
# [X/Fe] means by branch, as ("linear", a, b): a + b F; ("min", c, b, k): c + b min(F - k, 0), the thin disk's plateau above k
# and rise below; ("max", p, s, k): p + s max(F - k, 0), the high-alpha plateau below k. Fitted to [R0349] (Mg, Si, Ca,
# Al), [R3294] NLTE (C, O) and [R0285] (Eu), part A 2.7. The thin-disk Mg and Si are refitted to a
# catalogue of stars (GEN.989, and the thin-disk O of GEN.991; `scripts/fit_stellar_xfe_refit.py`): their stars sit 0.06 dex under the Sun in
# Mg, 0.03 in Si and 0.03 in O at [Fe/H] above solar, where Bensby's plateau is at the Sun and Nissen's O line goes on falling.
STELLAR_XFE_FITS = {
    "thin": {
        "Mg": ("min", -0.067, -0.284, 0.06), "Si": ("min", -0.047, -0.298, -0.07), "Ca": ("min", -0.041, -0.163, 0.42),
        "O": ("min", -0.028, -0.414, 0.07), "C": ("linear", -0.030, -0.163), "Al": ("min", 0.032, -0.029, 0.06),
        "Eu": ("linear", 0.060, -0.404),
        # GEN.1360: Ti, V, Cr and Mn are straight lines to the Brewer and Fischer dwarfs weighted by this branch's probability
        # (`scripts/fit_stellar_xfe_iron_peak.py`); P and Zn are lines through the printed bins of [R0349, R2785] over the
        # [Fe/H] range of `STELLAR_XFE_ELEMENT_RANGE`; Co, Cu and Li have no trend in hand and are solar-scaled (stand-ins, GEN.725).
        "Ti": ("linear", 0.011, -0.223), "V": ("linear", -0.032, -0.187), "Cr": ("linear", -0.016, 0.015), "Mn": ("linear", -0.050, 0.364),
        "P": ("linear", 0.03, -0.35), "Zn": ("linear", 0.0, -0.10),
        "Co": ("linear", 0.0, 0.0), "Cu": ("linear", 0.0, 0.0), "Li": ("linear", 0.0, 0.0)},
    "high-alpha": {
        "Mg": ("max", 0.357, -0.373, -0.73), "Si": ("max", 0.253, -0.199, -0.99), "Ca": ("max", 0.282, -0.251, -0.99),
        "O": ("max", 0.606, -0.495, -0.91), "C": ("max", 0.191, -0.521, -0.10), "Al": ("max", 0.225, -0.298, -0.48),
        "Eu": ("max", 0.446, -0.290, -0.93),
        "Ti": ("linear", 0.036, -0.347), "V": ("linear", 0.016, -0.228), "Cr": ("linear", -0.007, 0.039), "Mn": ("linear", -0.026, 0.387),
        "P": ("linear", 0.03, -0.35), "Zn": ("linear", 0.0, -0.10),
        "Co": ("linear", 0.0, 0.0), "Cu": ("linear", 0.0, 0.0), "Li": ("linear", 0.0, 0.0)},
}
STELLAR_XFE_ELEMENT_RANGE = {"P": (-0.5, 0.3), "Zn": (-1.0, 0.0)}
"""dict: For an element whose trend was read over a narrower [Fe/H] range than its branch's (`STELLAR_FE_H_FIT_RANGE`), that range: [Fe/H] is held at
its edge outside it. P is the bins of [R2785] (-0.5 to +0.3), Zn is those of [R0349] (+0.1 below [Fe/H] -1, 0 at and above 0)."""
STELLAR_XFE_SIGMA = {
    "thin": {"C": 0.095, "O": 0.102, "Mg": 0.046, "Si": 0.072, "Ca": 0.032, "Eu": 0.077,
             "Ti": 0.038, "V": 0.066, "Cr": 0.024, "Mn": 0.055, "P": 0.10, "Zn": 0.08, "Co": 0.07, "Cu": 0.10, "Li": 0.20},
    "high-alpha": {"C": 0.108, "O": 0.128, "Mg": 0.051, "Si": 0.126, "Ca": 0.035, "Eu": 0.084,
                   "Ti": 0.075, "V": 0.066, "Cr": 0.022, "Mn": 0.053, "P": 0.10, "Zn": 0.08, "Co": 0.07, "Cu": 0.10, "Li": 0.20}}
"""dict: Residual scatter (dex) of the fits above, by branch. C, O, Mg, Si and Ca are refitted to [R0535] (1,615 dwarfs,
`scripts/fit_stellar_xfe_refit.py`, GEN.988 and GEN.990): the scale of each that puts the generated variance of every populous [Fe/H] bin
on the table's robust one, the means and the branch mixture included; the ratio between the branches is the old one, and calcium's is
magnesium's. Eu is [R0285]'s."""
STELLAR_XFE_CORRELATION = (
    (1.00, 0.47, 0.57, 0.64, 0.35, 0.31, 0.44, 0.31, 0.11, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.47, 1.00, 0.26, 0.42, 0.41, 0.49, 0.13, 0.14, -0.41, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.57, 0.26, 1.00, 0.68, 0.02, 0.56, 0.51, 0.33, 0.15, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.64, 0.42, 0.68, 1.00, 0.30, 0.55, 0.57, 0.45, -0.13, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.35, 0.41, 0.02, 0.30, 1.00, 0.27, 0.13, 0.15, -0.29, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.31, 0.49, 0.56, 0.55, 0.27, 1.00, 0.45, 0.17, -0.29, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.44, 0.13, 0.51, 0.57, 0.13, 0.45, 1.00, 0.31, 0.05, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.31, 0.14, 0.33, 0.45, 0.15, 0.17, 0.31, 1.00, -0.14, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.11, -0.41, 0.15, -0.13, -0.29, -0.29, 0.05, -0.14, 1.00, 0.00, 0.00, 0.00, 0.00, 0.00),
    (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00, 0.00),
    (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00, 0.00),
    (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00, 0.00),
    (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 1.00, 0.00),
    (0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 1.00))
"""tuple: Residual correlation of C, O, Mg, Si, Ca, Ti, V, Cr and Mn ([R0535], 1,558 dwarfs of the full table with all nine, the residual
being [X/Fe] less its median in the 0.1 dex bin of [Fe/H]), so Mg/Si, a ratio of two correlated terms, has its narrow real scatter, and then
P, Zn, Co, Cu and Li, which have no sample in hand and are independent (GEN.1360; stand-in). The 844-dwarf table of the first fit gave 0.56,
0.69, 0.71, 0.36, 0.37, 0.77 for the C, O, Mg, Si pairs; calcium came with GEN.988; the first five rows and columns are unchanged by Ti, V, Cr and Mn,
so no earlier residual moved (the Cholesky factor of a block is the block of the factor)."""
STELLAR_CEMP = {"fe_h_below": -2.0, "probability": 0.25, "carbon_fe_min": 0.7, "carbon_fe_span": 1.3, "rich_probability_below": -4.0}
"""dict: Carbon-enhanced metal-poor stars [R1448]: below [Fe/H] -2 a fraction `probability` have [C/Fe] of
`carbon_fe_min` plus a uniform share of `carbon_fe_span`. The literature's rise to 1 below -4 is unreachable under the stored
[Fe/H] floor of -3.5 (`METALLICITY_RANGE_FE_H`)."""
STELLAR_NEON_FOLLOWS = "O"
"""str: Which element's [X/Fe] neon takes: "O" (the GEN.464 filing; oxygen from the NLTE fit) or "Mg" (part A 3.2); the two
differ in Z/Z0 by 8 percent at most (stellar-composition.md D11)."""
STELLAR_TH_EU = {"log_ratio_mean": 0.014, "log_ratio_sigma": 0.045}
"""dict: [Th/Eu] at zero age ([R0478, R0479], [R0479: Table 4]); Th is measured near solar [Fe/H] only, so Th
elsewhere is inferred through Eu."""
STELLAR_SOLAR_SYSTEM_AGE_GY = 4.568
"""float: How far back the solar scale's Th and U are decayed to give their birth abundances (the age of the oldest solids;
the photospheric Th and U of A21 are meteoritic)."""
# Surface changes of the first dredge-up on the red-giant branch ([R0467, R0468] Tables 2 and
# 4): per initial mass, the rise in helium mass fraction and the C/Z and N/Z at the end, for Z = 0.02 (initial Y 0.28, C/Z
# 0.1733, N/Z 0.0531) and Z = 0.001 (initial Y 0.24, C/Z 0.0765; N not extracted at low Z).
STELLAR_DREDGE_UP_MASSES_SOL = (1.0, 1.5, 2.0, 2.5)
STELLAR_DREDGE_UP_Z_HIGH = {
    "z": 0.02, "initial_y": 0.28, "initial_c_over_z": 0.1733, "initial_n_over_z": 0.0531,
    "final_y": (0.3025, 0.2957, 0.2888, 0.2915), "final_c_over_z": (0.1530, 0.1273, 0.1167, 0.1143),
    "final_n_over_z": (0.0771, 0.1073, 0.1197, 0.1324)}
STELLAR_DREDGE_UP_Z_LOW = {
    "z": 0.001, "initial_y": 0.24, "initial_c_over_z": 0.0765,
    "final_y": (0.2598, 0.2606, 0.2545, None), "final_c_over_z": (0.0654, 0.0518, 0.0449, None)}
# Wolf-Rayet surface composition ([R0948] section 3.5): mass fractions.
STELLAR_WOLF_RAYET = {
    "WN-early": {"H": 0.0, "N": 0.01, "C": 0.0005},
    "WN-late": {"H": (0.05, 0.25), "N": 0.01},
    "WN/WC": {"C": 0.05, "N": 0.01},
    "WC": {"C": (0.20, 0.55)},
    "WO": {"C": (0.30, 0.55), "O": (0.10, 0.40)}}
"""dict: Surface mass fractions by Wolf-Rayet subtype; a pair is a range. WC carbon is the refined 20 to 55 percent (C/He 0.1 to
0.5 by number), inside the wider 10 to 60 percent of the literature; the rest of each star is helium (and some oxygen in WN and WC,
the split open). WO is a stand-in (registry row BC24): [R0948] names the oxygen-rich stage without mass fractions, so the carbon and
oxygen ranges are argued from helium burning (carbon first made, then turned to oxygen by alpha capture; carbon still the larger,
oxygen well above WC's, the rest helium) and the draw takes both at one position, so the two never sum past 0.95 [I]."""
WR_WN_EARLY_MAX_SUBCLASS = 5
"""int: A WN star of this subclass number or lower is an early one (WNE, WN2 to WN5, hydrogen-free); a higher number is a late one
(WNL, WN6 to WN9, with the hydrogen the late row gives). The usual convention [R]."""
# White dwarfs: core type by mass [R0085], atmosphere type shares (Xu, [R4798],
# [R4798]).
STELLAR_WD_HELIUM_CORE_MAX_SOL = 0.45
"""float: A white dwarf below this mass has a helium core. Recalled, open (no source read for the number)."""
STELLAR_WD_ONE_CORE_MIN_SOL = 1.05
"""float: A white dwarf above this mass has an oxygen-neon core [R0085]."""
STELLAR_WD_DA_SHARE = 0.80
# The core of a carbon-oxygen white dwarf and what a polluted one accreted (GEN.1370, `physics.white_dwarf_core`).
WD_CENTRAL_OXYGEN_BY_MASS_SOL = ((0.5249, 0.788), (0.5701, 0.686), (0.5932, 0.704), (0.6096, 0.723), (0.6323, 0.755), (0.6598, 0.730),
                                 (0.7051, 0.661), (0.7670, 0.655), (0.8373, 0.641), (0.8779, 0.620))
"""tuple: `(white dwarf mass in solar masses, central oxygen mass fraction)` of the ten carbon-oxygen models of [R5238: Table 1], after the
Rayleigh-Taylor mixing (the column `X_O(RT)`), progenitors of 1 to 5 solar masses at Z = 0.01. Linear in the mass between the points and
held outside them. The values rise to a peak near 0.63 solar masses (a 2.25 solar mass progenitor) and fall to 0.62 at 0.88. [Stand-in 6.286 WDC1, tier T2, tweak L1.]"""
WD_CENTRAL_OXYGEN_RANGE = (0.61, 0.84)
"""tuple: The lowest and highest central oxygen mass fraction of the two helium-atmosphere white dwarf pulsators fitted by asteroseismology,
CBS 114 and GD 358 [R5239]; the central fraction is held to it. [Stand-in 6.286 WDC2, tier T3, tweak L0.]"""
WD_NEON22_PER_CNO = 1.0
"""float: The 22Ne atoms made per carbon, nitrogen and oxygen atom of the progenitor: every one of the three ends as 22Ne (14N, then 18O, then 22Ne in
the helium burning that follows the CNO cycle). The progenitor's CNO is its birth composition's. [Stand-in 6.286 WDC3, tier T6, tweak L0.]"""
POLLUTANT_CORE_RICH_METAL_FRACTION = 0.5
"""float: A body accreted by a white dwarf is a fragment of a core when at least this share of its grains is metal: the 8 of 202 polluted systems of
[R1832] that need an iron, nickel and chromium rich fragment are the extreme end of a distribution of mostly chondritic bodies. [Stand-in 6.286 WDC4, tier T6, tweak L1.]"""
POLLUTANT_CRUST_RICH_FACTOR = 2.0
"""float: A rock with no such metal is a fragment of a crust when its (Ca + Al) over Mg is at least this many times the proto-solar one: the single
crust-rich system of [R1832] has calcium and aluminium well above chondritic. [Stand-in 6.286 WDC5, tier T6, tweak L1.]"""
POLLUTANT_VOLATILE_RICH_FRACTION = 0.2
"""float: A body is volatile-rich (a comet-like or water-rich fragment) when its water and ice make at least this share of its grains. [Stand-in 6.286 WDC6, tier T6, tweak L1.]"""
POLLUTANT_ELEMENT_SHARES = {
    "kamacite": {"Fe": 0.94, "Ni": 0.06}, "taenite": {"Fe": 0.72, "Ni": 0.28},
    "complex_organics": {"C": 0.70, "O": 0.20, "H": 0.07, "N": 0.03}, "insoluble_organic_matter": {"C": 0.70, "O": 0.20, "H": 0.07, "N": 0.03},
    "kerogen": {"C": 0.70, "O": 0.20, "H": 0.07, "N": 0.03}, "tholin": {"C": 0.55, "N": 0.25, "H": 0.10, "O": 0.10},
}
"""dict: The element mass fractions of the materials-table rows that have no formula and are not minerals. The alloys take the middle of the
nickel ranges the table states (kamacite 5 to 7 percent, taenite 25 to 31 percent by mass); the organic solids are mostly carbon with the
oxygen, hydrogen and nitrogen of a kerogen-like solid, and tholin is nitrogen-rich. [Stand-in 6.286 WDC7, tier T6, tweak L1.]"""
POLLUTANT_FORMULAS = {
    "cronstedtite": "Fe4SiO9H4", "saponite": "CaMg24Si28Al4O80(OH)16", "tochilinite": "Fe27S30Mg25O50H50", "hibonite": "CaAl12O19",
    "melilite": "Ca2Al2SiO7", "schreibersite": "Fe2NiP",
}
"""dict: An end-member formula for the belt materials whose table row names a solid solution (the table keeps the member lists, not one formula):
cronstedtite with its iron(III), saponite without its hydration water (eight formula units, to whole subscripts), tochilinite from its 6 Fe0.9 S and 5 Mg(OH)2 (five units), hibonite as the calcium end
member, melilite as gehlenite and schreibersite as two iron to one nickel (the table states (Fe,Ni)3P). [Stand-in 6.286 WDC8, tier T3, tweak L1.]"""
# The layers of a white dwarf whose core the downloaded sequences do not hold (GEN.743, `physics.white_dwarf_layers`).
WD_ONE_CORE_MASS_FRACTIONS = {"oxygen": 0.55, "neon": 0.30, "trace": 0.15}
"""dict: The mass fractions of an oxygen-neon core: 16O about 0.55 and 20Ne about 0.30 [R0627] (Sect. 2.2, read); the
rest (22Ne, 23Na, 24Mg and traces) is the remainder, held as one `trace` share. [Stand-ins WL1 and WL2.]"""
WD_ONE_HELIUM_MASS_BY_WD_MASS_SOL = ((1.10, 3.24e-4), (1.16, 1.82e-4), (1.23, 0.78e-4), (1.29, 0.21e-4))
"""tuple: `(white dwarf mass, helium layer mass)` in solar masses of the four oxygen-neon models of [R0627] (Sect. 2.2: 3.24e-4, 1.82e-4 and
the last two as the text lists them in order); the log of the layer is straight between the points and held outside them. [Stand-in 6.197 WL3, tier T3, tweak L0.]"""
WD_ONE_HYDROGEN_MASS_SOL = 1.0e-6
"""float: The hydrogen envelope, solar masses, of a hydrogen-atmosphere oxygen-neon white dwarf: the 'maximum expected' 1e-6 [R0627] adopted for
ultra-massive models. [Stand-in 6.197 WL4, tier T1, tweak L0.]"""
WD_HELIUM_CORE_HYDROGEN_FRACTIONS = ((0.15, 2.0e-2), (0.45, 1.0e-3))
"""tuple: `(white dwarf mass, hydrogen envelope as a fraction of the star's mass)` of a hydrogen-atmosphere helium-core white dwarf: the
envelope of a low-mass star is thick (about a hundredth of its mass for the lightest, 'extremely low mass', stars) and thins toward the
flash-limit core; the log is straight between the points and held outside them. [Stand-in 6.197 WL5, tier T6, tweak L0.]"""
WD_THIN_HYDROGEN_FRACTION = 1.0e-10
"""float: The hydrogen fraction of a helium-atmosphere white dwarf whose sequences are not held (the thin-envelope case of the downloaded
sequences, `datasets.white_dwarf_models`). [Stand-in 6.197 WL6, tier T5, tweak L0.]"""
STELLAR_WD_POLLUTED_SHARE = (0.25, 0.50)
# Neutron stars [R3075, R3396, R3746, R3804].
STELLAR_NS_MASS_GAUSSIANS = (("slow", 1.49, 0.19), ("recycled", 1.54, 0.23))
"""tuple: `(population, mean, sigma)` of the observed neutron-star masses in solar masses."""
STELLAR_NS_MASS_FLOOR_SOL = 1.17
STELLAR_NS_MASS_HEAVIEST_SOL = 2.35
STELLAR_NS_MASS_HEAVIEST_SIGMA_SOL = 0.17
STELLAR_NS_MAXIMUM_NONROTATING_MASS_SOL = (2.01, 2.16)
STELLAR_NS_RADIUS_BAND_KM = (11.6, 13.1)
"""tuple: The hull of [R3075]'s 1-sigma radii at 1.4 and 2.08 solar masses; nearly mass independent, not a cap
(J0740+6620 alone is 13.7 +2.6 -1.5 km). GEN.463 owns the radius function."""
# Brown dwarfs: limits in Jupiter masses ([R4170: Table 1]) and in solar masses
# [R0606].
STELLAR_BROWN_DWARF = {
    "deuterium_mj": 13.55, "deuterium_solar_z": 0.0189, "deuterium_z_slope_mj_per_dex": -0.9,
    "deuterium_y_slope_mj_per_0p01": -0.2, "deuterium_reference_y": 0.25, "deuterium_range_mj": (11.0, 16.3),
    "lithium_sol": 0.06, "hydrogen_solar_z_sol": (0.070, 0.074), "hydrogen_zero_z_sol": 0.092}

# Globular clusters (GEN.159, docs/design/galaxy/globular-clusters.md). A cluster is stored as a density component, not as
# stars: its profile is a [R2359] model of one of ten concentrations `KING_W0_RANGE` (inclusive), solved once
# (`physics/king.py`) on `KING_TABLE_POINTS` log-spaced radii and scaled by length. A cluster's systems number its
# mass over the mean mass of its systems, worked out from its age (`generation/system_mass.py`, GEN.598). The tidal
# radius a cluster may not exceed is the Jacobi radius in the galaxy's own mass inside its distance from the center
# (`galaxy/enclosed_mass.py`, GEN.339: it used to be an isothermal halo of the Milky Way's 220 km/s).
KING_W0_RANGE = (3, 12)
KING_TABLE_POINTS = 2000
# Satellite galaxies (GEN.237, docs/design/galaxy/intergalactic-and-halo-contents.md 5.5) are stored the same way: the Clouds
# and Sagittarius as an exponential profile (density falling as exp(-r / a)), the dwarf spheroidals as a Plummer sphere
# (density as (1 + (r / a)^2)^-2.5), each cut off at a tidal radius that is `SATELLITE_TIDAL_OVER_HALF_MASS` times
# its half-mass radius (an exponential at 16 scale lengths holds all but 1e-5 of its mass, a Plummer sphere at
# 7.8 scale lengths 98%; the density is normalised so the cut profile holds the whole mass). The rows are real
# objects, but their sizes are recalled from [R2972] and not checked (the sources were out of reach).
SATELLITE_TIDAL_OVER_HALF_MASS = 6.0

# A generated galaxy's globular cluster system (`generation/clusters.py`, docs/design/galaxy/globular-clusters.md section 8):
# the count from the halo mass (`CLUSTER_SYSTEM_FRACTION_RANGE`); masses lognormal about `CLUSTER_MASS_PEAK_SOL` with `CLUSTER_MASS_SIGMA_DEX`, truncated to
# `CLUSTER_MASS_RANGE_SOL`; half-mass radii lognormal about `CLUSTER_HALF_MASS_RADIUS_PC` (width in dex, growing with
# distance from the center as `(R / reference) ** CLUSTER_RADIUS_GROWTH` (the reference radius in the galaxy's own
# scale lengths, `CLUSTER_RADIUS_REFERENCE_SCALE_LENGTHS`), limited to `CLUSTER_HALF_MASS_RADIUS_RANGE_PC`);
# a fraction `CLUSTER_CORE_COLLAPSED_FRACTION` is core-collapsed (W0 at the top of the range) and the rest draw their
# concentration c from a normal about `CLUSTER_CONCENTRATION_MEAN` (all recalled from [R1827], good to the shape of the distribution). [Fe/H] has two groups, `(fraction, mean, sigma)`: the
# metal-poor halo clusters and the metal-rich ones of the bulge and disk (the two peaks near -1.5 and -0.5), the
# metal-rich group sitting on flattened orbits about the center (median `CLUSTER_BULGE_MEDIAN_PC`, rotating at
# the circular speed of the galaxy's potential, `galaxy/potential.py`) and the halo group on a density falling as r**-3.5 between `CLUSTER_HALO_RADIUS_RANGE_PC`.
CLUSTER_SYSTEM_FRACTION_RANGE = (2.9e-5, 6.0e-5)
"""float: The globular cluster system's mass over its halo's mass, `eta` (GEN.403): [R1829]
(2.9e-5) to [R1831] (6e-5), [R2037] (4e-5) between them. The three disagree by a factor of two,
so each galaxy draws its `eta` log-uniform over the whole range (the standing rule: two in question, the widest range)."""
CLUSTER_SYSTEM_SCATTER_DEX = 0.2
"""float: The scatter of a system's mass about `eta` times the halo, dex ([R2037]: at most 0.2 dex intrinsic)."""
CLUSTER_MASS_PEAK_SOL = 2.0e5
CLUSTER_MASS_SIGMA_DEX = 0.5
CLUSTER_MASS_RANGE_SOL = (1.0e4, 3.0e6)
CLUSTER_HALF_MASS_RADIUS_PC = 5.0
CLUSTER_HALF_MASS_RADIUS_SIGMA_DEX = 0.3
CLUSTER_HALF_MASS_RADIUS_RANGE_PC = (1.5, 40.0)
CLUSTER_RADIUS_GROWTH = 0.3
CLUSTER_RADIUS_GROWTH_FLOOR_PC = 1000.0
"""float: The distance from the center, parsecs (times the galaxy's scale), inside which a cluster's half-mass radius stops shrinking with
`CLUSTER_RADIUS_GROWTH` (`clusters._structure`; GEN.2020): 1 kpc, the halo's inner limit. [Stand-in 6.335 GC4, tier T4, tweak L0]."""
CLUSTER_RADIUS_REFERENCE_SCALE_LENGTHS = 8000.0 / 2600.0
"""float: The radius clusters have their typical size at, in the disk's scale lengths (the Milky Way's 8 kpc over its
2.6 kpc, scaled to the galaxy; GEN.404 took the fixed 8 kpc out)."""
CLUSTER_CORE_COLLAPSED_FRACTION = 0.2
CLUSTER_CONCENTRATION_MEAN = 1.45
CLUSTER_CONCENTRATION_SIGMA = 0.4
CLUSTER_AGE_RANGE_GY = (10.0, 13.0)
CLUSTER_FE_H_GROUPS = ((0.65, -1.55, 0.3), (0.35, -0.55, 0.25))
CLUSTER_BULGE_MEDIAN_PC = 3000.0
CLUSTER_BULGE_DISTANCE_SIGMA_DEX = 0.3
"""float: The width, in dex, of the lognormal of the metal-rich (bulge) clusters' distance about `CLUSTER_BULGE_MEDIAN_PC`
(`clusters._bulge_distance`; GEN.2020). No source gives it; [Stand-in 6.335 GC2, tier T4, tweak L0]."""
CLUSTER_BULGE_INNER_LIMIT_DIVISOR = 3.0
"""float: The metal-rich clusters come no nearer the center than the halo's inner limit (`CLUSTER_HALO_RADIUS_RANGE_PC` low end) divided by
this, a third of it (`clusters._bulge_distance`; GEN.2020); [Stand-in 6.335 GC3, tier T4, tweak L0]."""
CLUSTER_BULGE_FLATTENING = 0.5
CLUSTER_HALO_RADIUS_RANGE_PC = (1000.0, 120000.0)
CLUSTER_HALO_SLOPE = 4.0
"""float: The outer slope of the metal-poor halo clusters' density, `rho ~ (1 + D / Dc)**-gamma` (GEN.297: [R5363] fit the Milky Way's old halo clusters with
the slope fixed at 4.0 and `Dc` 1.7 to 1.9 kpc; [R5361] find `R**-3.9` at large distance; the older fits give 3.5 to 4.0 with `Dc` 0.5 to 2 kpc; [Stand-in 6.335 GC1, tier T2, tweak L0])."""
CLUSTER_HALO_CORE_PC = 1800.0
"""float: The break distance `Dc` of the same law, 1.8 kpc, where the density flattens inward to `D**-2` and below ([R5363]'s fit at slope 4.0: 1.7 to 1.9 kpc; row GC1 of 6.335)."""
CLUSTER_HALO_DISPERSION_KMS = 110.0
CLUSTER_BULGE_DISPERSION_KMS = 60.0

# A cluster's density in the sector gate (`galaxy/component_field.py`, GEN.160): the density a cell gets is the cluster's
# systems inside the cell over the systems a cell holds at density 1, so the cube is integrated: on
# `CLUSTER_CELL_SUBSAMPLES` points a side within `CLUSTER_NEAR_EDGES` cell edges of a cluster's center (where its core
# varies faster than a cell) and at the center alone beyond. The skeleton's bound grows a cluster by
# `CLUSTER_BOUND_SLACK_EDGES` cell edges so a band that holds part of one still qualifies.
CLUSTER_CELL_SUBSAMPLES = 6
CLUSTER_NEAR_EDGES = 3.0
CLUSTER_BOUND_SLACK_EDGES = 2.0
CLUSTER_SMALL_REACH_PC = 256.0
"""float: A component whose tidal sphere is no wider than this (the young open clusters, GEN.244) is found by a window in a
sorted radius in `ComponentField.bound` and `high_band`, not tested one by one: tens of thousands of them are drawn."""
CLUSTER_GRID_PC = 1024.0

# A generated galaxy's young open clusters (GEN.244, `generation/open_clusters.py`, `physics/open_cluster_evolution.py`,
# docs/design/galaxy/intergalactic-and-halo-contents.md 5.14). Every number is from a paper read for this item, none from the
# Milky Way's catalogue of clusters; the sources are in the design note's table.
# Formed: a share of the disk's star formation (the cluster formation efficiency, [R2502],
# [R2502], his equation 45: `Gamma = 1 / (1.15 + 0.6 S^-0.4 + 0.05 S^-1)` for the star formation rate density
# `S` in solar masses per year per kpc2) goes into bound clusters whose initial masses fall as M^-2 between
# `OPEN_CLUSTER_MASS_RANGE_SOL` ([R2542]: slope -2, a physical upper
# limit as high as 1e6; [R2530]: 90% of embedded stars are in groups
# of 100 or more members, masses over 50).
OPEN_CLUSTER_CFE_COEFFICIENTS = (1.15, 0.6, -0.4, 0.05, -1.0)
OPEN_CLUSTER_MASS_RANGE_SOL = (50.0, 1.0e6)
OPEN_CLUSTER_MASS_FUNCTION_SLOPE = 2.0
OPEN_CLUSTER_MAX_COUNT = 100_000
"""int: The most young open clusters a galaxy draws, a program limit (GEN.244). A galaxy shaped to hold its star formation
in a few parsecs would form millions (the cluster formation efficiency rises to 0.7); the draw is cut by raising the low end
of the initial masses until this many are expected, so the clusters left are the heavier ones (the mass function falls as
M^-2, so the lighter ones hold little of the stars). The galaxies the generator draws form 5,000 to 92,000."""
OPEN_CLUSTER_AGE_RANGE_MYR = (OPEN_CLUSTER_AGE_EDGES_MYR[0], OPEN_CLUSTER_AGE_EDGES_MYR[-1])
# Lost: the cluster loses mass to stellar evolution (`OPEN_CLUSTER_EVOLUTION_LOSS`, [R2542: Table 1], rows of
# `(Z, a, b, c)`: the share of the initial mass lost is `10 ** ((log10 t - a) ** b + c)` for `t` in years, above
# `OPEN_CLUSTER_EVOLUTION_LOSS_START_MYR`) and to tidal disruption on a timescale that falls as the cluster loses mass,
# `t_dis = t0 (M / Msun) ** gamma` with `gamma = 0.62`, `t0 = Cenv 1e-4 gamma (rho_amb / (Msun / pc3)) ** -0.5` (Lamers et
# al. 2005 and Lamers, Gieles and Portegies [R2543, R4923], where `Cenv` is 300 to
# 800 Myr and `rho_amb` the mean density where the cluster lies). `Cenv` is drawn once per galaxy, from the seed. A
# cluster whose mass falls below `OPEN_CLUSTER_MASS_RANGE_SOL`'s low end is gone. The solar metallicity of the table
# is Z = 0.02 (its own convention); a cluster's Z is that times 10 ** [Fe/H].
OPEN_CLUSTER_DISRUPTION_GAMMA = 0.62
OPEN_CLUSTER_DISRUPTION_CENV_MYR = (300.0, 800.0)
OPEN_CLUSTER_EVOLUTION_LOSS_START_MYR = 12.5
OPEN_CLUSTER_EVOLUTION_LOSS = (
    (0.0004, 7.06, 0.265, -1.790), (0.0040, 7.06, 0.260, -1.800), (0.0080, 7.03, 0.260, -1.800),
    (0.0200, 7.00, 0.255, -1.805), (0.0500, 7.00, 0.250, -1.820),
)
OPEN_CLUSTER_SOLAR_Z = 0.02
# Sized: a young cluster's half-mass density is 10^(3 +- 1) solar masses per pc3 at ages under 10 Myr and its radius grows
# by a factor of 5 to 10 in its first 100 Myr, then stays (Portegies [R3580],
# [R3580], section 2.3 and figures 8 and 9). Its half-mass radius is `(3 M / (8 pi rho)) ** (1/3)` at birth;
# a tidally limited one keeps a sixth of its Jacobi radius at most [Henon's tidally filling cluster,
# recalled, to verify]: the profile is cut at six half-mass radii (`SATELLITE_TIDAL_OVER_HALF_MASS`), so the cap is
# a sixth of the Jacobi radius.
OPEN_CLUSTER_HALF_MASS_DENSITY_LOG10 = {"mean": 3.0, "sigma": 1.0}
OPEN_CLUSTER_EXPANSION_FACTOR_RANGE = (5.0, 10.0)
OPEN_CLUSTER_EXPANSION_AGE_GY = 0.1
# Placed: where stars of the cluster's age lie (`galaxy.density.population_densities`, the `young` population under
# 0.1 Gy and the `intermediate` one over it), on the circular orbit of the disk with that population's dispersion.
# A cluster's stars share one [Fe/H] to within `COMPONENT_FE_H_SIGMA["open_cluster"]`, which stands in for the
# homogeneity of open clusters [stand-in, to verify]; its value is the disk's mean at its radius, drawn with the
# population's scatter.
OPEN_CLUSTER_DISK_POPULATION_EDGE_GY = 0.1

# The galaxy density model's fixed Milky Way structure
# (`galaxy.density`, GEN.118, GEN.119): everything that isn't a
# `GalaxyShape` field, as ratios to those fields so it scales with the
# galaxy. Sources: [R0422] (ARA&A 54:529, "BHG16"),
# [R1202] (ApJ 445:716), [R4649] (MNRAS 435:1874).
#
# The reference radius, over the thin disk's scale length: the radius the populations' motions are characterised at,
# the nebula and star-formation profiles are quoted at, and the bar and the satellites' frame are angled from. A
# stand-in ratio from the Milky Way's R0 = 8.2 kpc and L = 2.6 kpc (BHG16), scaled to whatever galaxy this is; it
# fixes no position in the galaxy (GEN.404 removed the home position and the density's calibration point).
REFERENCE_RADIUS_SCALE_LENGTHS = 8200.0 / 2600.0
# The thick disk's mass, length and height, the bulge's axes and angle, and the stellar halo's share are drawn
# from the galaxy seed (`galaxy.structure_draw`, GEN.532, GEN.533); the Milky Way's published ones (BHG16: a thick
# disk of 900 pc and 2.0 kpc against the thin disk's 300 pc and 2.6 kpc; [R1202]'s G2 bulge fit with
# y0/x0 = 0.392 and z0/x0 = 0.272) are `galaxy.structure.REFERENCE_STRUCTURE`, a check target. The bulge is the bar's
# boxy/peanut core, as COBE/DIRBE sees it edge-on: rho = exp(-r_s^2 / 2) with r_s^4 =
# ((x/x0)^2 + (y/y0)^2)^2 + (z/z0)^4; `bulge_scale_radius_pc` is x0 (along the bar).

# The nuclear star cluster and the nuclear stellar disk (GEN.280, docs/design/galaxy/realistic-galactic-core.md 3), the
# two structures at the real center, are density terms of the model. Both are ratios to the galaxy's own bulge, so
# a toy galaxy gets a proportionate center, and `GalaxyShape.nuclear_amplitude` (1 is the observed center, 0 is
# none) scales the pair together. Calibrated on the default Milky Way-scale model, whose bulge holds 3.9e10 solar
# masses at 0.4 solar masses a system (the real bulge's 1.5e10 is in the model's units 2.6 times that, as every
# component's is; the totals are tuned to star counts, not to mass). The cluster's mass is drawn from the galaxy's
# stellar mass (`galaxy.structure_draw`, GEN.402: [R1538, R3273], or none); the disk's from the stellar mass
# too (GEN.628: [R1487]), 65% of an exponential disk of scale length 90 pc lying inside 200 pc.
# The size ratios below are STAND-INS (gap plan 6) from the Milky Way's measured center, kept until a size law is read.
NUCLEAR_CLUSTER_SCALE_RATIO = 2.07 / 1580.0
"""float: The cluster's Hernquist scale radius over the bulge scale radius (2.07 pc against 1,580 pc: a half-mass
radius of 5 pc, a projected half-light radius of 3.8 to 4.2 pc, against the observed 4.2)."""
NUCLEAR_DISK_LENGTH_RATIO = 90.0 / 1580.0
NUCLEAR_DISK_HEIGHT_RATIO = 35.0 / 1580.0
"""float: The nuclear disk's exponential scale length and `sech^2` scale height over the bulge scale radius (90 and
35 pc; the observed height is 30 to 45 pc, recalled)."""
NUCLEAR_RESOLUTION_PC = 2.0
"""float: The radius of the grid's core ball (shell 0, half the 4 pc shell depth). The cluster's cusp is held below
the radius at which its density equals the ball's mean, so the ball's cell holds exactly the cluster's mass inside
2 pc and no cell is asked for a density the grid cannot hold (`galaxy.density.model_terms`). The nuclear disk is switched off
when its length (`NUCLEAR_DISK_LENGTH_RATIO` times the bulge radius) is under it (GEN.614)."""

# The galactic center's gas and young stars (GEN.282, `galaxy.core_gas`, docs/design/galaxy/realistic-galactic-core.md 3.4).
# A bar carries the gas of its gap inward (`BAR_GAP_RADIUS_RATIO`) and piles it into a ring at the center, the central
# molecular zone; the ring forms stars at a small share of what comes in. All three are from the review of Henshaw et al.
# 2023 (PPVII, [R1909], read): the bar's gap gas leaves on a Gy (the simulations behind `BAR_GAP_STAR_FORMATION_FLOOR`),
# the inflow to the ring is 0.8 solar masses a year for the Milky Way (30% efficiency of the
# dust lanes' flow) against a star formation rate of 0.07 (Table 1: source counts 0.07, integrated light 0.07 to 0.09, more
# or less constant over the last 5 Myr to 100 Myr), by continuity `inflow = star formation + outflow + growth` (their eq. 1).
CORE_GAS_INFLOW_TIME_GY = 0.6
"""float: The time the bar takes to carry the gas of its gap to the center, Gy. The simulations the gap is read from remove the gas "on 1 Gyr timescales"; the exponential infall of
GEN.1230 leaves the inner rings about 40 percent less gas than the halo-growth inflow did, so 0.6 Gy (inside a factor of two of that "1 Gyr") gives the measured 0.8 solar masses a year
for the Milky Way shape (it was 1.0 Gy for 0.8). A stand-in tuned to a published statistic (tier T2, level L2, row CG1 of the registry, GEN.725)."""
CORE_STAR_FORMATION_PER_INFLOW = 0.07 / 0.8
"""float: The ring's star formation rate over the gas inflow to it (the Milky Way's measured 0.07 over 0.8 solar masses a
year; one galaxy measured, so a stand-in for the ratio in others) [R, stand-in for other galaxies]."""
CORE_RING_WIDTH_OVER_RADIUS = 0.5
"""float: The ring's full width at half maximum over its radius: the atlas of nuclear rings counts a ring only when its width is at most half its radius
([R5359], section 2), and the Milky Way's 50 pc over 100 pc is that limit. The edge of the definition, not a measured mean (GEN.1846, row NR3 of the registry, tier T6, tweak L1)."""
CORE_RING_HEIGHT_OVER_RADIUS = 0.3
"""float: The ring's vertical scale height over its radius: the Milky Way's 30 pc over 100 pc; no measurement of the shape of other rings was found, so the ratio is
a stand-in (GEN.1846, row NR4, tier T9, tweak L3: the ring is thin against its width either way and the young stars it holds are 4 scale heights deep at most)."""
CORE_RING_TOOMRE_Q = 1.0
"""float: The Toomre parameter the gas of the ring settles at (GEN.1846): a ring that holds more gas than `Q = 1` forms stars and loses it faster than the bar supplies it, so
the ring holds the gas at marginal stability, `Sigma = kappa sigma / (pi G Q)`, or what the bar has brought in over the ring's age, whichever is less. [R3720] find the Milky Way's
central molecular zone at Q = 0.94 (their Sec. 4.1, Sigma 1e3, kappa 2.61, sigma 5 km/s); the rings of [R5358] hold a few 1e8 solar masses of gas whatever their stars, which `Q = 1`
gives (1.3e8 in a 540 pc ring at 5 km/s). The dispersion is the ring's own, drawn with the galaxy's seed (GEN.1847, row RG1; row NR5, tier T2, tweak L1)."""

# The most massive cluster a ring can form and the clouds that disrupt it (GEN.1195, `physics/cluster_maximum_mass.py`,
# `physics/open_cluster_evolution.cloud_shock_mass_lost_sol`). The maximum is [R3720] (MNRAS 469,
# 1282, [R3720], read Eqs 1 to 11, section 5 and footnote 9): `M_cl,max = eps Gamma M_T f_coll`, with the Toomre
# mass `M_T = 4 pi^5 G^2 Sigma_g^3 / kappa^4` and the collapsed fraction `min(1, t_fb / t_ff,2D) ** 4`.
CLUSTER_MAX_MASS_EFFICIENCY = 0.1
"""float: The star formation efficiency of a collapsing cloud (`eps`, Eq 10; [R2530] give 0.1 to 0.3 for embedded
clusters, 0.03 to 0.06 for nearby clouds; the paper takes 0.1 and a factor of three either way)."""
DISK_GAS_DISPERSION_KMS = 10.0
"""float: The one-dimensional velocity dispersion of the gas of a disk (10 km/s), the value [R3720] take for the Milky Way (Section 4.1; the central ring's is drawn by the galaxy's seed, `structure_draw.draw_nuclear_ring`, GEN.1847); it sets
the Toomre parameter `Q = kappa sigma / (pi G Sigma_g)` (Eq 5) [stand-in: one galaxy's values for every galaxy]."""
CLUSTER_FEEDBACK_FIRST_SUPERNOVA_MYR = 3.0
CLUSTER_FEEDBACK_ENERGY_RATE_CM2_S3 = 0.16
CLUSTER_STAR_FORMATION_PER_FREE_FALL = 0.012
CLUSTER_MIDPLANE_GRAVITY_FACTOR = 3.0
"""The feedback time of Eq 4 to 7: the time of the first supernova (3 Myr), the energy injection rate per unit stellar mass
(0.16 cm2 s-3), the star formation per free-fall time of the gas (0.012; [R2510]) and the factor
for the gravity of the stars in the mid-plane density (`phi_P` = 3)."""
CLUSTER_SHOCK_GIELES_COEFFICIENT_GYR = 2.0
CLUSTER_SHOCK_GIELES_NUMERATOR = 5.1
CLUSTER_SHOCK_REFERENCE_MASS_SOL = 1.0e4
CLUSTER_SHOCK_REFERENCE_RADIUS_PC = 3.75
"""Disruption by passing molecular clouds ([R1555], Eq 24):
`t_dis = 2.0 S (M / 1e4) (3.75 pc / r_h) ** 3` Gyr with `S = 5.1 / (Sigma_n rho_n)`, `Sigma_n` the surface density of the
clouds and `rho_n` their density (5.1 is the solar neighbourhood's 170 times 0.03 as the paper writes it)."""
CORE_RING_CLOUD_SURFACE_DENSITY_MSUN_PC2 = 5.0e3
CORE_RING_CLOUD_DENSITY_MSUN_PC3 = 150.0
"""float: The clouds of the central ring that disrupt its clusters: the Brick, the template cloud, at 5e3 solar masses per pc2,
and the mean molecular density of the ring at 150 solar masses per pc3 ([R2505],
sections 3.1.2.6 and 3.1.3: 5.7 Myr for a cluster of 1e4 solar masses and half-mass radius 0.5 pc; they call it an upper
limit of the disruptive potential, and the ring's own density from the generated ring is 17, a factor of nine lower)
[stand-in: one template cloud for every galaxy]."""
# The bar's long axis leads the Sun-center line by an angle drawn from the seed (`galaxy.structure_draw.draw_bar`);
# the Milky Way's is 27 degrees (its near end at positive galactic longitude; [R4649], BHG16: 28-33).

# The stellar halo (GEN.234, docs/design/galaxy/intergalactic-and-halo-contents.md 2.1 and 4) replaces the flat
# floor GEN.78 put under the density (0.1% of the local density everywhere, half the real halo at the Sun
# and 200 to 340,000 times too much at 50 to 262 kpc). It is a spheroid with a broken power law,
# `A * (max(m, core) / break) ** -n` with `m = sqrt(R**2 + (z / q)**2)`, `n` the inner slope inside the break and
# the outer slope beyond it. Radii are ratios to the thin disk's scale length (2.6 kpc in the Milky Way), so a
# galaxy of any size gets a halo that scales with it. Sources: [R1026] (1.5e9 solar masses), SDSS
# fits (inner slope 2.3 to 3.3, outer 4.6 to 4.8, break 17 to 27 kpc, flattening 0.6 to 0.8), all in the design
# note.
HALO_SCALE_LENGTH_PC = 2600.0
HALO_BREAK_RATIO = 25000.0 / HALO_SCALE_LENGTH_PC
"""float: The break radius over the disk scale length (25 kpc, 9.6 scale lengths)."""
HALO_CORE_RATIO = 500.0 / HALO_SCALE_LENGTH_PC
"""float: The radius inside which the halo is flat, over the disk scale length (500 pc; the bulge dominates there)."""
HALO_INNER_SLOPE = 2.5
HALO_OUTER_SLOPE = 4.5
HALO_AXIS_RATIO = 0.7
# The halo's amount is the galaxy's own (`galaxy.structure.stellar_halo_system_fraction`, GEN.532): its mass over
# the galaxy's stellar mass drawn from the placeholder law of `galaxy.structure_draw`; the amplitude is solved from it
# like `k_norm` (`galaxy.density.halo_terms`).

# The sector profile (GEN.235, docs/design/galaxy/intergalactic-and-halo-contents.md 5.3): what a place sets for the
# rules that never change by place. A first model, not a fit, in the design note's order. The thin disk's, the
# bulge's and the halo's velocity dispersions are the galaxy's own (`galaxy.structure`, GEN.532); the rest are the
# middle of the note's ranges (a cluster 1 to 15 km/s inside and its orbit outside); `rotation` says what the
# population's net motion follows. [Recalled, to verify.]
# These are one-axis dispersions, the kind the observed ranges are quoted in (a line-of-sight value): the profile states
# them as three-axis totals, `sqrt(3)` times these, like the disk's, bulge's and halo's (GEN.284), and the pair and
# planet limits read the one-axis value back (`generation.place_terms.from_profile`).
STELLAR_POPULATION_DISPERSION_KMS = {
    "cluster": 8.0,
    "satellite": 25.0,       # the dwarfs' and Clouds' own 20 to 30 km/s (design note 5.3)
    "satellite_young": 25.0, "satellite_intermediate": 25.0,       # the same satellite, so the same motion (GEN.526)
    "nuclear_cluster": 150.0, "nuclear_disk": 80.0,
}
# A young open cluster's stars (GEN.244) take the thin disk's age heating of their own bin, from the galaxy's structure
# (`galaxy.structure.disk_dispersion_kms`), not a value here.
STELLAR_POPULATION_ROTATION = {
    "young": "disk", "intermediate": "disk", "old": "disk", "bulge": "bar", "halo": "none", "cluster": "orbit",
    "satellite": "orbit", "satellite_young": "orbit", "satellite_intermediate": "orbit",
    "nuclear_cluster": "none", "nuclear_disk": "disk",
}
STELLAR_POPULATION_ROTATION.update({name: "disk" for name in OPEN_CLUSTER_POPULATIONS})
# A cluster carries its own [Fe/H] (`physics.metallicity`); until the component table (GEN.237) gives each one
# its own, the profile of a cluster cell shows the two peaks of the Milky Way's clusters (-1.5 and -0.5,
# docs/design/galaxy/globular-clusters.md), as `(share, mean, sigma)`; the shares are recalled (about two thirds are the
# metal-poor ones).
METALLICITY_CLUSTER_PEAKS = ((0.65, -1.5, 0.3), (0.35, -0.5, 0.3))
# Where a cell holds components (GEN.237) the peaks of its `cluster` and `satellite` populations are the components'
# own [Fe/H], each with this scatter (dex), weighted by the systems each puts in the cell; the peaks below stand in
# for a place no component reaches (a sample drawn without a profile). A satellite's stand-in is the Clouds'
# and dwarfs' middle (LMC about -0.4, SMC about -0.9, the dwarf spheroidals -1.0 to -2.1, recalled).
COMPONENT_FE_H_SIGMA = {"cluster": 0.15, "satellite": 0.3, "open_cluster": 0.05}
METALLICITY_SATELLITE_PEAKS = ((1.0, -1.2, 0.5),)

# A satellite's star formation history (GEN.526, `galaxy.satellite_history`, docs/design/galaxy/intergalactic-and-halo-contents.md
# 5.5). Worked out from what its row holds (stellar mass, half-light radius, mean stellar age), with no value from the
# Clouds' own histories (those are the test targets of `tests/test_satellite_history.py`, never inputs).
SATELLITE_HISTORY_SPAN_GY = STELLAR_POPULATION_AGE_RANGES_GY["satellite"][1]
"""float: How long ago a satellite's first stars formed, Gy: the top of the age window, which is the age of the
Universe in this model. Its history runs from there to the present."""
STAR_FORMATION_LAW_COEFFICIENT = 2.5e-4
"""float: The Schmidt-Kennicutt law's coefficient: the star formation rate per area is this times the gas per area (solar
masses per pc2) to `STAR_FORMATION_LAW_EXPONENT`, in solar masses per year per kpc2 ([R2321], eq. 4:
(2.5 +/- 0.7) e-4, read in [R2321])."""
DISK_LAW_COEFFICIENT_SHARE = 0.95
"""float: The share of `STAR_FORMATION_LAW_COEFFICIENT` the thin disk's rings use (GEN.1202). The coefficient is a mean over spirals ([R2321], (2.5 +/- 0.7)e-4,
so 28% either way) and the Milky Way is known to sit below it at the Sun's radius; 0.95 is a nudge inside that range [I] that takes the disk's gas at 8 kpc from
10.26 to about 10.7 solar masses per pc2, inside the measured 11.9 +/- 1.6 ([R3002: Table 2]), with the depletion time (1.0 to 4.2 Gy) and the present rate
(1.65 +/- 0.19 a year) still inside their measured ranges. The central ring's gas no longer follows this gas (GEN.1846: it is the marginally stable gas of the ring's own rotation unless the bar's delivery is less), so the nudge is held by the disk's own measured ranges alone. Row GI4 of 6.124a (tier T2, tweak L1). The satellites' history keeps the plain coefficient."""
SATELLITE_GAS_TO_STELLAR_SCALE_LENGTH_RATIO = 1.8
"""float: A satellite's gas disk scale length over its stars' (GEN.1192). The HI of a late-type dwarf reaches 1.8 +/- 0.8 times
the optical diameter, the extent defined as 6.4 disk scale lengths ([R4277],
abstract read); the extent ratio is read as the scale length ratio [I], and the Clouds' gas (Large Cloud 4.8e8 solar masses,
[R4201], abstract read) is the check, within a factor of 2.5."""
SATELLITE_STAR_FORMATION_THRESHOLD_MSUN_PC2 = 3.0
"""float: The gas surface density below which a satellite forms no stars, solar masses per pc2. [R3951] (ApJ 609,
667, read in [R3951]) puts the empirical threshold at 3 to 10 and the point where the gas turns cold
at about 10 (some H II regions form at 2 to 4); the lower end is taken [I], so a dwarf with a trace of gas still forms
stars."""

# How deep one dense cell is filled (GEN.281, docs/design/galaxy/realistic-galactic-core.md 4.2). A cell that expects more
# systems than the cell star ceiling fills only the stars at or above the fill luminosity cap; the rest is
# unresolved, its count and mass computed from the address and never stored. Both are galaxy settings (`planetgen
# plan --cell-star-ceiling` and `--fill-luminosity-cap`, stored on `galaxy_shape`). Ordinary space never reaches the
# ceiling (a cell of the Milky Way's bar holds about a thousand systems).
CELL_STAR_CEILING = 5_000.0
"""float: The default cell star ceiling, systems a cell expects before it is filled only down to the cap (14
minutes of generation, 2.4 GB, at the measured 16.4 ms and 48 KiB a system)."""
CELL_SECONDS_PER_SYSTEM = 0.02
"""float: What generating one system of a crowded cell takes, seconds (measured with the galactic core's cells, GEN.364:
about 20 ms), for the estimate beside the cell star ceiling on the Generate page."""
CELL_BYTES_PER_SYSTEM = 48 * 1024
"""int: What one generated system takes in the database, bytes (GEN.281's measurement, 48 KiB)."""
FILL_LUMINOSITY_CAP_SOL = 100.0
"""float: The default fill luminosity cap, solar luminosities: the dimmest star a cell above the ceiling resolves.
The lowest a cap can be is the brightest white dwarf (`WD_LUMINOSITY_RANGE_SOL`), the dimmest threshold the star
model takes."""
TIER_DOMINANCE_SHARE = 0.5
"""float: The share of a band's density a term must reach for the band to take that term's tier
(`galaxy.scatter_limits`): the nuclear terms for the core tier, the halo for the halo tier (GEN.333)."""

CORE_TIER_FACTOR = 1.10
"""float: How much higher than the baseline the core's scatter limits default (docs/design/galaxy/realistic-galactic-core.md
5.1, Boss): the core luminosity floor and mass limit follow the galaxy's baseline times this until they are set."""
HALO_MIN_LUMINOSITY_SOL = 500.0
"""float: The default halo luminosity floor, solar luminosities (GEN.283, Boss 1:09 AM EDT 2026-10-16)."""
HALO_MIN_LUMINOSITY_RANGE_SOL = (50.0, 4.0e6)
"""tuple: The lowest and highest halo luminosity floor `plan` accepts (Boss, 10:06 PM EDT 2026-10-15: lowest 50)."""

# Gas and dark matter in a cell (docs/design/galaxy/intergalactic-and-halo-contents.md 2.4 and 2.6). The ambient medium
# is whichever of three is densest: the disk's interstellar medium (about 1 H per cm3 at the plane near the Sun
# [recalled], scaled by the cold-gas fraction), the hot halo (1e-4 per cm3 at 50 kpc falling as r^-1.5 [recalled]),
# and the intergalactic medium (the cosmic mean 1.9e-7 H per cm3, the Local Group 25 times that). Radii scale
# with the galaxy's disk scale length like the stellar halo's. 0.0326 solar masses per pc3 per H per cm3 is
# hydrogen plus helium (the note's 1.9e-7 H per cm3 is 6.2e-9 solar masses per pc3).
DISK_ISM_DENSITY_CM3 = 1.0
HOT_HALO_DENSITY_CM3 = 1.0e-4
HOT_HALO_REFERENCE_PC = 50000.0
HOT_HALO_SLOPE = 1.5
HOT_HALO_CORE_PC = 1000.0
COSMIC_MEAN_DENSITY_CM3 = 1.9e-7
LOCAL_GROUP_GAS_OVERDENSITY = 25.0
GAS_SOLAR_MASS_PER_PC3_PER_CM3 = 0.0326
# The NFW dark-matter halo of docs/design/galaxy/galactic-potential.md (M_h = 5.4e11 solar masses, r_h = 16 kpc): 0.0091
# solar masses per pc3 at the Sun. Both scale with the disk scale length (a flat rotation curve: mass over radius
# is constant).
DARK_MATTER_SCALE_MASS_SOLAR = 5.4e11
DARK_MATTER_SCALE_RADIUS_PC = 16000.0

# Pre-placed bright stars (star_population.sample_bright_stars): the
# mass grid, in log-spaced cells over the IMF's range, on which the chance
# of a star being at least the threshold's brightness is tabulated.
BRIGHT_STAR_MASS_GRID_CELLS = 4000

BRIGHT_TABLE_FE_H_STEP_DEX = 0.25
"""float: The width, dex, of the [Fe/H] bins the bright-star sampling tables are built at (GEN.651): a star's lifetimes
and giant branch follow its birth [Fe/H], so a table's cell bounds are valid for the stars of its own bin only."""

BRIGHT_TABLE_BIN_GRID_CELLS = 500
"""int: The mass cells of a sampling table of an [Fe/H] bin other than the reference composition's
(`BRIGHT_STAR_MASS_GRID_CELLS` has the reference one's, which works out the share the counts use): such a table's
bounds already stretch over the bin's lifetimes, by more than a coarse cell's width, and it takes an eighth of the time
to build, which the worker warm pays for every bin of every population (GEN.651)."""

BRIGHT_TABLE_BOUND_MARGIN = 1.1
"""float: What a table's cell bound is multiplied by so a star anywhere in its [Fe/H] bin is under it (calibrated by
`tests/test_star_population.py`, which draws masses and compositions across every bin and checks the ratio)."""
BRIGHT_TABLE_EVOLVED_MARGIN = 2.0
"""float: What the greatest measure of the windows after the main sequence read at a cell's masses is multiplied by to bound
every mass of the cell (GEN.935): the pieces of a track as spiky as the thermal pulses fall differently for each mass, a
few tens of percent either way. `tests/test_star_population.py` draws masses and compositions across every bin and checks it."""
BRIGHT_TABLE_MAIN_SEQUENCE_SLACK = 1.1
"""float: How much brighter than its threshold a cell's bound reads the main sequence (GEN.652): the MIST rows step by a
few percent over a few tenths of a percent of mass, so the end of a cell's main sequence is read a tenth brighter."""

OBJECT_FIRST_CAPACITIES = (1, 2, 4, 8, 16)
"""tuple: The object counts a sector can take in the object-first scatter (PERF.58): its capacity is the smallest
of these that its expected count rarely exceeds (`OBJECT_FIRST_TAIL`); an object past it is dropped."""

OBJECT_FIRST_TAIL = 1.0e-4
"""float: The chance a sector's Poisson count may exceed its capacity (PERF.58)."""

SCATTER_COVERS_REACH = True
"""bool: The bright-star and mass passes draw the grid's whole reach (262 kpc by default), the bands beyond the outline
included (GEN.322). Always true in a run; the tests turn it off, because a toy galaxy's fixed-size halo would fill the
reach with stars."""

OBJECT_FIRST_FAR_PIECES = 16
"""int: Steps of colatitude each hemisphere of a far run of shells is cut into when the shells too faint to bound one
by one are drawn together (`object_first.ReachGroups.far`, GEN.322)."""

OBJECT_FIRST_FAR_STEPS = 128
"""int: A far run of shells is as thick as 1/this of its distance from the center (`ReachGroups.far_blocks`)."""

OBJECT_FIRST_FAR_MEAN = 4.0
"""float: A shell beyond the outline is drawn on its own, in groups of bands, while its coarse bound expects at least
this many stars; the shells past the last such one are drawn together (GEN.322). A waste of this many candidates a shell
costs about a hundred microseconds, so it is not set to keep the loss under 10%."""

OBJECT_FIRST_GROUP_BANDS = 64
"""int: Beyond the galaxy's outline the object-first scatter bounds the density over groups of this many bands (GEN.322),
the group's bound being taken at its nearest point; a pass to the 262 kpc reach would otherwise bound 6.75e9 bands."""

POISSON_REJECTION_MEAN = 10.0
"""float: From this mean up `util/poisson.py` draws a Poisson count by transformed rejection (constant time);
below it, by Knuth's method (PERF.60)."""

BINARY_MASS_RATIO_RANGE = (0.1, 1.0)
"""tuple: The ends of the mass ratio q = M2/M1 of a primary's companion ([R3108]:15, who count
companions with q > 0.1); the secondary shares the primary's age. The law over it is `generation/mass_ratio.py` (GEN.951)."""

MASS_RATIO_BREAK = 0.3
"""float: Where the mass ratio's small-q power law meets its large-q one ([R3108], Eqn. 2); the density is continuous there."""

MASS_RATIO_TWIN_FROM = 0.95
"""float: The mass ratio from which the twin excess is spread, to 1 ([R3108: Table 1])."""

# The tables below are [R3108: Table 13], one row per primary mass of `COMPANIONS_PER_DECADE_BY_PRIMARY_MASS` (straight
# in log mass between them, flat past either end) and one column per `COMPANION_LOG_PERIODS_DAYS`; the mass ratio of a companion is
# drawn from the mix of the four periods' laws in the shares of that table's companions per decade, the period itself being drawn
# after the masses (`generation/mass_ratio.py`).
MASS_RATIO_TWIN_EXCESS = (
    (0.30, 0.20, 0.10, 0.0),
    (0.22, 0.10, 0.0, 0.0),
    (0.17, 0.0, 0.0, 0.0),
    (0.14, 0.0, 0.0, 0.0),
    (0.08, 0.0, 0.0, 0.0),
)
"""tuple: Per primary mass and period, the excess fraction of the companions with q > 0.3 that are twins, spread evenly over
`MASS_RATIO_TWIN_FROM` to 1 (F_twin). Their upper limits (< 0.03) are read as none."""

MASS_RATIO_LARGE_Q_SLOPE = (
    (-0.5, -0.5, -0.5, -1.1),
    (-0.5, -0.9, -1.4, -2.0),
    (-0.5, -1.7, -2.0, -2.0),
    (-0.5, -1.7, -2.0, -2.0),
    (-0.5, -1.7, -2.0, -2.0),
)
"""tuple: Per primary mass and period, the power-law slope of the mass-ratio density over q = 0.3 to 1 (gamma_largeq)."""

MASS_RATIO_SMALL_Q_SLOPE = (
    (0.3, 0.3, 0.3, 0.3),
    (0.2, 0.1, -0.5, -1.0),
    (0.1, -0.2, -1.2, -1.5),
    (0.1, -0.2, -1.2, -1.5),
    (0.1, -0.2, -1.2, -1.5),
)
"""tuple: Per primary mass and period, the power-law slope of the mass-ratio density over q = 0.1 to 0.3 (gamma_smallq)."""

BROWN_DWARF_COMPANION_CHANCE = 0.057
"""float: The chance a star heavier than the hydrogen-burning limit has a brown dwarf companion besides its stars (GEN.899,
GEN.331). The `star-count` table counts stars, so a companion drawn under the limit used up one of its places (an M2V primary lost
nearly half of them); the brown dwarfs are an extra member in this share of the systems instead. Its axis is the law below, so
the share of these that lie at 28 to 1,590 AU (about 0.56 after the room other members leave) is the 3.2% ([R3048] find 3.2% (+3.1, -2.7) of solar-type
stars with a companion of 0.013 to 0.075 solar masses at 28 to 1590 AU). Stand-in tier "Unverified" (second-hand), tweak scale L2
(the total is the 3.2% over the window's share of the law)."""

BROWN_DWARF_AXIS_RANGE_AU = (10.0, 5000.0)
"""tuple: `(inner edge of the desert, widest axis)` of the law a brown dwarf's orbit about the rest of its tree follows (GEN.331):
the density per decade of axis is flat from the inner edge outward ([R3048]'s companions at 28 to 1590 AU are flat in log axis, and the
wide companions known to a few thousand AU keep the run to 5,000 AU), and `BROWN_DWARF_DESERT_KEEP` of it inside the edge. Stand-in
tier "Educated guess based on needed output" for the outer end, tweak scale L3."""

BROWN_DWARF_DESERT_KEEP = 0.01
"""float: The density of the brown-dwarf law inside the desert's inner edge (`BROWN_DWARF_AXIS_RANGE_AU[0]`) as a share of its density
outside it: [R3048] find under 0.6% of solar-type stars with a brown dwarf at 3 to 10 AU, and the law keeps 1% of its draws there,
which is 0.2% of the brown dwarfs. Stand-in tier "Unverified", tweak scale L2."""

BROWN_DWARF_PAIR_SHARE = 0.15
"""float: The share of brown-dwarf companions that are a pair of two brown dwarfs (GEN.331; the resolved binary fraction of the field's
brown dwarfs is 15%, Burgasser et al., Protostars and Planets V, recalled). Stand-in tier "Confident unverified", tweak scale L0."""

BROWN_DWARF_PAIR_AXIS_LOG10_AU = (0.6, 0.4)
"""tuple: `(mean, sigma)` of the log10 axis, AU, of the pair of a brown-dwarf pair (GEN.331): the pairs of the field peak near 4 AU
and almost all lie inside 20 AU (Burgasser et al., recalled). Stand-in tier "Confident unverified", tweak scale L0."""

BROWN_DWARF_PAIR_MASS_RATIO_RANGE = (0.8, 1.0)
"""tuple: The second brown dwarf of a pair is this share of the first's mass, drawn uniformly (GEN.331): the pairs of brown dwarfs are
nearly equal in mass (q over 0.8 for most; Burgasser et al., recalled). Stand-in tier "Confident unverified", tweak scale L0."""

PLANETARY_MASS_COMPANION_CHANCE = 0.005
"""float: The chance a star heavier than the hydrogen-burning limit has a planetary-mass companion (GEN.331): a member of its tree under
the deuterium-burning limit, 5 Jupiter masses up, on the brown-dwarf axis law. Directly imaged companions of 5 to 13 Jupiter masses
at tens to hundreds of AU are found round under 1% of the stars surveyed (recalled; the surveys give 0.5 to 1%). Stand-in tier
"Unverified", tweak scale L0."""

PLANETARY_MASS_COMPANION_RANGE_JUPITER = (5.0, 13.0)
"""tuple: The masses a planetary-mass companion is drawn over, Jupiter masses, from the brown-dwarf mass function continued below
the deuterium limit (`BROWN_DWARF_MASS_FUNCTION_SLOPE`). Stand-in tier "Educated guess based on inferred physics", tweak scale L0."""

# --- Close-binary types (GEN.270, `generation/multistar.py`, docs/design/multi-star-systems.md 13.2) ---
SPECTROSCOPIC_MAX_AXIS_AU = 0.26
"""float: A pair closer than this is a spectroscopic binary (the catalogue's "close detached binary, a under 0.26 AU",
design note 13.1); `MemberTree.spectroscopic_nodes`."""

CONTACT_TERTIARY_KEEP_SHARE = 0.48
"""float: The share of the contact binaries that hold the placed star and have a tertiary which keep it (GEN.270). The
member-tree draw gives 88% of contact binaries a tertiary (94% before the mass ratios of GEN.951, 84% before GEN.652 read the
stars' radii from MIST), because the stability screen leaves the inner pair of a hierarchy only short periods; stripping the others
from 52% of those where the pair holds the placed star brings the share to the catalogue's 60% (measured over 120,000 seeded disk
systems: 34% with none kept, 88% with all kept, the twins of GEN.951 making more of the pairs that are alone; it was 26% kept
before; a stand-in until GEN.631's fill measures it again)."""

YOUNG_GROUP_AGE_MAX_YR = 3.0e5
"""float: A massive system (O or early B, a birth mass of `mass_boundaries.B_SUBCLASS_LOWER_MASS_SOL`'s early-B limit and up) older than this is
never drawn as a young group (the design note's 0.3 Myr, GEN.327). The share that is a group is the `young-group` row of
`SYSTEM_TYPE_RATES`."""

YOUNG_GROUP_DECAY_AGE_RANGE_YR = (1.0e4, 4.0e4)
"""tuple: The range a group's `decay_age_yr` is drawn from, log-uniform: trapezia decay in 1e4 to 4e4 years ([R0075],
1701.03440, 1908.11437; multi-star-systems.md 3.3). A group younger than its decay age is stored as a group, an older one is
drawn as its remnant."""

YOUNG_GROUP_SIZE_WEIGHTS = {3: 0.3, 4: 0.4, 5: 0.3}
"""dict: The weight of each member count of a young group. The Orion Trapezium has 4 to 5 members and the catalogued
trapezium-type multiples run from 3; the weights are a stand-in [P, bracket 3 to 5 members] until a count by size is read."""

YOUNG_GROUP_RADIUS_AU_RANGE = (3.0e3, 3.0e4)
"""tuple: The radius within which a young group's members are drawn, in AU, log-uniform (a stand-in [P]: the Trapezium's
core is some 0.03 pc, 6e3 AU; the bracket is a factor of 3 either side of it)."""

YOUNG_GROUP_VELOCITY_DISPERSION_KMS = 2.5
"""float: The one-dimensional velocity dispersion of a young group's members, km/s (a stand-in [P]: the Orion Trapezium
cluster is some 2 to 3 km/s, recalled, not read in this repository). Each component of a member's velocity is a draw of it."""

YOUNG_GROUP_REMNANT_MAX_AXIS_AU = 300.0
"""float: The widest axis of the hierarchy a decayed group leaves, AU (a stand-in [P]): the lightest member is ejected and the
rest harden, so the remnant is tighter than the field's draw (multi-star-systems.md, `decayed-trapezium-remnant`)."""

MERGER_MASSIVE_MIN_MASS_SOL = 9.0
"""float: The birth mass from which a star counts as massive for the merger-product and mass-gainer shares (the
early-B and O stars, `mass_boundaries.B_SUBCLASS_LOWER_MASS_SOL`; [R1071] give the 8% and 20% for O and early-B stars)."""

YOUNG_POPULATION_MAX_AGE_GY = STELLAR_POPULATION_AGE_RANGES_GY["young"][1]
"""float: The age under which a star belongs to the young population, Gy: the gate of the Be stars, the massive merger
products and the young-only types of the catalogue (the generator knows a star's age, not its population)."""

OLD_POPULATION_MIN_AGE_GY = STELLAR_POPULATION_AGE_RANGES_GY["old"][0]
"""float: The age from which a star belongs to the old population, Gy: the gate of the R Coronae Borealis and FK Comae
stars and the Thorne-Zytkow objects, and from which an Algol no longer forms (the catalogue's `algol` row)."""

BE_STRIPPED_COMPANION_MASS_RANGE_SOL = (0.3, 0.5)
"""tuple: The mass of the stripped helium star that is a Be star's companion (design note 13.2, as the hot subdwarf row:
0.3 to 0.5 solar masses)."""

BE_STRIPPED_PROGENITOR_RATIO_RANGE = (1.2, 2.0)
"""tuple: A stripped companion's birth mass over the Be star's birth mass, uniform. A stand-in: the donor of the transfer
that spun the Be star up was the heavier of the pair, so the ratio is over 1; the range is a design default."""

STRIPPED_HELIUM_RADIUS_SOL_AT_0_47 = 0.2
"""float: The radius of a 0.47 solar mass stripped helium star or hot subdwarf, solar radii (a typical sdB, [R1875]:082001); the radius of another mass scales as the mass to the power -1/3 (the degenerate-envelope trend)."""

STRIPPED_PAIR_PERIOD_DAYS = (30.0, 1000.0)
"""tuple: The periods a Be star and its stripped companion are drawn over, log-uniform, days. A stand-in: such pairs
are detached after the transfer and have periods of tens to hundreds of days; the range is a design default, not a
measured one."""

OLD_GIANT_SYSTEM_SHARE = 0.005
"""float: The share of all systems whose placed star is a giant of the old population. A stand-in, used to turn a type's
Galaxy count (R Coronae Borealis, FK Comae, Thorne-Zytkow) into the chance among old giants; remeasure from a fill."""

# --- White-dwarf binary types (GEN.271, `generation/multistar.py`, docs/design/systems/multi-star-systems.md 13.3) ---
DOUBLE_WHITE_DWARF_AXIS_AU = (0.001, 4.0)
"""tuple: The axis of a close double white dwarf, log-uniform, AU (Maoz et al.: within 4 AU); the Peters rule
(`stability.survives_gravitational_waves`) drops a pair that would have merged by the system's age."""

POST_COMMON_ENVELOPE_AXIS_AU = (0.005, 2.0)
"""tuple: The axis of a post-common-envelope white dwarf and companion, log-uniform, AU (design note 13.3)."""

CATACLYSMIC_PERIOD_HOURS = (1.3, 10.0)
"""tuple: The orbital period of a cataclysmic variable, hours (design note 13.3)."""

CATACLYSMIC_MAGNETIC_SHARE = 0.36
"""float: The share of cataclysmic variables whose white dwarf is magnetic (a polar or an intermediate polar)."""

CATACLYSMIC_DONOR_MASS_RANGE_SOL = (0.08, 0.7)
"""tuple: The mass of a cataclysmic variable's main-sequence donor, uniform, solar masses. A stand-in: the donor fills its
lobe, so its mass sets the period, and this range gives the periods of `CATACLYSMIC_PERIOD_HOURS`; a draw whose period
falls outside is made again."""

AM_CVN_PERIOD_MINUTES = (5.0, 65.0)
"""tuple: The orbital period of an AM Canum Venaticorum binary, minutes (design note 13.3)."""

AM_CVN_DONOR_MASS_RANGE_SOL = (0.009, 0.13)
"""tuple: The mass of an AM CVn helium donor, log-uniform, solar masses. A stand-in that gives the periods of
`AM_CVN_PERIOD_MINUTES` with the zero-temperature radius law (`physics.degenerate_radius`); a draw whose period falls
outside is made again."""

ACCRETING_FILL_FACTOR = 1.05
"""float: How far a cataclysmic variable's or AM CVn's donor fills its Roche lobe (1 is exactly full); a pair at this
filling has `interaction` accreting."""

HOT_SUBDWARF_POST_CE_SHARE = 0.05
"""float: The share of post-common-envelope pairs whose companion is a stripped helium star or hot subdwarf (kind
`stripped-helium`, 0.3 to 0.5 solar masses). A stand-in: the observed sdB and sdO binaries are a few percent of the
white dwarf plus star pairs, and the note gives no share."""

BARIUM_GIANT_MAX_INITIAL_MASS_SOL = 3.0
"""float: A giant born lighter than this is a G or K giant for the barium and symbiotic shares (the giants of the
intermediate and old populations are nearly all of such mass; a stand-in for the spectral class, which the member does
not carry)."""

BARIUM_PERIOD_DAYS = (80.0, 1.0e4)
"""tuple: The period of a barium or CH star's white dwarf companion, log-uniform, days ([R2198]: tens of
days to tens of years)."""

SYMBIOTIC_PERIOD_DAYS = (200.0, 2000.0)
"""tuple: The period of a symbiotic star's white dwarf, log-uniform, days (200 to 1,500 days)."""

# The white dwarfs that are double white dwarf merger products (GEN.708, docs/design/research/gap-filling-plan.md 6.330, rows WM1 to WM3).
WHITE_DWARF_MERGER_FRACTION_BY_MASS = (
    (0.9, 1.0, 0.25),
    (1.0, 1.1, 0.36),
    (1.1, 1.2, 0.78),
    (1.2, 1.3, 0.49),
    (1.3, 1.35, 0.38),
)
"""tuple: The share of the white dwarfs of a mass that are merger products, `(low, high, share)` per bin, solar masses ([R5355: Table 7],
the 100 pc sample of 204 white dwarfs of 0.9 solar masses and up: 12 of 48, 13 of 36, 45 of 58, 24 of 49 and 5 of 13; the
abstract gives 25, 78 and 49 percent for 0.9 to 1, 1.1 to 1.2 and 1.2 to 1.3, the other two bins were read from a second-hand
summary of the table). The last bin is held to the top of `WD_MASS_RANGE_SOL`. Tier T2, tweak level L0 (registry row WM1)."""
WHITE_DWARF_MERGER_BELOW_SHARE = 0.25
"""float: The share of the white dwarfs between `WHITE_DWARF_MERGER_FLOOR_SOL` and 0.9 solar masses that are merger products. [R5354]
puts 25 percent of the stars of 0.7 to 1 solar mass in the secondary peak at 0.80 solar masses, which is also [R5355]'s share at 0.9 to 1;
the peak is not all mergers, so this is a stand-in. Tier T3, tweak level L0 (registry row WM2)."""
WHITE_DWARF_MERGER_FLOOR_SOL = 0.65
"""float: The lightest white dwarf that can be a merger product, solar masses: [R5354]'s secondary peak is of stars of 0.7 to 1 solar mass and
no source gives the edge itself, so it is nudged below that range's lower edge (0.7) to 0.65, inside its 0.6 to 0.8 uncertainty (GEN.1896): at
0.7 an old population came to 7.4 percent flagged, under [R5354]'s 8 to 12 percent, at 0.65 it is 10.8 percent. Tier T4, tweak level L1
(registry row WM3)."""

# The blue stragglers of the globular clusters (GEN.326, docs/design/research/gap-filling-plan.md 6.331, rows BN1 to BN4).
CLUSTER_BLUE_STRAGGLER_CORE_MASS_EXPONENT = 0.38
"""float: The exponent of the number of blue stragglers in a cluster core against the mass in the core, N_BSS ~ M_core^0.38 ([R2397], a
power-law fit to 56 clusters, 0.38 +- 0.04; [R5367] has 0.40 +- 0.05 for the same law). Read in the paper. Tier T1, tweak level L0 (registry row BN1)."""
CLUSTER_BLUE_STRAGGLERS_AT_1E4_CORE_MASS = 30.0
"""float: The number of blue stragglers in the core of a cluster whose core holds 1e4 solar masses: the normalization of the law, which [R2397]
does not give (the fit's intercept is in a figure, and the per-cluster counts are in a table of a later paper). 30 is a number inside the 'tens
to a few hundred' a cluster holds (docs/design/galaxy/globular-clusters.md): 12 at 1e3 solar masses, 72 at 1e5. Tier T9 (the output
needed), tweak level L0 (registry row BN2)."""
BLUE_STRAGGLER_LIFETIME_GY = 1.5
"""float: How long a blue straggler stays one, Gy: the time a merger product takes to lose the light of its extra mass ([R2397] takes 1.5 Gy from
the works it cites). The age of a drawn blue straggler is uniform up to it, or to its main-sequence life when that is shorter. Tier T2, tweak
level L0 (registry row BN3)."""
BLUE_STRAGGLER_MASS_RANGE_SOL = (1.0, 1.7)
"""tuple: The mass of a blue straggler, solar masses, drawn from the initial mass function between them: the merger of two stars under the turn-off
of a cluster (0.85 solar masses) is under 1.7 (docs/design/galaxy/globular-clusters.md). Tier T6, tweak level L0 (registry row BN4)."""


# Accreting compact binaries (GEN.272, docs/design/systems/multi-star-systems.md 13.4). Every figure below is a stand-in
# unless it names a source; the shares of the registry rows (`high-mass-xray-binary`, `low-mass-xray-binary`,
# `microquasar`, `millisecond-pulsar-companion`) are in `generation/phenomena/system_types.py`.
SUPERGIANT_XRAY_PERIOD_DAYS = (1.4, 100.0)
"""tuple: The period of a wind-fed (supergiant) high-mass X-ray binary, log-uniform, days (Cyg X-1 5.6 d, Vela X-1 9 d,
GX 301-2 41 d: 1 to 100 d). A star whose lobe the span would put inside takes the span out to `XRAY_SPAN_ROOM` times the
closest the pair may be."""

BE_XRAY_PERIOD_DAYS = (10.0, 300.0)
"""tuple: The period of a Be/X-ray binary, log-uniform, days (10 to 300 d; the orbit is eccentric)."""

LOW_MASS_XRAY_PERIOD_DAYS = (0.17, 1.0)
"""tuple: The period of a low-mass X-ray binary with a main-sequence donor, days (4 to 24 hours, most of the 349 known)."""

LOW_MASS_XRAY_DONOR_MASS_RANGE_SOL = (0.1, 1.5)
"""tuple: The initial mass of the low-mass star that a neutron star or a black hole accretes from, solar masses (a stand-in
for the range of donors of the low-mass X-ray binaries)."""

XRAY_SPAN_ROOM = 4.0
"""float: How far past the closest allowed axis an X-ray binary's span reaches when its period range would put the donor
inside its lobe (see `SUPERGIANT_XRAY_PERIOD_DAYS`)."""

SPIDER_PERIOD_DAYS = (0.1, 1.0)
"""tuple: The orbital period of a black widow or a redback, log-uniform, days (hours to a day, [R4279])."""

BLACK_WIDOW_MASS_RANGE_SOL = (0.01, 0.05)
"""tuple: A black widow's companion mass, solar masses (the registry row: 0.01 to 0.05)."""

REDBACK_MASS_RANGE_SOL = (0.2, 0.4)
"""tuple: A redback's companion mass, solar masses (the registry row: 0.2 to 0.4; 0.07 to 0.1 is empty)."""

MICROQUASAR_SHARE_OF_XRAY_BINARIES = 0.10
"""float: The share of accreting neutron stars and black holes that launch jets (a microquasar). A stand-in: several dozen
microquasars (the registry row's 50) against the 165 high-mass and 349 low-mass X-ray binaries known."""

ACCRETION_EFFICIENCY_BLACK_HOLE = 0.1
"""float: The share of the rest-mass energy of accreted gas that a black hole radiates (a stand-in for a moderate spin; the
neutron star's is its surface potential, `physics/accretion.py`)."""

WIND_MASS_LOSS_MSUN_YR_AT_1E5_LSUN = 1.0e-6
WIND_MASS_LOSS_LUMINOSITY_EXPONENT = 1.5
"""A hot massive star's wind loses `WIND_MASS_LOSS_MSUN_YR_AT_1E5_LSUN` solar masses a year at 1e5 solar luminosities,
scaling as the luminosity to this power (stand-ins within the range of [R4557] for O and B supergiants)."""

WIND_SPEED_OVER_ESCAPE = 1.5
"""float: The terminal wind speed of a hot massive star over its surface escape speed (1.5 to 3 for OB stars; the low end)."""

BE_DISK_MASS_LOSS_MSUN_YR = 1.0e-8
BE_DISK_OUTFLOW_KMS = 20.0
"""A Be star's decretion disk supplies the neutron star at periastron: the rate and the slow outflow speed of the disk gas
(stand-ins; Be/X-ray outbursts average 1e36 to 1e37 erg/s)."""

OVERFLOW_TIMESCALE_YR = {"main-sequence": 5.0e8, "giant": 1.0e7}
"""dict: A lobe-filling donor gives up its mass over this many years, by the kind of donor (a stand-in for the angular
momentum loss of a main-sequence donor and the expansion of a giant)."""

# The chance of a companion inside 10 AU against the star's own [Fe/H] (GEN.103; Boss, 2026-10-16, 6:12 to 6:15 PM
# EDT: one pooled trend, every star mass). [R3109]:61 [R3109], for solar-type
# primaries (0.6 to 1.5 Msun, periods under 10^4 d): 53 +-12% at [Fe/H] -3.0, 40 +-6% at -1.0, 24 +-4% at -0.2 and
# 10 +-3% at +0.5. `generation.close_binary_trend.close_companion_factor` reads the straight line through them, held flat
# past the ends, as `F(fe_h) / F(0)` on the odds of the generator's own close share (Boss, 2026-10-16: the odds, not the chance). The errors are reference values for the check
# (TEST.196), not inputs.
CLOSE_BINARY_FRACTION_BY_FE_H = {-3.0: 0.53, -1.0: 0.40, -0.2: 0.24, 0.5: 0.10}

# The semi-major axis at which half of the pairs of age t survive passing stars is
# `ENCOUNTER_LIMIT_COEFFICIENT * (M1 + M2) * sigma / (G * rho_2 * t)` ([R0229]:15, as
# [R2166]:977 restate it in their equation (1), [R2166]), with sigma the dispersion of
# the relative velocity (root 2 times a population's one-dimensional dispersion) and rho_2 the second moment of the
# perturbers' mass function (GEN.447, `generation.place_terms`). The coefficient reproduces their worked 3.1e4 AU.
ENCOUNTER_LIMIT_COEFFICIENT = 0.002

# A system drawn with no galaxy placement (a single system from the command line) has no cell to read a density and
# a dispersion from; it takes the Sun's neighbourhood (a stand-in until the place's own density is read, like the
# distance from the center `galaxy.scales.default_galactocentric_pc` gives it). Recalled round values (a mass density of 0.1 Msun/pc^3 and a field dispersion of
# 30 km/s; [R2166] use 0.045 Msun/pc^3 for the observed stars and 29 km/s, their equation 47 and section 5),
# to verify.
SOLAR_NEIGHBOURHOOD_MASS_DENSITY_SOLAR_PC3 = 0.1
SOLAR_NEIGHBOURHOOD_DISPERSION_KMS = 30.0

# The orbit beyond which a planet has been stripped by passing systems (GEN.325, `physics.planet_survival`): the largest
# axis whose expected number of ionizing passes in `PLANET_SURVIVAL_AGE_GY` is one, for a host of
# `PLANET_SURVIVAL_HOST_MASS_SOLAR` (docs/design/galaxy/globular-clusters.md section 7 and realistic-galactic-core.md
# section 7: 12 Gy and 0.5 solar masses, a typical host of the old populations). A star younger than the age has been
# exposed to its own age only (`generation.place_terms.planet_limit_au`).
PLANET_SURVIVAL_AGE_GY = 12.0
PLANET_SURVIVAL_HOST_MASS_SOLAR = 0.5

# --- Planet Classification Data ---

# The letters of the classes, each with its kind ('t' for terrestrial, 'g' for gas giant). The words that describe a class are
# in `physics/data/planet_classes.json` (the phrase of each row) (GEN.1212); GEN.1619 retired the composition strings that were here. A class is derived from a finished body's
# conditions (`physics/planet_classes.py`, `physics/data/planet_classes.json`); nothing here says what a body of the class
# looks like for generation: no radius, zone, density, albedo or probability.
PLANET_CLASSES = {
    'A': {
        "type": 't',
    },
    'B': {
        "type": 't',
    },
    'C': {
        "type": 't',
    },
    # GEN.1160: Class D is a rule over the finished body's conditions (`physics/data/planet_classes.json`): no air, round (a roundness ratio of 1 or more) and under 0.1 Earth masses.
    # Rock or ice, a dwarf planet or a moon; a body under a roundness ratio of 1 is an Asteroid and has no letter. At 0.1 Earth masses and over, an airless body is Class C.
    'D': {
        "type": 't',
    },
    'E': {
        "type": 't',
    },
    'F': {
        "type": 't',
    },
    'G': {
        "type": 't',
    },
    'I': {
        "type": 'g',
    },
    'J': {
        "type": 'g',
    },
    'K': {
        "type": 't',
    },
    'L': {
        "type": 't',
    },
    'M': {
        "type": 't',
    },
    'N': {
        "type": 't',
    },
    # GEN.1207: the letters of the best-fit classes (GEN.1221, GEN.1258): Q hot moderate-air (GEN.1618), U methane-ethane, X ammonia-water, Y sulfuric acid, Z hot thin-air.
    'Q': {
        "type": 't',
    },
    'S': {
        "type": 't',
    },
    'T': {
        "type": 'g',
        "also_type": 't',       # GEN.1142: a terrestrial-kind body under about 10 Earth masses with a hydrogen-dominated air is a gas dwarf too
    },
    'U': {
        "type": 't',
    },
    'V': {
        "type": 't',
    },
    'W': {
        "type": 't',
    },
    'X': {
        "type": 't',
    },
    'Y': {
        "type": 't',
    },
    'Z': {
        "type": 't',
    },
}


# --- Life Data ---
# What lives on a world is a life class (`physics/data/life_classes.json`, GEN.889), drawn from the conditions the world stores.

# Not a world's schedule since GEN.750: a world draws its own five ages (`physics.life_timeline`, `LIFE_STEP_MEANS_GYR`). This table
# names the three paces (the words `life_facts.pace_label` writes), gives the star-level helpers the paces a star's lifespan allows
# (`stellar_object.supported_evolutionary_scales`; GEN.942) and is what migration 0156 read to fill the ages of an older database.
EVOLUTIONARY_TIMELINES = {
    "normal": { # Changed from "norm" to "normal" for consistency
        "star_lifespan": 10.0, # Billion Years
        "abiogenesis": 0.5, # Billion Years
        "first_producers": 1.5, # Billion Years
        "complex_cells": 2.5, # Billion Years
        "multicellularity": 4.0, # Billion Years
        "technological_civilization": 4.5 # Billion Years
    },
    "fast": {
        "star_lifespan": 0.1, # Billion Years (100 Million Years)
        "abiogenesis": 0.005, # Billion Years (5 Million Years)
        "first_producers": 0.015, # Billion Years (15 Million Years)
        "complex_cells": 0.030, # Billion Years (30 Million Years)
        "multicellularity": 0.050, # Billion Years (50 Million Years)
        "technological_civilization": 0.080 # Billion Years (80 Million Years)
    },
    "slow": {
        "star_lifespan": 1000.0, # Billion Years (1 Trillion Years)
        "abiogenesis": 3.0, # Billion Years
        "first_producers": 8.0, # Billion Years
        "complex_cells": 15.0, # Billion Years
        "multicellularity": 25.0, # Billion Years
        "technological_civilization": 35.0 # Billion Years
    }
}

EVOLUTIONARY_PACE_LABELS = {"fast": "hyper-accelerated", "normal": "standard", "slow": "decelerated"}
"""dict: How each `EVOLUTIONARY_TIMELINES` pace is worded in the life sentence (DB.100: the words are not in the milestone
table, so a page is written from a world's stored pace and needs no table of ages)."""

# --- Planet Generation Specific Constants ---
"""
dict[str, str]: Maps a habitable planet class code to the highest
`EVOLUTIONARY_TIMELINES`-milestone key its own generated description text
is consistent with -- see `evolution.get_evolutionary_state`'s
`planet_class` parameter, the only reader of this mapping. A class not
present here is uncapped (full range, up to and including a technological
civilization).
"""

HABITABILITY_LIFE_SCORE_MIN = 0.005
"""
float: A planet's `phi_bio` (microbial) or `phi_cpx` (complex life) likelihood
below this counts as none (GEN.206, and a life score of 0, GEN.649): the habitability
index allows no life of that kind, so the description must not claim it.
"""

LIFE_MILESTONES = ("abiogenesis", "first_producers", "complex_cells", "multicellularity", "technological_civilization")
"""
tuple[str]: The evolutionary milestones (`EVOLUTIONARY_TIMELINES` keys) in ascending order of life
complexity. `evolution.MILESTONE_KEYS` and `physics.life_scores` read it.
"""

LIFE_SCHEDULE_FIELDS = tuple(f"life_age_{key}_gyr" for key in LIFE_MILESTONES)
"""tuple[str]: The body columns holding a world's milestone schedule (DB.100), one age in Gyr for each `LIFE_MILESTONES`
milestone in order: `life_age_abiogenesis_gyr` ... `life_age_technological_civilization_gyr`."""

LIFE_STEP_MEANS_GYR = (0.3, 0.9, 2.5, 3.0, 60.0)
"""
tuple[float]: The mean waiting time of each hard step of `LIFE_MILESTONES`, Gyr (GEN.750; docs/design/habitability/life-timeline-and-oxygen.md,
reports/best-guess-standins-2026-10-24.md section 14): abiogenesis, oxygenic-type photosynthesis, complex cells, multicellular animals,
civilisation. Each step takes an exponential waiting time with this mean once the one before it is done (the hard-step model of [R4642]; the early means are shorter than the later because the first steps came early on the one world we know, which is a test point and
not a preset). Boss chose these on 10-28 (9:03 PM EDT) from a Monte Carlo of the timeline: complex cells 2.5, animals 3 and a civilization 60
Gyr make animals common and a civilization rare. GEN.1798 (Boss 7:01 PM EST 2026-11-18, levers tuned inside reasonable ranges for the Class M set) took
the first two means from 0.5 and 1.5 to 0.3 and 0.9 Gyr, 0.6 times each, inside the registered range of 0.5 to 2 times: Earth's own first oxygenic photosynthesis came
about 0.7 to 1 Gyr after its first life (the fits put it between 3.5 and 2.7 billion years ago against a first life of 3.8 to 4.1), so a mean of 0.9 is the same size as the one
sample. Measured on 40,000 timelines (oxygen 2 Gyr after the first photosynthesis, star ages of 3 to 13 Gyr): complex cells 65 to 72 in 100, animals 40 to 46, a civilization
2.1 to 2.4; for stars of 1 to 10 Gyr animals 20 to 25 and a civilization 0.7 to 1.0. Stand-in T7, L3.
"""

LIFE_STEP_SCALE = 1.0
"""
float: A factor on every `LIFE_STEP_MEANS_GYR` mean, the one knob that scales how common every stage is (GEN.750). It is 1.0: the means are the
ones Boss chose. Measured by drawing 40,000 timelines (`life_timeline.schedule`) against a star of any age from 3 to 13 Gyr, oxygenic life at the
reference temperature and oxygen 2 Gyr after the first photosynthesis: complex cells are reached in 65 in 100, animals in 41 in 100 and a
civilization in 2 in 100 (oxygen at 0.7 Gyr: 76, 51 and 2.9). For stars of 1 to 10 Gyr (G) and 1 to 13.8 Gyr (K, M) animals are 21, 33 and 23 in
100 and a civilization 0.6, 1.5 and 0.7. Stand-in T9, L3: chosen so that animals are common and a civilization rare; Boss can retune it.
"""

LIFE_START_AGE_GYR = 0.1
"""float: The age of a world, Gyr, at which the waiting for abiogenesis starts: its surface has cooled and its first ocean has settled (stand-in
T6, L0; Earth's oceans were there by about 4.4 Ga, 0.15 Gyr after it formed)."""

LIFE_ACTIVATION_ENERGY_EV = 0.30
"""float: The activation energy, eV, of the rate of every hard step: a step goes faster on a warm world by a Boltzmann factor. Metabolic theory
gives 0.65 eV for the rate of a cell's chemistry ([R1571] for the rate of evolution itself; from memory);
a hard step is a rare event of mutation and selection, whose temperature dependence the geological record cannot pin, and 0.65 eV makes a world at
26 C three times faster than the reference, so that nearly half of the warm worlds of a Sun-like star would have a civilization by 8 Gyr. Half of it
gives 1.6. Stand-in T7, L3: lowered to keep the stages rare on a warm world, inside the range of 0.2 to 0.8 eV of the same papers."""

LIFE_REFERENCE_TEMPERATURE_K = 288.0
"""float: The surface temperature, K, at which a step takes its mean time (the temperature of the world that gave the first test point)."""

LIFE_RATE_FACTOR_RANGE = (0.25, 2.5)
"""tuple[float]: The least and most the temperature changes the rate of a step (stand-in T6, L1: the factor of a few over the liquid range that
the Boltzmann law gives at `LIFE_ACTIVATION_ENERGY_EV`, kept from running away at the edges of it)."""

LIFE_PACE_FAST_ABOVE = 1.5
LIFE_PACE_SLOW_BELOW = 0.67
"""float: A world whose rate factor is above `LIFE_PACE_FAST_ABOVE` has the pace "fast", below `LIFE_PACE_SLOW_BELOW` "slow", else "normal"
(the words the life sentence uses; the pace is a label of how warm the world is, not a table)."""


LIFE_SCORE_MAX = 9
"""int: The top of the four life scores (Microbial, Flora, Fauna, Sentient): 0 is none, 9 is abundant (GEN.649)."""

LIFE_SCORE_SIMPLE_FLORA_MAX = 3
"""int: The most flora a world can show before multicellular life: mats and algae (stage first_producers or complex
cells) never rise above this, however kind the surface (DESIGN, GEN.649)."""

LIFE_SCORE_SENTIENT_FULL_GYR = 0.01
"""float: Gyr a technological civilization needs after its milestone to fill its surface (Sentient 9 at the best
conditions); a younger one scores in proportion, never less than 1 (DESIGN, GEN.649: 10 Myr)."""

LIFE_NPP = {
    "chemosynthesis_share": 1.0e-3,
    "light_ratio_max": 3.0,
    "tie_factor": 2.0,
}
"""
dict: The net primary production of a life class, the number that picks the class that lives on a world (GEN.889,
docs/design/habitability/life-classes.md 8.2). A light class's is the usable light of the surface over Earth's, times its pigment band's share of
the star's photons over the Sun's share of 400 to 700 nm (at most `light_ratio_max`); a chemical class's is `chemosynthesis_share` times its heat
flow in Earth's. Classes whose production is within `tie_factor` of the largest are tied and the draw between them is weighted by production.
`chemosynthesis_share`: chemosynthesis is about a thousandth of the primary production of Earth's ocean (vent and seep estimates of 0.02 to 0.2
Gt C a year against 50; recalled), stand-in T4, L3. `light_ratio_max` keeps a hot star's photon surplus from running away, T9, L3. `tie_factor` is
the design's "within a factor of 2" (life-classes.md 8.2), T9, L3.
"""

LIFE_COMPLEXITY = {
    "thresholds": {"complex_cells": 1.0e-5, "multicellularity": 3.0e-5, "A1": 1.0e-4, "A2": 1.0e-3, "A3": 1.0e-1},
    "oxygen_floor_kpa": {"A1": 0.1, "A2": 2.0, "A3": 6.0},
    "oxygen_full_yield_kpa": 2.0,
    "anaerobic_yield": 0.11,
    "full_complexity": 0.3,
    "fauna_cap": (0, 3, 6, 9),
    "anoxic_animal_chance": 0.03,
    "anoxic_animal_donor_min": 0.3,
    "anoxic_route_share": 0.25,
    "anoxic_route_slowdown": 3.0,
    "other_plan_share": 0.2,
    "other_plan_index": 1.0e-2,
}
"""
dict: The complexity index and the animal grades (GEN.890, GEN.877, GEN.882 to GEN.884; life-classes.md 7.3). A class's index C is its net primary
production over Earth's (`LIFE_NPP`, `life_classes.ClassScore.npp`) times the yield of what it breathes (1 for aerobic respiration, `anaerobic_yield`,
a ninth, for none; an oxygen breather's follows the air, rising from the anaerobic yield to 1 at `oxygen_full_yield_kpa`) times the temperature rate
factor of its clock (`life_timeline.rate_factor`). `thresholds` are the C a class needs for complex cells, multicellular bodies and the three animal
grades A1 (sessile), A2 (small mobile) and A3 (large active; a civilization needs it). `oxygen_floor_kpa` is the oxygen partial pressure, kPa, an
oxygen-breathing class needs for each grade: about 0.1 to 0.8 kPa for sponge-grade animals ([R3084]; recalled), rising with body size by the
diffusion argument ([R0691]; recalled). `full_complexity` is the C at which the complex-life score is full. `fauna_cap` is the most
Fauna each grade shows (0 to 9). `anoxic_animal_chance` is the share of anoxic worlds with a donor supply of `anoxic_animal_donor_min` or more that
get animals that have lost aerobic respiration (route R4; contested: [R0992, R4803]). `anoxic_route_share` (GEN.2090) is the share of oxygen-breathing worlds that
never have free oxygen but still get complex cells by an anoxic route (anaerobic eukaryotes with hydrogenosomes and mitosomes exist on Earth; whether complex
cells need oxygen is open; the registry has no entry for it yet); `anoxic_route_slowdown` is how much longer that wait is. Stand-ins T9, L3 (GEN.725), no source for either number. `other_plan_share` (GEN.2091) is the share of worlds whose life reaches sentience in another body plan (cephalopod, corvid, social-insect colony: all evolved cognition on Earth outside the large land animal), which needs a small mobile animal (A2) and an index of `other_plan_index`, a tenth of A3's; stand-ins T9, L3. No class is barred from sentience by what it is (Boss, 12-19). Stand-ins T9, L3 (the floors T2 for A1, T7 above;
the R4 chance T4); set from the first census, not fixed.
"""

FLAVOR_CHANCE_SYSTEM = 0.05 # The chance flavor text will be added to a system.
FLAVOR_CHANCE_PLANET = 0.05 # The chance flavor text will be added to a planet.
MAX_FLAVOR_TOTAL = 3 # The maximum flavor items total in a system.
# The flavor lines themselves are the gated tree `physics/data/flavor_tree.json` (`physics/flavor_tree.py`, GEN.1430).

# --- Exotic Stellar Phenomena (phenomenonGen.py, generation/phenomena/compact_remnant.py,
# nebulaData.py, supernovaRemnantData.py, roguePlanetData.py) ---
#
# These five phenomena are generated by a separate, rarer, on-demand
# mode (phenomenonGen.py) rather than StarSystem._generate_planets's
# normal per-slot rolls -- see that module's docstring.

# Stellar-mass black hole mass function: real X-ray binary mass
# measurements cluster in a ~5-20 Msun range with a paucity of
# compact objects between the heaviest neutron stars and the lightest
# black holes (the "lower mass gap", [R3397]:1918;
# [R1328]:103). Modeled here as a simple uniform draw
# over the well-populated range; INTERMEDIATE_MASS_CHANCE occasionally
# instead draws an intermediate-mass black hole (IMBH), log-uniform over
# ~1e2-1e5 Msun -- the range between stellar and supermassive black
# holes (Greene, Strader & Ho 2020, ARA&A 58:257). Boss (2026-09-30)
# wants them "a smattering (rare)": retuned 2026-10-09 from 2% to 0.1%, which
# gave about 1e5 in a Milky Way-sized galaxy against the handful of observed
# candidates, and on 2026-10-16 (Boss, decision card, GEN.259) to 3e-6, so that
# a Milky Way-sized galaxy, with about 1e8 black holes, holds about 300 of them
# ("hundreds, as the observations suggest") [R]. GEN.563 (Boss, card BH4, 12:34 AM EDT on 2026-10-18) holds that count: the
# stellar-mass black holes now follow the stars' metallicity, but these are not remnants of failed supernovae, so
# they keep the rate they had, 3e-6 of 7e-5 per pc^3 over `REFERENCE_STELLAR_DENSITY_PC3`.
BLACK_HOLE_MASS_RANGE_SOLAR = (5.0, 20.0)
BLACK_HOLE_MASS_TOP_SOLAR = 50.0
"""float: The heaviest stellar-mass hole a metal-poor place makes, solar masses (GEN.554, stand-in BHM1, L2): the law of
`BLACK_HOLE_MASS_RANGE_SOLAR` is the solar anchor, and its span above 5 solar masses grows with the metals falling
(`physics.fryer_remnants.mass_trend`, the mean hole mass of [R1466]'s delayed engine over the stars that fail, relative to the sun's) up to this top.
50 is inside [R5365]'s lower edge of the pair-instability mass gap, 45 solar masses (40 to 56 for the carbon-oxygen
reaction rate's one-sigma range): the pulsations that gap comes from strip the heavier stars before they collapse."""
BLACK_HOLE_INTERMEDIATE_MASS_RANGE_SOLAR = (1e2, 1e5)
BLACK_HOLE_INTERMEDIATE_MASS_CHANCE = 3.0e-6
BLACK_HOLE_INTERMEDIATE_RATE_PER_STAR = BLACK_HOLE_INTERMEDIATE_MASS_CHANCE * 7.0e-5 / 0.14

# A supermassive black hole sits at the center of every galaxy (generate.add_galactic_nucleus), quiescent or an
# active quasar. Its mass follows the galaxy's bulge or stellar mass (`galaxy.structure.black_hole_mass_solar`,
# GEN.402). The class edge is the usual definition, a million solar masses.
BLACK_HOLE_SUPERMASSIVE_MIN_MASS_SOLAR = 1e6

# A quiescent nucleus accretes far below its Eddington limit: Sgr A*
# shines at ~1e-9 of it ([R1535], RvMP
# 82:3121), low-luminosity nuclei up to ~1e-5. Drawn log-uniform; it
# always keeps a (faint) accretion flow.
BLACK_HOLE_SUPERMASSIVE_EDDINGTON_RATIO_RANGE = (1e-9, 1e-6)

# A supermassive black hole's sphere of influence, r = G*M / sigma^2, stands in for the Hill sphere a stellar-mass
# one uses; sigma is the bulge dispersion of the M-sigma relation for its mass (`galaxy.structure`, GEN.402).

BLACK_HOLE_MASS_CLASSES = ("stellar", "intermediate", "supermassive")
"""tuple: `black_holes.mass_class` values (schema v36)."""

# Dimensionless spin parameter a* = c*J/(G*M^2), physically bounded to
# [0, 1) (a*=1 is the extremal Kerr limit). Population-synthesis and
# X-ray-binary spin measurements span this whole range with no strong
# preferred value ([R1434]:17), so a uniform
# draw is used rather than a peaked distribution.
BLACK_HOLE_SPIN_RANGE = (0.0, 0.998)

# Chance a generated black hole retains a visible accretion disk (most
# stellar-mass black holes are quiescent/isolated; only a minority are
# actively accreting from a companion or interstellar medium enough to
# be luminous, e.g. Cygnus X-1-like systems).
BLACK_HOLE_ACCRETION_DISK_CHANCE = 0.001

# Where remnants are against where stars are (GEN.132; see
# docs/design/systems/compact-remnant-regions.md). Estimates from the trends there.
# A remnant's layer is this many times as thick as the thin disk: compact
# remnants about 3x the stars' height (Sweeney et al., 1260 pc against
# 306-420 pc), black holes 2.5x (786 pc against 306 pc).
REMNANT_SCALE_HEIGHT_RATIO = {"neutron-star": 3.0, "black-hole": 2.5}
REMNANT_VERTICAL_FACTOR_MAX = 4.0
# Black holes' extra share toward the core (smaller kicks keep them near
# where they formed): this much more at the center, over this scale.
BLACK_HOLE_CORE_EXCESS = 1.0
BLACK_HOLE_CORE_SCALE_PC = 2000.0
# Active radio pulsars' radial profile, [R2750] (a = 1.9, b = 5.0),
# against the disk's own stars, with the radius it is quoted at (`REFERENCE_RADIUS_SCALE_LENGTHS`) and the disk's scale
# length both the galaxy's own (`galaxy.scales`).
PULSAR_RADIAL_A = 1.9
PULSAR_RADIAL_B = 5.0

# Neutron star mass range in solar masses -- real measured masses cluster
# tightly around ~1.4 Msun with a hard floor near the Chandrasekhar-like
# collapse threshold and a soft ceiling near the maximum mass general
# relativity allows before further collapse to a black hole (compiling radio pulsar timing masses).
NEUTRON_STAR_MASS_RANGE_SOLAR = (1.1, 2.2)

# The initial mass of the stars that end as a white dwarf. A star of 8 solar masses or more ends as a neutron star or a
# black hole, by the windows of `EXPLOSION_FAILURE_ISLANDS_SOL` (GEN.554, `physics.remnant_progenitors`).
WHITE_DWARF_PROGENITOR_SOL = (_boundaries.sol("white_dwarf_progenitor_floor"), _boundaries.sol("core_collapse_limit"))

EXPLOSION_FAILURE_ISLANDS_SOL = ((23.0, 25.0), (35.0, 45.0))
"""tuple: The windows of initial mass, solar masses, in which a star of solar metallicity fails to explode and leaves a black
hole, when little of the massive stars fail: [R3327] for the [R4765] progenitors,
"~23-25 Msun and ~35-45 Msun" (their 0 to 7% of the massive stars), the islands of [R4251],
"islands of 'explodability' in a sea of black hole formation" (GEN.560, docs/design/systems/black-hole-formation-sources.md).
Only these two windows are sourced. A galaxy that fails a smaller share shrinks them about their centers; one that fails a
larger share keeps them and adds the top of the mass range down to the mass that makes up the share (the widest verified
share, 45%, reaches down to about 14.5 solar masses, where [R1286] put the lowest
island) [S, stand-in: the nesting of the windows is not sourced]."""

# Pulsar spin period, in milliseconds, split into the two real observed
# populations ([R2749], "Binary and Millisecond Pulsars", Living
# Reviews in Relativity 11:8, reviewing the ATNF pulsar catalog): young,
# high-field pulsars spin slower (tens of ms to a few seconds) while
# recycled millisecond pulsars (spun up by past accretion from a binary
# companion) spin far faster (~1-10 ms).
PULSAR_SPIN_PERIOD_MS_RANGE_YOUNG = (16.0, 2000.0)
PULSAR_SPIN_PERIOD_MS_RANGE_MILLISECOND = (1.4, 10.0)

# Surface magnetic field strength, in Gauss, for the same two
# populations [R2749] -- young pulsars carry the strong
# fossil fields inherited from core collapse, while millisecond
# pulsars' fields have decayed/been buried over a much longer active
# lifetime.
PULSAR_MAGNETIC_FIELD_GAUSS_RANGE_YOUNG = (1e11, 1e13)
PULSAR_MAGNETIC_FIELD_GAUSS_RANGE_MILLISECOND = (1e8, 1e9)

# Whether a neutron star is actively pulsing follows its age (GEN.153): a
# young radio pulsar stays active about 1e7 years, so the chance it still
# pulses is exp(-age / PULSAR_ACTIVE_LIFETIME_YR); older stars that pulse
# are recycled millisecond pulsars, spun up by a companion, at a small
# fixed share (about 1e5 known beamed radio pulsars among about 5e8
# isolated neutron stars; [R2749], Living Rev. Relativ. 11:8). The
# result is scaled by PULSAR_RATE_SCALE (1.0 is the physical rate).
PULSAR_ACTIVE_LIFETIME_YR = 1.0e7
PULSAR_RECYCLED_CHANCE = 1.0e-4
PULSAR_RATE_SCALE = 1.0

# Planets of a millisecond pulsar (GEN.317; docs/design/systems/exotic-environments-planets-and-compact-binaries.md section
# 2.1). Whether a pulsar holds any is the remnant satellite table's (0.7% of millisecond pulsars, a young pulsar none);
# these are the origins of the ones that do, from the four known systems (low confidence): the fallback disk of a
# disrupted white dwarf (PSR B1257+12), a captured circumbinary giant (PSR B1620-26 b, needs a globular cluster) and
# an ablated companion (PSR J1719-1438 b, J2322-2650 b). The disk and the giant (for a pulsar of a cluster only, GEN.163) are built; the companion draws and
# gives the pulsar no planets until its kind exists (the sub-stellar companion with the pair builder, GEN.555).
PULSAR_PLANET_ORIGIN_WEIGHTS = {"disk": 25.0, "captured-giant": 25.0, "ablated-companion": 50.0}
PULSAR_PLANET_BUILT_ORIGINS = ("disk", "captured-giant")
PULSAR_PLANET_PREREQUISITES = {"ablated-companion": "the pair builder, due in version 8.4"}

# The captured giant (GEN.163; the design note section 2.1, "mass 1 to 4 Jupiter masses at 20 to 50 AU", published for PSR B1620-26 b: about 2.5 +- 1 Jupiter masses at about 23 AU): one planet, mass and
# distance log-uniform in these ranges, built only for a pulsar of a globular cluster (`phenomenon_scatter.cluster_id`).
PULSAR_GIANT_MASS_JUPITER_RANGE = (1.0, 4.0)  # published: the design's range round PSR B1620-26 b, about 2.5 +- 1 Jupiter masses (GEN.163)
PULSAR_GIANT_DISTANCE_AU_RANGE = (20.0, 50.0)  # published: the design's range round PSR B1620-26 b, about 23 AU (GEN.163)

# The disk origin: 1 to 3 planets in 0.1 to 0.6 AU, masses log-uniform from 0.01 to 10 Earth masses (the least
# massive known pulsar planet is 0.02, the most 4.3), each period near a low-order ratio to the one inside it (PSR
# B1257+12's outer pair sits near 3:2). A planet's period is its ratio times the inner one's, scattered by a normal
# deviation of this fraction. The whole mass range is drawn (GEN.593); the radius follows from the mass by the terrestrial law.
PULSAR_DISK_PLANET_COUNT = (1, 3)
PULSAR_DISK_DISTANCE_AU_RANGE = (0.1, 0.6)
PULSAR_DISK_MASS_EARTH_RANGE = (0.01, 10.0)
PULSAR_DISK_PERIOD_RATIOS = (4.0 / 3.0, 3.0 / 2.0, 5.0 / 3.0, 2.0)
PULSAR_DISK_PERIOD_RATIO_SCATTER = 0.01

# The pulsar wind's momentum flux on a body is XI * Edot / (4 pi r^2 c) for a spin-down power Edot and a distance r
# (the same order of unity the design note takes).
PULSAR_WIND_XI = 1.0

# Magnetars (GEN.153), a subtype of neutron star: B of 1e14 to 1e15 G and a
# spin of 2 to 12 s, active only about 1e4 years (an older one has decayed
# to an ordinary high-field star), born in 1 to 10% of core collapses,
# default 10% ([R3346]:6; [R1566]). The
# birth lottery applies to the cores of young supernova remnants; the
# free-standing ones are scatter rows (below).
MAGNETAR_ACTIVE_LIFETIME_YR = 1.0e4
MAGNETAR_BIRTH_FRACTION = 0.10
MAGNETAR_MAGNETIC_FIELD_GAUSS_RANGE = (1e14, 1e15)
MAGNETAR_SPIN_PERIOD_MS_RANGE = (2000.0, 12000.0)

# Magnetars as a scatter class of neutron stars (GEN.278, design note
# later-phenomena-scatter-rules.md section 3): about 100 active in the
# Galaxy against about 1e9 neutron stars ([R3346]; 30 to 600),
# so 1e-7 of them. They follow the young population, not the stars, so the
# rate per star is divided by the young population's share of all stars in
# a Milky Way-like galaxy (the integral of the young density over that of
# every component, 0.18%, it was 0.16% before GEN.1230 gave the disk an exponential infall: since GEN.469 the disk's populations have their shares from its gas history (a galaxy of
# 5e10 solar masses; a lighter one forms its stars later and holds more young ones) and since GEN.544 the exponential
# height (it was 0.19% over the isothermal one); test_gen_magnetar_scatter checks it); a galaxy
# with a different young share holds proportionally more or fewer.
MAGNETAR_PER_NEUTRON_STAR = 1.0e-7
MAGNETAR_YOUNG_STAR_SHARE = 0.0018
# A scattered magnetar's age: from the first century to the end of its active life.
MAGNETAR_AGE_RANGE_GY = (1.0e-7, MAGNETAR_ACTIVE_LIFETIME_YR / 1e9)

# A neutron star's surface temperature is the cooling curve's of its age (physics/dark_light.py, GEN.1529); the range it was drawn from is gone.

# Age since the core-collapse supernova that formed the compact
# remnant, in billions of years -- capped well below
# UNIVERSE_AGE_GY since these are always described as galactic
# (Population I/II), not primordial, remnants. The floor is a magnetar's
# active life (MAGNETAR_ACTIVE_LIFETIME_YR): a free neutron star is never
# young enough to be one (GEN.278); the magnetars are scatter rows and the
# cores of young supernova remnants, which carry their own ages.
COMPACT_REMNANT_AGE_RANGE_GY = (1.0e-5, 10.0)

# The time the node phases of a scatter drawn before any orbit update hold at (GEN.262): 2000-01-01 00:00 UTC. The
# orbit clock does not exist until the first update, and a fixed origin keeps one galaxy seed's members identical in
# every run; the nightly update never writes a node, and a member's place at time t advances from its phase here.
SCATTER_PHASE_ORIGIN_UNIX = 946684800.0

# --- Nebulae and supernova remnants (nebulaData.Nebula,
# supernovaRemnantData.SupernovaRemnant) ---
#
# Nebulae fall into five families (a textbook division): diffuse
# interstellar gas, emission (H II) regions ionized by hot young stars,
# reflection nebulae scattering a nearby star's light off dust, planetary
# nebulae expelled by a dying low/intermediate-mass star, and dark
# (molecular) clouds seen in silhouette. `nebulae.nebula_type` stores the
# family; the class letter below says what is actually in the cloud.
NEBULA_FAMILIES = {
    "diffuse": {
        "composition": "thin, warm interstellar gas, mostly hydrogen and helium",
        "formation_cause": "the galaxy's general interstellar medium, stirred, and heated by starlight and old supernova blasts",
    },
    "emission": {
        "composition": "ionized hydrogen (H II) glowing under ultraviolet radiation from nearby hot young stars",
        "formation_cause": "ultraviolet radiation from newly-formed O and B class stars ionizing the surrounding hydrogen cloud",
    },
    "reflection": {
        "composition": "fine interstellar dust scattering the blue light of an adjacent bright star",
        "formation_cause": "a bright star passing through or forming within a dense dust cloud, illuminating it by reflection rather than ionization",
    },
    "planetary": {
        "composition": "ionized gas shells of hydrogen, helium, oxygen, and nitrogen expelled by a dying star",
        "formation_cause": "a low-to-intermediate-mass star shedding its outer envelope at the end of its asymptotic giant branch phase, exposing a hot white dwarf core",
    },
    "dark": {
        "composition": "dense molecular hydrogen and cold dust grains, opaque to visible light",
        "formation_cause": "a cold, dense molecular cloud that has not yet collapsed to form stars, visible only in silhouette against background starlight",
    },
}

# Nebula and supernova remnant classes, one letter each like
# PLANET_CLASSES (GEN.11; reasoning, sources and the family tables in
# docs/design/systems/nebula-and-asteroid-field-classes.md). I and O are unused so
# they aren't read as 1 and 0; Y and Z are reserved. A-Q and X (the Wolf-Rayet ring, GEN.243) are nebulae, R-W are
# supernova remnants ("stellar remnants" means supernova remnants only,
# Boss 2026-09-30; compact objects keep their own tables).
#
# Each class: `name`, `family` (a NEBULA_FAMILIES key, or
# "supernova-remnant"), `species` (dominant contents), `density_range_cm3`
# (particle density nH, log-uniform), `temperature_range_k` (log-uniform),
# `extinction_range_av` (optical extinction in magnitudes, log-uniform
# unless the low end is 0), `center` (the central-object rule of GEN.10
# builds on), and `frequency` (relative weight within its family group).
# A class with `host_only` is never drawn free (by family or frequency): only a star of its kind lights one (X).
# Nebulae also carry `radius_range_ly`; a remnant's radius comes from its
# age (Sedov-Taylor, below), so remnants carry `morphology` (the [R4556]
# shell/plerion/composite shape), `age_range_years` and `compact` (which
# compact remnants the class allows: "neutron_star", "black_hole", None).
NEBULA_CLASSES = {
    "A": {"name": "Diffuse neutral cloud", "family": "diffuse",
          "species": "neutral hydrogen and helium with trace ions",
          "radius_range_ly": (10.0, 150.0), "density_range_cm3": (0.1, 10.0),
          "temperature_range_k": (6000.0, 10000.0), "extinction_range_av": (0.0, 0.1),
          "center": "none", "frequency": 3.0},
    "B": {"name": "Diffuse ionized gas", "family": "diffuse",
          "species": "ionized hydrogen and free electrons",
          "radius_range_ly": (20.0, 200.0), "density_range_cm3": (0.1, 1.0),
          "temperature_range_k": (8000.0, 10000.0), "extinction_range_av": (0.0, 0.1),
          "center": "none nearby", "frequency": 2.0},
    "C": {"name": "Compact H II region", "family": "emission",
          "species": "ionized gas still inside its dusty birth cloud",
          "radius_range_ly": (0.3, 3.0), "density_range_cm3": (1e3, 1e4),
          "temperature_range_k": (8000.0, 12000.0), "extinction_range_av": (1.0, 10.0),
          "center": "one young O or early-B star", "frequency": 1.0},
    "D": {"name": "Classical H II region", "family": "emission",
          "species": "H+, e-, O2+, N+, and S+",
          "radius_range_ly": (10.0, 100.0), "density_range_cm3": (10.0, 1e3),
          "temperature_range_k": (8000.0, 12000.0), "extinction_range_av": (0.0, 1.0),
          "center": "a small O/B cluster", "frequency": 2.0},
    "E": {"name": "Giant H II complex", "family": "emission",
          "species": "H+, e-, O2+, N+, and S+ in many nested shells",
          "radius_range_ly": (50.0, 200.0), "density_range_cm3": (10.0, 1e3),
          "temperature_range_k": (8000.0, 12000.0), "extinction_range_av": (0.0, 1.0),
          "center": "a young massive cluster", "frequency": 0.5},
    "F": {"name": "Reflection nebula", "family": "reflection",
          "species": "silicate grains, PAHs, carbon soot, and ices in neutral gas",
          "radius_range_ly": (1.0, 20.0), "density_range_cm3": (1e2, 1e3),
          "temperature_range_k": (10.0, 100.0), "extinction_range_av": (0.5, 3.0),
          "center": "a B or A star", "frequency": 2.0},
    "G": {"name": "Emission-reflection nebula", "family": "emission",
          "species": "ionized core inside a dusty rim",
          "radius_range_ly": (2.0, 20.0), "density_range_cm3": (1e2, 1e3),
          "temperature_range_k": (50.0, 10000.0), "extinction_range_av": (0.5, 3.0),
          "center": "an early-B star", "frequency": 1.0},
    "X": {"name": "Wolf-Rayet ring nebula", "family": "emission",
          "species": "ionized hydrogen and helium in a thin swept-up shell around a hollow interior",
          "radius_range_ly": (6.5, 114.0), "density_range_cm3": (10.0, 1e3),
          "temperature_range_k": (8000.0, 12000.0), "extinction_range_av": (0.0, 1.0),
          "center": "a Wolf-Rayet star (required)", "frequency": 1.0, "host_only": True},
    "H": {"name": "Young planetary nebula", "family": "planetary",
          "species": "ionized hydrogen, carbon, nitrogen, oxygen, and neon",
          "radius_range_ly": (0.1, 0.5), "density_range_cm3": (1e4, 1e5),
          "temperature_range_k": (10000.0, 20000.0), "extinction_range_av": (0.0, 0.3),
          "center": "a hot central star", "frequency": 1.0},
    "J": {"name": "Evolved planetary nebula", "family": "planetary",
          "species": "thinning ionized hydrogen, carbon, nitrogen, oxygen, and neon",
          "radius_range_ly": (0.5, 3.0), "density_range_cm3": (1e2, 1e3),
          "temperature_range_k": (10000.0, 20000.0), "extinction_range_av": (0.0, 0.3),
          "center": "a white dwarf", "frequency": 2.0},
    "K": {"name": "Carbon-rich planetary nebula", "family": "planetary",
          "species": "ionized gas with carbon-rich dust and PAHs",
          "radius_range_ly": (0.1, 2.0), "density_range_cm3": (1e2, 1e4),
          "temperature_range_k": (10000.0, 20000.0), "extinction_range_av": (0.0, 0.3),
          "center": "a central star from a 1.5-3 Msun progenitor", "frequency": 1.0},
    "L": {"name": "Nitrogen-rich bipolar planetary nebula", "family": "planetary",
          "species": "nitrogen- and helium-enriched gas in bipolar lobes",
          "radius_range_ly": (0.2, 3.0), "density_range_cm3": (1e2, 1e4),
          "temperature_range_k": (10000.0, 20000.0), "extinction_range_av": (0.0, 0.3),
          "center": "a central star from a 3-8 Msun progenitor, often binary", "frequency": 1.0},
    "M": {"name": "Giant molecular cloud", "family": "dark",
          "species": "H2, He, CO, PAHs, silicates",
          "radius_range_ly": (20.0, 150.0), "density_range_cm3": (1e2, 1e6),
          "temperature_range_k": (10.0, 30.0), "extinction_range_av": (10.0, 100.0),
          "center": "none; embedded young clusters possible", "frequency": 1.0},
    "N": {"name": "Dark cloud", "family": "dark",
          "species": "H2, CO, cold dust",
          "radius_range_ly": (1.0, 50.0), "density_range_cm3": (1e3, 1e5),
          "temperature_range_k": (10.0, 30.0), "extinction_range_av": (5.0, 50.0),
          "center": "none", "frequency": 3.0},
    "P": {"name": "Bok globule", "family": "dark",
          "species": "H2, CO, organics, and dust",
          "radius_range_ly": (0.3, 3.0), "density_range_cm3": (1e4, 1e5),
          "temperature_range_k": (10.0, 30.0), "extinction_range_av": (5.0, 50.0),
          "center": "none or one protostar", "frequency": 2.0},
    "Q": {"name": "Star-forming core", "family": "dark",
          "species": "H2 with outflows, Herbig-Haro jets, and masers",
          "radius_range_ly": (0.1, 1.0), "density_range_cm3": (1e5, 1e6),
          "temperature_range_k": (10.0, 30.0), "extinction_range_av": (10.0, 100.0),
          "center": "embedded protostars", "frequency": 1.0},
    "R": {"name": "Young ejecta-dominated remnant", "family": "supernova-remnant",
          "species": "Fe, Si, S, and O ejecta",
          "morphology": "shell", "age_range_years": (50.0, 3000.0),
          "compact": ("neutron_star", "black_hole", None),
          "density_range_cm3": (0.1, 100.0),
          "temperature_range_k": (1e6, 1e7), "extinction_range_av": (0.0, 0.1),
          "center": "a neutron star or black hole", "frequency": 1.0},
    "S": {"name": "Shell remnant", "family": "supernova-remnant",
          "species": "shocked interstellar gas and ejecta",
          "morphology": "shell", "age_range_years": (50.0, 100000.0),
          "compact": ("neutron_star", "black_hole", None),
          "density_range_cm3": (0.1, 10.0),
          "temperature_range_k": (1e6, 1e7), "extinction_range_av": (0.0, 0.1),
          "center": "a neutron star, a black hole, or nothing", "frequency": 3.0},
    "T": {"name": "Pulsar wind nebula (plerion)", "family": "supernova-remnant",
          "species": "relativistic electrons in a magnetic field",
          "morphology": "plerion", "age_range_years": (50.0, 20000.0),
          "compact": ("neutron_star",),
          "density_range_cm3": (0.01, 1.0),
          "temperature_range_k": (1e4, 1e6), "extinction_range_av": (0.0, 0.1),
          "center": "a pulsar (required)", "frequency": 1.0},
    "U": {"name": "Composite remnant", "family": "supernova-remnant",
          "species": "a shocked shell around a pulsar wind nebula",
          "morphology": "composite", "age_range_years": (1000.0, 30000.0),
          "compact": ("neutron_star",),
          "density_range_cm3": (0.1, 10.0),
          "temperature_range_k": (1e6, 1e7), "extinction_range_av": (0.0, 0.1),
          "center": "a pulsar", "frequency": 1.0},
    "V": {"name": "Old radiative remnant", "family": "supernova-remnant",
          "species": "a cooling shell merging with the interstellar medium",
          "morphology": "shell", "age_range_years": (20000.0, 100000.0),
          "compact": ("neutron_star", "black_hole", None),
          "density_range_cm3": (1.0, 100.0),
          "temperature_range_k": (1e4, 1e6), "extinction_range_av": (0.0, 0.1),
          "center": "a neutron star far off-center, or nothing", "frequency": 2.0},
    "W": {"name": "Thermonuclear remnant", "family": "supernova-remnant",
          "species": "iron-rich ejecta with no hydrogen",
          "morphology": "shell", "age_range_years": (50.0, 100000.0),
          "compact": (None,),
          "density_range_cm3": (0.1, 10.0),
          "temperature_range_k": (1e6, 1e7), "extinction_range_av": (0.0, 0.1),
          "center": "nothing (a Type Ia supernova leaves no core)", "frequency": 1.0},
}

SUPERNOVA_REMNANT_MORPHOLOGIES = ("shell", "plerion", "composite")
"""tuple: The remnant shapes `supernova_remnants.morphology` allows (Vink
2012, A&A Rev 20:49): a limb-brightened shell, a plerion (filled by a
pulsar wind nebula, like the Crab), or a composite of both. Each remnant
class in `NEBULA_CLASSES` fixes its own."""

# Sedov-Taylor phase expansion, R = C * (E51 / n)^(1/5) * t^(2/5): the
# self-similar blast-wave solution for a remnant that has swept up enough
# interstellar mass to decelerate from its initial free-expansion phase
# ([R4314], Proc. Roy. Soc. A 201:159; [R3996], "Similarity and
# Dimensional Methods in Mechanics"). C = 1.03 ly for E51 = 1 (an explosion
# energy of 1e51 erg), n in cm^-3 and t in years: 5.0 pc at 1,000 yr in
# n = 1 (GEN.151). The radius stops growing at the end of the Sedov phase,
# where radiative cooling begins and the snowplow starts, R_pds = 45.7 ly
# * E51^(2/7) * n^(-3/7) (14.0 pc, [R0807], ApJ
# 334:252).
SEDOV_TAYLOR_RADIUS_COEFFICIENT_LY = 1.03
SEDOV_TAYLOR_TIME_EXPONENT = 2 / 5
SEDOV_TAYLOR_DENSITY_EXPONENT = -1 / 5
SEDOV_TAYLOR_ENERGY_E51 = 1.0
SNOWPLOW_ONSET_RADIUS_COEFFICIENT_LY = 45.66
SNOWPLOW_ONSET_ENERGY_EXPONENT = 2 / 7
SNOWPLOW_ONSET_DENSITY_EXPONENT = -3 / 7

# Supernova remnant age range, in years -- from newly-formed (a visible
# shell needs at least some expansion) out to the point (order 10^5
# years) real remnants fade into the general interstellar medium and
# are no longer identifiable as such [R4556].
SUPERNOVA_REMNANT_AGE_RANGE_YEARS = (50.0, 100000.0)

# A Type Ia (thermonuclear disruption of a white dwarf, no compact
# remnant left behind) vs. core-collapse (massive-star death, leaves a
# neutron star or black hole) progenitor, and the chance a core-collapse
# remnant's compact core is still detectable within it -- real core-
# collapse supernovae outnumber Type Ia roughly 3:1 in star-forming
# galaxies (Li et al. 2011, MNRAS 412:1441).
SUPERNOVA_PROGENITOR_TYPE_IA_CHANCE = 0.25
SUPERNOVA_CORE_COLLAPSE_REMNANT_VISIBLE_CHANCE = 0.6

# Of a core-collapse supernova's visible compact remnant, the chance it is
# specifically a black hole rather than a neutron star -- most core-
# collapse progenitors (roughly 8-20 Msun) leave a neutron star, while only
# the most massive (>~20-25 Msun) leave a black hole ([R1879],
# ApJ 591:288, "How Massive Single Stars End Their Life").
SUPERNOVA_CORE_COLLAPSE_BLACK_HOLE_CHANCE = 0.15

SUPERNOVA_KICK_SPEED_RANGE_KMS = {"neutron_star": (100.0, 700.0), "black_hole": (20.0, 200.0)}
"""dict: Birth-kick speed of a core-collapse remnant's compact core, km/s,
drawn log-uniformly -- pulsars move at ~400 km/s on average (Hobbs et al.
2005, MNRAS 360:974); black holes get smaller kicks ([R3739]:2799). Times the remnant's age, it puts the core off the
remnant's center: a young remnant's core sits near the middle, an old
remnant's can have left it entirely (class V's "far off-center")."""

NEBULA_HOST_RULES = (
    ("O", 0, 9, ("C", "D", "E"), 0.25),
    ("B", 0, 2, ("C", "G"), 0.25),
    ("B", 3, 9, ("F",), 0.05),
    ("A", 0, 9, ("F",), 0.01),
    ("W", 0, 9, ("X",), 0.4),
)
"""tuple: Nebulae a sector grows around its own stars (GEN.10), as
`(spectral letter, lowest subclass, highest subclass, classes, chance)`
for a main-sequence primary. Only O and early-B stars put out enough
ultraviolet below 91.2 nm to ionize hydrogen,
and a catalogued H II region is about one per four O stars: about 8,000
are known against some 270,000 O stars (GEN.204; the nebula density study,
docs/design/systems/nebula-density-vs-reality.md). The `chance` is that the star
still sits in its natal cloud (the one number the catalogues fix, 0.25 for
O and B0-B2 stars), and whether it hosts a class is then decided by the
star's own age against `NEBULA_CLASS_MAX_AGE_MYR`: a B1V of 20 Myr is too
old for a class G region, an O star always young enough. The rows used to
carry a chance per spectral type (B0-B2 0.1); the age test now thins B0-B2
to about 0.06 of them with no number of its own (GEN.150). A single B0-B2
star cannot ionize 10 to 100 ly (one B2V ionizes about 0.8 ly), so class D
is no longer one of their classes, and G needs an early-B star, so it left
the B3-B9 row. Later B and A stars light dust without ionizing it, a
reflection nebula (F) when a dusty cloud happens to be near (van den Bergh
1966, AJ 71:990 catalogs ~150 within a few kpc); their chance is that of
the cloud. The class is drawn among the classes the star is young enough
for, by NEBULA_CLASSES frequency."""

NEBULA_CLASS_MAX_AGE_MYR = {"C": 1.0, "D": 10.0, "E": 20.0, "F": 50.0, "G": 5.0, "X": 10.0}
"""dict: The oldest a host star can be and still sit in a nebula of the class, Myr
(design note, "Lifetimes by class": C 0.1 to 1, D 3 to 10, E 5 to 20, F 1 to 50, G 1
to 5; X: the longest a Wolf-Rayet star's life runs, 8.5 Myr at the threshold mass, GEN.243).
Only the upper limits are used: the lower ones come out of the physics, a
young region has not grown to the class's radius (`physics.hii`)."""

NEBULA_CLUSTER_MASS_RANGE_SOL = {"D": (300.0, 1.0e4), "E": (1.0e4, 1.0e5)}
"""dict: The mass of the cluster behind a class D or E region, solar masses, log-uniform:
a small O/B cluster of 300 to 10,000 Msun (log Q 49.2 to 50.7) and a young massive
cluster of 10,000 to 100,000 (50.7 to 51.7). The other ionized classes are one star's
(design note, "Q needed by class" and the cluster mass table)."""

NEBULA_SEED_MASS_RANGE_SOL = {
    "C": (11.0, 60.0), "D": (18.0, 150.0), "E": (18.0, 150.0), "F": (2.0, 8.5), "G": (11.0, 25.0),
}
"""dict: The star a nebula built with no host star of its own is given (a nebula the
phenomenon mode makes), solar masses, from the IMF: one O or early-B star for
class C, an O star for D and E, an early B star for G, a B or A star for F."""

PLANETARY_NEBULA_COMPANION_CHANCE = 0.20
"""float: The share of planetary nebulae whose central star has a close companion (the class table says one is
"often" there; GEN.320)."""

NEBULA_CLOUD_PROTOSTARS = {"P": {"chance": 0.30}, "Q": {"mean": 2.0}}
"""dict: The protostars a field cloud holds (GEN.320): a Bok globule (P) one in `chance` of globules, a star-forming
core (Q) a zero-truncated Poisson count of mean `mean` (one to four are the usual; the draw is capped at 4)."""
NEBULA_CLOUD_PROTOSTAR_MAX = 4
NEBULA_CLOUD_CLUMP_FRACTION = 1.0 / 3.0
"""float: The protostars of a core are scattered about its center with a Gaussian of this fraction of its radius
[I: "clumped near the center"], redrawn if one falls outside the cloud."""

NEBULA_CLUSTER_HALF_MASS_PC = {"D": 1.0, "E": 2.0}
"""dict: The half-mass radius, parsecs, of the Plummer sphere the ionizing members of a class D or E region are placed in
(GEN.321; a small O and B cluster, a young massive one; the design note's 1 and 2 pc), clipped to the nebula's radius."""

HABING_FLUX_ERG_CM2_S = 1.6e-3
"""float: One Habing unit (G0), the far-ultraviolet flux that is the yardstick of external photoevaporation
(nebula-and-asteroid-field-classes.md, "Photoevaporation and G0"; [R4722])."""

CLOUD_FUV_FRACTION_BY_TEFF_K = {12000.0: 0.16, 20000.0: 0.46, 30000.0: 0.54, 40000.0: 0.45}
"""dict: Teff, kelvin, to f_FUV, the share of a hot star's light in the 6 to 13.6 eV band, linear between the rows and
held at the end rows beyond them (the design note's four values, [C]); the FUV flux of a host is `f_FUV L / (4 pi d^2)`."""

CLOUD_G0_TIER_EDGES = (1.0e2, 1.0e3, 1.0e4)
"""tuple: The G0 at which the radiation tier rises by one (design note, "Rule table": under 1e2 adds nothing; 1e3 is
where mass loss is significant and 1e4 is where outer disks are destroyed in about 1 Myr [R, [R1852]])."""

CLOUD_HOST_MIN_DISTANCE_PC = 0.01
"""float: A host star is never taken closer than this to a system, parsecs, so the sum over a cluster placed at the
cloud's center stays finite for a system near it. A stand-in: the hosts of a seeded cloud have no stored positions yet."""

CLOUD_CLASS_RADIATION_TIER = {
    "C": 1, "G": 1,
    "H": 3, "J": 2, "K": 2, "L": 2,
    "R": 3, "S": 2, "T": 3, "U": 2, "V": 1, "W": 1,
}
"""dict: The radiation tier a cloud of the class adds before any host's G0 (design note, "Rule table"): the planetary
nebulae's ultraviolet and the young remnants' cosmic rays and X-rays. A class not listed adds 0; D, E and X rise by their
hosts' G0 alone and M, N and F by the heliopause tier, which is the habitability index's. The tier a system gets is
the larger of this and the G0 tier. Design values [R, design]."""

CLOUD_ENRICHMENT_CLASSES = ("D", "E", "R", "S", "T", "U", "V", "W")
"""tuple: The classes whose systems draw an 26Al enrichment `k` (design note, "Rule table": a system inside D or E, or in
a remnant)."""

CLOUD_ENRICHMENT_FIELD_MEDIAN = 0.1
"""float: The median of `k`, the 26Al/27Al ratio in units of `CLOUD_ENRICHMENT_REFERENCE_RATIO`, for a system without a
recent nearby source: the galactic mean 6e-6 against the Solar System's 5.25e-5 [C, design note]."""

CLOUD_ENRICHMENT_RICH_MEDIAN = 1.0
"""float: The median of `k` for a system a massive star or supernova enriched."""

CLOUD_ENRICHMENT_SIGMA_DEX = 0.5
"""float: The spread of `k`, dex, log-normal (design values)."""

CLOUD_ENRICHMENT_RICH_CHANCE = {"D": 0.15, "E": 0.3, "R": 0.5, "S": 0.5, "U": 0.5}
"""dict: The chance a system in a cloud of the class has the rich median rather than the field one (design values)."""

PLANETARY_NEBULA_CENTRAL_STAR_TYPES = ("O3VII", "O5VII", "O7VII", "O9VII", "B0VII")
"""tuple: The central star a planetary nebula is generated around (GEN.10):
the exposed hot core of a dying 0.8-8 Msun star, 30,000 K and
up, already a white dwarf in the Yerkes scheme (class VII)."""

# --- Rogue Planets & Interstellar Comets (roguePlanetData) ---
#
# Free-floating ("rogue"/nomad) planet mass range, in Jupiter masses --
# microlensing surveys found
# Jupiter-mass free-floating objects roughly twice as common as main-
# sequence stars in the galaxy, with subsequent analysis (Mroz et al.
# 2017, Nature 548:183) revising the abundance down but still finding a
# genuine population spanning sub-Earth to super-Jupiter masses
# ([R4239]:1856, order-of-magnitude population
# estimate). This range covers the terrestrial-to-giant span those
# surveys probe.
# Mass bins (Boss's research, 2026-09-30; docs/design/systems/
# interstellar-object-rates.md): the classes a rogue planet's mass falls in.
# Terrestrial 0.1-2 Earth masses, sub-Neptune / ice giant 2-20, Saturn-class
# 20 Earth masses to 1 Jupiter mass, Jupiter-mass 1-13 Jupiter masses. The bins
# only name a mass; how many rogues there are and how heavy comes from the
# ejections (the planet architecture's loss records) and, for the top-up, from
# `rogue_mass_function` (GEN.1287). Above 13 Jupiter masses is a brown dwarf
# (ROGUE_BROWN_DWARF_*).
ROGUE_PLANET_MASS_BIN_EDGES_EARTH = {
    "terrestrial": (0.1, 2.0),
    "sub-neptune": (2.0, 20.0),
    "saturn": (20.0, _physical_constants.JUPITER_MASS_EARTH),
    "jupiter": (_physical_constants.JUPITER_MASS_EARTH, _boundaries.jupiter("deuterium_burning_limit") * _physical_constants.JUPITER_MASS_EARTH),
}
"""dict: bin name -> `(min_mass_earth, max_mass_earth)`, the classes of a rogue planet's mass."""

ROGUE_BROWN_DWARF_MASS_RANGE_JUPITER = (_boundaries.jupiter("deuterium_burning_limit"), _boundaries.jupiter("brown_dwarf_upper_limit"))
"""tuple: A free-floating brown dwarf, between the deuterium-burning
(~13 Mjup) and hydrogen-burning (~80 Mjup) limits. Stored as a
`rogue_planets` row with `mass_bin = 'brown-dwarf'` (schema v37)."""

ROGUE_PLANET_MASS_BIN_CHOICES = tuple(ROGUE_PLANET_MASS_BIN_EDGES_EARTH) + ("brown-dwarf",)
"""tuple: Every `rogue_planets.mass_bin` value."""

ROGUE_LEVEL_CEILINGS = {"None": 0.0, "Few": 2.5, "Normal": 4.3, "Many": 10.0}
"""dict: The Rogues level -> the most rogue planets per star a sector may hold after its top-up (GEN.1125; Boss accepted these numbers 5:39 PM EDT 2026-10-30; the page shows only the
words). Source tier T9, tweak level L3 (GEN.725 row 6.86:RT1)."""

ROGUE_TOPUP_PLACEMENT = 1.0
"""float: The share of the sector's edge, centered on the sector, inside which the top-up places a rogue uniformly (1 is the whole sector). Boss wants to play with it
(`region-object-store.md` 8.5). Source tier T9, tweak level L3 (GEN.725 row 6.86:RT2)."""

# --- Rogue planet surface conditions (rogueSurface; Boss's research,
# 2026-10-01: [R0606, R1714, R4219], Abbot &
# [R3519, R4449]) ---
#
# With no star, a rogue planet's only heat is its own: radioactive decay
# and leftover formation heat in a rocky body, slow Kelvin-Helmholtz
# contraction in a giant. Values marked "a default" are this generator's
# picks where the research gives no number.

ROGUE_PLANET_AGE_RANGE_GY = (0.1, 10.0)
"""tuple: A rogue planet's age, drawn uniformly: the thin disk has formed
stars (and so ejected planets) at a roughly steady rate for ~10 Gyr (a
default)."""

ROGUE_EARTH_REFERENCE_AGE_GY = 4.5
"""float: The Earth's age, Gy, the age a body is given where its star has none."""

RADIOGENIC_SILICATE_MASS_FRACTION = 0.675
"""float: The heat-producing (bulk silicate) share of a rocky body's mass: the Earth's 1 minus its core mass fraction 0.325 (part E
2.8e). The stand-in for a body with no stored composition; `radiogenic.rock_of` reads the drawn one (GEN.428)."""

GCR_SOLAR_MODULATION_RANGE = (0.5, 1.64)
"""tuple: The cosmic-ray dose as a fraction of its mean over the solar cycle, drawn log-uniformly per body (GEN.453): the
Mars dose equivalent runs from 0.35 to 1.15 mSv/day around a mean of 0.7 ([R1730, R1843]; a total spread of
3.3). The same field at another star differs in the same way, so the draw stands for the host's modulation level. A rogue planet
(a starless host) has no heliosphere and takes the top of the range, 1.64: the least-modulated cosmic-ray flux the solar cycle
reaches, the stand-in for the interstellar flux (GEN.1949; tier T3, tweak level L0, the interstellar spectrum itself is not modeled)."""


RADIOGENIC_OFFSET_SIGMA_DEX = 0.22
"""float: The scatter of a host-less body's thorium and uranium against the solar scale, dex: chosen so the 1 to 99 percent range of the
Hypatia catalogue's Eu/Mg, plus or minus 0.5 dex, is 2.33 sigma ([R3293]; radiation-model.md R15). The stand-in for a body
whose host star has no stored composition (a rogue planet)."""

RADIOGENIC_OFFSET_LIMIT_DEX = 0.5
"""float: The truncation of that offset, dex, host-less or from the host star (radiation-model.md R15)."""

INTERIOR_VISCOSITY_PREFACTOR_RANGE_PA_S = (9.3e7, 1.9e11)
"""tuple: The mantle viscosity prefactor `eta0` of `eta = eta0 exp(Ea / R T)`, Pa s, drawn uniformly (GEN.1185). [R1716] take 2.6e10 to 5.3e13 with an
activation energy of 200 to 300 kJ/mol ([R1716] section 2.2.3; READ); the activation range moved up to the diffusion-creep values of the laboratory
(`INTERIOR_ACTIVATION_RANGE_KJ_MOL`), and these bounds are theirs multiplied by `exp(-(325 - 250) kJ/mol / (R 1600 K))`, 3.56e-3, so the viscosity of a mantle at 1,600 K in the middle of the
ranges holds (1.7e20 Pa s) and the corners of the viscosity at 1,600 K go from 9e16 and 3e23 Pa s to 3e16 and 1e24 Pa s. Source tier T4, tweak level L3 (registry GEN.725, row IHA1)."""

INTERIOR_ACTIVATION_RANGE_KJ_MOL = (260.0, 390.0)
"""tuple: The viscosity activation energy `Ea`, kJ/mol, drawn uniformly (GEN.1185): the diffusion creep a tide and a convecting mantle follow, 261 to 375 kJ/mol dry and 335 to 387 wet
([R2451: Table 3]; READ). [R1716] take 200 (wet enstatite) to 300 (dry olivine), below every laboratory value for olivine. Source tier T1, tweak level L1 (row IHA2)."""

INTERIOR_LIQUIDUS_COEFFICIENT_K_GPA = 310.317
"""float: `a_l` of the mantle's liquidus `T_l(p) = a_l (p + p_l)^c_l`, K per GPa^c_l: chondritic material, [R2857]
([R2857: Table 1] and Eq. 7, a Simon and Glatzel form fitted to experiments; READ). 1,874 K at the surface and 4,717 K at the
Earth's core-mantle boundary (135 GPa)."""

INTERIOR_LIQUIDUS_OFFSET_GPA = 29.102
"""float: `p_l` of the liquidus, GPa (the same table)."""

INTERIOR_LIQUIDUS_EXPONENT = 0.5337
"""float: `c_l` of the liquidus (the same table)."""

# Brown dwarfs as stars (GEN.252, GEN.549, GEN.948, docs/design/systems/brown-dwarf-state.md): the cooling track (the Baraffe table,
# `datasets/baraffe_isochrones.py`), the mass function and the map from temperature to spectral type.
BROWN_DWARF_TRACK_END_GY = 10.0
"""float: The age the Baraffe table is cut at (10 Gy): a mass the table still holds at its last age has settled on its plateau."""

BROWN_DWARF_TEMPERATURE_AGE_EXPONENT = -0.32
"""float: [R0606] (Rev. Mod. Phys. 73:719, eq. 2, read, [R0606]): the effective temperature of
an old brown dwarf falls as `t^-0.32`. It continues a mass past the last age the Baraffe table holds it at (the models stop where an
object has cooled below their range, about 1,500 K)."""

BROWN_DWARF_MASS_FUNCTION_SLOPE = 0.6
"""float: The substellar mass function `dN/dM ~ M^-0.6` ([R2374]:7, [R2374], read:
alpha = 0.6 +- 0.1 from the 20 pc census of 525 L, T and Y dwarfs). It is drawn between
`ROGUE_BROWN_DWARF_MASS_RANGE_JUPITER`; the generator's own stellar mass function is not continued below
`IMF_BREAKS_SOL[0]`, since continuing it would give 0.7 brown dwarfs per star against the census's 0.2 (the
free-floating rate `PHENOMENON_DENSITY_PC3["brown-dwarf"]`)."""

ROGUE_GIANT_PHOTOSPHERE_PRESSURE_BAR = 0.3
"""float: Where a Jupiter-gravity giant's photosphere (optical depth 2/3)
sits. It fixes one Rosseland mean opacity (kappa = (2/3) g / P) for every
giant, so a heavier one's photosphere sits deeper, and puts a 1 Mjup,
4.5 Gyr rogue at ~140 K at 1 bar (Boss's research: 130-170 K)."""


# Interstellar object hyperbolic excess speed range, in km/s -- both
# confirmed interstellar visitors, 1I/'Oumuamua and 2I/Borisov, were
# measured on unbound hyperbolic trajectories with excess speeds in
# this range relative to the Sun ([R2159], Annual Review
# of Astronomy and Astrophysics 61:197, review of both objects).
INTERSTELLAR_OBJECT_SPEED_KMS_RANGE = (10.0, 90.0)

# Interstellar comet nucleus diameter range, in km -- 'Oumuamua was
# estimated at ~0.1-0.4 km and Borisov at ~0.4-1 km (Jewitt & Seligman
# 2023), widened modestly at both ends for generation variety.
INTERSTELLAR_COMET_NUCLEUS_DIAMETER_RANGE_KM = (0.05, 5.0)

# Chance a generated interstellar comet is currently active (showing a
# coma/tail from sublimating ices, as Borisov did) rather than an inert,
# 'Oumuamua-like body with no detected outgassing.
INTERSTELLAR_COMET_ACTIVE_CHANCE = 0.5

# A comet nucleus's makeup is drawn by `physics/small_body_composition.draw_comet` (GEN.442): the refractory-to-ice ratio, the
# organic share, the porosity and the volatiles, with the density they make.

# --- Star-Bound Comets (cometData.Comet) ---
#
# Unlike InterstellarComet (unbound, hyperbolic, encountered once, always
# standalone), a Comet here is bound to a star's own system, propagated
# via real two-body Kepler/Barker orbital mechanics (see keplerMotion.py)
# rather than a fixed hyperbolic excess speed. See
# docs/design/systems/comet-orbital-realism.md for the full research/design
# writeup this implements.

# A star-bound comet's nucleus diameter follows the size law of the Jupiter family: the cumulative number of nuclei above a
# diameter falls as D^-q, with q = 1.92 +- 0.20 for nuclei of radius 1.25 km and up ([R4139], abstract) and about 1.9 in a
# second sample of 89 nuclei ([R5296], abstract). `Comet` draws from it between the two ends below by inverting its
# cumulative distribution (GEN.1765, `util.random.sample_power_law`), so small nuclei are the common ones.
COMET_NUCLEUS_CUMULATIVE_INDEX = 1.92
"""float: The power-law index q of the cumulative nucleus size law, N(>D) ~ D^-q. [Stand-in 6.303 CMT6, tier T1, tweak L0.]"""

# The ends of the draw, in km. The lower end is the edge of the fit ([R4139]: radius 1.25 km): both samples say the observed
# numbers fall short below it, and the generator models a star's few most notable comets, not its whole swarm.
# The upper end is hand set, wide of the largest nuclei measured (Halley's is about 15 x 8 km, [R2301]) until the
# belt's own largest body sets it. [Stand-in 6.303 CMT9, tier T6, tweak L3, for the upper end.]
BOUND_COMET_NUCLEUS_DIAMETER_RANGE_KM = (2.5, 20.0)

# Perihelion distance range, in AU, for a star-bound comet -- wide enough
# to cover both a sungrazer-like close pass and an outer-system comet that
# never gets very active. COMET_ACTIVITY_PERIHELION_THRESHOLD_AU (below)
# is what actually drives whether a given perihelion produces visible
# activity, not this range's own bounds. Flat in perihelion, as an isotropic cloud
# with a full loss cone gives ([Stand-in 6.303 CMT7, tier T6, tweak L3.]).
COMET_PERIHELION_DISTANCE_RANGE_AU = (0.05, 5.0)

# Real ices (dominated by water ice) begin sublimating noticeably inside
# roughly 2.5-3 AU of a Sun-like star -- the classic "ices turn on" comet
# activity threshold (e.g. [R3020], "Physical and chemical
# evolution of cometary nuclei", in "Comets II"). Used by
# `Comet._roll_activity` to scale activity chance by perihelion distance
# rather than a flat roll (contrast INTERSTELLAR_COMET_ACTIVE_CHANCE,
# where an interstellar comet's arbitrary/often-irrelevant perihelion
# makes a flat roll the more honest choice).
COMET_ACTIVITY_PERIHELION_THRESHOLD_AU = 3.0

# Activity-chance floor/ceiling `Comet._roll_activity` interpolates
# between across COMET_ACTIVITY_PERIHELION_THRESHOLD_AU: near-certain
# activity for a sungrazer-close perihelion, down to a small residual
# chance (a comet can still show faint activity, or have shed enough
# volatiles over past passages, well beyond the nominal sublimation
# threshold) at or beyond it.
COMET_ACTIVITY_MAX_CHANCE = 0.9
COMET_ACTIVITY_MIN_CHANCE = 0.05

COMET_PERIOD_CLASSES = {
    # Real dynamical comet families (see docs/design/systems/comet-orbital-realism.md's
    # taxonomy table) -- each entry's period_range_years/eccentricity_range/
    # inclination_max_deg are drawn from, in that order: Jupiter-family
    # comets (repeatedly perturbed by Jupiter into short, low-inclination,
    # moderately eccentric orbits -- e.g. 2P/Encke, 67P/Churyumov-
    # Gerasimenko), Halley-type comets (intermediate period, can retain a
    # high or even retrograde inclination from their less-processed
    # Oort-Cloud-adjacent origin -- 1P/Halley itself is inclined 162 deg,
    # i.e. retrograde), and long-period comets (e very close to 1,
    # isotropic inclination -- true Oort Cloud origin, only weakly
    # dynamically processed). `weight` is this family's relative share of
    # generated elliptical comets, not a physical population estimate; a star whose outer disk a giant scattered reads the shares from the disk
    # instead (`physics/comet_supply.family_weights`, GEN.1765).
    # Registry rows: period cuts [Stand-in 6.303 CMT1, tier T2, tweak L0.], outer ends [Stand-in 6.303 CMT2, tier T4, tweak L3.],
    # eccentricity [Stand-in 6.303 CMT3, tier T4, tweak L3.], inclination [Stand-in 6.303 CMT4, tier T2, tweak L1.],
    # weights [Stand-in 6.303 CMT5, tier T9, tweak L3.]
    "jupiter_family": {
        "period_range_years": (3.3, 20.0),
        "eccentricity_range": (0.2, 0.75),
        "inclination_max_deg": 30.0,
        "weight": 0.5,
    },
    "halley_type": {
        "period_range_years": (20.0, 200.0),
        "eccentricity_range": (0.5, 0.97),
        "inclination_max_deg": 180.0,
        "weight": 0.3,
    },
    "long_period": {
        "period_range_years": (200.0, 4_000_000.0),
        "eccentricity_range": (0.9, 0.999),
        "inclination_max_deg": 180.0,
        "weight": 0.2,
    },
}
"""
dict: Elliptical star-bound comet subtype table, keyed by `period_class`
(see `cometData.Comet`'s own docstring) -- flavor/plausibility metadata
only (`keplerMotion.py`'s propagation is identical for every subtype; only
the *sampled ranges* differ per family), not a separate physics model.
"""

# A "parabolic" Comet's stored eccentricity is drawn from just under 1.0
# rather than fixed at exactly 1.0 -- realistic near-parabolic long-period/
# single-apparition comets are never mathematically exact parabolas -- but
# `keplerMotion.py` always propagates orbit_type == "parabolic" via the
# exact Barker's-equation solution regardless of the specific value drawn
# here (the numerical difference between e=1.0 and e=0.998 over a single
# apparition is negligible, and the elliptical Kepler-equation solver
# converges poorly as e -> 1 anyway -- see keplerMotion.solve_eccentric_anomaly).
PARABOLIC_COMET_ECCENTRICITY_RANGE = (0.995, 1.0)

# Chance a star-bound comet generates as parabolic (single-apparition,
# escapes after this one perihelion passage) rather than elliptical
# (periodic, returns every orbit) -- see docs/design/systems/comet-orbital-realism.md's
# taxonomy table. Most bound comets observed are periodic; long-period/
# parabolic "great comets" are the rarer, more dramatic case.
COMET_PARABOLIC_CHANCE = 0.3

# Inclination is drawn independently of COMET_PERIOD_CLASSES'
# inclination_max_deg for a parabolic comet (which has no period_class of
# its own) -- isotropic, like a true long-period/Oort-Cloud-origin comet,
# since a single-apparition object hasn't been dynamically flattened into
# a low-inclination orbit the way a repeatedly-perturbed Jupiter-family
# comet has.
PARABOLIC_COMET_INCLINATION_MAX_DEG = 180.0

# Chance a given star (per `StarSystem._generate_comets`, one roll per
# star -- the primary, and again for a wide binary's independently-rolled
# secondary) has any native comets at all, when
# `SystemConfig.COMETS` is left at its default `None` (random chance) --
# most real stars aren't known to host an observed comet population, so
# this stays well under 1.0 rather than guaranteeing every system gets
# one. [Stand-in 6.303 CMT8, tier T9, tweak L3, with SYSTEM_COMET_COUNT_RANGE.]
SYSTEM_COMET_CHANCE = 0.3
"""float: The chance a star with no scattered outer disk has native comets under a comet abundance tier (GEN.1775, `generation.comet_abundance`): `COMET_TIER_MULTIPLIERS` times this. A star the
physics gives comets (an outer-disk belt a giant scattered) has them whatever it is, and on `science` the others have none."""

COMET_TIER_MULTIPLIERS = {"sparse": 0.25, "scattered": 0.5, "plentiful": 1.0, "abundant": 2.0}
"""dict: Comet abundance tier -> the factor on `SYSTEM_COMET_CHANCE` for a star with no scattered outer disk (GEN.1775: Boss, 8:43 PM EST 2026-11-16, "Use physics but provide a scale option ... with a default
of Science"). `science`, the default, is not a row: the stand-in does not act. `plentiful` is the chance the generator held before the tier. FIRST-PASS values, not calibrated. A planetGen stand-in past known
science (tier T9 "from needed output", tweak L4; registry row 6.303:CMT10)."""

LIFE_ENERGY_FACTOR_BASE = 2.0
"""float: The base of the Life energy setting's factor (GEN.2074, Boss, 5:24 PM EST 2026-12-17): the energy a world's life has is multiplied by this to the power of the setting, so -1 halves it, 0 leaves it and +1
doubles it (`life_classes.energy_scale`). A complete stand-in past known science (tier T9 "from needed output", tweak L4; registry row 6.303:LE1); the default setting a galaxy takes is calibrated by census."""

LIFE_ENERGY_DEFAULT = 0.7
"""float: The Life Abundance setting a galaxy takes when its plan left it on Auto (GEN.2074, raised from +0.4 by Boss, 3:47 PM EST 2026-12-19, GEN.2085): +0.7, an energy factor of 1.62. Measured on 157 Sun-like Abundant systems (reports/oxygen-energy-sinks-2026-12-19/): 0, +0.4 and +1.0 give Class M 15, 18, 18 and fauna 71, 74, 87, so +0.7 sits between; first-pass value from one system per star type at 21 settings (reports/energy-slider/sweep-2026-12-17.md and the
second sweep): flora and fauna on every star type, a civilization on the red dwarf. NOT calibrated by census (registry row 6.303:LE2, tier T9, tweak L4)."""

PLANET_MATERIAL_FACTOR_BASE = 1.5
"""float: The base of the Planet Material setting's factor (GEN.2076, Boss, 5:12 AM EST 2026-12-18): the solids of a star's disk that the planets are built from are multiplied by this to the power of the setting (-10 to +10, so the ends are 1/58 and 58 times the disk),
0 leaves them (`planet_mass.material_scale`, which scales the disk's scatter, `planet_mass.draw_disk_scatter`, as a heavier or lighter disk of the same star does). A complete stand-in past known science
(tier T9 "from needed output", tweak L4; registry row 6.303:DM1; the inner system follows the same factor by `INNER_PLANET_MASS_MATERIAL_EXPONENT`); a galaxy's default is 0, the physics as it was. Boss, 1:49 PM EST 2026-12-18: a wider range; the sweep (reports in material-slider/) shows a factor of 2 per whole step wastes the ends (nothing forms under 1/32, planets stop growing past 64 times), so 1.5 spreads the useful span over the slider."""

INNER_PLANET_MASS_MATERIAL_EXPONENT = 1.5
"""float: How an inner system's planet mass scale goes with the Planet Material factor (GEN.2076, `planet_architecture.inner_chain`): the isolation mass law the outer chain follows, mass as the solids' surface density to the 3/2
power (`formation.isolation_mass_kg`), applied to the inner system whose registered scale hardly follows the disk's scatter (`INNER_PLANET_MASS_DISK_EXPONENT`, 0.017: the Kepler planets are alike over disks of very different mass). Inferred physics
past known science (tier T7, tweak L0; registry row 6.303:DM2); at the default setting the factor is 1 and the scale is as it was."""

# --- Prevalence (generation/prevalence.py, GEN.52) ---# --- Prevalence (generation/prevalence.py, GEN.52) ---
# The share of systems that come out with each feature that no single draw
# decides, measured over 20,000 systems generated with default options
# (four seeds of 5,000; 2026-10-07, remeasured 2026-10-17 after GEN.447 to
# GEN.449 changed the companions and 2026-10-18 after GEN.404 moved a system with
# no place to the galaxy's half-mass radius; habitable_world alone remeasured
# 2026-10-23 after GEN.146 widened the zone to the Kopparapu edges, the same
# 20,000 systems: 0.4216 where it was 0.253; all four remeasured 2026-10-23 over
# 20,000 systems, four seeds of 5,000, after GEN.631 drew a system's stars as a
# tree: its pairs are closer, so fewer have room for planets; habitable_world alone
# remeasured 2026-10-29 over 6,000 systems, four seeds of 1,500, after GEN.855 let
# the air follow its life: 0.354 where it was 0.402; and 2026-10-29 over 3,000 systems, two seeds of 1,500, after GEN.646 derived the class
# from the finished body: 0.722, most of it classes Q, P, V and K, which the feature counts as able to carry life while few are habitable
# by the score; all four remeasured 2026-10-30 over 2,000 systems, seed 11, after trains 3 and 4: habitable_world 0.598, asteroid_belt 0.039 where
# it was 0.549 (the belt mass cut keeps only the belts that clear it), large_star 0.050, planets 0.809; and all four remeasured 2026-11-05 over 4,000 systems, four seeds of
# 1,000, after train 10 (TEST.579): asteroid_belt 0.653 where 0.039 stood, because belts are no longer cut by mass (GEN.1068, GEN.1156), habitable_world 0.584,
# large_star 0.056, planets 0.822); habitable_world alone remeasured 2026-11-08 over 240 systems, seeds 900 to 1139, after GEN.1397 took away the list of life classes it counted: 0.025). A sector or galaxy run's
# `--prevalence feature=+50` forces the feature on in enough systems to
# make that share 1.5 times as large. Remeasure after a change to
# generation moves one of them: tests/test_prevalence.py checks they still
# hold within a few points.
PREVALENCE_BASE_SHARES = {
    "habitable_world": 0.025,   # a planet or moon that meets the habitable request or is rated habitable, Blue or Green (GEN.1397: no list of class letters; see above)
    "asteroid_belt": 0.653,     # an asteroid belt
    "large_star": 0.056,        # a primary born at LARGE_STAR_MIN_MASS_SOL or more
    "planets": 0.822,           # at least one planet or belt
}

# The share of systems that have the feature among those `prevalence.resolve` forces it on (GEN.1322). A belt, a large star and planets are made as asked
# (1.0). A habitable world is only asked for (GEN.1130: the odds of the conditions are multiplied by REQUEST_ODDS and the request never forces), and the
# test counts a planet or moon that meets the request or is rated habitable (GEN.1397), so a forced system has one in 0.069 of cases and a run cannot reach a higher share
# than that. Measured over 160 systems with `HABITABLE_WORLD` True (11 had one; run seeds 800 to 959, 2026-11-08), the way the base shares are; remeasure with them (tests/test_prevalence.py).
PREVALENCE_FORCED_HIT_RATES = {
    "habitable_world": 0.069,
}

# The usual share of each feature one draw decides (ADM.16: the Generate
# page starts each prevalence field at its usual share), measured over
# 10,000 systems with default options (four seeds of 2,500; 2026-10-08;
# comets, binary_system and wide_binary remeasured 2026-10-17 over 20,000
# systems, four seeds of 5,000: GEN.448 puts 93% of the binaries in the wide
# class, the close class being the 0.05 to 0.25 AU range only; binary_system and
# wide_binary remeasured 2026-10-23 over 20,000 systems, four seeds of 5,000,
# after GEN.631 drew a system's stars as a tree: 0.239 have a pair, 0.810 of the
# pairs have an axis over 0.25 AU).
# Each is a share of the things in its comment, not always of systems.
# Remeasure with PREVALENCE_BASE_SHARES.
PREVALENCE_DRAW_SHARES = {
    "comets": 0.321,            # systems with comets at the `plentiful` comet abundance tier (GEN.1775: the flat chance of before, each star of a wide pair draws); the default `science` tier gives a far smaller share, so the Generate page no longer starts a field at it
    "binary_system": 0.315,     # systems with a pair (the two stars of a system of more than two count)
    "wide_binary": 0.810,       # pairs that are wide (S-type: an axis of 0.25 AU or more)
    "moons": 0.429,             # planets with at least one moon
    "max_planets": 0.037,       # stars that get the most orbits they can hold
    "multi_star": 0.0049,       # systems with five or more stars (see below)
}
# `multi_star` is not measured from generated systems: `StarSystem` builds only a
# single star, a close pair or a wide pair until the member-tree host lands
# (GEN.630), so no run yet has five stars. It is the `star-count` table's
# five-or-more columns (`generation.multistar.star_count_weights`) averaged over the
# placed star's primary mass function (`imf.PRIMARY`, GEN.928; 400 log bins
# from 0.08 to 150 solar masses), before any age or remnant, 0.442% of systems.
# Remeasure it from generated systems once GEN.630 merges.

# The most stars a system may hold (`SystemConfig.MAX_STARS`, GEN.267; the
# member-tree draw's cap, multi-star-systems.md 11 item 11). 12 is Boss's default
# of 2026-10-15 6:08 PM EDT; the ceiling a user may raise the cap to is a stand-in:
# a chain of axis ratio 3 fits a dozen levels (section 3 item 1), so a few dozen stars
# is as many as branching could hold in the 1e6 span of axes, and a stored tree of
# more would be unreadable on a system map. Gap plan registry: "stars ceiling".
MAX_STARS_DEFAULT = 12
MAX_STARS_CEILING = 64

# How many comets a star that DOES get any (per SYSTEM_COMET_CHANCE, or
# `SystemConfig.COMETS = True` forcing at least this many) actually
# generates -- a small handful, not a full population (this generator
# only models a system's few most notable comets, the same way
# ASTEROID_BELT models zero-or-one belts, not an exhaustive minor-body
# catalog).
SYSTEM_COMET_COUNT_RANGE = (1, 3)

# A star of a wide binary keeps every comet inside its stable limit
# (a_crit_au), or the comet's orbit would cross the companion's (GEN.228).
# Each comet is re-rolled this many times to find an orbit that fits, then
# dropped: close wide pairs leave little room, so most comets there don't.
COMET_CEILING_ATTEMPTS = 25

# --- Asteroid Fields (asteroidFieldData.AsteroidField) ---

# Radius range for a standalone asteroid field drifting in open
# interstellar space (as opposed to AsteroidBelt, which orbits a star),
# in light-years. Lower bound is well above our own Kuiper Belt's real
# scale (~30-50 AU, ~0.0005-0.0008 ly) -- a field with no central star to
# hold it together can plausibly be spread far wider by galactic tidal
# shear over billions of years -- while the upper bound stays below a
# planetary nebula's own radius range (NEBULA_CLASSES "H"-"L", 0.1-3
# ly) so the two remain visually/narratively distinct phenomena.
ASTEROID_FIELD_RADIUS_RANGE_LY = (0.001, 1.0)

ASTEROID_FIELD_SPEED_KMS_RANGE = (0.1, 15.0)
"""tuple: The rms speed a hand-made asteroid field spreads at, km/s, log-uniform (GEN.1103): a tidally disrupted rubble body is the slow end (0.1), the fastest rubble of a collision the fast end
(15), the design's table (docs/design/systems/interstellar-asteroid-fields.md section 5.2). Registry section 6.203, row AF1."""

# NAV.54: the keep-out radii a course keeps from an object that is not a Hill sphere (docs/design/orbits/course-avoidance.md section 2).
KEEP_OUT_STAR_FLUX_W_M2 = 50000.0
"""float: The starlight a ship may be asked to stand, W/m^2 (50 kW/m^2): a star inside its own system keeps out `sqrt(L / (4 pi F))`, 0.17 AU for the Sun and 165 AU for an O3 star (Boss, 2026-10-10: defaults approved)."""
KEEP_OUT_STAR_FLOOR_RADII = 10.0
"""float: A star keeps out at least this many of its own radii whatever its light (the photosphere and corona floor; 0.047 AU for the Sun)."""
KEEP_OUT_QUASAR_FLUX_W_M2 = 10000.0
"""float: The light a ship may be asked to stand near a quasar's nucleus, W/m^2 (10 kW/m^2): its keep-out is the larger of this radius and the sphere of influence."""

# NAV.26: the course planner (docs/design/orbits/course-avoidance.md section 5).
COURSE_BELOW_RESOLUTION = 0.002
"""float: A keep-out sphere smaller than this fraction of the straight course is still stepped around, with two tangent points, but it is listed apart and not drawn (section 2.1)."""
COURSE_MAX_WRAPS = 300
"""int: A course that needs more wraps than this is given as the straight line with the warning `wrap_limit`."""
COURSE_ARC_SAMPLE_RAD = 0.05
"""float: The arc of a wrap is checked against the other spheres every this many radians."""
COURSE_POLYLINE_SAGITTA = 0.01
"""float: The drawn arc of a wrap is cut so that no chord sags from the sphere by more than this fraction of its radius (about 12 segments for a half circle)."""

# NAV.27: the course planner inside a star system (docs/design/orbits/course-avoidance.md section 6).
COURSE_SYSTEM_WARP_FACTOR = 1
"""int: The warp factor a course inside a system is flown at when its destination's arrival time is worked out (warp 1 is the slowest of the planning tables, so the destination has moved the most; at warp 1 a planet moves 3% of Mercury's Hill radius while a ship crosses 0.28 AU)."""
COURSE_SYSTEM_AIM_STEPS = 3
"""int: The destination of a course inside a system is aimed at where it will be on arrival, a fixed point that converges in 2 to 3 steps (the speed of a planet against the ship's is below 2e-4)."""

# Asteroid field classes (GEN.14, Boss 2026-09-30: "a digit and part
# of the class"). The letter comes from composition and density, following
# asteroid taxonomy (C carbonaceous, S stony, M metallic, D/P icy primitive,
# V basaltic, Icarus 158:146; [R1066], Icarus
# 202:160); the digit is the field's size, floor(log10(radius in AU)), so a
# 0.001-1 ly field is 1-4. A full class reads like "C3". V-Z are reserved.
#
# Each composition family: `letters` keyed by density (`sparse`, `typical`,
# `dense`), `description`, and `frequency` (relative weight; what its bodies are
# made of is `small_body_composition.FIELD_FAMILIES`).
ASTEROID_FIELD_COMPOSITIONS = {
    "carbonaceous": {
        "letters": {"sparse": "A", "typical": "B", "dense": "C"},
        "description": "dark carbon-rich bodies with hydrated clays",
        "frequency": 30.0,
    },
    "stony": {
        "letters": {"sparse": "D", "typical": "E", "dense": "F"},
        "description": "silicate rock with flecks of metal",
        "frequency": 20.0,
    },
    "metallic": {
        "letters": {"sparse": "G", "typical": "H", "dense": "J"},
        "description": "iron-nickel cores of shattered bodies",
        "frequency": 8.0,
    },
    "icy": {
        "letters": {"sparse": "K", "typical": "L", "dense": "M"},
        "description": "volatile-rich primitive bodies, ices bound in dark crusts",
        "frequency": 20.0,
    },
    "basaltic": {
        "letters": {"sparse": "N", "typical": "N", "dense": "P"},
        "description": "basalt from a differentiated body's crust",
        "frequency": 4.0,
    },
    "mixed": {
        "letters": {"sparse": "Q", "typical": "R", "dense": "S"},
        "description": "a mix of rock, metal, and carbonaceous bodies",
        "frequency": 10.0,
    },
    "dust": {
        "letters": {"sparse": "T", "typical": "T", "dense": "T"},
        "description": "mostly dust and gravel, with few large bodies",
        "frequency": 5.0,
    },
    "collisional": {
        "letters": {"sparse": "U", "typical": "U", "dense": "U"},
        "description": "fragments of one parent body broken apart in a collision",
        "frequency": 3.0,
    },
}
"""dict: See the comment above. What a family is made of is its mixture of asteroid taxa
(`physics/small_body_composition.FIELD_FAMILIES`, GEN.477)."""

# --- Collisions (GEN.345, docs/design/orbits/collisions-and-mergers.md section 5.1) ---

ALWAYS_DESTROY_TERRESTRIAL = False
"""bool: Boss's literal rule for two rocky or icy bodies (2026-10-03): any contact destroys both and leaves one field of
the total mass. Off, the outcome table of section 5.1 decides (merge, hit-and-run, erosion or disruption by speed,
angle and mass ratio)."""

COLLISION_MERGE_SPEED_RATIO = 1.2
"""float: Two terrestrial bodies that meet slower than this many mutual escape speeds merge (a design value, section 5.1)."""

COLLISION_HIT_AND_RUN_SPEED_RATIO = 1.5
"""float: A grazing pass faster than this many escape speeds is a hit-and-run, slower a graze-and-merge (a design value)."""

COLLISION_EROSION_X = 0.1
"""float: Below this share of the catastrophic energy a head-on pass of two terrestrial bodies is a clean merger; above it
(and under 1) a partial erosion."""

COLLISION_FIELD_MIN_SHARE = 0.01
"""float: A hit-and-run's eroded mass becomes an asteroid field only when it is at least this share of the pair's mass,
else it is only logged."""

GIANT_MERGER_LOSS_RANGE = (0.01, 0.5)
"""tuple: The share of a merged giant's mass lost as gas, `Q_R / (2 Q*_RD)` held between these (SPH finds at least 97 percent
kept for quick Jupiter-Jupiter mergers, section 4.2)."""

COLLISION_BORDERLINE_SHARE = 0.03
"""float: A merger within this share of the hydrogen-burning limit is flagged borderline in the report (section 4.3)."""

ASTEROID_FIELD_SIZE_DIGIT_RANGE = (1, 4)
"""tuple: The size digit's clamp -- floor(log10(radius in AU)) over
`ASTEROID_FIELD_RADIUS_RANGE_LY` (63 AU to 63,241 AU)."""

# --- Quasars (quasarData.Quasar) ---
#
# A quasar is not a free-floating object: it is a galaxy's own central
# supermassive black hole caught in a phase of near-Eddington accretion,
# its accretion disk outshining every star in the host galaxy combined.
# There is exactly one such nucleus per galaxy, at its dynamical center,
# so the generator only ever places a quasar there (see
# `generate.add_galactic_nucleus`), never scattered
# through ordinary sectors the way `PHENOMENON_DENSITY_PC3`'s
# types are.

QUASAR_ACTIVE_NUCLEUS_CHANCE = 0.1
"""
float: The chance a generated galaxy's nucleus is active -- i.e. that the
one sector that hosts the galactic center gets a quasar at all. Real
quasar activity is rarer still in today's universe (quasars peaked around
redshift ~2, some 10 billion years ago -- and the Milky Way's own Sagittarius A* is quiescent), so this
is a deliberately generous "rare but possible" setting rather than a
derived rate.
"""

QUASAR_EDDINGTON_RATIO_RANGE = (0.1, 1.0)
"""
tuple: Bolometric luminosity as a fraction of the Eddington limit, sampled
log-uniformly -- luminous quasars cluster between ~0.1 and 1 with a
median near 0.25 ([R2436]:128).
"""

EDDINGTON_LUMINOSITY_W_PER_SOLAR_MASS = 1.26e31
"""
float: The Eddington luminosity per solar mass of accretor, in watts
(`4 pi G M m_p c / sigma_T` for ionized hydrogen, ~1.26e38 erg/s per
solar mass).
"""

QUASAR_RADIATIVE_EFFICIENCY = 0.1
"""
float: Fraction of accreted rest-mass energy radiated away, `L = eta *
Mdot * c^2` -- the standard ~10% thin-disk value.
"""

QUASAR_RADIO_LOUD_CHANCE = 0.1
"""
float: The chance a quasar is radio-loud (launches relativistic jets) --
roughly 10% of optically selected quasars are ([R2108]:2364).
"""

QUASAR_JET_LENGTH_RANGE_LY = (3e4, 3e6)
"""
tuple: Jet/radio-lobe extent range for a radio-loud quasar, in
light-years, sampled log-uniformly -- from ~10 kpc to the ~1 Mpc of giant
radio sources. Far larger than the host galaxy, which is why it is
described rather than drawn at map scale.
"""

QUASAR_ACTIVE_AGE_RANGE_YEARS = (1e6, 1e8)
"""
tuple: How long this episode of quasar activity has been running, in
years, sampled log-uniformly -- quasar lifetimes are constrained to
~1e6-1e8 years.
"""

QUASAR_BOLOMETRIC_CORRECTION_5100 = 9.26
"""
float: Bolometric luminosity divided by the 5100-angstrom monochromatic
luminosity (`L_bol / lambda L_5100`) for a typical quasar spectrum.
"""

QUASAR_BLR_RADIUS_LIGHT_DAYS_AT_1E44 = 33.65
QUASAR_BLR_RADIUS_LUMINOSITY_SLOPE = 0.533
"""
Broad-line-region radius-luminosity relation from reverberation mapping,
`R_BLR = 33.65 light-days * (lambda L_5100 / 1e44 erg/s)^0.533` (Bentz et
al. 2013, ApJ 767:149).
"""

MILKY_WAY_STELLAR_LUMINOSITY_W = 2.5e10 * 3.828e26
"""
float: The combined starlight of a Milky-Way-sized galaxy, in watts
(~2.5e10 solar luminosities -- [R2681]:96), which a quasar's description compares itself against.
"""

# --- Phenomenon Generation Mode (phenomenonGen.py) ---

PHENOMENON_TYPE_CHOICES = _phenomena_registry.phenomenon_types()
"""
tuple: The valid `--type` values `phenomenonGen.py` accepts, read from the
phenomena registry (GEN.250). Omitting
`--type` picks uniformly at random among `RANDOM_PHENOMENON_TYPE_CHOICES`.
"""

RANDOM_PHENOMENON_TYPE_CHOICES = tuple(
    choice for choice in PHENOMENON_TYPE_CHOICES if choice != "quasar"
)
"""
tuple: `PHENOMENON_TYPE_CHOICES` minus `"quasar"`, which only exists at a
galaxy's center (see `QUASAR_ACTIVE_NUCLEUS_CHANCE`) and so is only ever
generated when asked for by name.
"""

# --- Sector-Level Exotic Phenomena (generation/run_sector.py, generation/run_galaxy.py) ---
#
# Every generated sector seeds a population of exotic phenomena, sampled
# independently per type via a Poisson draw (spaceSector.
# _sample_poisson_count, generate.generate_sector_phenomena).
#
# Rates come from Boss's research of 2026-09-30 (docs/design/systems/
# interstellar-object-rates.md): each type has a local number density
# n_i0 (objects per pc^3) at the solar neighborhood's stellar density
# n_*0 = REFERENCE_STELLAR_DENSITY_PC3, and scales with the local stellar
# density, n_i = n_i0 * n_* / n_*0. A sector's star count already follows
# n_* * V, so that is a fixed rate per STAR, n_i0 / n_*0, times the
# sector's own star count (`phenomenon_rate_per_star`).

REFERENCE_STELLAR_DENSITY_PC3 = 0.14
"""float: Stars per pc^3 in the solar neighborhood (0.10-0.14 in the
literature), the density every PHENOMENON_DENSITY_PC3 figure is quoted at."""

PHENOMENON_DENSITY_PC3 = {
    # No rate for rogue planets: they come from the systems that threw them out (GEN.1111), and the top-up's level ceilings.
    # 0.025-0.035 ([R2374]:7), ~1 per 4.7 stars.
    "brown-dwarf": 0.03,
    # Stars moving > 30 km/s, 1-2% of stars ([R4310]:L6).
    # A flag on an ordinary generated system, not a phenomenon row.
    "runaway-star": 2.1e-3,
    # Stars moving > 500 km/s, ejected by the central black hole, at
    # HVS_REFERENCE_SCALE_LENGTHS; scales as r_GC^-2 ([R0556], ARA&A
    # 53:15). The research's 5e-9 implies ~4e5 out to 100 kpc against a
    # stated 1e3-1e4 total; 1e-10 matches the total. Also a system flag.
    "hypervelocity-star": 1e-10,
    # ~1e9 isolated neutron stars and ~1e8 black holes galaxy-wide
    # ([R3921]:A23; [R3348]:A94). Tuned to the star model's own remnant
    # shares (docs: galaxy-studies star-fix spec, 2026-09-30): a Kroupa IMF
    # with a 10 Gy thin disk leaves ~0.5% of stars as neutron stars and
    # ~0.1% as black holes, i.e. 0.005 and 0.001 per star at n*0 = 0.14.
    # GEN.100 retune (Boss, 2026-10-09): the central observed values, 1e9
    # neutron stars (0.4% of ~2.5e11 stars) and 1e8 black holes (0.05%).
    "neutron-star": 5.6e-4,
    # The stellar-mass black holes are not a rate of their own: they follow from the stars' metallicity
    # (`galaxy.remnant_density`, GEN.563). The old 7e-5 (1e8 in the Galaxy, 0.05% of ~2.5e11 stars) is a test target.
    # Giant molecular clouds: 1e-6 to 1e-5 ([R2320], ARA&A
    # 50:531): cloud centers, generated as dark-family nebulae (classes
    # M-Q). GMC_ARM_FILLING_FACTOR is the matching fraction of arm volume
    # inside a cloud, for reference.
    "molecular-cloud": 5e-6,
    # ~20,000 planetary nebulae galaxy-wide ([R1460], PASA
    # 27:129).
    # 1.4e-8 is 1e-7 per star (20,000 over ~2e11 stars).
    "planetary-nebula": 1.4e-8,
    # About 3,000 supernova remnants galaxy-wide (GEN.203): the supernova
    # rate gives 400 to 3,000 that are still visible ([R1675], 310
    # catalogued; [R3657]), 1.5e-9 per pc^3 is the top of
    # that range. It was 1e-8, 20,000 remnants (n_* * rho_gas),
    # which counted every faint one.
    "supernova-remnant": 1.5e-9,
    # Notable interstellar comets kept as rows, a design rate (today's
    # 0.05 per star). The real population of comets and planetesimals,
    # INTERSTELLAR_DEBRIS_DENSITY_PC3, is a computed sector figure.
    "comet": 0.007,
    # Free asteroid fields spread past a light year in some tens of thousands of years (`field_dispersal`), so the only ones that stand are those a physical source puts
    # there (GEN.1103; Boss, 4:54 PM EDT 2026-10-30: no game rate). This is the fields two colliding rogue planets leave, `collision_field.standing_density_pc3()`
    # (tests/test_collision_field.py holds the literal to it); the fields of supernova remnants are hosted by their remnants (`field_host`), not rolled.
    "asteroid-field": 6.6e-21,
}
"""dict: Local number density per pc^3 at REFERENCE_STELLAR_DENSITY_PC3,
the research value for each kind (see the design doc's table)."""

WEIRDNESS_DIAL = 1.0
"""float: The world-level weirdness dial (GEN.1036, docs/design/systems/weird-worlds.md 4.4): it multiplies the rate of every oddity row
(`physics/oddities.py`); 0 turns every oddity off, 1 gives the literature rates. Default 1.0 (design; Boss asked for a dial,
4:15 PM EDT 2026-10-30)."""

WEIRDNESS_RATE_SCALE = {}
"""dict: A multiplier per oddity id (`{"W10": 0.5}`, default 1.0 for any id not named), applied with `WEIRDNESS_DIAL` to the rate of that row."""

PHENOMENON_RATE_SCALE = {kind: 1.0 for kind in _phenomena_registry.rated_kinds()}
"""dict: A multiplier per kind (default 1.0) to dial a rate up or down
without touching its research value -- e.g. 0.1 for "rogue-planet" gives
about 6 rogues per local sector instead of about 58 (Boss chose the full
rate on 2026-09-30)."""

GMC_ARM_FILLING_FACTOR = 0.015
"""float: Share of spiral-arm volume inside a giant molecular cloud
(0.01-0.02), for GEN.10's cloud placement. Nothing places clouds from it;
the nebula audit test (TEST.136) holds the field's arm-crest filling to its band."""

NEBULA_FIELD_KEEP = {"M": 0.095, "N": 0.5, "P": 1.0, "Q": 1.0}
"""dict: The share of each field class's drawn clouds that the galaxy keeps (GEN.152). The field draws 700,000
clouds at `PHENOMENON_DENSITY_PC3["molecular-cloud"]`, class M ten times the 8,107 to 9,710 catalogued giant
molecular clouds and the volume inside the clouds' bounding spheres 2 to 24% against 0.5 to 2% observed. Each
cloud keeps or loses by a hash of its cell and draw number (`nebula_field.cloud_kept`), so the draw, and every
survivor's position and object ID, are as they were. Class N (dark clouds) has the lowest confidence; P and Q are
in range. Study: docs/design/systems/nebula-density-vs-reality.md."""

GMC_GAS_DENSITY_EXPONENT = 1.4
"""float: Molecular clouds scale with gas density to this power
(Schmidt-Kennicutt), for GEN.10."""

NEBULA_FIELD_CELL_PC = 50.0
"""float: Edge of the galaxy's molecular cloud field cells, parsecs
(GEN.47, `nebulaField`): each cell draws its own clouds from its own
seed. About a cloud's own size, so a sector reads a few dozen cells."""

NEBULA_FIELD_ARM_AMPLITUDE = 0.6
"""float: The molecular gas's arm contrast, `1 + A cos(arm phase)` like
`STELLAR_POPULATION_ARM_AMPLITUDE`: 0.6 puts four times as much gas on an
arm's crest as midway between arms (CO arm to interarm contrasts run
about 2 to 5; [R2412]:L132)."""

NEBULA_FIELD_MAX_GAS_FACTOR = 3.0
"""float: The most molecular gas the cloud field assumes anywhere,
relative to the solar circle's average (`nebulaField.gas_factor`). The
young-star tracer climbs twentyfold toward the inner disk; uncapped, the
inner galaxy would be solid cloud. At 3, an arm crest or the inner disk
has about a quarter of its volume inside a dark cloud."""

MILKY_WAY_MOLECULAR_GAS_MASS_SOLAR = 1.2e9
"""float: The Milky Way's molecular gas, solar masses (H2): 1.2e9 in the 8,107 clouds of the CO catalogue [R3102]. The field's cloud
count is tuned to those 8,107 (`NEBULA_FIELD_KEEP`), so a satellite's cloud count is read against this mass (GEN.367)."""

MILKY_WAY_CATALOGUED_CLOUDS = 8107
"""int: The molecular clouds catalogued across the Milky Way disk [R3102], the target of `NEBULA_FIELD_KEEP["M"]`."""

SATELLITE_MOLECULAR_GAS_MASS_SOLAR = {"Large Magellanic Cloud": 5.0e7, "Small Magellanic Cloud": 3.2e7}
"""dict: The molecular gas of the two reference satellites that hold any, solar masses. Large Cloud: about 5e7 in 272 CO clouds with
X_CO 7e20 [R5128]. Small Cloud: H2 3.2e7 from dust, with X_CO 13e21 over the whole galaxy [R5129]; dust counts gas the CO does not
trace, so it is the upper end for the clouds. Not the CO-bright mass of the Milky Way's catalogue, but the same order of method."""

SATELLITE_NEBULA_GAS_SCALE = {"Large Magellanic Cloud": 0.435, "Small Magellanic Cloud": 0.724}
"""dict: STAND-IN (tier T1, tweak L2, GEN.725 rows MG1 and MG2): the factor on a satellite's gas tracer in the nebula field, by the
satellite's name; a satellite not named here has 1. A satellite's gas follows its young stars' density, and a Cloud's young stars sit
in a ball out to six half-mass radii, so unscaled the field draws 1,085 giant clouds in the Large Cloud and 340 in the Small (the
class M clouds it keeps). The Milky Way's 8,107 clouds hold 1.2e9 solar masses of H2, so a satellite holds
`MILKY_WAY_CATALOGUED_CLOUDS * mass / MILKY_WAY_MOLECULAR_GAS_MASS_SOLAR` of them: 338 for the Large Cloud (272 catalogued above
the survey's limit [R5128]) and 216 for the Small. The scale is that target over the unscaled count; `tests/test_gen367_cloud_gas.py`
works both again and holds the scale to them within 15 percent."""

SUPERBUBBLE_CELL_PC = 250.0
"""float: Edge of the superbubble field's columns, parsecs (GEN.254, `superbubble_field`). The design note said 50,
the molecular cloud field's cell, but a bubble reaches up to `SUPERBUBBLE_RADIUS_RANGE_PC[1]` and a point would
read 20 cells in each direction (8,000 columns); at 250 it reads 5."""

SUPERBUBBLE_RADIUS_RANGE_PC = (50.0, 500.0)
"""tuple: The radius of a superbubble, parsecs, drawn log-uniform: 100 to 1,000 pc across, the Local Bubble's 100 to
200 pc ([R4916]:334) at the small end, the large superbubbles of other galaxies at the other."""

SUPERBUBBLE_FILL_FRACTION = 0.12
"""float: The share of the plane at the solar circle inside a superbubble. Superbubbles fill about 10 to 15% of the
disk ([R3001] put the hot phase at 10 to 30%); the arms and inner disk hold more, as the
molecular gas does (`nebulaField.gas_factor`)."""

SUPERBUBBLE_CENTER_HEIGHT_SIGMA_PC = 60.0
"""float: The spread of a superbubble's center above and below the plane, parsecs, about the young stars' layer: they
are blown by the supernovae of OB associations, which are born in it."""

SUPERBUBBLE_AMBIENT_DENSITY_RANGE_CM3 = (0.001, 0.01)
"""tuple: The gas inside a cavity, H atoms per cm3, log-uniform; the Local Bubble holds about 0.005 (Snowden et al.
1990, [R2536]) against the disk's 1. Remnants inside swell to match (GEN.151)."""

SUPERBUBBLE_TEMPERATURE_K = 1.0e6
"""float: The gas inside a cavity: ionized, about a million kelvin (the soft X-ray background)."""

SUPERBUBBLE_DRIVING_POWER_ERG_S = 6.3e36
"""float: The one mechanical power every bubble is driven at, erg per second (GEN.392). The mean power of the superbubbles of
M33, within the few times 1e36 to 1e37 of the galaxies measured ([R5373], their observed means: 4.8e36 for M31, 6.3e36 for M33, 8.6e36
for the SMC). One power for all bubbles is Boss's choice (2026-11-26, 7:42 PM EST); a stand-in, tier T6, tweak L1 (GEN.725, SB1)."""

SUPERBUBBLE_DRIVING_DENSITY_CM3 = 0.5
"""float: The ambient density of the gas a bubble expands into, particles per cm3 (GEN.392): the value [R5373] takes for its
stall radius and luminosity. A stand-in of the row SB1 (GEN.725): the size law of a bubble's age, not the gas inside it
(`SUPERBUBBLE_AMBIENT_DENSITY_RANGE_CM3`)."""

SUPERBUBBLE_MEAN_MASS_PER_PARTICLE = 1.25
"""float: The mean mass of a particle of the ambient gas, in hydrogen masses (GEN.392): [R5373]'s mu, which turns
`SUPERBUBBLE_DRIVING_DENSITY_CM3` into the mass density Weaver's [R5374] law is written in."""

SUPERBUBBLE_WEAVER_COEFFICIENT = (250.0 / (308.0 * 3.141592653589793)) ** 0.2
"""float: The coefficient of Weaver's [R5374] radius of a wind-blown bubble in a uniform medium, `radius = coefficient * (power *
age ** 3 / mass density) ** (1 / 5)` in cgs units, 0.76 (GEN.392, derived: `(250 / (308 pi)) ** (1 / 5)`, eq. 24 of [R5373])."""

SUPERBUBBLE_EXPANSION_LIFETIME_MYR = 40.0
"""float: How long a bubble's driving power lasts, Myr, and so the cap on its age (GEN.392): the cluster drives it at a constant power
until its lowest-mass supernova progenitors, about 8 solar masses, expire at about 40 Myr ([R5373], section 2.1: "a
universal lifetime for all shells"). Row SB2 of GEN.725, tier T2, tweak L0."""

SUPERBUBBLE_SCHMIDT_EXPONENT = 1.5
"""float: The power of the gas density that the rate of star formation goes as, in a volume (the Schmidt law; GEN.392). Row SB4 of GEN.725, tier T3, tweak L0; the disk's surface law is `STAR_FORMATION_LAW_EXPONENT`, 1.4 +/- 0.15, and the two agree inside that range."""

SUPERBUBBLE_SHELL_THICKNESS = 0.3
"""float: The shell's thickness over the bubble's radius, a number (GEN.392, GEN.393). The shell is the outer 0.3 of the radius, its gas
`1 / (3 * 0.3)` = 1.11 times the disk's and its star formation that to the power 1.5 (1.17 times). Row SB3 of GEN.725, tier T6, tweak L2
(Boss chose 0.3 on 2026-11-29, 1:58 AM EST): tuned to the census of young stars, not derived. A cooled shell compressed by `(20 / 8) ** 2` = 6
would be `1 / 18` = 0.06 thick, but then the young stars of the disk rise to 1.45 of their count and 40 percent sit on a shell; at 0.3 they are
0.99 of it and 24 percent are on a shell, inside the 14 to 30 percent of [R4347] (a test target, never an input)."""

SUPERBUBBLE_EDGE_SHARE = 0.25
"""float: The half-width of the smooth edge of a bubble's shell as a share of the shell's thickness: the factor goes from the interior's
to the shell's across `2 * share * thickness` of the radius (GEN.392; not a physical quantity: it only keeps the factor smooth, so a bound
and a mean over a cell do not see a step; the shell's effective thickness is the plateau's)."""

SUPERBUBBLE_YOUNG_AGE_WINDOW_MYR = STELLAR_POPULATION_AGE_RANGES_GY["young"][1] * 1000.0
"""float: The age window of the young population, Myr (`STELLAR_POPULATION_AGE_RANGES_GY["young"]`, 0 to 0.1 Gy; GEN.392, derived): a
bubble that opened `age` Myr ago has no young star younger than that, which is the share `age` over this window of them
(the disk's rate across the window is flat to a few percent, so the ages are taken uniform)."""

HVS_REFERENCE_SCALE_LENGTHS = 8000.0 / 2600.0
"""float: Galactic radius the "hypervelocity-star" density is quoted at, in the galaxy's thin disk scale lengths (the Milky
Way's 8 kpc over its 2.6 kpc, scaled to whatever galaxy this is; `galaxy.scales`, GEN.404)."""
DISK_HALF_MASS_SCALE_LENGTHS = 1.6783469900170382
"""float: The radius that holds half of an exponential disk's stars, in scale lengths (the root of `1 - (1 + x) exp(-x)
= 1/2`): where a system with no place in the galaxy is taken (`galaxy.scales.default_galactocentric_pc`)."""

INTERSTELLAR_DEBRIS_DENSITY_PC3 = 1e15
"""float: Interstellar objects of about 100 m and up per pc^3 at REFERENCE_STELLAR_DENSITY_PC3: 0.1 to 0.2 per au^3,
which is 7e14 to 1.8e15 per pc^3 (Do, [R1124] from 'Oumuamua; [R2159], ARA&A), 1e15 the
middle of the range; smaller bodies are more numerous still (`docs/design/small-body-size-laws.md`). Far too many for
rows, so a sector shows it as a figure (`planetgen.db.query.interstellar_debris_count`)."""

RUNAWAY_STAR_SPEED_RANGE_KMS = (30.0, 200.0)
"""tuple: A runaway star's speed relative to its neighbors, km/s
(log-uniform; [R4310])."""

HYPERVELOCITY_STAR_SPEED_RANGE_KMS = (500.0, 1000.0)
"""tuple: A hypervelocity star's speed, km/s [R0556]."""

HYPERVELOCITY_STARS_PER_GALAXY = (1e3, 1e4)
"""tuple: How many hypervelocity stars a galaxy's scatter places out to `HYPERVELOCITY_COUNT_RADIUS_KPC`, drawn
log-uniformly between the two ends (Boss 2026-10-08: "about 1e3 to 1e4 galaxy-wide"; [R0556]). Each starts at the
central black hole and moves outward at `HYPERVELOCITY_STAR_SPEED_RANGE_KMS`; their density falls as r^-2, so the
count out to a reach is this number times the reach over that radius (GEN.238)."""

NEUTRON_STAR_KICK_SIGMA_KMS = 265.0
"""float: The one-dimensional dispersion of a neutron star's natal kick, km/s, a Maxwellian in three dimensions (Hobbs et
al. 2005's pulsar birth velocities, 265 km/s, as `docs/design/systems/multistar-and-compact-systems.md` records it) [R, recalled in
the repository's notes and not re-read: Boss, 2026-10-21, 1:17 PM EDT, "assume already included information is valid"]. With
the galaxy's escape speed (`galaxy.natal_kick`) it sets the share of the neutron stars a galaxy ejects (GEN.554)."""

NEUTRON_STAR_KICK_BIRTH_RADII = 32
"""int: How many equal shares of the thin disk's massive stars the neutron stars' birth radius is averaged over
(`galaxy.natal_kick`); the integral over a smooth tail, so more changes the share in the third digit."""

NEUTRON_STAR_UNBOUND_FRACTION_TARGET_RANGE = (0.2, 0.4)
"""tuple: The share of the Milky Way's neutron stars the kicks send out of it, a test target and no input (GEN.554): 20% to
40% (the old per-galaxy draw: [R1966]'s kick distribution against the escape speed [S, recalled]; "about 40%" in
one population synthesis, `docs/design/systems/compact-remnant-regions.md`). A galaxy of the Milky Way's masses lands inside it."""

BLACK_HOLE_UNBOUND_FRACTION = 0.02
"""float: The share of a galaxy's black holes that are ejected (GEN.238; about 2%) [S, recalled; to verify]."""

CORE_COLLAPSE_MASS_RANGE_SOL = (SUPERGIANT_MIN_MASS_SOL, IMF_BREAKS_SOL[-1])
"""tuple: The initial masses that end as a neutron star or a black hole, solar masses: 8 (the supergiants' edge) to the
top of the IMF, 150 (GEN.560). 0.772% of the stars born (0.713% before GEN.922 moved the center of the mass function, 0.637% on the Kroupa function before GEN.927)."""

BLACK_HOLE_FAILED_SHARE_SOLAR_RANGE = (0.0, 0.45)
"""tuple: The share of the massive stars of solar metallicity that fail to explode and leave a black hole: the widest
verified range, 0 ([R3327]'s lowest) to 45% ([R4251]'s highest; [R1208] give 5 to
21%). A galaxy draws its own, uniform over the range (only the range is known) and cut by the neutron star budget
(`physics.black_hole_formation.share_cap`). GEN.563, docs/design/systems/black-hole-formation-sources.md."""

BLACK_HOLE_FAILED_SHARE_METAL_FREE_RANGE = (0.15, 0.32)
"""tuple: The same share for a metal-free population, 15% [R3327] to 32% ([R1208]'s
highest; Sukhbold et al. give solar only). Drawn uniform over the range, cut at the neutron star budget and not below
the galaxy's solar share. GEN.563."""

REFERENCE_BLACK_HOLE_DRAWS = (0.55, 0.5)
"""tuple: The two uniform draws (solar share first, then metal-free) of a galaxy built with no seed, the reference structure that
stands for the Milky Way (`physics.black_hole_formation.reference_failed_shares`). The metal-free draw is the middle of its range.
The solar draw was the middle (0.5) until the halo of the 5e10 solar masses of stars got lighter (GEN.1154: 1.6e12 against 2.0e12
solar masses), which lifted the neutron stars' unbound share from 0.159 to 0.208, cut the black hole budget (`share_cap`) from 0.35
to 0.32 and so the middle share from 0.175 to 0.161: 9.3e7 black holes in a galaxy of 5e10 solar masses of stars, under the 1e8 to 1e9
of the older estimates [R3348] list (their own count is 1.3e8). 0.55 gives a share of 0.177 (0.175 before) and 1.02e8, back
inside that range at its low edge, and keeps the second moment the design note records (the draw that would give Olejak's 1.3e8,
0.70, moves that moment by 13 percent). A stand-in tuned to the edge of one published range (tier T1, level L2, row BR1 of the registry,
GEN.725)."""

BLACK_HOLE_FORMED_MASS_STEPS = 64
BLACK_HOLE_FORMED_AGE_STEPS = 64
"""int: Log-spaced progenitor masses and ages across a window the share of formed remnants is averaged over (numerical,
`physics.black_hole_formation.remnant_formed_share`)."""

BLACK_HOLE_FAILED_MEAN_TABLE_STEPS = 1025
"""int: Points of the table the failed share's mean over a metallicity peak is read from (it is smooth in the peak's mean)."""
BLACK_HOLE_GALAXY_MEAN_RADIAL_STEPS = 72
BLACK_HOLE_GALAXY_MEAN_POLAR_STEPS = 24
BLACK_HOLE_GALAXY_MEAN_AZIMUTH_STEPS = 6
"""int: The log-spaced radii, equal-area polar angles and azimuths of the grid a galaxy's mean black hole rate per star
is averaged over (`galaxy.remnant_density.mean_rate_per_star`, GEN.563)."""

EJECTA_SPEED_RANGE_KMS = (300.0, 500.0)
"""tuple: The speed an ejected stellar black hole has far out, above the galaxy's escape speed, km/s (GEN.238) [I]: a
stand-in, since no kick model gives the black holes' (`BLACK_HOLE_UNBOUND_FRACTION` is a placeholder too). The population's
density takes the middle of it; each object draws its own, uniform. An ejected neutron star's speed follows the kick law
(`galaxy.natal_kick.ejecta_speeds_kms`)."""

EJECTA_SPEED_QUANTILES = 16
"""int: How many equal-share quantiles of an ejected neutron star's far speed a galaxy's structure holds
(`Structure.neutron_star_ejecta_speeds_kms`); the density takes their mean and each object draws between two of them."""

EJECTA_AGE_GY = 10.0
"""float: How long the ejecta of a galaxy have been leaving, Gyr: with `EJECTA_SPEED_RANGE_KMS` it sets where the
population ends, at `v T` (3 to 5 Mpc, far beyond any grid's reach) (GEN.238) [I]."""

EJECTA_MAX_PER_CELL = 50.0
"""float: The most ejected objects of one kind a cell draws (GEN.238), a program limit: the draw is O(mean), and a galaxy
shaped to hold astronomically many systems in a few cells would otherwise draw more than a cell has room for. The real
galaxy's densest cells draw far fewer."""

HYPERVELOCITY_COUNT_RADIUS_KPC = 100.0
"""float: The radius the count `HYPERVELOCITY_STARS_PER_GALAXY` is read to: "galaxy-wide" is taken as out to 100 kpc,
the halo's extent (docs/design/galaxy/intergalactic-and-halo-contents.md 2.3) [I]."""


PHENOMENON_MIN_MASS_PRESETS = (8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0)
"""tuple: The mass limits the user may pick (GEN.183, Boss 2026-10-10): the
Generate page's slider and `--phenomenon-min-mass` accept only these."""

COMPACT_MIN_MASS_PRESETS = (1.0, 2.0, 4.0, 6.0)
"""tuple: The compact-object limits the user may pick (GEN.195, Boss 2026-10-10): the
lowest mass of a neutron star or black hole the scatter places. `--compact-min-mass`
and the Generate page's compact-object control accept only these, or "star" to use the
stellar mass limit."""

COMPACT_MIN_MASS_STAR = "star"
"""str: `--compact-min-mass`'s word for "use the stellar mass limit" (the default)."""

PHENOMENON_MIN_MASS_SOLAR = 14.0
"""float: The phenomenon scatter's lowest mass, the default of
`PHENOMENON_MIN_MASS_PRESETS` (GEN.167, `planetgen plan
--phenomenon-min-mass`; docs/design/systems/phenomenon-scatter-mass-cut.md, Boss
2026-10-09). The scatter places only the neutron stars and black holes at
or above it; a sector draws the rest when it is filled (GEN.168). An
object's tidal sphere (1.44 pc per cube root of a solar mass) reaches one
4 pc sector edge at about 21 solar masses, so below the cut an object's
pull stays within its own and the neighbouring sectors. 20 first (only the
intermediate-mass black holes scattered: about 2.7e5 rows at a 0.1%
share, about 800 at the 3e-6 of GEN.259, instead of 1.17e9); 8 on 2026-10-10 (Boss, the bottom preset)."""


def phenomenon_rate_per_star(kind):
    """Expected count of `kind` (a PHENOMENON_DENSITY_PC3 key) per star:
    its density over REFERENCE_STELLAR_DENSITY_PC3, times its
    PHENOMENON_RATE_SCALE."""
    return PHENOMENON_DENSITY_PC3[kind] * PHENOMENON_RATE_SCALE.get(kind, 1.0) / REFERENCE_STELLAR_DENSITY_PC3


# --- Galaxy Random-Start Generation (generation/run_galaxy.py) ---

GALAXY_RADIUS_PC = 15000.0
"""
float: The Milky Way's real approximate radius, in parsecs (commonly cited
~15 kpc). Only a fallback for the Galaxy Map's camera range before any
`planetgen plan` has run; once a galaxy is planned, its stored outline
(`galaxy_layer`) is the only bound anything uses -- generation never picks
or accepts an address outside it.
"""

DEFAULT_GENERATE_RADIUS_PC = 12.0
"""
float: The default generate-around sphere, in parsecs: `planetgen
galaxy`'s no-argument random start, and `POST
/api/sectors/<id>/generate-neighborhood` (the Sector page's and the
Generate page's neighborhood) when no radius is given, fill every
not-yet-generated sector this close to their center. Boss (GEN.23,
2026-10-01): "about 10 pc, rounded up" -- to the next whole 4 pc sector,
12 pc. It was 100 ly (about 30.7 pc) before; beyond the sphere, the
sectors out from every sector the fill made get their bright stars
(`BRIGHT_STAR_BACKFILL_RING_MASSES_SOL`, `backfill_targets`; GEN.2022: the
same from `planetgen galaxy`, the neighborhood route and the block route).
"""

PROGRESS_BAR_SECONDS = 5.0
"""
float: A step of a generation or maintenance run draws its own progress bar
when it is predicted to take longer than this (Boss, 2026-10-09: "a progress
bar on all substeps that automatically activates on the start of that
sub-item if it's predicted to take longer than 15 seconds"; Boss, 12:13 AM EST
2026-11-08, UX.289: anything that takes more than 5 seconds gets a bar at the 5
second mark), and the moment it runs past it if it was not
(`planetgen.generation.steps`).
"""

PROGRESS_LOG_SECONDS = 30.0
"""
float: A long step that works in many units writes a log line about every this many seconds (PERF.189), so a log
read without the bar (a job's stage log, `tail -f`) never goes quiet longer than this.
"""

BRIGHT_STAR_BACKFILL_RING_MASSES_SOL = (1.0, 2.0, 5.0, 8.0)
"""
tuple: The bright-star backfill around the generated sectors (GEN.187;
Boss, GitHub issue #952, 2026-10-10), as the initial mass in solar masses
each ring is filled down to, nearest first. The first ring is every
unfilled sector a face away (no diagonals) from a sector the run
generated and gets every living star born with at least 1 solar mass; the
second, a face past the first, gets 2; the third 5; the fourth 8. Beyond
the fourth only the scatter's own mass pass (`galaxy_shape`'s mass limit)
holds. A sector keeps the lightest mass it has been filled to
(`sector_stats.bright_mass_sol`), so a sector a nearer one reaches later
is topped up with only the band it lacks.
"""

RANDOM_START_MAX_PLACEMENT_ATTEMPTS = 1000
"""
int: Retry cap for picking a random, not-yet-occupied sector address before
`generation/run_galaxy.py`'s random-start mode gives up -- generous, since even a
fairly well-populated galaxy leaves overwhelmingly more addresses empty
than occupied (see docs/design/galaxy/galaxy-coordinate-system.md section 9's
storage-analysis addendum: ~320 billion addressable sector slots total).
"""

# --- Navigation Parameters ---

WARP_FACTORS_FOR_NAV = (1, 2, 4, 8, 9, 9.5, 9.9, 9.995)
"""
The warp factors NAV output reports travel time at (see
`planetgen.galaxy.navigation.warp_travel_times`) -- the rows of Boss's warp
table (docs/design/orbits/navigation-frames.md, "Travel speeds"), from warp 1
(exactly c) up to 9.995, where the curve climbs steeply toward its
asymptote at warp 10.
"""

WARP_VELOCITY_EXPONENT = 10 / 3
"""
The exponent of the warp curve's base term, `warp_factor **
WARP_VELOCITY_EXPONENT` (in multiples of light-speed) -- "warp factor to
the 3.33...". Below about warp 9 the whole curve is effectively this term;
see `planetgen.galaxy.navigation.warp_speed_c` for the full formula.
"""

WARP_TRANSITION_STEEPNESS = 9.3575
"""
The logistic steepness `k` in the warp curve's blend term, `1 / (1 +
e^(-k (w - WARP_TRANSITION_MIDPOINT)))`, which hands the curve over from
the plain `w^(10/3)` term to the asymptotic high-warp term around
`WARP_TRANSITION_MIDPOINT`.
"""

WARP_TRANSITION_MIDPOINT = 9.5
"""
The warp factor where the warp curve's blend term is exactly one half
(see `WARP_TRANSITION_STEEPNESS`).
"""

WARP_ASYMPTOTE_COEFFICIENT = 198.9
"""
The numerator of the warp curve's asymptotic term, `198.9 / (10 - w) **
WARP_ASYMPTOTE_EXPONENT`, which grows without bound as `w` nears
`WARP_FACTOR_LIMIT`.
"""

WARP_ASYMPTOTE_EXPONENT = 0.75
"""
The exponent on `(10 - w)` in the warp curve's asymptotic term (see
`WARP_ASYMPTOTE_COEFFICIENT`).
"""

WARP_HIGH_WARP_OFFSET = 1721.7
"""
The constant added to the asymptotic term inside the warp curve's blend,
in multiples of light-speed: `(198.9 / (10 - w)^0.75 + 1721.7 - w^(10/3))`.
"""

WARP_FACTOR_LIMIT = 10
"""
The unreachable top of the warp scale: the asymptotic term divides by
`(WARP_FACTOR_LIMIT - w)`, so a warp factor must be below this.
"""

FOLD_FACTORS_FOR_NAV = (4, 5, 6, 6.5, 7, 7.5, 8, 8.5)
"""
The dimensional fold factors NAV output reports travel time at (see
`planetgen.galaxy.navigation.fold_travel_times`) -- the rows of Boss's fold
table.
"""

FOLD_SPEED_COEFFICIENT = 6
"""
The coefficient in the dimensional fold curve, speed in c = `6 F^4 / (10 -
F)` (see `planetgen.galaxy.navigation.fold_speed_c`).
"""

FOLD_SPEED_EXPONENT = 4
"""
The exponent on the fold factor `F` in the dimensional fold curve.
"""

FOLD_FACTOR_LIMIT = 10
"""
The unreachable top of the fold scale: the fold curve divides by
`(FOLD_FACTOR_LIMIT - F)`, so a fold factor must be below this.
"""

NAV_ADJACENCY_K = 6
"""
How many nearest neighbors each system is connected to when building the
NAV adjacency graph (`planetgen.galaxy.nav_graph.build_knn_adjacency`) that
optimal-route pathfinding runs over. Symmetrized after building (see that
function's docstring), so a system can end up connected to more than `k`
neighbors if others chose it as one of theirs.
"""

NAV_ISLAND_LINKS = 6
"""
How many nearest islands each island of the NAV route graph is linked to
(`planetgen.galaxy.nav_graph.join_islands`, NAV.34). The 6-nearest graph
splits into islands wherever separately generated areas sit apart; in
the hop-length study (2026-10-02), linking each island to its 6 nearest
joined all 714 islands of 2,000 scattered sectors and gave a
cross-galaxy route 1.29 times the direct distance (3 left 2 islands, 1
left 208). Rounds repeat until one island is left, so any value of 1 or
more always joins the graph; a bigger value gives shorter detours.
"""

NAV_CORRIDOR_FRACTION = 0.25
"""float: A route is first searched among the systems within this fraction
of the direct distance of the straight line between its ends (NAV.10),
clamped to `NAV_CORRIDOR_MIN_LY` to `NAV_CORRIDOR_START_MAX_LY`."""

NAV_CORRIDOR_MIN_LY = 25.0
NAV_CORRIDOR_START_MAX_LY = 100.0
NAV_CORRIDOR_MAX_LY = 6400.0
"""float: The corridor's half-width starts between the first two and
doubles up to the last while the route found still has a hop longer than
half the half-width (a hop that long may be hugging the corridor's edge,
with stepping stones just outside it)."""

NAV_CORRIDOR_MAX_SYSTEMS = 300000
"""int: A corridor holding more systems than this is not widened further."""

NAV_BYPASS_MAX_EDGES = 60000
"""int: Most distinct hops NAV.48's bypass test (a route search that may not cross an
uncharted sector) looks at before it gives up and says the answer is unknown."""

NAV_GRAPH_NEIGHBOURS = 6
"""int: The most systems off the route listed for one stop in the graph round a route (NAV.65, `route.graph`); the rest
are counted in the graph's `more`. The relative neighbourhood graph linked 6 systems at most to any system in the
research's synthetic galaxies, so this seldom cuts."""

NAV_GRAPH_CANDIDATES = 24
"""int: How many of the nearest systems the graph round a route weighs for each stop (NAV.65). A link of the relative
neighbourhood graph is exact when no closer system is left out, so a link to a system beyond the 24th nearest of a stop
is not looked for."""

NAV_CHART_CONFIRM_SECTORS = 5000
"""int: Charting the sectors of a course (NAV.48) asks for an explicit confirmation past this many sectors
(Boss, 2026-10-10); the PERF.3 disk refusal applies on top."""

NAV_STONE_KINDS = ("black-hole", "neutron-star", "quasar", "hypervelocity-star")
"""tuple: The kinds of scattered phenomenon a jump through unknown space may stop at (NAV.47, Boss,
2026-10-03), beside the scattered bright stars. Planetary nebulae and supernova remnants are not stops
(default decided 2026-10-10)."""

NAV_STONE_CORRIDOR_MIN_PC = 8.0
NAV_STONE_CORRIDOR_FRACTION = 0.1
"""float: The stops of a jump through unknown space are read from the cells within this half-width of
the straight jump: the larger of `NAV_STONE_CORRIDOR_MIN_PC` and this fraction of its length."""

NAV_STONE_MAX_CELLS = 3000
"""int: Most uncharted cells read for the stops of one jump (the corridor is narrowed to fit)."""

NAV_STONE_MAX_STONES = 5000
"""int: Most candidate stops one jump considers (the nearest to the straight jump are kept)."""

NAV_UNKNOWN_JUMP_PENALTY = 0.5
"""float: A chain of stops replaces a jump through unknown space only when it is no longer than the
jump times one plus this (the direct jump is kept in reserve at that cost)."""


# --- Facilities (schema v42) ---

FACILITY_KINDS = {
    "colony": "A settlement people live in; makes its world inhabited.",
    "outpost": "A small crewed post: a research, relay, or survey station.",
    "mining-colony": "A settlement built to work an asteroid belt.",
    "station": "A crewed space station.",
    "starbase": "A large station: a port, yard, and base in one.",
}
"""dict: Every facility kind (`facilities.kind`), with a one-line meaning."""

FACILITY_RULES = {
    # (placement, host type): the kinds allowed there. Boss, 2026-09-30:
    # gas giants take orbital facilities only; terrestrial worlds and moons
    # take colonies and orbital facilities; asteroid belts take outposts and
    # mining colonies, asteroid fields outposts; a star can have an outpost
    # (or a station) in orbit around it; stand-alone ones park in space.
    ("terrestrial", "planet"): ("colony", "outpost"),
    ("terrestrial", "moon"): ("colony", "outpost"),
    ("orbital", "star"): ("outpost", "station", "starbase"),
    ("orbital", "planet"): ("outpost", "station", "starbase"),
    ("orbital", "moon"): ("outpost", "station", "starbase"),
    ("asteroid", "asteroid_belt"): ("outpost", "mining-colony"),
    ("asteroid", "asteroid_field"): ("outpost",),
    ("standalone", "space"): ("outpost", "station", "starbase"),
}
"""dict: Which facility kinds (`FACILITY_KINDS`) may go where, keyed by
`(placement, host_type)`. A terrestrial facility also needs a terrestrial
(`body_type = 't'`) planet or moon -- `facilities.check_facility`."""

FACILITY_RATING_GREEN = 0.66
"""float: A suggested rating score at or above this is Green (POP.10, `facility_suggest`)."""

FACILITY_RATING_YELLOW = 0.33
"""float: At or above this (and below `FACILITY_RATING_GREEN`) is Yellow; below it, Red."""

FACILITY_RATING_NOISE = 0.1
"""float: A suggested score gets a stable draw of up to this much either way, seeded from the facility."""

FACILITY_RATING_UNKNOWN = 0.5
"""float: What a missing input (an index nobody drew, a host with no habitability) counts as."""

FACILITY_RATING_ORBITAL_HABITABILITY = 0.6
"""float: The habitability an orbital or free-flying facility counts as: sealed, off the surface."""

FACILITY_RATING_UNAFFILIATED_PENALTY = 0.2
"""float: Taken off a facility's crime score when no polity polices it."""

FACILITY_KIND_SIZE = {"colony": 1.0, "starbase": 0.8, "mining-colony": 0.7, "station": 0.6, "outpost": 0.4}
"""dict: How much room a kind of facility has to house people, 0 to 1 (the housing score)."""

FACILITY_HOST_RICHNESS = {"asteroid_belt": 0.9, "asteroid_field": 0.9, "planet": 0.6, "moon": 0.6, "star": 0.5,
                          "space": 0.2}
"""dict: What a host offers a facility to work with, 0 to 1 (the resources score)."""

FACILITY_DEFAULT_ORBIT_RADII = 3.0
"""float: An orbital facility around a planet or moon with no distance
given orbits at this many of its host's radii."""

FACILITY_ORBIT_FLOOR = 1.01
"""float: The lowest orbit the facility form offers, in host radii: just
above the surface (`facilities.orbit_limits`)."""

FACILITY_ORBIT_FALLBACK_RADII = 1000.0
"""float: The highest orbit the facility form offers, in host radii, for
a host with no stored sphere of influence (a planet or moon without a
`hill_radius_km`, a star without a heliosphere)."""

FACILITY_ORBIT_STEPS = 1000
"""int: The facility form's orbit slider runs from 0 to this; each step
is the same factor of distance (`facilities.distance_from_step`)."""

# --- Galaxy pre-placement (schema v43) ---

BRIGHT_STAR_MIN_LUMINOSITY_SOL = 18000.0
"""float: Every star at least this bright (solar luminosities) is generated
and placed galaxy-wide right after `planetgen plan`, before any sector is
filled (`bright_stars`, schema v43). Its sector is still generated later,
around it. 500 on 2026-10-01, then 1000 (GEN.30), with the dimmer stars
filled in near generated sectors by the backfill (luminosity tiers, then the
mass rings of GEN.187); 3000 on 2026-10-10 (GEN.184, Boss), then 5000 the same day, 9000 after, and 18000 on
2026-11-13 (Boss: twice as high; a survey of the default galaxy put the luminosity pass at 24,794 stars at 9000 and 5,983 at
18000, see reports/generation-order-2026-11-13/report.md). The user
picks it from the ladder in `generation/luminosity_floor.py`, from
`BRIGHT_STAR_FLOOR_MIN_SOL` to `BRIGHT_STAR_FLOOR_MAX_SOL`. A galaxy
already scattered keeps the level it was scattered at. The value a scatter
used is stored in `galaxy_shape.bright_star_min_luminosity_sol`, and
filling reads that, not this, so retuning it can't make a fill
double-count or skip stars. See
/mnt/project-files/galaxy-studies/bright-star-preplacement-plan.md."""

BRIGHT_STAR_FLOOR_MIN_SOL = 2500.0
"""float: The lowest luminosity floor a user may choose (GEN.184, Boss
2026-10-10 03:01Z)."""

BRIGHT_STAR_FLOOR_MAX_SOL = 4_000_000.0
"""float: The highest luminosity floor a user may choose (GEN.184)."""

BRIGHT_STAR_FLOOR_MIN_STEP_SOL = 100.0
"""float: The gap between presets at the lowest floor, for the best control
there (GEN.184)."""

BRIGHT_STAR_FLOOR_MAX_STEP_SOL = 500_000.0
"""float: The gap between presets near the highest floor (GEN.184)."""

# --- Population and politics (schema v44, POP.1 to POP.4) ---
# See docs/design/habitability/population-and-politics.md.

LIFE_WORLD_STAGES = ("multicellularity", "technological_civilization")
"""tuple: The evolutionary milestones (`evolution.MILESTONE_KEYS`) that
make a planet a life world with a named dominant species. Simpler
biospheres keep their life chemistry but get no `species` row."""

CIVILIZATION_CHANCE = 0.001
"""float: The chance that a planet whose timeline reached the
`technological_civilization` milestone (which only says the window for one
has opened -- about 0.06 percent of generated systems reach it, GEN.1888: a
civilization step of 60 Gyr mean and animals of grade 3) actually has
a civilization now. 1 in 1,000 gives about one civilization per 1.7 million
systems, so the nearest neighbor of a civilization is about 460 ly away and
territories (`TERRITORY_REACH_CAP_LY`) do not touch
(docs/design/habitability/population-and-politics.md, "Civilization age"). A system generated
with intelligent life requested (`system_configs.intelligent_life = 1`)
has the odds of that chance multiplied by `REQUEST_ODDS` and no more (GEN.1130). The rest still get a named dominant species, with no
civilization."""

CIVILIZATION_MIN_AGE_YEARS = 100.0
"""float: The youngest a technological civilization can be. Its age is a
log-uniform draw between this and the time since its homeworld's
`technological_civilization` milestone (`population.civilization_age`)."""

CIVILIZATION_ERAS = (
    ("Industrial", 0.0, False),
    ("Interplanetary", 300.0, False),
    ("Interstellar", 2_000.0, True),
    ("Established", 50_000.0, True),
    ("Ancient", 1_000_000.0, True),
    ("Elder", 100_000_000.0, True),
)
"""tuple: `(era, starts at age in years, spacefaring)` in ascending order.
A civilization is in the last era whose start its age has reached. Tuning
these needs no migration: every population pass recomputes `species.era`
and `species.spacefaring` from the stored age."""

TECH_DOMAINS = ("energy", "materials", "information", "medical", "propulsion", "defense")
"""tuple: The six tech domains of the Technological Assessment, in the order of `TECH_WEIGHTS`
(Energy, Materials, Information, Medical, Propulsion, Defense)."""

TECH_WEIGHTS = (0.25, 0.20, 0.20, 0.15, 0.10, 0.10)
"""tuple: The weights of the six domain indices in a tech level (Boss's Technological Assessment, "Domain
Weighting System"); they sum to 1. TL = 0.25 EI + 0.20 MI + 0.20 II + 0.15 MeI + 0.10 PI + 0.10 DI."""

TECH_DOMAIN_OFFSETS = (0.066, 0.066, -0.171, -0.053, 0.066, -0.053)
"""tuple: Each domain's shift in decades of log10 effective age (negative is earlier), solved so the median
index vector at 266 years is Earth's 2026 (E 3.0, M 3.0, I 3.4, Me 3.2, P 3.0, D 3.2)."""

TECH_CURVE_STEEPNESS = 0.97
"""float: `k`, the index gained per decade of log10 age at the middle of a domain's logistic."""

TECH_CURVE_CENTER = 2.655
"""float: `m`, the center of the logistic in log10 years (about 450 years, where an index is 3.5)."""

TECH_PACE_SIGMA = 0.30
"""float: The spread of a species' shared pace, in decades (a factor of 2 in time per sigma)."""

TECH_DOMAIN_SIGMA = 0.09
"""float: The scale of each domain's own t(4) noise, in decades (standard deviation about 0.13)."""

TECH_CEILING_MEAN = 6.2
TECH_CEILING_SD = 0.6
TECH_CEILING_DOMAIN_SD = 0.4
TECH_CEILING_SOFTNESS = 5.0
"""float: A species' ceiling is a normal draw of `TECH_CEILING_MEAN` and `TECH_CEILING_SD` clipped to 4 to 7,
each domain's `TECH_CEILING_DOMAIN_SD` away from it; the index is a soft minimum of the curve and the ceiling
with this sharpness."""

TECH_STAGNATION_CHANCE = 0.12
TECH_STAGNATION_LOG10_YEARS = (2.7, 6.0)
"""A species freezes at a plateau age (log10 years, drawn evenly between these) with this chance."""

TECH_COLLAPSE_RATE_PER_DECADE = 0.10
TECH_COLLAPSE_KEEP = (0.01, 0.30)
"""Collapses are a Poisson process of this rate per decade of log10 age past `CIVILIZATION_MIN_AGE_YEARS`;
at each one the effective age is multiplied by a draw between these."""

TECH_SPIKE_CHANCE = 0.03
TECH_SPIKE_SIZE = (1.5, 3.0)
"""A lopsided species has one domain raised by a draw between these after the prerequisite clamps."""

TECH_PREREQUISITES = (
    ("information", ("materials",), 1.5),
    ("medical", ("information", "materials"), 1.5),
    ("propulsion", ("energy", "materials", "information"), 1.0),
    ("defense", ("energy", "materials"), 1.0),
)
"""tuple: `(domain, the domains it needs, margin)`: the domain is at most the lowest of those plus the margin,
applied in this order."""

TECH_BANDS = (
    (0.0, "Primal"), (0.5, "Agrarian"), (1.5, "Industrial"), (2.5, "Atomic"), (3.5, "Fusion"),
    (4.5, "Gravitic"), (5.5, "Antimatter"), (6.5, "Transcendent"),
)
"""tuple: `(tech level where the band starts, name)` in ascending order."""

TERRITORY_BASE_REACH_LY = 5.0
"""float: A polity's territory reach (light years) the moment its species
goes interstellar. Reach grows with the square root of age from there:
`TERRITORY_BASE_REACH_LY * sqrt(age / interstellar start)`."""

TERRITORY_REACH_CAP_LY = 100.0
"""float: The farthest any polity's territory reaches (light years),
reached at about 800,000 years."""

GOVERNMENT_FORMS = (
    "Hegemony", "Concord", "Republic", "Union", "Directorate", "Dominion", "Assembly",
    "Commonwealth", "Collective", "Compact", "Federation", "Sovereignty", "Ascendancy", "League",
)
"""tuple: The form of government a polity's name ends with ("the Voranthi
Concord")."""


WEB_LOCK_WAIT_SECONDS = 5
"""int: How long a web request waits for a row lock in the control schema (the account, session and audit tables)
before it gives up, where the server's own limit is 50 s (ADM.53). The app has five threads and a 60 s request
limit, so a handful of requests stuck behind one long transaction would otherwise stop every page, the login
included."""

# --- Species environment limits (POP.12) -------------------------------------------------------

SPECIES_LIMIT_MARGIN = {"pressure_factor": 1.5, "temperature_c": 10.0, "wet_bulb_c": 2.0, "dose_factor": 3.0,
                        "o2_factor": 1.25, "gas_factor": 1.5}
"""dict: How far inside Blue a species' homeworld sits when its limits are generated from it
(`species_limits.generated`): the homeworld's pressure is 1.5 times inside the Blue pressure edges, its
temperature cycle 10 degrees inside the Blue temperature edges, a wet bulb limit 2 degrees above its wet bulb,
its dose a third of the Blue dose edge, the chronic inspired O2 limit a quarter above its own, and each of CO2, CO, H2S and SO2 (when the air holds more than the human limit) a third under the chronic edge of
its own gas band (`gas_factor` 1.5, GEN.1772). planetGen defaults (Boss's default of 2026-10-15: a species passes its own homeworld)."""

SPECIES_EQUIPMENT_TECH = {
    "cold-weather clothing": 0.0, "cooling clothing": 0.0, "sun-cover clothing": 0.0, "weather clothing": 0.0,
    "insulated suit": 2.0, "liquid-cooled suit": 2.0, "heated diving suit": 2.0, "full-cover suit": 2.0,
    "thermal suit": 2.0,
    "heated sealed suit": 3.0, "heat-shielded suit": 3.0, "chemical-barrier suit": 3.0, "sealed suit": 3.0,
    "pressure suit": 3.0, "armored suit": 4.0, "vehicle only": 99.0, "powered frame": 3.0,
    "antigravity rig": 3.0, "gravity rig": 3.0, "magnetic boots": 2.0,
    "dust filter": 2.0, "dust-tight seals": 2.0, "gas filter": 2.5, "full-face gas filter": 2.5,
    "powered gas filter": 3.0, "CO2 scrubber": 2.5,
    "gas-mix mask": 2.0, "self-contained air": 3.0, "mixed-gas rig": 3.5, "isolated air": 4.0,
    "shielded garment": 1.0, "storm vest": 2.5, "hardened suit": 3.5, "shielded shelter": 2.0, "hardened habitat": 4.0,
}
"""dict: The least tech level (0 to 7) a species needs to make each item of the survival equipment
(`physics/equipment.py`, by the item's name; a "hardened" suit needs the larger of the hardened suit's and its own), for
the "could live there with equipment" list (POP.12, POP.15). It replaces the five-tier tuple (0, 2, 2.5, 3, 4). Vehicle
only is never within reach (99). A planetGen default."""

COLD_END_LABORATORY_CORRECTION = True
"""bool: Whether the cold-end vapor pressures of nitrogen, carbon monoxide, methane, oxygen and ammonia are the 2026
Grundy preprint's set (True), which multiplies the 2024 laboratory fits by 1.19 +/- 0.03, or the 2024 papers' (False)
(`physics.saturation`, GEN.497). A switch until the preprint is read in print. A planetGen default."""

ORBIT_UPDATE_ROW_CEILING = 10_000_000
"""int: The most rows one orbital-update run moves (PERF.103), counted across every table it moves. When more rows
are due, the run moves this many (the oldest due of each table first, a share of it per table by how many are due),
warns with the backlog and leaves the rest due for the next night. 0 moves everything that is due, however many.
`planetgen.cli.orbits --row-ceiling` sets it for one run. A planetGen default."""

# --- Slow page requests (PERF.105) -------------------------------------------------------------

SLOW_PAGE_ROW_BUDGET = 2_000_000
"""int: A page request that reads more rows than this is slow (`web/lib/slowpages.py`): the rows are the
database's own estimate (`information_schema`) of the tables the route reads in full, and are used only until a
build of that exact request has been timed. A planetGen default."""

SLOW_PAGE_SECONDS = 3.0
"""float: A page request whose last build took longer than this is slow, whatever its row estimate said. A
measured time always beats the estimate. A planetGen default."""

SLOW_PAGE_ROWS_PER_SECOND = 250_000
"""int: How many rows a build reads per second, for the first estimate of how long a request will take, before one
has been timed. A planetGen default."""

SLOW_PAGE_PATH_SECONDS = 600
"""int: How long the slowest recent build of a route (any request on it) counts for a request of that route that
has not been timed itself (`slowpages.cost`). A planetGen default."""

SLOW_PAGE_JOB_SECONDS = 3600
"""int: How long a slow request's job (its id, progress and finished state) is kept in Redis. A planetGen default."""

SLOW_PAGE_WANTED_SECONDS = 120
"""int: How long a slow page's job that has not started stays wanted after the last visitor asked after it (a page polls it every second or two, and a browser puts a background tab's timer to sleep for up
to a minute). A job nobody has asked after for that long is dropped, not run (OPS.230, W12 of the job engine audit). A planetGen default, derived from that background-tab timer: twice its longest sleep."""

SLOW_PAGE_FAILED_SECONDS = 30
"""int: How long a failed or canceled job is shown to the visitors who ask for the same request, before the next
one queues a new job. A planetGen default."""

SLOW_PAGE_DELIVER_SECONDS = 300
"""int: How long a finished page job keeps its answer for the visitors waiting on it when the page cache would not take
it (data changed while it was built, or Redis had no room), so the page that asked is answered instead of queuing the
same job again (UX.234). It is served only while the page cache has no copy, and only to a page that waited for the job.
A planetGen default."""

SLOW_PAGE_ESTIMATE_SECONDS = 60
"""int: How long a web process keeps the table row estimates before it asks the API again. A planetGen default."""

SLOW_PAGE_TIMING_SECONDS = 7 * 86400
"""int: How long the build time of a request is remembered in Redis. A planetGen default."""

# --- Nightly New galaxy smoke run (PERF.183) ---------------------------------------------------

SMOKE_RADIUS_PC = 12.0
"""float: The radius, in parsecs, of the one neighborhood the nightly smoke run (`planetgen.cli.smoke`) fills, with
the scatters on: small enough to finish in minutes, large enough to run every step of a New galaxy job. A planetGen
default."""

SMOKE_BUDGET_MB = {"mysql": 1800, "workers": 1400, "step": 600, "host": 5000}
"""dict: The most memory, in megabytes, the smoke run may peak at in any one step of the job, by group (`memwatch`):
`mysql` (every mysqld), `workers` (every planetgen worker process), `step` (the step's own process tree) and `host`
(the whole host's memory in use). A step over any of them fails the run, so a change that makes a step hold far more
memory is caught the night it merges and not on the first big galaxy. Set about twice the first measured run (906 MB
MySQL, 661 MB workers, 271 MB a step, 2,535 MB host in the worst step, 10-24). A planetGen default."""

SMOKE_STEP_BUDGET_MB = {"Scatter the phenomena": {"mysql": 3600, "workers": 1500, "step": 4200, "host": 9700}}
"""dict: Budgets of single steps (by the step's label on the Generate page) that replace `SMOKE_BUDGET_MB` for it. The
phenomena scatter held 6,391 MB in its own process on the first measured run (a 12 pc neighborhood, host 8,655 MB),
far above every other step; PERF.187 made its block light totals write each block as the shells pass it and its nebula
block totals write one level at a time, and the run then measured 2,100 MB in the step (the nebula block totals pass,
which still holds the cover of the level-3 blocks as dicts), 1,819 MB MySQL, 644 MB workers and 4,853 MB host
(10-24). Set about twice that. A planetGen default."""


AERIAL_HABITAT = {"window_k": (273.15, 346.0), "min_pa": 1.0e4}
"""
dict: The temperate liquid water cloud as a habitat (GEN.2092, `physics/aerial_habitat.py`): `window_k` is the temperature range of the cloud droplets that life may
use (the freezing point of water to 346 K, the upper limit of the active water class), `min_pa` the least pressure of the layer (a droplet layer over 10 kPa shields
the cells from the star's ultraviolet). Stand-ins T9, L3 (registry row AH1): no source says that aerial water life is stable, only that Earth's clouds carry living microbes.
"""


PRESSURE_LIMITS = {"reference_pa": 2.0e7, "k_per_decade": 30.0, "max_k": 40.0}
"""
dict: How the upper temperature limit of water life rises with the pressure it lives under (GEN.2093, `life_classes.pressure_shift_k`): none up to `reference_pa`
(20 MPa, the pressure of the vent where the 395 K, 122 C, record of Methanopyrus kandleri was set), `k_per_decade` kelvin for each decade of pressure over it and at most
`max_k` (high pressure stabilises proteins and membranes against heat; the growth limits of piezophiles are measured to about 120 MPa). Stand-ins T9, L3 (registry row PL1).
"""
