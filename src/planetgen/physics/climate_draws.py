# planetgen/physics/climate_draws.py

"""
The albedo and the greenhouse quantity a body's temperature is made of (GEN.412).

`planets.calculate_atmospheric_conditions` draws a Bond albedo A from the range of the body's regime (`albedo_range`, GEN.684) and a greenhouse quantity G (the
CO2-likeness of the air), and the surface temperature is exactly what they give:

    T_e = (((1 - A) S / 4 + F) / sigma)^(1/4)   the temperature with no air
    T_s = T_e (1 + G)^(1/4)                      G = (T_s / T_e)^4 - 1

`S` is the starlight at the body's orbit (W/m2; a moon's is its parent planet's), `F` the body's own heat flux through its surface (W/m2, below) and nothing is
colder than the cosmic microwave background, so `T = max(2.725 K, formula)`. The generator keeps the three numbers on the body (`bond_albedo`,
`greenhouse_factor`, `climate_heat_flux_w_m2`) instead of the temperature alone, and `albedo_basis` says where they came from. The design is
docs/design/composition/atmosphere-colour.md sections 5 and 8.

The own heat `F` (GEN.1932) is the heat flow of the interior and of the tides (`interior_heat.update_heat`: `internal_heat_flux_w_m2` plus `tidal_flux_w_m2`) as it
stood when the air was made, for every body with a surface: the same law under a star as without one (GEN.1111 added it for a starless body only, on the ground that
it is under a part in a thousand of the absorbed light; that holds for an Earth, and not for the small, far or dimly lit bodies that are most of a system, whose few
milliwatts of own heat are more than the light they absorb). A giant keeps `F = 0`: its own heat is radiated by its air and is inside its `G`, which is taken against
the starlight alone (GEN.1030). A row made before the column existed has no `F` and reads as 0, which is what it was made with unless it has no star.

A galaxy made before the columns existed keeps its stored scale height, whose barometric law holds the no-air
temperature, so `from_stored` recovers both draws exactly (`BASIS_INVERSE`) and says when it cannot, and
`backfill_draw` then takes a seeded draw from the range of the row's regime with G worked out from the stored temperature, so the
stored temperature never moves (`BASIS_BACKFILL_DRAW`).
"""

import math

from planetgen import tuning
from planetgen.physics import albedo_color, constants
from planetgen.util import draw

CLIMATE_FIELDS = ("bond_albedo", "greenhouse_factor", "albedo_basis", "climate_heat_flux_w_m2")
"""tuple: The attributes (and `planets`/`moons`/`rogue_planets` columns) this module sets."""

BASIS_GENERATED = 0
BASIS_INVERSE = 1
BASIS_BACKFILL_DRAW = 2
BASIS_NAMES = {BASIS_GENERATED: "generated", BASIS_INVERSE: "exact inverse", BASIS_BACKFILL_DRAW: "backfill draw"}
"""dict: `albedo_basis`: the generator recorded the draws (0); worked out exactly from a stored row (1); a seeded draw
from the range of the body's regime because the row could not be inverted (2)."""

DEFAULT_ALBEDO_RANGE = (0.12, 0.35)
"""tuple: The Bond albedo range a stored dry row is backfilled from when its albedo cannot be worked out (`backfill_albedo_range`); the generator no longer draws a dry body from it (GEN.684 part A: the ground gives the albedo)."""

GIANT_BOND_ALBEDO_RANGE = (0.29, 0.503)
"""tuple: The Bond albedo a generated giant draws from (GEN.1030): the lowest and the highest of the four measured in the Solar System, Neptune 0.29 [R3466], Uranus 0.30 [R3466], Saturn 0.342 and Jupiter 0.503 (Li et al. 2018). Registry row CC9."""

GIANT_ALBEDO_RANGE = (0.02, 0.91)
"""tuple: The open bracket for a giant with no class range ([R4250]: about 0.02 to 0.8; [R0622]: Bond up to
0.914), used only to backfill a row (docs/design/composition/atmosphere-colour.md section 8)."""

GREENHOUSE_RANGE = (0.0, 500.0)
"""tuple: The greenhouse quantity an inversion may give; outside it the row is not one this code built."""

PRESSURE_TOLERANCE = 1e-6
"""float: How far above the barometric law's pressure a stored one may sit before the row is called edited."""

FLOOR_TOLERANCE = 1e-9
"""float: A temperature this close to the 2.725 K floor counts as on it (the equation is then an inequality)."""


def starlight_w_m2(luminosity_w, distance_km):
    """The starlight at `distance_km` from a star of `luminosity_w`, W/m2 (the generator's own form: W per km2, 1e-6)."""
    return (luminosity_w / (4.0 * math.pi * distance_km ** 2)) / 1e6


def balance_flux_w_m2(albedo, flux_w_m2, internal_flux_w_m2=0.0):
    """What the surface of a body takes in, W/m2, averaged over the sphere: the starlight it absorbs, `(1 - A) S / 4`, and its own heat flux `F`
    (`internal_flux_w_m2`, the module note). With no air it radiates exactly this, `sigma T_e^4`."""
    return (1.0 - albedo) * flux_w_m2 / 4.0 + internal_flux_w_m2


def equilibrium_temperature_k(albedo, flux_w_m2, internal_flux_w_m2=0.0):
    """T_e, K: the temperature the starlight gives a body of Bond albedo `albedo` with no air, floored at the cosmic
    microwave background. `internal_flux_w_m2` is the body's own heat flux through its surface (interior and tides, the module note), added as a flux
    to the absorbed starlight (the way `giant_draw.effective_temperature_k` adds a giant's): `T^4 = (1 - A) S / 4 sigma + F / sigma`. It is
    what sets the temperature of a body with no star (GEN.1111, TEST.498: the rogue chain's `rogue_surface.effective_temperature_k`) and of a small or far
    body under a dim one (GEN.1932); under the light an Earth gets it is below a part in a thousand of T^4."""
    return max(constants.COSMIC_BACKGROUND_TEMPERATURE_K,
               (balance_flux_w_m2(albedo, flux_w_m2, internal_flux_w_m2) / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25)


def surface_temperature_k(albedo, greenhouse_factor, flux_w_m2, internal_flux_w_m2=0.0):
    """T_s, K: `T_e (1 + G)^(1/4)` with the same floor. `greenhouse_factor` 0 is no air; `internal_flux_w_m2` is the stored own heat `F`
    (`climate_heat_flux_w_m2`, 0 for a giant and for a row with none)."""
    return max(constants.COSMIC_BACKGROUND_TEMPERATURE_K,
               (balance_flux_w_m2(albedo, flux_w_m2, internal_flux_w_m2) * (1.0 + greenhouse_factor) / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25)


def greenhouse_from_temperature(surface_k, albedo, flux_w_m2, internal_flux_w_m2=0.0):
    """G = (T_s / T_e)^4 - 1 for a stored `surface_k`, `albedo`, starlight and own heat (the inverse of `surface_temperature_k`
    for a temperature above the floor). `None` when the body takes in nothing to work from (no starlight it can absorb and no own heat)."""
    taken = balance_flux_w_m2(min(albedo, 1.0), max(flux_w_m2 or 0.0, 0.0), internal_flux_w_m2)
    if taken <= 0.0:
        return None
    return constants.STEFAN_BOLTZMANN_CONSTANT * surface_k ** 4 / taken - 1.0


def albedo_for_temperature(surface_k, flux_w_m2, internal_flux_w_m2=0.0):
    """The Bond albedo at which a surface of `surface_k` with no greenhouse is in balance with the starlight `flux_w_m2` and its own heat
    (`1 - A = 4 (sigma T^4 - F) / S`), or `None` when the starlight is zero.
    A body whose haze keeps more sunlight from the ground than its greenhouse returns (the anti-greenhouse of Titan) is colder than its albedo alone gives; the greenhouse quantity is not
    negative, so the balance is kept in the albedo."""
    if not flux_w_m2 or flux_w_m2 <= 0.0:
        return None
    return 1.0 - 4.0 * (constants.STEFAN_BOLTZMANN_CONSTANT * surface_k ** 4 - internal_flux_w_m2) / flux_w_m2


def record(planet, albedo, greenhouse_factor, heat_flux_w_m2=0.0):
    """Sets the four fields on a body just drawn: the albedo, the greenhouse quantity, the own heat flux the temperature was made with (0 for a giant, the module note)
    and the basis."""
    planet.bond_albedo = albedo
    planet.greenhouse_factor = greenhouse_factor
    planet.climate_heat_flux_w_m2 = heat_flux_w_m2
    planet.albedo_basis = BASIS_GENERATED


def from_stored(row, flux_w_m2):
    """
    The exact albedo and greenhouse quantity of a stored body, or `None` with the reason when it has no solution.

    `row` holds `surface_temperature_k`, `atmosphere` (`"None"` for no air), `scale_height_km`, `atm_molar_density` (kg/mol),
    `gravity_g`, `atm_density` and `atmospheric_pressure_pa`; `flux_w_m2` is the starlight at the body's orbit. The scale
    height keeps T_e (`H = R T_e / (M g)`), so `1 - A = 4 sigma T_e^4 / S` and `G = (T_s / T_e)^4 - 1` follow, with no draw
    (airless: `T_e = T_s`, `G = 0`).

    Returns:
        tuple: `(albedo, greenhouse_factor, None)`, or `(None, None, reason)`.
    """
    if not flux_w_m2 or flux_w_m2 <= 0.0:
        return None, None, "no starlight to work from"
    if row.get("body_type") == "g":
        # GEN.1059: a giant's scale height is set by its own air, deep and warmed by its own heat, not by the no-air temperature, so the barometric law below
        # gives it no albedo (every generated giant came out below 0, or "edited"); the row is backfilled (`backfill_draw`), whose G is against the starlight alone
        return None, None, "a giant's scale height is not the no-air temperature's (its own heat and deep air set it)"
    surface_k = row.get("surface_temperature_k")
    if not surface_k or surface_k <= 0.0:
        return None, None, "no surface temperature"
    floor = constants.COSMIC_BACKGROUND_TEMPERATURE_K * (1.0 + FLOOR_TOLERANCE)
    if surface_k <= floor:
        return None, None, "the surface sits on the background floor"
    sigma = constants.STEFAN_BOLTZMANN_CONSTANT
    airless = row.get("atmosphere") in (None, "None")
    if airless:
        equilibrium = surface_k
        greenhouse = 0.0
    else:
        height_m = (row.get("scale_height_km") or 0.0) * 1000.0
        molar = row.get("atm_molar_density") or 0.0
        gravity = (row.get("gravity_g") or 0.0) * constants.EARTH_GRAVITY
        if height_m <= 0.0 or molar <= 0.0 or gravity <= 0.0:
            return None, None, "the scale height, molar mass or gravity is missing"
        equilibrium = height_m * molar * gravity / constants.R
        if equilibrium <= floor:
            return None, None, "the no-air temperature sits on the background floor"
        pressure = row.get("atmospheric_pressure_pa")
        density = row.get("atm_density")
        if pressure is not None and density:
            ceiling = density * gravity * height_m * (row.get("gravity_g") or 0.0)
            if pressure > ceiling * (1.0 + PRESSURE_TOLERANCE):
                return None, None, "the pressure is above the barometric law (an edited row)"
        greenhouse = (surface_k / equilibrium) ** 4 - 1.0
    albedo = 1.0 - 4.0 * sigma * equilibrium ** 4 / flux_w_m2
    if not 0.0 <= albedo < 1.0:
        return None, None, f"the albedo {albedo:.3g} is outside 0 to 1"
    if not GREENHOUSE_RANGE[0] - 1e-9 <= greenhouse <= GREENHOUSE_RANGE[1]:
        return None, None, f"the greenhouse quantity {greenhouse:.3g} is outside {GREENHOUSE_RANGE}"
    return albedo, max(0.0, greenhouse), None


def is_dry_ground(body_type, water_mass_fraction, flux_w_m2):
    """Whether a body takes its Bond albedo from its dry ground (`ground_albedo.fresh_bond_albedo`, GEN.684): a rocky body with less than `tuning.ALBEDO_WET_MIN_WATER_FRACTION` of water or with no starlight."""
    return body_type != "g" and (not water_mass_fraction or water_mass_fraction < tuning.ALBEDO_WET_MIN_WATER_FRACTION
                                 or not flux_w_m2 or flux_w_m2 <= 0.0)


def albedo_range(body_type, water_mass_fraction, flux_w_m2, star_temperature_k=None):
    """
    The Bond albedo range a body draws from before its air is solved (GEN.684): `GIANT_BOND_ALBEDO_RANGE` for a giant (GEN.1030); a body with surface water (`tuning.ALBEDO_WET_MIN_WATER_FRACTION` or more) draws
    the albedo of its ice-free state, ocean and cloud (`tuning.ALBEDO_WET_RANGE`), scaled to the colour of the star of `star_temperature_k` (`albedo_color.shifted_range`, GEN.912; with no star temperature it is the
    Sun's). The ice is not in the draw: the surface-air fixed point raises the albedo with the ice that the temperature leaves (`surface_air.ice_albedo_law`, GEN.972), so a cold wet world is bright by its
    temperature. A dry rocky body draws nothing (`is_dry_ground`, `ground_albedo.fresh_bond_albedo`); `DEFAULT_ALBEDO_RANGE` is returned for it only so a stored row whose albedo cannot be worked out has a
    range to be backfilled from (`backfill_albedo_range`).
    """
    if body_type == "g":
        return GIANT_BOND_ALBEDO_RANGE
    if is_dry_ground(body_type, water_mass_fraction, flux_w_m2):
        return DEFAULT_ALBEDO_RANGE
    return albedo_color.shifted_range(tuning.ALBEDO_WET_RANGE, "wet", star_temperature_k)


def backfill_albedo_range(row, flux_w_m2):
    """The range a stored row's albedo is backfilled from: the open giant bracket for a giant, else `albedo_range`."""
    if row.get("body_type") == "g":
        return GIANT_ALBEDO_RANGE
    return albedo_range(row.get("body_type"), row.get("water_mass_fraction"), flux_w_m2)


def backfill_draw(row, flux_w_m2, seed):
    """
    A seeded albedo from the range of the row's regime (`backfill_albedo_range`) for a row `from_stored` could not invert, and the greenhouse quantity the
    stored temperature then needs, so the stored temperature does not move. The albedo is held at or above
    `1 - 4 sigma T_s^4 / S` (G is never negative). `seed` keys the draw (the body's table and id).

    Returns:
        tuple: `(albedo, greenhouse_factor)`, the factor `None` when there is no starlight.
    """
    stream = draw.Stream(f"albedo-backfill:{seed}")
    low, high = backfill_albedo_range(row, flux_w_m2)
    surface_k = row.get("surface_temperature_k") or 0.0
    if flux_w_m2 and flux_w_m2 > 0.0 and surface_k > 0.0:
        low = max(low, 1.0 - 4.0 * constants.STEFAN_BOLTZMANN_CONSTANT * surface_k ** 4 / flux_w_m2)
    high = max(high, low)
    albedo = min(stream.uniform(low, high), 0.999)
    return albedo, greenhouse_from_temperature(surface_k, albedo, flux_w_m2) if surface_k else None
