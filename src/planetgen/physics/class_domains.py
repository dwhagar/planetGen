# planetgen/physics/class_domains.py

"""
The class-by-domain matrix (GEN.1221; design: reports/class-type-and-domain-scoring-design-2026-10-31.md section 3 and
reports/class-families-and-positions-design-2026-10-31.md)
==========================================================================================================================

Every class of `physics/data/planet_class_fit.json` is judged on the same physical properties, grouped into domains:

| domain | quantities |
|---|---|
| `structure` | the mass (and with GEN.1219 the body type, which is a hard gate) |
| `gravity` | the surface gravity |
| `thermal` | the mean surface temperature |
| `air_amount` | the surface pressure (the airless gate at 10 Pa) |
| `air_chemistry` | the shares of oxygen, carbon dioxide, hydrogen, sulfur dioxide and the reducing gases |
| `water` | the ocean cover, the water mass fraction, the relative humidity, the groundwater and the ammonia of the water |
| `regional` | the hottest and the coldest latitude band (annual means of the seven bands) |
| `day` | the hottest day (the hottest band's mean plus half its swing) |
| `night` | the coldest night (the coldest band's mean less half its swing) |
| `wet_bulb` | the wet-bulb temperature at the hottest day and the stored humidity (`habitability.wet_bulb_c`) |
| `phase` | whether the family's liquid is a liquid at the body's pressure and temperature (`phase_gate`) |

The cell of a class in a domain is the conditions of the fit table whose quantity is in that domain (`matrix`): a core edge and, past it, a shoulder
(the width of the quantity in `fudge_table.json`, GEN.1314). A class with no condition in a domain has the full range there (score 1). `domain_scores` grades a body in each
domain as the mean membership of the cell's conditions; `overall` is the weighted geometric mean of the six main domains (`weights` in the data file, equal to start).

Quantities a body does not store (a row made before GEN.1108 has no bands, before GEN.1221 no humidity) are `None` and score 0, as everywhere in the fit table.

Use:

    class_domains.derived(values)                   # the regional, day, night, wet-bulb, humidity, groundwater and phase quantities of a body's stored values
    class_domains.matrix(cls)                       # {"thermal": [conditions], "water": [...], ...}
    class_domains.domain_scores(cls, found)         # {"thermal": 1.0, "water": 0.4, ...}
"""

import math

from planetgen.physics import atmosphere, constants, phase_gate

DOMAINS = ("structure", "gravity", "thermal", "air_amount", "air_chemistry", "water")
"""tuple: The six main domains, over which the overall score is taken."""

EXTRA_DOMAINS = ("regional", "day", "night", "wet_bulb", "phase")
"""tuple: The domains of the regional, day, night and wet-bulb temperatures and of the phase gate of a family."""

ALL_DOMAINS = DOMAINS + EXTRA_DOMAINS

PHASE_PREFIX = "phase_"

SEA_COVER_MIN = 0.005
"""float: STAND-IN CL1 (GEN.1617, T9, L3): the least share of the surface that a sea of methane or ethane covers for a body to hold the seas class U names. Titan's lakes and seas cover 1.6
percent of it [R1857], and `surface_liquid_world.SURFACE_SHARE_OF_ICE` is tuned to that; a third of Titan's cover is a body whose seas are more than a lake or two."""
MOLTEN_COVER_MIN = 0.5
"""float: STAND-IN MC1 (GEN.2287, T5, L0; design docs/design/habitability/molten-world-class.md): the least share of the surface that a lava covers for a body to be the molten class O: the point where more of the surface is liquid than solid."""

METHANE_ETHANE_SEAS = ("methane", "ethane")
"""tuple: The liquids of `surface_liquids` that are the seas of class U."""


QUANTITY_DOMAIN = {
    "mass_earth": "structure", "gravity_g": "gravity", "temperature_k": "thermal", "pressure_pa": "air_amount",
    "ocean_fraction": "water", "water_mass_fraction": "water", "relative_humidity": "water", "groundwater_present": "water",
    "hottest_region_k": "regional", "coldest_region_k": "regional", "day_temperature_k": "day", "night_temperature_k": "night",
    "wet_bulb_c": "wet_bulb", "reducing_share": "air_chemistry", "o2_partial_pa": "air_chemistry", "co2_partial_pa": "air_chemistry", "ammonia_water_mass_fraction": "water",
    "heavy_element_fraction": "structure", "ice_share_of_heavy": "structure", "sea_methane_ethane": "water", "acid_pool": "water", "ammonia_ocean": "water", "water_envelope": "water", "volcanic_heat": "structure", "lava_surface": "thermal",
}
"""dict: The domain of each quantity of the fit table that is not a gas share (`share_<gas>` is air chemistry, `phase_<family>` is the phase gate)."""

BAND_COUNT = constants.BAND_COUNT


def domain_of(quantity):
    """The domain a quantity of the fit table belongs to."""
    if quantity.startswith("share_"):
        return "air_chemistry"
    if quantity.startswith(PHASE_PREFIX):
        return "phase"
    return QUANTITY_DOMAIN[quantity]


def _bands(values):
    """`(mean, swing)` of each stored latitude band, or an empty list when the body has none."""
    bands = []
    for number in range(1, BAND_COUNT + 1):
        mean, swing = values.get(f"band{number}_mean_k"), values.get(f"band{number}_swing_k")
        if mean is None:
            return []
        bands.append((mean, swing or 0.0))
    return bands


def relative_humidity(values):
    """The stored relative humidity of a body, else the one its air and temperature give (`habitability_world.relative_humidity`); `None` for a body with no temperature."""
    stored = values.get("relative_humidity")
    if stored is not None:
        return stored
    temperature = values.get("surface_temperature_k")
    if temperature is None:
        return None
    from planetgen.physics import habitability_world
    return habitability_world.relative_humidity(values)


def derived(values):
    """The quantities of the matrix that are not in `planet_classes.quantities`, from a body's stored `values`:
    `hottest_region_k`, `coldest_region_k`, `day_temperature_k`, `night_temperature_k`, `relative_humidity`, `wet_bulb_c`, `groundwater_present` (1.0 or 0.0: an aquifer under a dry surface, or the water table under the land of a world with liquid at its surface, GEN.1638), `ammonia_water_mass_fraction` (the ammonia over the water's mass, `None` when no ice share is stored) and
    `phase_<family>` (1.0 where the family's liquid is a liquid at the body's temperature and pressure, else 0.0)."""
    found = {}
    bands = _bands(values)
    found["hottest_region_k"] = max(mean for mean, _ in bands) if bands else None
    found["coldest_region_k"] = min(mean for mean, _ in bands) if bands else None
    found["day_temperature_k"] = max(mean + swing / 2.0 for mean, swing in bands) if bands else None
    found["night_temperature_k"] = min(mean - swing / 2.0 for mean, swing in bands) if bands else None
    humidity = relative_humidity(values)
    found["relative_humidity"] = humidity
    day = found["day_temperature_k"]
    from planetgen.physics import habitability   # here, not at the top: habitability loads the class fit, which reads this module's `domain_of` while it loads (a cycle at import)
    found["wet_bulb_c"] = None if day is None or humidity is None else habitability.wet_bulb_c(day - 273.15, humidity)
    from planetgen.physics import surface_liquid_world
    found["ammonia_water_mass_fraction"] = surface_liquid_world.ammonia_water_mass_fraction(values)      # GEN.1258: the stored percent of the liquid, else the body's ice and water
    groundwater = values.get("groundwater")
    if groundwater is None and values.get("surface_temperature_k") is not None:
        from planetgen.physics import habitability_world
        groundwater = habitability_world.groundwater(values)
    found["groundwater_present"] = None if groundwater is None else (0.0 if groundwater == "none" else 1.0)
    from planetgen.physics import habitability_world
    if found["groundwater_present"] == 0.0 and values.get("hydrosphere") in habitability_world.LIQUID_WATER_STATES and (values.get("ocean_fraction") or 0.0) > 0.0:
        found["groundwater_present"] = 1.0      # GEN.1638: a world with liquid at its surface has a water table under its land; the stored `groundwater` stays the water held only underground, which the habitability score reads
    found.update(liquid_quantities(values))
    temperature, pressure = values.get("surface_temperature_k"), values.get("atmospheric_pressure_pa") or 0.0
    for family in phase_gate.FAMILIES:
        found[PHASE_PREFIX + family] = None if temperature is None else (1.0 if phase_gate.holds(family, temperature, pressure) else 0.0)
    return found


def _cover_of(values, liquids):
    """The share of the surface that the stored liquids named in `liquids` cover: the main liquid and the second one (GEN.1218b), 0 for none."""
    cover = 0.0
    for liquid, fraction in (("surface_liquid", "surface_liquid_fraction"), ("surface_liquid_2", "surface_liquid_2_fraction")):
        if values.get(liquid) in liquids:
            cover += values.get(fraction) or 0.0
    return cover


def water_envelope(values):
    """
    Whether a body is a water world with a supercritical envelope (class X, GEN.1910): its stored air is the 1,000 bar level of a steam-dominated air (`tuning.ENVELOPE_START_PA`, `tuning.ENVELOPE_WATER_SHARE`)
    at a temperature over the critical temperature of water, so the water under it is one fluid with no ground. Read from the stored pressure, steam share and temperature, which are all a body keeps of it.
    """
    from planetgen import tuning
    from planetgen.physics import atmosphere, surface_pressure
    pressure, temperature = values.get("atmospheric_pressure_pa") or 0.0, values.get("surface_temperature_k")
    if temperature is None or pressure < tuning.ENVELOPE_START_PA * (1.0 - 1.0e-6) or temperature < surface_pressure.LIQUID_WATER_K[1]:
        return False
    return atmosphere.partial_kpa(values, "h2o") * 1000.0 >= tuning.ENVELOPE_WATER_SHARE * pressure


def liquid_quantities(values):
    """
    The quantities of the classes that name a liquid or a volcano, from what a body stores of its liquids (GEN.1617; each is 1.0 or 0.0, a condition `equals` 1.0):

    * `sea_methane_ethane`: seas of liquid methane or ethane cover at least `SEA_COVER_MIN` of the surface (class U; the stored `surface_liquid` and `surface_liquid_2`).
    * `acid_pool`: liquid sulfuric acid lies at the ground (class Y; the stored `surface_liquid_acid_layer` is `pool`; a body with no layer has no acid).
    * `ammonia_ocean`: the liquid of the surface or under its lid holds ammonia (class X; a stored `surface_liquid_ammonia_wt`, which a liquid water ocean and the ammonia-water solution both store).
    * `water_envelope`: the body is a water world with a supercritical envelope (class X, GEN.1910; `water_envelope`).
    * `lava_surface`: a lava (`surface_liquid_world.LAVA_IDS`) covers at least `MOLTEN_COVER_MIN` of the surface (class O, GEN.2288; the stored `surface_liquid` and `surface_liquid_fraction`, read as they are stored).
    * `volcanic_heat`: the heat that flows out of the interior, with the tide's, is at least the middle of the range the ground's volcanism gate draws its floor from
      (`surface_composition.VOLCANISM_FLOOR_MIDDLE_W_M2`), so the rock melts and resurfaces (class A; reused from the ground, not a second rule).
    """
    from planetgen.physics import surface_composition, surface_liquid_world
    heat = (values.get("internal_heat_flux_w_m2") or 0.0) + (values.get("tidal_flux_w_m2") or 0.0)
    return {
        "sea_methane_ethane": 1.0 if _cover_of(values, METHANE_ETHANE_SEAS) >= SEA_COVER_MIN else 0.0,
        "acid_pool": 1.0 if values.get("surface_liquid_acid_layer") == surface_liquid_world.POOL_LAYER else 0.0,
        "ammonia_ocean": 1.0 if values.get("surface_liquid_ammonia_wt") is not None else 0.0,
        "water_envelope": 1.0 if water_envelope(values) else 0.0,
        "lava_surface": 1.0 if _cover_of(values, surface_liquid_world.LAVA_IDS) >= MOLTEN_COVER_MIN else 0.0,
        "volcanic_heat": 1.0 if heat >= surface_composition.VOLCANISM_FLOOR_MIDDLE_W_M2 else 0.0,
    }


def matrix(cls):
    """`{domain: [conditions]}` for every domain, the conditions of the class `cls` (a `class_fit.FitClass`) that lie in it; an empty list is the full range."""
    cells = {domain: [] for domain in ALL_DOMAINS}
    for condition in cls.when:
        cells[domain_of(condition["quantity"])].append(condition)
    return cells


def domain_scores(cls, found, membership):
    """`{domain: score}` of a body for `cls`: the mean membership of the conditions of the domain (1 for a domain with none). `membership(condition, found)` is
    `class_fit.membership`."""
    scores = {}
    for domain, conditions in matrix(cls).items():
        scores[domain] = 1.0 if not conditions else sum(membership(condition, found) for condition in conditions) / len(conditions)
    return scores


def overall(scores, weights):
    """The weighted geometric mean of the six main domain scores (0 when any is 0)."""
    total = sum(weights[domain] for domain in DOMAINS)
    if any(scores[domain] <= 0.0 for domain in DOMAINS):
        return 0.0
    return math.exp(sum(weights[domain] * math.log(scores[domain]) for domain in DOMAINS) / total)
