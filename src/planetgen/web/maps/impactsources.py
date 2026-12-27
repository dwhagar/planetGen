# planetgen/web/maps/impactsources.py

"""
The impactor sources of a system, read from its stored rows (impact solving for every body; `physics/system_impacts.py`).

`flux_scales(stars, planets, belts)` gives each planet of a system the flux of impactors its own system's belts and leftovers send it, over the generic law's, by the same late-supply rules the generator's
late accretion uses (`generation/late_accretion.early_of_belt`, `leftover_of`, `physics/late_supply`); a moon takes its planet's. The rows keep each belt's primordial mass, its stirring and its scatter fates (v204), so
nothing is guessed here; a belt made before v204 has no primordial mass and sends nothing (the leftovers and the floor remain).
"""

import json
from types import SimpleNamespace

from planetgen.generation import late_accretion
from planetgen.physics import constants, system_impacts, unit_registry as units

_kg_to_earth = units.converter("kg", "Mearth")
_kg_to_msun = units.converter("kg", "Msun")
_AU_KM = constants.AU_M / 1000.0


def _fates(belt):
    """The belt's stored `scatter_fates` as a dict, or `None`."""
    raw = belt.get("scatter_fates")
    if not raw:
        return None
    try:
        return json.loads(raw) if isinstance(raw, str) else raw
    except ValueError:
        return None


def _belt_object(belt):
    """The attributes `late_accretion.early_of_belt` reads, from a belt row."""
    return SimpleNamespace(
        body_type="a", primordial_mass_earth=belt.get("primordial_mass_earth"), lower_limit=belt["lower_limit_km"] / _AU_KM,
        upper_limit=belt["upper_limit_km"] / _AU_KM, scatter_fates=_fates(belt), stirred=bool(belt.get("stirred")))


def _body_object(planet, star):
    """The attributes `late_accretion.leftover_of` reads, from a planet row."""
    return SimpleNamespace(body_type=planet["body_type"], is_moon=False, mass=planet["mass_kg"], radius=planet["radius_km"], distance=planet["distance_km"] / _AU_KM, star=star)


def flux_scales(stars, planets, belts):
    """
    `{planet id: flux scale}`: the scale of each solid planet row of the system over the generic law's (`system_impacts.flux_scale`). A planet that is not solid, has no mass, radius or distance, or whose
    star's mass is not stored is left out (the picture then takes the generic law).
    """
    out = {}
    by_id = {star["id"]: star for star in stars}
    for star in stars:
        own = [p for p in planets if by_id.get(p.get("star_id"), stars[0]) is star]
        solid = [p for p in own if p.get("mass_kg") and p.get("radius_km") and p.get("distance_km")]
        if not solid:
            continue
        star_object = SimpleNamespace(snow_line_au=(star.get("snow_line_km") or 0.0) / _AU_KM)
        siblings = [_body_object(p, star_object) for p in solid]
        mine = [b for b in belts if by_id.get(b.get("star_id"), stars[0]) is star]
        reservoirs = [late_accretion.early_of_belt(obj) for obj in map(_belt_object, mine) if (obj.primordial_mass_earth or 0.0) > 0.0]
        leftover = late_accretion.leftover_of(star_object, siblings) if star_object.snow_line_au > 0.0 else None
        if leftover is not None:
            reservoirs.append(leftover)
        bodies = [(b.radius, b.distance, b.mass) for b in siblings if b.body_type in ("t", "g")]
        mass_solar = _kg_to_msun(star["mass_kg"]) if star.get("mass_kg") else None
        if not mass_solar:
            continue
        for row, obj in zip(solid, siblings):
            if row["body_type"] != "t":
                continue
            out[row["id"]] = system_impacts.flux_scale((obj.radius, obj.distance, obj.mass), bodies, mass_solar, reservoirs, _kg_to_earth(obj.mass))
    return out
