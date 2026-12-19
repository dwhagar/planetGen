# planetgen/physics/aerial_habitat.py

"""
Life in the air of a thick-air world: the temperate liquid water cloud (GEN.2092)
==================================================================================

Until GEN.2092 a water class needed liquid water or a refuge on the ground (`surface_refuge`); only the acid class 5a lived aloft (`acid_medium`). A thick air over a
hot or dry ground, though, cools with height along its adiabat, and where the water in it condenses at a temperature that liquid water life tolerates the air holds a
cloud of liquid droplets, a habitat. Earth's own clouds carry living, metabolising microbes ([R0992], recalled), and the temperate layer of Venus-like and steam-world
air is the standing aerial-life question; whether it is stable is unshown. So the generator offers the layer as one more place for the water classes, as a refuge,
and leaves the outcome to the existing gates and scores.

`layer(values)` finds it on a body's stored `values`: the level of the dry adiabat (`aerosols.profile`) in the temperature window `tuning.AERIAL_HABITAT["window_k"]`
and at a pressure of at least `min_pa` where the water of the air saturates (a liquid cloud), the warmest such level (the base of the cloud). `life_classes.quantities`
puts its temperature and pressure in place of the ground's for a world whose ground gives no refuge, and the class clock runs at it
(`life_classes.clock_temperature_k`). Reuse: `air_column`, `aerosols.profile` and `saturation_pa`, `acid_medium.skin_k`, and the quantities the water classes
already read; no class row is added.
"""

import dataclasses

from planetgen import tuning
from planetgen.physics import acid_medium, aerosols, air_column, atmosphere, constants


@dataclasses.dataclass(frozen=True)
class Layer:
    """The temperate liquid water cloud of a body: its temperature, K, and pressure, Pa (both `None` for no layer)."""
    temperature_k: float | None = None
    pressure_pa: float | None = None

    @property
    def exists(self):
        """Whether the body has a layer."""
        return self.temperature_k is not None


NONE = Layer()


def layer(values):
    """The `Layer` of a body's stored `values` (a column-named mapping with its gases), or `NONE`: no air, no gravity, no surface temperature, no water in the air or no
    level of its adiabat that is both inside the window and saturated."""
    surface = values.get("surface_temperature_k")
    low, high = tuning.AERIAL_HABITAT["window_k"]
    if not surface or surface <= high:
        return NONE         # the ground is in the window or colder than its top: the surface rules read it (and the adiabat only cools)
    gas = atmosphere.gas_partials_pa(values)
    gravity = (values.get("gravity_g") or 0.0) * constants.EARTH_GRAVITY
    total = sum(gas.values()) if gas else 0.0
    if total <= 0.0 or not surface or gravity <= 0.0 or gas.get("H2O", 0.0) <= 0.0:
        return NONE
    mixing = gas["H2O"] / total
    column = air_column.from_partials(air_column.partials_pa(values), gravity)
    pressure, level = aerosols.profile(column, surface, skin_k=acid_medium.skin_k(values, surface))
    best = None
    for p, t in zip(pressure, level):
        if not (low <= t <= high) or p < tuning.AERIAL_HABITAT["min_pa"]:
            continue
        if mixing * p >= aerosols.saturation_pa("H2O", float(t)) and (best is None or t > best[1]):
            best = (float(p), float(t))
    return NONE if best is None else Layer(best[1], best[0])
