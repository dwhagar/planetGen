"""
GEN.2008: the lid a body's air is made on, in one fixed order.

The mobile lid's chance reads whether the body keeps a liquid surface ocean (`magnetism.mobile_lid_chance`), the ocean is what the air leaves, and the air reads the heat the lid gives
(`interior_heat.update_heat`). Before this module the air was made on a stagnant lid every time and the regime was drawn after the hydrosphere, so a body that ended with a mobile lid had an
air made on the wrong one. Now the ocean is predicted before the air (`predicted_surface_ocean`: the temperature the air's first solve starts from, the water the body holds and water's
boiling point at one standard atmosphere), the lid is drawn on the prediction, the air is made on it, and after the hydrosphere the regime the real ocean gives is compared with the one the
air was made on. When they differ (`needs_second_pass`) the air is made again once, on the regime the real ocean gives, from the same draws, and the pass is logged and counted.
"""

from planetgen.physics import constants, hydrosphere, magnetism
from planetgen.util import log
from planetgen.physics import unit_registry as units

_kg_to_mearth = units.converter("kg", "Mearth")

LID_CHANCE_TOLERANCE = 0.0
"""float: How far the mobile-lid chance of the real ocean may lie from the chance of the predicted one before the air is made again. At 0 any change of the chance that flips the regime of the body's own coin
(`interior_heat.generate_lid`) asks for the second pass; the regime is a coin against the chance, so a body whose coin lies outside the two chances keeps its regime and needs no pass, whatever the
tolerance. [Stand-in 6.351 LP1, tier T6, tweak L3.] Measured on the Earth analog and a census before it is raised."""

second_passes = 0
"""int: How many second passes this process has made, for the log line's running count (GEN.2008); the status line reads it through `count`."""


def count():
    """The number of second passes made so far in this process."""
    return second_passes


def predicted_surface_ocean(body, surface_w, start_temperature_k):
    """
    Whether the air is predicted to leave `body` a liquid surface ocean (GEN.2008), before it is solved: water covers some of the surface (`hydrosphere.ocean_cover` of the surface water `surface_w`),
    and the temperature the air's first solve starts from (`start_temperature_k`, `air_branches.formation_start_k`) is between water's melting point and its boiling point at one standard atmosphere.
    A body with no ground or no water is predicted none. No draws, nothing set on the body.
    """
    if surface_w is None or not surface_w > 0.0:
        return False
    if not hydrosphere.ocean_cover(body, surface_w) > 0.0:
        return False
    return hydrosphere.WATER_MELTING_K <= start_temperature_k < hydrosphere.water_boiling_k(constants.STANDARD_ATMOSPHERE_PA)


def needs_second_pass(body, used_regime, predicted_ocean, tolerance=LID_CHANCE_TOLERANCE):
    """
    Whether the air of `body` is to be made again (GEN.2008): its real ocean (the stored hydrosphere; `interior_heat.generate_lid` has just set the regime it gives) has a mobile-lid chance
    more than `tolerance` away from the chance of the ocean the air was predicted on (`predicted_ocean`), and the regime it gives is not the regime the air was made on (`used_regime`).
    """
    if body.lid_regime == used_regime:
        return False
    mass_earth = _kg_to_mearth(body.mass)
    actual = getattr(body, "hydrosphere", None) == "surface ocean"
    return abs(magnetism.mobile_lid_chance(body, mass_earth, actual) - magnetism.mobile_lid_chance(body, mass_earth, predicted_ocean)) > tolerance


def log_second_pass(body, predicted, actual, used_regime, new_regime):
    """One normal-log line for each second pass (GEN.2008): the body, the ocean predicted and the ocean it got, the regime the air was made on and the one it is made again on, and the running count."""
    global second_passes
    second_passes += 1
    log.normal(f"Second air pass ({second_passes} so far): {getattr(body, 'name', None) or 'a body'} was predicted {'a surface ocean' if predicted else 'no surface ocean'} and got "
               f"{'one' if actual else 'none'}, so its air made on a {used_regime} lid is made again on a {new_regime} one (tolerance {LID_CHANCE_TOLERANCE}).")
