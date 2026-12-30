# planetgen/physics/air_epoch_body.py

"""
A generated body's air as an epoch history (GEN.2243, slice E7b: the body adapter; plan: docs/design/composition/epoch-stepped-air-e7-plan.md)
==================================================================================================================================================

`history(body, setting, air, air_input)` builds the formation state and the laws of a rocky body from what the present path already computed for it (`surface_air.solve`'s `Air`: the delivered inventory and the degassing efficiencies it drew; the
`air_history` clocks: the star's light, the interior's heat and the surface temperature at each age; `interior_heat.released_by`; the star's XUV from `thermosphere`) and runs `air_integrator.run` from the first step to the star's age. It returns the
final `AirState` and the records. It reads the body and draws nothing; nothing reads this module yet, so the stored output of a run is the one it was. The life laws of GEN.2226 and GEN.2228 join the list when those merge.
"""

import math

from planetgen.physics import air_epoch, air_history, air_integrator, air_loss, air_state, constants, interior_heat, surface_air, surface_pressure, thermosphere, unit_registry

_msun_to_kg = unit_registry.converter("Msun", "kg")

CRUST_SILICATE_MOL = 1.0e30
"""float: The calcium silicate the crust offers the weathering law, mol: far more than any air's carbon dioxide can use in a history, so the weathering is set by the rate law and the carbon dioxide and not by the rock (stand-in AE2, tier G, tweak level L3, until the fresh-rock supply of the tectonic rate is a law: `air_fluxes.EARTH_ANCHORS`)."""
EXOBASE_OVER_RADIUS = 1.05
"""float: The exobase radius over the surface radius, for bodies whose thermosphere is not solved (stand-in AE3, tier G, tweak level L3: a few scale heights of a thin upper air; the loss law reads it only through the tidal and Hill-sphere factors)."""


def _interpolated(steps, key):
    ages = [s.age_gyr for s in steps]
    values = [key(s) for s in steps]

    def at(age):
        if age <= ages[0]:
            return values[0]
        for index in range(1, len(ages)):
            if age <= ages[index]:
                span = ages[index] - ages[index - 1]
                weight = 0.0 if span <= 0.0 else (age - ages[index - 1]) / span
                return values[index - 1] + weight * (values[index] - values[index - 1])
        return values[-1]

    return at


def history(body, setting, air, air_input):
    """
    `(final state, records)` of the epoch history of `body`: its delivered volatiles outgassed as its interior releases heat, weathered, split by UV and taken by its star, to the star's age, at the temperatures of `air_history.run`.

    Args:
        body (Planet): A rocky body with a star (`star.age`, `mass`, `radius`, `distance`).
        setting (surface_air.Setting): The solver's input of its final air.
        air (surface_air.Air): The final air solve (`air.mixture.inventory`, `air.late`, `air.constants`).
        air_input (tuple): `body.build.air_input`, for the temperature path.
    """
    star_age = body.star.age
    if air_input is None or air_input[2] is None:
        raise ValueError("the body's final air solve is airless (a captured envelope or no air), so it has no outgassed-air history")
    steps = [s for s in air_history.run(body, air_input=air_input) if s.temperature_k is not None]
    if not steps:
        raise ValueError("the body has no temperature history")
    temperature_at = _interpolated(steps, lambda s: s.temperature_k)
    light_at = _interpolated(steps, lambda s: s.luminosity_ratio or 1.0)
    absorbed_at = lambda age: setting.absorbed_flux_w_m2 * light_at(age) / light_at(star_age)
    teq_at = lambda age: (absorbed_at(age) / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25

    efficiencies = {**surface_pressure.DEGAS_EFFICIENCY, "H": air.constants.get("degas_efficiency_h", 1.0), "N": air.constants.get("degas_efficiency_n", 1.0)}
    state, pulses, _ = air_epoch.formation_state(setting.mantle_kg, air.mixture.inventory, air.late)
    state = air_epoch.seed_crust_silicate(state, CRUST_SILICATE_MOL)

    subject = setting.subject_of(temperature_at(star_age), 1.0, False, False)
    xuv_now = thermosphere.xuv_flux_earth(subject) * constants.EARTH_XUV_FLUX_W_M2
    mass_sol, luminosity_w = subject.get("host_mass_solar"), (subject.get("luminosity_solar") or 0.0) * constants.SOLAR_LUMINOSITY
    xuv_at = (lambda age: 0.0) if not (mass_sol and luminosity_w and xuv_now) else (lambda age: xuv_now * thermosphere.xuv_ratio(mass_sol, luminosity_w, star_age, max(age, 1.0e-4)))
    exobase_m = setting.radius_m * EXOBASE_OVER_RADIUS
    loss_body = air_loss.Body(mass_kg=body.mass, xuv_radius_m=exobase_m, exobase_radius_m=exobase_m,
                              host_mass_kg=_msun_to_kg(mass_sol or 0.0), semi_major_axis_m=(body.distance or 0.0) * constants.AU_M)
    land = setting.area_m2 * max(1.0 - setting.ocean_cover, 0.0)
    floor = setting.area_m2 * setting.ocean_cover
    water_world = surface_air.water_world_of(setting, dict(air.constants))
    heat_at = _interpolated(steps, lambda s: s.heat_w_m2 if s.heat_w_m2 is not None else setting.heat_flux_w_m2)
    laws = [air_epoch.outgassing_law(lambda age: interior_heat.released_by(body, age), setting.mantle_kg, efficiencies),
            air_epoch.weathering_law(temperature_at, absorbed_at, land, setting.gravity_m_s2, setting.radius_m, air.constants.get("weathering_lambda_scale", 1.0)),
            air_epoch.seafloor_law(temperature_at, heat_at, floor, water_world.law, water_world.sealed, setting.gravity_m_s2, setting.radius_m),
            air_epoch.escape_law(loss_body, setting.gravity_m_s2, setting.radius_m, xuv_at, teq_at)]
    events = [air_epoch.late_event(pulses, air_history.FIRST_STEP_GYR)]
    ages = [0.0] + sorted({s.age_gyr for s in steps if s.age_gyr > 0.0})
    settle = air_epoch.saturation_settle(temperature_at, setting.gravity_m_s2, setting.radius_m)
    records = air_integrator.run(state, laws, ages, events=events, settle=settle)
    return records[-1].state, records
