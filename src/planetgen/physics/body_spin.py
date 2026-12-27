# planetgen/physics/body_spin.py

"""
The spin of a generated planet or moon under the torques on it (GEN.957)
========================================================================

`spin_torques` is the physics of the torques on a spinning body (the tide of the star it goes round, the tide of each moon, the thermal tide
of its air) and the flow of a spin under them; this module fills it from a body's stored fields and runs it for the age of the body's star:

* **Rheology.** A rocky body's `k2/Q` is `tidal_rheology.rock_response` at the semi-diurnal frequency of the tide it feels, so the torque depends
  on how fast the body turns (`spin_torques.rheology_dissipation`), with the mantle temperature, melt and viscosity of `interior_heat` (the
  temperature is `interior_heat.tide_temperature_k`, the same that sets the circularisation and the heat) and the solidus of its pressure. A
  gas giant keeps its fixed `k2` and `Q` (`tidal_heating`). An icy body's depends on what its water makes of it (`interior_heat.icy_regime`, GEN.1755, GEN.1756): the ice shell's own (`icy_tide`, GEN.960) where
  a shell sits on an ocean, solid ice's (`tidal_rheology.ice_response`) where the shell would be thicker than the body, and the rock's, with the air's thermal tide, where the surface is too warm for ice.
* **The star.** The first raiser is what the body goes round, a star for a planet and the planet for a moon, on the body's own orbit.
* **The air.** A rocky planet with an atmosphere feels the thermal tide of its star on it [R2606]: `spin_torques.ThermalTide` with the
  amplitude and relaxation time of the stored surface pressure and the starlight at the body's orbit. Where the thermal and gravitational tides
  balance away from synchronism the planet keeps a spin of its own (Venus, retrograde; the non-synchronous planets of the inner habitable zone).
* **The state.** The spin is carried from its birth spin until a synchronous state, a spin-orbit resonance whose window holds the orbit's
  eccentricity, or a balance of the tides catches it, or the age is up (`SpinResult`).

The moons of a planet act on its spin in the same sum (`torques_of` takes them) and move as they do (`moon_orbits`, GEN.959). Stand-ins: the
rows of `docs/design/research/gap-filling-plan.md` sections 6.14 (SP7 to SP10, now with a frequency-dependent torque), 6.23 and 6.24.
"""

import math

from planetgen.physics import constants, icy_tide, interior_heat, radiogenic, spin_torques, tidal_heating, tidal_spin
from planetgen.physics import eclipses, radiation_field, tide_sources


def planet_of(body):
    """The `spin_torques.Planet` of a body: its mass and radius with the moment of inertia of its kind."""
    return spin_torques.Planet(body.mass, body.radius * 1000.0, tidal_spin.moment_factor(body))


DESPIN_EPOCHS = 24
"""int: How many stretches of equal length a rocky body's age is cut into for its spin, each with the mantle temperature of its middle (`interior_heat.tide_temperature_at_k`): the
mantle cools through its melt in under a gigayear and the tide's `k2/Q` rises and falls by a factor of ten across it, so a stretch of 0.2 Gyr in 4.5 follows it (a numerical setting of
the spin's time step, derived: Mercury is caught in 3:2 at the same spin for 6 to 48 stretches, see `test_tidal_spin`)."""


def dissipation_of(body, planet, age_gy=None):
    """
    The `k2/Q` of `body` as a function of the tide's frequency, the callable `spin_torques.Torques` takes: a gas giant's or an icy body's fixed pair, and for rock the
    rheology at the mantle temperature with the viscosity it drew and the solidus and liquidus of the pressure in its mantle: that of `interior_heat.tide_temperature_k` (now)
    or, with `age_gy`, that of the mantle at that age after the body formed (`interior_heat.tide_temperature_at_k`).
    """
    if getattr(body, "body_type", None) == "g":
        return spin_torques.constant_dissipation(tidal_heating.GIANT_K2, tidal_heating.GIANT_TIDAL_Q)
    regime = interior_heat.icy_regime(body)
    if regime == interior_heat.SHELL:
        flux, top = interior_heat.icy_shell_flux_w_m2(body), interior_heat.icy_shell_top_k(body)
        return spin_torques.tabulate(lambda frequency: icy_tide.k2_over_q(planet.mass_kg, planet.radius_m, frequency, flux, top))
    if regime == interior_heat.FROZEN:
        # GEN.1755: frozen through, no ocean for the shell model to stand on: the body flexes as the ice of its own temperature does
        return spin_torques.tabulate(lambda frequency: interior_heat.frozen_response(body, frequency).k2_over_q)
    interior = interior_heat.interior_of(body)
    if interior is None or radiogenic.content_of(body) is None:
        raise interior_heat.InteriorHeatError("a rocky body's spin needs its stored content and mantle draws")
    mantle = interior_heat.mantle_of(body.mass, body.radius, radiogenic.rock_of(body))
    temperature_k = interior_heat.tide_temperature_k(body) if age_gy is None else interior_heat.tide_temperature_at_k(body, age_gy)
    return spin_torques.rheology_dissipation(planet, temperature_k, interior.eta0_pa_s,
                                             interior.activation_kj_mol * 1000.0, mantle.solidus_k, mantle.liquidus_k)


def starlight_w_m2(body):
    """The light the body gets, W/m2, averaged over its orbit (the circle of the same mean flux, `orbit_elements.flux_distance_au`): 0 with no star."""
    from planetgen.physics import orbit_elements
    star = getattr(body, "star", None)
    luminosity = getattr(star, "luminosity", None)
    if not luminosity or not body.distance:
        return 0.0
    distance_au = orbit_elements.flux_distance_au(body.distance, body.host_eccentricity if body.is_moon else body.eccentricity)
    return (luminosity / (4.0 * math.pi * (distance_au * constants.AU_TO_M) ** 2) + radiation_field.companion_light_w_m2(star, distance_au)) * eclipses.kept_share(eclipses.light_factor_of(body))     # GEN.1441, GEN.1484


def thermal_tide_of(body, star_raiser):
    """The `spin_torques.ThermalTide` of a rocky planet's air under its star, or `None` for a body with no air, a moon (it is held by its planet) or a body that
    is not rock."""
    if getattr(body, "body_type", None) != "t" or getattr(body, "is_moon", False) or interior_heat.icy_regime(body) != interior_heat.ROCK:      # an icy body with a shell or ice through it keeps none; one too warm for ice has the air's tide (GEN.1756)
        return None
    pressure_pa = getattr(body, "atmospheric_pressure", None)
    flux = starlight_w_m2(body)
    if not pressure_pa or pressure_pa <= 0.0 or flux <= 0.0:
        return None
    return spin_torques.ThermalTide(star_raiser, spin_torques.thermal_pressure_amplitude_pa(pressure_pa, flux),
                                    spin_torques.thermal_relaxation_rate(pressure_pa, flux))


def torques_of(body, host_mass_kg, semi_major_axis_m, moons=(), age_gy=None):
    """The `spin_torques.Torques` on `body`: the tide of what it orbits (first), the tide of each moon in `moons` (`spin_torques.Raiser`s), the tide of every other body of the system that pulls on it (`tide_sources.spin_raisers`, GEN.1502) and the thermal tide of its air."""
    planet = planet_of(body)
    star = spin_torques.Raiser(host_mass_kg, semi_major_axis_m, spin_torques.orbital_rate(host_mass_kg, semi_major_axis_m))
    return spin_torques.Torques(planet, (star, *moons, *tide_sources.spin_raisers(body)), dissipation_of(body, planet, age_gy), thermal_tide_of(body, star))


def evolve(body, host_mass_kg, semi_major_axis_m, spin_rate, age_s, eccentricity=0.0, moons=(), capture_units=spin_torques.ALWAYS_CAPTURED, start_age_s=0.0):
    """
    A body born spinning at `spin_rate` (rad/s) after `age_s` of the torques on it: the `spin_torques.SpinResult`, with the rate in rad/s (negative for a
    retrograde spin), the ratio of the spin to the orbital rate if a synchronous state or a resonance has caught it, and the kind of state.

    A rocky body's mantle cools through its melt over the age, and the tide it feels follows it (a young mantle near its melt flexes ten times as much as the cold one), so its age is run in
    `DESPIN_EPOCHS` stretches, each under the torques of the mantle of its middle (`start_age_s` is how long after the body formed the spin starts, for a run that goes on from a later
    state); the spin is carried from one to the next until a state catches it. A gas giant, an icy body and one with no mantle keep one torque for the whole age.
    """
    if getattr(body, "body_type", None) == "g" or interior_heat.icy_regime(body) != interior_heat.ROCK:
        return spin_torques.evolve(torques_of(body, host_mass_kg, semi_major_axis_m, moons), spin_rate, age_s, eccentricity, capture_units)
    rate, step_s = spin_rate, age_s / DESPIN_EPOCHS
    for epoch in range(DESPIN_EPOCHS):
        middle_gy = (start_age_s + (epoch + 0.5) * step_s) / constants.SECONDS_PER_GY
        found = spin_torques.evolve(torques_of(body, host_mass_kg, semi_major_axis_m, moons, middle_gy), rate, step_s, eccentricity, capture_units)
        if found.kind != "free":
            return found
        rate = found.rate
    return found
