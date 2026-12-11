"""
The depth at which a giant's hydrogen turns metallic (GEN.1935).

`Planet.gas_giant_depth` gave the depth of the 1 Mbar level by the isothermal law `H ln(P_t / P)` beside a temperature from the dry adiabat: 13 times too shallow
for a Jupiter, and a level of liquid metal for ice giants whose interior has none. The level is now the one of the body's own stored interior.
"""

import math

import pytest

from planetgen.describe import build
from planetgen.generation.config import SystemConfig
from planetgen.generation.planet import Planet
from planetgen.generation.star import Star
from planetgen.physics import constants, giant_interior
from planetgen.util import draw


@pytest.fixture(scope="module")
def star():
    config = SystemConfig()
    config.STAR_TYPE = "G2V"
    with draw.bound("gas-giant-depth-star"):
        return Star(config)


def giant(star, mass_earth, seed):
    with draw.bound(f"gas-giant-depth:{seed}"):
        return Planet(star.system_config, star, star.habitable_zone, star.habitable_zone[1] * 3.0, mass=mass_earth * constants.EARTH_MASS_TO_KG, moon_count=0)


def text_of(sentences):
    return " ".join(str(part) for sentence in sentences for part in (sentence if isinstance(sentence, (list, tuple)) else [sentence]))


def test_a_gas_giant_reads_the_level_from_its_own_interior(star):
    planet = giant(star, 318.0, 1)
    assert planet.body_type == "g"
    interior = giant_interior.interior_of(planet)
    molecular = interior.layer("molecular_envelope")
    assert interior.layers[1].state == "metallic_fluid"
    depth = planet.gas_giant_depth()
    assert depth["transition_depth_km"] == pytest.approx(planet.radius * (1.0 - molecular.bottom_radius_fraction), rel=1e-12)
    # the molecular envelope of a Jupiter-mass giant is a tenth to a third of its radius deep, thousands of kilometers, not the few hundred of the isothermal law
    assert 0.05 * planet.radius < depth["transition_depth_km"] < 0.4 * planet.radius
    isothermal_km = planet.scale_height * math.log(constants.HYDROGEN_METALLIZATION_PRESSURE_PA / planet.atmospheric_pressure)
    assert depth["transition_depth_km"] > 5.0 * isothermal_km
    exponent = (constants.ADIABATIC_INDEX_H2_HE - 1.0) / constants.ADIABATIC_INDEX_H2_HE
    pressure_pa = planet.metallization_pressure_gpa * 1e9
    assert molecular.bottom_pressure_gpa == pytest.approx(planet.metallization_pressure_gpa, rel=1e-6)
    assert depth["transition_temperature_k"] == pytest.approx(planet.surface_temperature * (pressure_pa / planet.atmospheric_pressure) ** exponent, rel=1e-9)
    # the pressure at the center is the one of the deepest stored layer, the number the interior's own sentences give
    assert depth["core_pressure_pa"] == pytest.approx(interior.layers[-1].bottom_pressure_gpa * 1e9, rel=1e-12)
    assert depth["core_pressure_pa"] > depth["transition_temperature_k"] and depth["core_pressure_pa"] > pressure_pa


def test_an_ice_giant_has_no_metallic_level_and_no_sentence_for_one(star):
    planet = giant(star, 15.0, 2)
    interior = giant_interior.interior_of(planet)
    assert planet.body_type == "g" and interior is not None
    assert not any(layer.state == "metallic_fluid" for layer in interior.layers)
    depth = planet.gas_giant_depth()
    assert depth["transition_depth_km"] is None and depth["transition_temperature_k"] is None
    assert math.isfinite(depth["depth_km"]) and depth["doubling_km"] > 0.0 and depth["core_pressure_pa"] > 0.0
    sentences = build._gas_giant_depth_sentences(planet)
    assert len(sentences) == 2
    assert "liquid metal" not in repr(sentences)
    assert all("liquid metallic" not in line for line in planet._gas_giant_pressure_depth_text())


def test_the_sentences_of_a_gas_giant_state_its_own_level(star):
    planet = giant(star, 318.0, 1)
    sentences = build._gas_giant_depth_sentences(planet)
    assert len(sentences) == 3 and "liquid metal" in repr(sentences[1])
    assert len(planet._gas_giant_pressure_depth_text()) == 3


def test_a_giant_with_no_stored_interior_follows_the_adiabat_for_depth_and_temperature(star):
    planet = giant(star, 318.0, 1)
    giant_interior.clear(planet)
    depth = planet.gas_giant_depth()
    exponent = (constants.ADIABATIC_INDEX_H2_HE - 1.0) / constants.ADIABATIC_INDEX_H2_HE
    ratio = constants.HYDROGEN_METALLIZATION_PRESSURE_PA / planet.atmospheric_pressure
    assert depth["transition_depth_km"] == pytest.approx(planet.scale_height / exponent * (ratio ** exponent - 1.0), rel=1e-12)
    assert depth["transition_temperature_k"] == pytest.approx(planet.surface_temperature * ratio ** exponent, rel=1e-12)
    # the temperature at the level is the one the depth's own lapse gives: T = T_0 (1 + k z / H_0)
    assert depth["transition_temperature_k"] == pytest.approx(planet.surface_temperature * (1.0 + exponent * depth["transition_depth_km"] / planet.scale_height), rel=1e-9)
    assert depth["transition_depth_km"] > 10.0 * planet.scale_height * math.log(ratio)
    assert depth["core_pressure_pa"] == pytest.approx(math.pi * constants.G * planet.mass ** 2 / (8.0 * (planet.radius * 1000.0) ** 4), rel=1e-12)


def test_a_body_with_no_air_numbers_has_no_depth(star):
    planet = giant(star, 318.0, 1)
    planet.scale_height = None
    assert planet.gas_giant_depth() is None
    assert build._gas_giant_depth_sentences(planet) == []
