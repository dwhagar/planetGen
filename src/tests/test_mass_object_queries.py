"""The questions every mass answers (GEN.2186, GEN.2184): where it is at a time without moving, its mass, Hill radius, Roche limit and the point of mass it is."""

import math

import pytest

from planetgen.generation.mass_object import GravitySource, MassObject
from planetgen.physics import constants, relations

MU = (2.0 * math.pi) ** 2      # AU^3/yr^2: a circle of 1 AU takes one year
HOST_KG = MU * constants.AU_M ** 3 / constants.SECONDS_PER_YEAR ** 2 / constants.G


class _Body(MassObject):
    FIELD_UNITS = {"mass": "kg", "radius": "km"}
    SERIALIZABLE_FIELDS = ["mass", "radius"]

    def __init__(self, mass_kg, radius_km):
        self.mass, self.radius = mass_kg, radius_km

    def orbit_mu_au3_per_year2(self):
        return MU


def _on_circle(au=1.0, mass_kg=5.97e24, radius_km=6371.0):
    body = _Body(mass_kg, radius_km)
    speed_kms = math.sqrt(MU / au) / (constants.SECONDS_PER_YEAR / constants.AU_M) / 1000.0      # circular speed, km/s
    body.set_position_au(au, 0.0, 0.0)
    body.set_velocity_kms(0.0, speed_kms, 0.0)
    return body


def test_position_at_answers_without_moving_the_body():
    body = _on_circle()
    quarter = constants.SECONDS_PER_YEAR / 4.0
    x, y, z = body.position_at(quarter)
    assert (x, y, z) == pytest.approx((0.0, 1.0, 0.0), abs=1e-6)
    assert body.spatial.get_coordinates("system", "cartesian") == pytest.approx((1.0, 0.0, 0.0))


def test_position_at_agrees_with_advance():
    body = _on_circle()
    seconds = 0.37 * constants.SECONDS_PER_YEAR
    asked = body.position_at(seconds)
    body.advance(seconds)
    assert body.spatial.get_coordinates("system", "cartesian") == pytest.approx(asked, abs=1e-12)


def test_position_at_of_a_body_with_no_state_is_a_value_error():
    with pytest.raises(ValueError):
        _Body(1.0e20, 100.0).position_at(1.0)


def test_the_mass_and_the_primarys_mass_come_from_the_body_and_its_pull():
    body = _on_circle()
    assert body.mass_at(123.0) == pytest.approx(5.97e24)
    assert body._primary_mass_kg() == pytest.approx(HOST_KG, rel=1e-9)


def test_the_hill_radius_is_the_one_formula_at_the_axis_or_the_pericenter():
    body = _on_circle(au=1.0)
    expected = relations.hill_radius(constants.AU_M, 5.97e24, HOST_KG)
    assert body.hill_radius_m() == pytest.approx(expected, rel=1e-9)
    assert body.hill_radius_m(pericenter=True) == pytest.approx(expected, rel=1e-9)       # a circle: the two agree
    eccentric = _on_circle(au=1.0)
    eccentric.set_velocity_kms(0.0, 0.8 * math.sqrt(MU) / (constants.SECONDS_PER_YEAR / constants.AU_M) / 1000.0, 0.0)
    assert eccentric.hill_radius_m(pericenter=True) < eccentric.hill_radius_m()


def test_a_body_on_an_open_orbit_has_no_hill_radius():
    body = _on_circle()
    body.set_velocity_kms(0.0, 60.0, 0.0)
    with pytest.raises(ValueError):
        body.hill_radius_m()


def test_the_roche_limit_is_the_one_fluid_function():
    body = _on_circle(radius_km=6371.0)
    radius_m = 6.371e6
    density = 5.97e24 / (4.0 / 3.0 * math.pi * radius_m ** 3)
    assert body.roche_limit_m(3000.0) == pytest.approx(relations.roche_limit(radius_m, density, 3000.0), rel=1e-12)


def test_a_body_is_a_point_of_mass_with_its_state():
    body = _on_circle()
    source = body.gravity_source()
    assert isinstance(source, GravitySource)
    assert source.mass_kg == pytest.approx(5.97e24)
    assert source.position_au == pytest.approx((1.0, 0.0, 0.0))
    assert source.velocity_au_yr[1] == pytest.approx(math.sqrt(MU), rel=1e-6)
    assert _Body(1.0, 1.0).gravity_source() is None
