"""GEN.2142: a body's clock starts when it is whole, not when its star is born (`physics/star_age.py`)."""

import types

import pytest

from planetgen.physics import disk_truncation, star_age


def _star(age, mass_kg=1.989e30):
    return types.SimpleNamespace(age=age, mass=mass_kg, stars=None, initial_mass_sol=1.0)


def test_a_rocky_planet_is_younger_than_its_star_by_the_disk_time_and_the_assembly():
    star = _star(4.6)
    planet = types.SimpleNamespace(star=star, body_type="r", is_moon=False)
    delay = star_age.formation_delay_yr(planet)
    assert delay == pytest.approx(disk_truncation.disk_time_yr(star) + star_age.ROCKY_ASSEMBLY_YR)
    assert star_age.of_body(planet, "a test") == pytest.approx(4.6 - delay / 1.0e9)


def test_a_giant_is_done_with_its_disk_and_a_moon_is_taken_as_a_rocky_planet():
    star = _star(4.6)
    giant = types.SimpleNamespace(star=star, body_type="g", is_moon=False)
    moon = types.SimpleNamespace(star=star, body_type="g", is_moon=True)
    assert star_age.formation_delay_yr(giant) == pytest.approx(disk_truncation.disk_time_yr(star))
    assert star_age.formation_delay_yr(moon) == pytest.approx(disk_truncation.disk_time_yr(star) + star_age.ROCKY_ASSEMBLY_YR)


def test_a_young_systems_planets_are_ten_to_sixty_percent_younger_than_the_star():
    star = _star(0.08)
    planet = types.SimpleNamespace(star=star, body_type="r", is_moon=False)
    share = star_age.of_body(planet, "a test") / 0.08
    assert 0.1 < share < 0.9


def test_a_body_older_clock_than_its_star_never_goes_to_zero():
    star = _star(0.01)
    planet = types.SimpleNamespace(star=star, body_type="r", is_moon=False)
    assert star_age.of_body(planet, "a test") == pytest.approx(star_age.MIN_BODY_AGE_GY)


def test_a_body_with_no_star_keeps_its_hosts_age_and_a_body_with_no_age_is_refused():
    host = types.SimpleNamespace(age=3.0)
    assert star_age.of_body(types.SimpleNamespace(star=host, body_type="r"), "a test") == 3.0
    with pytest.raises(ValueError):
        star_age.of_body(types.SimpleNamespace(star=None), "a test")
