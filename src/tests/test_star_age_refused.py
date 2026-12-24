# tests/test_star_age_refused.py

"""
GEN.1956: no law takes an age for a body whose star has none. Thirteen places took `tuning.ROGUE_EARTH_REFERENCE_AGE_GY` (4.5 Gyr, one known system's age) in
silence; each now refuses, as the giant's heat did in GEN.1944 (`physics.star_age`). Every generated body carries its star's age (a body with no star, its host's).
"""

import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from planetgen import tuning
from planetgen.physics import giant_draw, ground_albedo, interior_heat, isotope_record, star_age, surface_air

PHYSICS = Path(__file__).resolve().parents[1] / "planetgen" / "physics"
AGELESS = [SimpleNamespace(), SimpleNamespace(age=None), SimpleNamespace(age=0.0)]


@pytest.mark.parametrize("star", AGELESS)
def test_a_star_with_no_age_is_refused(star):
    with pytest.raises(ValueError, match="needs the age of its star"):
        star_age.of_star(star, "a test")
    with pytest.raises(ValueError, match="needs the age of its star"):
        star_age.of_body(SimpleNamespace(star=star), "a test")


def test_a_body_with_no_star_is_refused_and_one_with_an_age_gives_it():
    with pytest.raises(ValueError):
        star_age.of_body(SimpleNamespace(), "a test")
    assert star_age.of_body(SimpleNamespace(star=SimpleNamespace(age=3)), "a test") == 3.0


@pytest.mark.parametrize("star", AGELESS)
def test_the_places_that_read_an_age_refuse_a_body_whose_star_has_none(star):
    body = SimpleNamespace(star=star, mass=1.0e24, radius=6000.0)
    if getattr(star, "age", None) is None:                                  # the isotope record reads a star of age 0 as a star at its birth
        with pytest.raises(ValueError, match="needs the age of its star"):
            isotope_record._age_gy(star)
    with pytest.raises(ValueError, match="needs the age of its star"):
        ground_albedo.surface_age_gy(body)
    with pytest.raises(ValueError, match="needs the age of its star"):
        giant_draw.own_flux_w_m2(body)
    with pytest.raises(ValueError, match="needs the age of its star"):
        interior_heat.heat_of(body)


def test_a_setting_cannot_be_made_with_no_age():
    with pytest.raises(TypeError):
        surface_air.Setting(gravity_m_s2=9.8, radius_m=6.4e6, mantle_kg=4.0e24, released_j=0.0, heat_flux_w_m2=0.06, ocean_cover=0.0, water_kg=0.0,
                            absorbed_flux_w_m2=240.0, released_at_seal_j=0.0, subject_of=None)


def test_no_law_takes_the_rogue_reference_age_for_a_missing_one():
    """The constant is the age scale of the rogue giant's cooling law (`rogue_surface`) and its definition; nowhere else may a missing age become it."""
    holders = sorted(path.name for path in PHYSICS.glob("*.py") if re.search(r"\bROGUE_EARTH_REFERENCE_AGE_GY\b", path.read_text(encoding="utf-8")))
    assert set(holders) <= {"rogue_surface.py", "star_age.py"}, holders      # GEN.1982: the rogue giant's heat reads the evolution grid, so `rogue_surface` may hold it or not
    everywhere = sorted(str(path.relative_to(PHYSICS.parent)) for path in PHYSICS.parent.rglob("*.py")
                        if path.name != "tuning.py" and re.search(r"\bROGUE_EARTH_REFERENCE_AGE_GY\b", path.read_text(encoding="utf-8")))
    assert [name for name in everywhere if not name.startswith("physics/")] == [], everywhere      # GEN.2046: the sheet no longer takes it for an interstellar body
    assert tuning.ROGUE_EARTH_REFERENCE_AGE_GY == 4.5
