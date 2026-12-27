# tests/test_flame_limit.py

"""GEN.2242 (epoch-stepped air, slice E6): the flame-temperature limit of oxygen for any diluent (`physics/flame_limit.py`)."""

import pytest

from planetgen.physics import flame_limit as flame, mixture_oxygen

NITROGEN, ARGON = {"N2": 1.0}, {"Ar": 1.0}


def test_the_flame_is_hotter_with_more_oxygen_and_hotter_in_a_diluent_of_lower_heat_capacity():
    assert flame.flame_temperature_k(0.1, NITROGEN) < flame.flame_temperature_k(0.21, NITROGEN) < flame.flame_temperature_k(0.35, NITROGEN)
    assert flame.flame_temperature_k(0.21, ARGON) > flame.flame_temperature_k(0.21, NITROGEN) + 300
    assert flame.flame_temperature_k(0.21, {"CO2": 1.0}) < flame.flame_temperature_k(0.21, NITROGEN)
    assert flame.flame_temperature_k(0.0, NITROGEN) == pytest.approx(flame.AMBIENT_K, abs=0.01)


def test_the_cap_for_a_nitrogen_air_is_the_cap_the_present_path_holds_and_an_argon_air_has_less_oxygen_room():
    nitrogen = flame.oxygen_cap_pa({"N2": 65000.0})
    assert nitrogen == pytest.approx(mixture_oxygen.BIOTIC_O2_PRESSURE_MAX_PA, rel=0.01)
    argon = flame.oxygen_cap_pa({"Ar": 65000.0})
    assert argon < 0.8 * nitrogen, "monatomic argon holds less heat, so the same flame temperature comes with less oxygen"
    assert flame.oxygen_cap_pa({"CO2": 65000.0}) > nitrogen
    assert flame.oxygen_cap_pa({}) == 0.0


def test_the_lowest_oxygen_that_burns_is_lower_in_argon_than_in_nitrogen_and_in_the_range_measured_for_fuels():
    lean_nitrogen, lean_argon = flame.lean_limit_share(NITROGEN), flame.lean_limit_share(ARGON)
    assert lean_argon < lean_nitrogen
    assert 0.10 < lean_nitrogen < 0.20, "polymers and wood stop burning between 14 and 20 percent oxygen in nitrogen (limiting oxygen index): a check, not an input"
    assert lean_nitrogen < flame.oxygen_cap_share(NITROGEN)


def test_a_mixed_diluent_lies_between_its_parts():
    mixed = flame.oxygen_cap_share({"N2": 0.5, "Ar": 0.5})
    assert flame.oxygen_cap_share(ARGON) < mixed < flame.oxygen_cap_share(NITROGEN)
