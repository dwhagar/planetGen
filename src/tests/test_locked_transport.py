"""
GEN.2038: the heat the air and the sea carry across a world that keeps one face to its star is the scaling of [R2434] (Koll 2022) with the sea's transport of [R5406] (Hu and Yang
2014), where the share was `column / (column + 0.1)` of the air's pressure over gravity alone.
"""

import pytest

from planetgen.physics import constants, regional_temperature as rt

EARTH_RADIUS_M = constants.EARTH_RADIUS_M
N2 = 296.8            # J/(kg K), the nitrogen air of the paper's three planets


@pytest.mark.parametrize("name, radius_earths, gravity, paper_k", [("TRAPPIST-1b", 1.12, 7.95, 1.2), ("GJ 1132b", 1.16, 11.8, 1.9), ("LHS 3844b", 1.32, 12.9, 2.3)])
def test_the_planets_part_of_the_scaling_is_the_papers_own_k(name, radius_earths, gravity, paper_k):
    """[R2434] section 3.2 prints `k` for its three planets with a nitrogen air (Table 1: radius, gravity); the closed form of its equation 9 gives them, to its two figures."""
    assert rt.locked_k(gravity, radius_earths * EARTH_RADIUS_M, N2) == pytest.approx(paper_k, abs=0.06)


def _share(pressure_bar=1.0, greenhouse=0.64, equilibrium_k=255.0, sea=0.0, gravity=9.8):
    return rt.locked_transport_share(pressure_bar * constants.BAR_PA, gravity, equilibrium_k, greenhouse, sea)


def test_the_limits_are_the_papers_a_bare_rock_and_a_uniform_world():
    assert _share(pressure_bar=0.0) == 0.0 and _share(greenhouse=0.0) == 0.0         # no air, or none that absorbs: the bare rock's f = 2/3
    assert _share(pressure_bar=1.0e5, greenhouse=100.0) == pytest.approx(1.0, abs=1e-6)       # a thick, opaque air: uniform, f = 1/4
    assert _share(pressure_bar=0.006, greenhouse=0.02, equilibrium_k=210.0, gravity=3.7) < 0.05          # Mars's air


def test_the_share_rises_with_pressure_and_with_opacity_and_falls_with_the_equilibrium_temperature():
    """[R2434] equation 10: the share is X / (k + X) with X rising as p^(2/3) and tau_LW and falling as T_eq^(4/3), so a hotter planet redistributes less at the same air."""
    base = _share()
    assert _share(pressure_bar=2.0) > base and _share(greenhouse=1.28) > base and _share(equilibrium_k=400.0) < base
    x = rt.locked_tau_lw(0.64) * (255.0 / 600.0) ** (-4.0 / 3.0)
    assert base == pytest.approx(x / (rt.locked_k(9.8, EARTH_RADIUS_M, rt.LOCKED_DEFAULT_GAS_CONSTANT_J_KG_K) + x), rel=1e-12)
    assert rt.locked_tau_lw(rt.LOCKED_GREENHOUSE_EARTH) == pytest.approx(rt.LOCKED_TAU_EARTH, rel=1e-12)


def test_earths_air_on_a_locked_world_carries_less_than_the_pressure_only_share_gave_it():
    """The finding of the item: at Earth's pressure and greenhouse and an equilibrium temperature of 255 K the share is 0.835 where `column / (column + 0.1)` gave 0.909."""
    assert _share() == pytest.approx(0.835, abs=0.005)


def test_the_sea_adds_its_transport_as_a_conductance_and_a_dry_world_is_the_airs_alone():
    """[R5406]: the ocean carries 0.37 of the day to night heat of an all-sea world at the lowest carbon dioxide they ran; the transports add as conductances toward the world's mean."""
    air = _share()
    assert _share(sea=0.0) == air
    full = _share(sea=1.0)
    assert full > _share(sea=0.5) > air
    conductance = air / (1.0 - air)
    assert full / (1.0 - full) == pytest.approx(conductance / (1.0 - rt.OCEAN_TRANSPORT_SHARE), rel=1e-12)       # the ocean carries 0.37 of the whole transport
    assert _share(sea=1.5) == full and _share(sea=-1.0) == air                                                      # a share of the surface, kept to 0 to 1


def test_a_body_that_stores_its_scale_height_and_radius_has_its_own_k():
    """The air's gas constant is `H g / T` and the radius is the stored one: a hydrogen air (a quarter of the gas constant of nitrogen's mass) moves heat better than a nitrogen one at the same
    pressure, which the paper names (`k` falls with the mean molecular weight)."""
    gravity = 9.8
    nitrogen = rt.locked_transport_share(1.0e5, gravity, 255.0, 0.64, 0.0, EARTH_RADIUS_M, 297.0)
    hydrogen = rt.locked_transport_share(1.0e5, gravity, 255.0, 0.64, 0.0, EARTH_RADIUS_M, 4157.0)
    assert hydrogen > nitrogen
    values = dict(surface_temperature_k=288.0, atmospheric_pressure_pa=1.0e5, gravity_g=1.0, greenhouse_factor=0.64, radius_km=6371.0,
                  scale_height_km=297.0 * 288.0 / constants.EARTH_GRAVITY / 1000.0)
    taken = constants.STEFAN_BOLTZMANN_CONSTANT * 288.0 ** 4 / 1.64
    expected = rt.locked_transport_share(1.0e5, constants.EARTH_GRAVITY, (taken / constants.STEFAN_BOLTZMANN_CONSTANT) ** 0.25, 0.64, 0.0, EARTH_RADIUS_M, 297.0)
    assert rt.locked_share_of_values(values) == pytest.approx(expected, rel=1e-12)
