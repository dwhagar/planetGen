# tests/test_comet_ice_formation.py

"""GEN.1022, GEN.1904: the temperature a comet's ice formed at drives its N2, Ar, Kr and Xe, and its CO / H2O (`physics/comet_ice_formation.py`). 67P is the one reference comet; the other comets measured are tests, never inputs."""

import math
import random

import pytest

from planetgen.physics import comet_ice_budget as budget
from planetgen.physics import comet_ice_formation as ice
from planetgen.physics import comet_species as cs

K5_MU, K5_SIGMA = math.log10(0.025), 0.65         # row k5: the CO / H2O of the population of comets, in decades
SUN_W = 3.828e26


def latent_species_over_h2o(co_over_h2o, residuals=None, temperature=None, n_over_c=1.0, ar_over_c=1.0, s_over_c=1.0):
    """The chain row k7 draws, with the standard normals given: N2 and Ar about the temperature's value, Kr about the argon, Xe about the krypton."""
    z = {name: 0.0 for name in ice.LATENT_SPECIES}
    z.update(residuals or {})
    unknown = set(z) - set(ice.LATENT_SPECIES)
    if unknown:
        raise ValueError(sorted(unknown))
    n2 = ice.latent_log10("N2", co_over_h2o, temperature, n_over_c, ar_over_c, s_over_c) + ice.residual_dex("N2") * z["N2"]
    argon = ice.latent_log10("Ar", co_over_h2o, temperature, n_over_c, ar_over_c, s_over_c) + ice.residual_dex("Ar") * z["Ar"]
    krypton = ice.tie_log10("Kr", 10.0 ** argon, co_over_h2o, temperature, n_over_c, ar_over_c, s_over_c) + ice.residual_dex("Kr") * z["Kr"]
    xenon = ice.tie_log10("Xe", 10.0 ** krypton, co_over_h2o, temperature, n_over_c, ar_over_c, s_over_c) + ice.residual_dex("Xe") * z["Xe"]
    return {"N2": 10.0 ** n2, "Ar": 10.0 ** argon, "Kr": 10.0 ** krypton, "Xe": 10.0 ** xenon}


def _temperature_that_gives(value_at, target):
    """The temperature (K) at which a quantity falling with temperature has `target`, by bisection from 19 to 80 K."""
    low, high = 19.0, 80.0
    for _ in range(80):
        mid = 0.5 * (low + high)
        if value_at(mid) > target:
            low = mid
        else:
            high = mid
    return mid


def _population(count=4000, seed=1022):
    rng = random.Random(seed)
    comets = []
    for _ in range(count):
        co = 10.0 ** rng.gauss(K5_MU, K5_SIGMA)
        z = {name: rng.gauss(0.0, 1.0) for name in ice.LATENT_SPECIES}
        comets.append((co, latent_species_over_h2o(co, z)))
    return comets


def _correlation(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    covariance = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return covariance / math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))




def test_the_reference_comet_is_67p_at_its_own_temperature_and_nothing_else_is_an_input():
    at = ice.REFERENCE_TEMPERATURE_K
    n2 = 10.0 ** ice.latent_log10("N2", ice.REFERENCE_OVER_H2O["CO"], at)
    assert n2 == pytest.approx(ice.REFERENCE_OVER_H2O["N2"])
    assert 10.0 ** ice.latent_log10("Ar", 0.031, at) == pytest.approx(5.8e-6)
    kr = 10.0 ** ice.tie_log10("Kr", 5.8e-6, 0.031, at)
    xe = 10.0 ** ice.tie_log10("Xe", kr, 0.031, at)
    assert kr == pytest.approx(5.8e-6 * 0.089) and xe == pytest.approx(kr * 0.269)
    assert ice.formation_temperature_k(0.031) == pytest.approx(at)


@pytest.mark.parametrize("species", ("CO", "N2", "Ar", "Kr", "Xe"))
def test_a_colder_ice_holds_a_larger_share_up_to_all_of_it_at_the_pure_line(species):
    shares = [ice.held_share(species, t) for t in (80.0, 60.0, 47.5, 40.0, 30.0, 25.0)]
    assert shares == sorted(shares) and all(0.0 < s <= 1.0 for s in shares)
    assert ice.held_share(species, ice.pure_line_k(species)) == 1.0 and ice.held_share(species, 5.0) == 1.0


def test_the_pure_lines_are_the_registered_condensation_lines_and_the_noble_gases_share_one():
    from planetgen.physics import disk_condensation
    assert ice.pure_line_k("CO") == disk_condensation.LINES_K["CO"] and ice.pure_line_k("N2") == disk_condensation.LINES_K["N2"]
    assert ice.pure_line_k("Ar") == ice.pure_line_k("Kr") == ice.pure_line_k("Xe") == ice.PURE_NOBLE_LINE_K


def test_the_comets_measured_are_tests_each_implies_a_cold_ice_and_the_temperatures_agree():
    """
    Hale-Bopp (argon 8.7e-3 per water, CO / H2O 0.2), C/2016 R2 (N2 per CO 0.09) and Halley (CO / H2O 0.035) were never inputs. Each, run back through the share law, gives the temperature
    its ice formed at: Halley near 48 K (where the first law was anchored), the other three colder than 67P and within a few kelvin of one another (24 to 32 K, the disk 25 to 35 AU out).
    """
    argon = _temperature_that_gives(lambda t: ice.nebular_over_h2o("Ar") * ice.held_share("Ar", t), 8.7e-3)
    nitrogen = _temperature_that_gives(lambda t: ice.nebular_over_h2o("N2") / ice.nebular_over_h2o("CO") * ice.held_share("N2", t) / ice.held_share("CO", t), 0.09)
    carbon_monoxide = ice.formation_temperature_k(0.2)
    halley = ice.formation_temperature_k(0.035)
    assert 42.0 < halley < 52.0
    for t in (argon, nitrogen, carbon_monoxide):
        assert 22.0 < t < 34.0
    assert max(argon, nitrogen, carbon_monoxide) - min(argon, nitrogen, carbon_monoxide) < 9.0
    assert all(t < ice.REFERENCE_TEMPERATURE_K - 10.0 for t in (argon, nitrogen, carbon_monoxide))


def test_a_comet_of_the_cold_disk_is_argon_and_nitrogen_rich_the_way_hale_bopp_and_r2_are():
    value = latent_species_over_h2o(0.2, temperature=26.0)
    assert 2e-3 < value["Ar"] < 3e-2 and 0.06 < value["N2"] / 0.2 < 0.4
    warm = latent_species_over_h2o(0.031, temperature=48.0)
    assert value["Ar"] > 100.0 * warm["Ar"]


def test_the_disk_is_colder_round_a_dim_star_so_its_comets_are_richer_in_n2_and_argon():
    sun, dim = ice.disk_formation_temperature_k(10.0, SUN_W), ice.disk_formation_temperature_k(10.0, 0.1 * SUN_W)
    assert dim < sun and sun == pytest.approx(budget.disk_temperature_k(10.0, SUN_W))
    rich, poor = latent_species_over_h2o(0.025, temperature=dim), latent_species_over_h2o(0.025, temperature=sun)
    for species in ("N2", "Ar", "Kr", "Xe"):
        assert rich[species] > poor[species]


def test_the_temperature_a_caller_gives_replaces_the_one_the_co_implies():
    implied = ice.formation_temperature_k(0.05)
    assert latent_species_over_h2o(0.05) == latent_species_over_h2o(0.05, temperature=implied)
    assert latent_species_over_h2o(0.05, temperature=30.0)["Ar"] > latent_species_over_h2o(0.05)["Ar"]


def test_a_share_is_never_above_the_nebular_amount_and_the_ice_never_holds_more_than_there_is():
    for t in (6.0, 15.0, 21.0, 30.0):
        v = latent_species_over_h2o(0.5, temperature=t)
        assert v["Ar"] <= ice.nebular_over_h2o("Ar") * (1 + 1e-12)
        assert v["Kr"] <= ice.nebular_over_h2o("Kr") * (1 + 1e-12)
        assert v["Xe"] <= ice.nebular_over_h2o("Xe") * (1 + 1e-12)


def test_krypton_and_xenon_follow_the_comets_argon_and_the_residual_of_the_argon_carries():
    value = latent_species_over_h2o(0.07)
    moved = latent_species_over_h2o(0.07, {"Ar": 1.0})
    assert moved["Kr"] / value["Kr"] == pytest.approx(10 ** 0.4) and moved["Xe"] / value["Xe"] == pytest.approx(10 ** 0.4)


def test_a_residual_moves_only_its_own_species_by_its_width():
    base = latent_species_over_h2o(0.07)
    moved = latent_species_over_h2o(0.07, {"N2": 2.0})
    assert moved["N2"] / base["N2"] == pytest.approx(10 ** (2.0 * ice.RESIDUAL_DEX["N2"]))
    assert moved["Ar"] == base["Ar"]
    kr = latent_species_over_h2o(0.07, {"Kr": -1.0})
    assert kr["Kr"] / base["Kr"] == pytest.approx(10 ** -ice.NOBLE_TIE_DEX) and kr["Ar"] == base["Ar"]


def test_the_host_ratios_scale_the_species_they_belong_to():
    base = latent_species_over_h2o(0.07)
    assert latent_species_over_h2o(0.07, n_over_c=2.0)["N2"] == pytest.approx(2.0 * base["N2"])
    rich = latent_species_over_h2o(0.07, ar_over_c=3.0)
    assert rich["Ar"] == pytest.approx(3.0 * base["Ar"]) and rich["Kr"] == pytest.approx(3.0 * base["Kr"]) and rich["N2"] == base["N2"]


def test_the_species_rise_together_with_the_co_the_way_the_data_say():
    comets = _population()
    co = [math.log10(c) for c, _v in comets]
    for species in ("N2", "Ar", "Kr", "Xe"):
        assert _correlation(co, [math.log10(v[species]) for _c, v in comets]) > 0.7, species
    argon_poor_with_co = sum(1 for c, v in comets if c > 0.1 and v["Ar"] < 1e-5)
    argon_rich_without_co = sum(1 for c, v in comets if c < 0.025 and v["Ar"] > 1e-4)
    assert argon_rich_without_co / len(comets) < 0.01 and argon_poor_with_co / len(comets) < 0.01


def test_the_spread_across_comets_covers_67p_to_hale_bopp_for_argon_and_the_two_comets_for_n2():
    comets = _population()
    argon = sorted(v["Ar"] for _c, v in comets)
    assert argon[int(0.02 * len(argon))] < 1.5e-5 and argon[int(0.98 * len(argon))] > 5e-3        # 67P (5.8e-6) to Hale-Bopp (8.7e-3)
    n2_per_co = sorted(v["N2"] / c for c, v in comets)
    assert n2_per_co[int(0.05 * len(n2_per_co))] < 0.04 and n2_per_co[int(0.95 * len(n2_per_co))] > 0.07        # 67P 0.0287 to C/2016 R2 0.09


def test_the_co_of_the_comets_is_the_k5_draw_unchanged():
    """The latent is read off the CO / H2O, never drawn over it: the population's spread is the one k5 gives."""
    logs = [math.log10(c) for c, _v in _population()]
    mean = sum(logs) / len(logs)
    assert mean == pytest.approx(K5_MU, abs=0.03)
    assert math.sqrt(sum((x - mean) ** 2 for x in logs) / len(logs)) == pytest.approx(K5_SIGMA, abs=0.03)


def test_refusals():
    with pytest.raises(ValueError):
        ice.formation_temperature_k(0.0)
    with pytest.raises(ValueError):
        ice.latent_log10("OCS", 0.05)
    with pytest.raises(ValueError):
        ice.tie_log10("Ar", 1e-5, 0.05)
    with pytest.raises(ValueError):
        ice.tie_log10("Kr", 0.0, 0.05)
    with pytest.raises(ValueError):
        ice.residual_dex("O2")
    with pytest.raises(ValueError):
        ice.latent_log10("Ar", 0.05, ar_over_c=0.0)
    with pytest.raises(ValueError):
        ice.held_share("Ar", 0.0)
    with pytest.raises(ValueError):
        ice.pure_line_k("O2")


def test_the_share_of_argon_falls_between_three_and_six_decades_from_25_to_100_kelvin_the_way_bar_nuns_trapping_does():
    decades = math.log10(ice.held_share("Ar", 25.0) / ice.held_share("Ar", 100.0))
    assert 3.0 < decades < 6.0
    assert math.log10(ice.held_share("N2", 25.0) / ice.held_share("N2", 100.0)) > 2.0


def test_a_comet_with_hardly_any_co_formed_no_warmer_than_the_water_line():
    from planetgen.physics import disk_condensation
    assert ice.formation_temperature_k(1e-9) == disk_condensation.LINES_K["H2O"]
    assert ice.formation_temperature_k(1.0) == ice.pure_line_k("CO") or ice.formation_temperature_k(1.0) > ice.pure_line_k("CO")
