# tests/test_comet_ice_formation.py

"""
GEN.1022, GEN.1904: the temperature a comet's ice formed at drives its argon, krypton and xenon, and its CO/H2O drives its N2 (`physics/comet_ice_formation.py`).
No comet is an input. 67P, Hale-Bopp, C/2016 R2 and Halley are the tests, and `test_how_far_each_comet_measured_lands` prints every miss.
"""

import math
import random

import pytest

from planetgen.physics import comet_ice_budget as budget
from planetgen.physics import comet_ice_formation as ice
from planetgen.physics import comet_species as cs
from planetgen.physics import disk_condensation

K5_MU, K5_SIGMA = math.log10(0.025), 0.65         # row k5: the CO / H2O of the population of comets, in decades
SUN_W = 3.828e26

# What the comets measured hold per water (and per CO for N2 of C/2016 R2), the tests: 67P [R3835, R3834, R0109], Hale-Bopp [R4215], C/2016 R2 [R0836], Halley [R3836].
MEASURED = {
    "67P": {"co": 0.031, "N2": 8.9e-4, "Ar": 5.8e-6, "Kr": 4.9e-7, "Xe": 2.4e-7},
    "Hale-Bopp": {"co": 0.2, "Ar": 8.7e-3},
    "C/2016 R2": {"N2_per_co": 0.09},
    "Halley": {"co": 0.035},
}


def latent_species_over_h2o(co_over_h2o, residuals=None, temperature=None, n_over_c=1.0, ar_over_c=1.0):
    """The row k7 draws of N2, Ar, Kr and Xe per water, with the standard normals given."""
    z = {name: 0.0 for name in ice.LATENT_SPECIES}
    z.update(residuals or {})
    unknown = set(z) - set(ice.LATENT_SPECIES)
    if unknown:
        raise ValueError(sorted(unknown))
    return {name: 10.0 ** (ice.latent_log10(name, co_over_h2o, temperature, n_over_c, ar_over_c) + ice.residual_dex(name) * z[name]) for name in ice.LATENT_SPECIES}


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


def _dex(predicted, measured):
    return math.log10(predicted / measured)


def test_how_far_each_comet_measured_lands(capsys):
    """
    The comets are tests, never inputs: each one's CO/H2O gives its temperature (`formation_temperature_k`) and the law gives the rest; the miss, in decades, is printed and bounded. 67P's argon is
    the one that looks like a fit and is not independent: `HYDRATE_SLOPE_K` was set inside its range (15 to 35 kJ/mol) after seeing that argon wants about 19 to 21 kJ/mol.
    """
    misses = {}
    t67 = ice.formation_temperature_k(MEASURED["67P"]["co"])
    for species in ("N2", "Ar", "Kr", "Xe"):
        misses[f"67P {species}"] = _dex(10.0 ** ice.latent_log10(species, MEASURED["67P"]["co"]), MEASURED["67P"][species])
    hb = MEASURED["Hale-Bopp"]
    misses["Hale-Bopp Ar"] = _dex(10.0 ** ice.latent_log10("Ar", hb["co"]), hb["Ar"])
    misses["C/2016 R2 N2 per CO"] = _dex(ice.N2_PER_CO, MEASURED["C/2016 R2"]["N2_per_co"])
    halley_t = ice.formation_temperature_k(MEASURED["Halley"]["co"])
    with capsys.disabled():
        print()
        print("GEN.1904 how far the comets measured land (decades, predicted over measured):")
        for name, miss in misses.items():
            print(f"  {name:22s} {miss:+.2f}")
        print(f"  temperatures: 67P {t67:.1f} K, Hale-Bopp {ice.formation_temperature_k(hb['co']):.1f} K, Halley {halley_t:.1f} K")
    assert all(abs(miss) < 1.0 for miss in misses.values()), misses            # every comet lands within a decade
    assert abs(misses["67P Kr"]) < 0.5 and abs(misses["67P Xe"]) < 0.5 and abs(misses["67P N2"]) < 0.5


def test_the_temperatures_the_comets_imply_are_those_of_a_cold_water_ice():
    for co in (0.025, 0.031, 0.035, 0.2):
        assert 40.0 < ice.formation_temperature_k(co) < 60.0
    assert ice.formation_temperature_k(0.2) < ice.formation_temperature_k(0.031) < ice.formation_temperature_k(0.025)


def test_the_clathrate_lines_are_the_registered_condensation_lines_and_krypton_xenon_hold_the_cage_share_where_argon_does_not():
    # at 51 K the ice is above the argon line (48 K), below the krypton and xenon lines (53 and 69 K)
    cages = ice.cage_share()
    assert ice.noble_share("Kr", 51.0) == pytest.approx(cages) and ice.noble_share("Xe", 51.0) == pytest.approx(cages)
    assert ice.noble_share("Ar", 51.0) < 0.1 * cages
    assert ice.noble_share("Ar", disk_condensation.LINES_K["Ar"]) == pytest.approx(cages)
    assert ice.noble_share("Ar", 5.0) == 1.0 and ice.noble_share("Xe", 22.0) == 1.0


@pytest.mark.parametrize("species", ice.NOBLE_GASES)
def test_a_colder_ice_holds_a_larger_share_up_to_all_of_it_below_the_pure_line(species):
    shares = [ice.noble_share(species, t) for t in (150.0, 100.0, 70.0, 55.0, 48.0, 30.0, 22.0)]
    assert shares == sorted(shares) and all(0.0 < s <= 1.0 for s in shares)


def test_the_cages_take_no_more_than_the_water_has_and_the_guests_share_them():
    cages = ice.cage_share()
    assert cages == pytest.approx(ice.CAGE_PER_WATER / sum(ice.nebular_over_h2o(s) for s in ("CO", "N2", "Ar", "Kr", "Xe")))
    assert 0.05 < cages < 0.12
    assert ice.cage_share(n_over_c=4.0) < cages                    # a nitrogen-rich host has more guests for the same cages
    assert ice.cage_share(n_over_c=1e-6, ar_over_c=1e-6) <= 1.0


def test_co_is_trapped_in_amorphous_ice_with_the_7_5_percent_of_the_budget_at_the_co2_line_and_more_below():
    assert ice.co_share(budget.ICE_LINES_K["CO2"]) == pytest.approx(budget.TRAPPED_FRACTION)
    assert ice.co_share(30.0) > ice.co_share(budget.ICE_LINES_K["CO2"]) > ice.co_share(80.0)
    assert ice.co_share(budget.ICE_LINES_K["CO"]) == 1.0
    assert math.log10(ice.co_share(25.0 + 1e-9) / ice.co_share(100.0)) > 1.5 and ice.AMORPHOUS_SLOPE_K == pytest.approx(460.5, abs=0.1)


def test_the_co_over_h2o_and_the_temperature_are_one_law_read_both_ways():
    for co in (0.005, 0.025, 0.07, 0.2, 0.9):
        t = ice.formation_temperature_k(co)
        assert ice.co_share(t) * ice.nebular_over_h2o("CO") == pytest.approx(co, rel=1e-6) or t in (budget.ICE_LINES_K["CO"], disk_condensation.LINES_K["H2O"])
    assert ice.formation_temperature_k(1e-12) == disk_condensation.LINES_K["H2O"]
    assert ice.formation_temperature_k(5.0) == budget.ICE_LINES_K["CO"]


def test_n2_follows_the_co_by_one_number_for_the_population_not_the_value_of_a_comet():
    per_co = 10.0 ** ice.latent_log10("N2", 0.07) / 0.07
    assert per_co == pytest.approx(ice.N2_PER_CO) == pytest.approx(math.sqrt(0.0287 * 0.09))
    assert 10.0 ** ice.latent_log10("N2", 0.2) == pytest.approx(4.0 * 10.0 ** ice.latent_log10("N2", 0.05))
    assert ice.latent_log10("N2", 0.07, n_over_c=2.0) == pytest.approx(ice.latent_log10("N2", 0.07) + math.log10(2.0))


def test_the_disk_is_colder_round_a_dim_star_so_its_comets_are_richer_in_argon_and_xenon():
    sun_line, dim_line = budget.SUN_SNOW_LINE_AU, budget.condensate_shares.ice_line_au(0.1 * SUN_W, "H2O")          # the dim star's snow line is nearer in
    sun, dim = ice.disk_formation_temperature_k(10.0, sun_line), ice.disk_formation_temperature_k(10.0, dim_line)
    assert dim < sun and sun == pytest.approx(budget.disk_temperature_k(10.0, sun_line))
    rich, poor = latent_species_over_h2o(0.025, temperature=dim), latent_species_over_h2o(0.025, temperature=sun + 20.0)
    assert rich["Ar"] > 10.0 * poor["Ar"] and rich["Kr"] >= poor["Kr"] and rich["Xe"] >= poor["Xe"]


def test_the_temperature_a_caller_gives_replaces_the_one_the_co_implies():
    implied = ice.formation_temperature_k(0.05)
    assert latent_species_over_h2o(0.05) == latent_species_over_h2o(0.05, temperature=implied)
    assert latent_species_over_h2o(0.05, temperature=30.0)["Ar"] > latent_species_over_h2o(0.05)["Ar"]


def test_a_noble_gas_never_holds_more_than_the_nebula_has():
    for t in (6.0, 15.0, 21.0, 30.0, 60.0):
        v = latent_species_over_h2o(0.5, temperature=t)
        for species in ice.NOBLE_GASES:
            assert v[species] <= ice.nebular_over_h2o(species) * (1 + 1e-12)


def test_a_residual_moves_only_its_own_species_by_its_width():
    base = latent_species_over_h2o(0.07)
    for species in ice.LATENT_SPECIES:
        moved = latent_species_over_h2o(0.07, {species: 2.0})
        assert moved[species] / base[species] == pytest.approx(10 ** (2.0 * ice.RESIDUAL_DEX[species]))
        assert all(moved[other] == base[other] for other in ice.LATENT_SPECIES if other != species)


def test_the_host_ratios_scale_the_species_they_belong_to():
    base = latent_species_over_h2o(0.07)
    assert latent_species_over_h2o(0.07, n_over_c=2.0)["N2"] == pytest.approx(2.0 * base["N2"])
    rich = latent_species_over_h2o(0.07, ar_over_c=3.0)
    assert rich["N2"] == base["N2"] and rich["Ar"] > base["Ar"]


def test_the_noble_gases_and_n2_rise_with_the_co_the_way_the_data_say():
    comets = _population()
    co = [math.log10(c) for c, _v in comets]
    assert _correlation(co, [math.log10(v["N2"]) for _c, v in comets]) > 0.9
    assert _correlation(co, [math.log10(v["Ar"]) for _c, v in comets]) > 0.7
    argon_poor_with_co = sum(1 for c, v in comets if c > 0.1 and v["Ar"] < 1e-5)
    argon_rich_without_co = sum(1 for c, v in comets if c < 0.025 and v["Ar"] > 1e-4)
    assert argon_rich_without_co / len(comets) < 0.05 and argon_poor_with_co / len(comets) < 0.05


def test_the_spread_across_comets_covers_the_comets_measured_for_argon_and_n2():
    comets = _population()
    argon = sorted(v["Ar"] for _c, v in comets)
    assert argon[int(0.05 * len(argon))] < 1.5e-5 and argon[int(0.95 * len(argon))] > 1e-3
    n2_per_co = sorted(v["N2"] / c for c, v in comets)
    assert n2_per_co[int(0.05 * len(n2_per_co))] < 0.04 and n2_per_co[int(0.95 * len(n2_per_co))] > 0.07


def test_the_co_of_the_comets_is_the_k5_draw_unchanged():
    """The latent is read off the CO / H2O, never drawn over it: the population's spread is the one k5 gives."""
    logs = [math.log10(c) for c, _v in _population()]
    mean = sum(logs) / len(logs)
    assert mean == pytest.approx(K5_MU, abs=0.03)
    assert math.sqrt(sum((x - mean) ** 2 for x in logs) / len(logs)) == pytest.approx(K5_SIGMA, abs=0.03)


def test_nothing_of_a_comet_is_in_the_module():
    """No 67P, Hale-Bopp, C/2016 R2 or Halley value is a constant here but N2 per CO, a statistic of two comets that measured it."""
    assert not hasattr(ice, "REFERENCE_OVER_H2O") and not hasattr(ice, "REFERENCE_TEMPERATURE_K") and not hasattr(ice, "tie_log10")
    assert not hasattr(cs, "KR_OVER_AR") and not hasattr(cs, "XE_OVER_KR")


def test_refusals():
    with pytest.raises(ValueError):
        ice.formation_temperature_k(0.0)
    with pytest.raises(ValueError):
        ice.latent_log10("OCS", 0.05)
    with pytest.raises(ValueError):
        ice.latent_log10("Ar", 0.0)
    with pytest.raises(ValueError):
        ice.latent_log10("N2", 0.05, n_over_c=0.0)
    with pytest.raises(ValueError):
        ice.residual_dex("O2")
    with pytest.raises(ValueError):
        ice.noble_share("N2", 30.0)
    with pytest.raises(ValueError):
        ice.noble_share("Ar", 0.0)
    with pytest.raises(ValueError):
        ice.co_share(-1.0)
    with pytest.raises(ValueError):
        ice.nebular_over_h2o("O2")
