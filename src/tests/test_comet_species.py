# tests/test_comet_species.py

"""GEN.1005, GEN.1021, GEN.1904, k7: the species few comets have measured. OCS, SO2 and O2 sit between the comets that did (`physics/comet_species.py`); N2, Ar, Kr and Xe follow the ice formation temperature (`comet_ice_formation`). The comets measured are the tests, never the inputs."""

import pytest

from planetgen.physics import comet_species as cs


def test_the_carbon_in_co_is_half_of_the_nebulas():
    assert cs.carbon_in_co_share() == pytest.approx(0.52, abs=0.01)


def test_o2_krypton_and_xenon_have_no_host_ratio():
    for species in ("O2", "Kr", "Xe"):
        with pytest.raises(ValueError):
            cs.nebular_per_co(species)


def test_every_species_of_row_k7_is_here():
    assert set(cs.SPECIES) == {"N2", "O2", "OCS", "SO2", "Ar", "Kr", "Xe"}


# --- GEN.1021: the brackets between the comets measured --------------------------------------------------------

BRACKET_SPECIES = ("OCS", "SO2", "O2")


@pytest.mark.parametrize("species", BRACKET_SPECIES)
def test_every_bracket_is_a_proper_range_above_zero(species):
    low, high = cs.bracket_over_h2o(species)
    assert 0.0 < low < high


@pytest.mark.parametrize("species, measured", [("SO2", 1.3e-3), ("OCS", 7e-4), ("O2", 3.8e-2), ("O2", 3.7e-2)])
def test_a_comet_measured_falls_inside_its_species_bracket(species, measured):
    """Tests against measurement, never inputs: 67P (SO2, OCS, O2), Halley (O2)."""
    low, high = cs.bracket_over_h2o(species)
    assert low <= measured <= high


def test_the_species_the_temperature_drives_have_no_bracket_any_more():
    for species in ("N2", "Ar", "Kr", "Xe"):
        with pytest.raises(ValueError):
            cs.bracket_over_h2o(species)
    assert not hasattr(cs, "N2_OVER_CO") and not hasattr(cs, "AR_OVER_H2O")


def test_the_noble_gas_ratios_of_67p_stay_for_the_reference_comet():
    assert cs.KR_OVER_AR == pytest.approx(0.089) and cs.XE_OVER_KR == pytest.approx(0.269)


def test_the_brackets_follow_the_hosts_sulfur_and_o2_follows_nothing():
    assert cs.bracket_over_h2o("SO2", s_over_c=0.5) == pytest.approx(tuple(0.5 * v for v in cs.bracket_over_h2o("SO2")))
    assert cs.bracket_over_h2o("OCS", n_over_c=9.0, ar_over_c=9.0) == cs.bracket_over_h2o("OCS")
    assert cs.bracket_over_h2o("O2", n_over_c=3.0, ar_over_c=3.0, s_over_c=3.0) == cs.bracket_over_h2o("O2")


@pytest.mark.parametrize("species", ("OCS", "SO2"))
def test_a_sulfur_species_never_holds_more_than_the_nebular_sulfur_of_its_host(species):
    for s_over_c in (0.1, 1.0, 5.0):
        low, high = cs.bracket_over_h2o(species, s_over_c=s_over_c)
        assert high <= cs.nebular_per_co(species, s_over_c=s_over_c) * cs.CO_OVER_H2O_MEDIAN * (1 + 1e-12)
        assert 0.0 < low < high


def test_a_host_ratio_that_is_not_above_zero_or_a_species_not_here_is_a_refusal_for_the_brackets_too():
    with pytest.raises(ValueError):
        cs.bracket_over_h2o("OCS", s_over_c=0.0)
    with pytest.raises(ValueError):
        cs.bracket_over_h2o("CH4")
