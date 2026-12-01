# tests/test_oxygen_fugacity.py

"""GEN.498: one oxygen-fugacity scale, against the figures of the G3 research (docs/design/composition/body-composition-research.md section 15)."""

import pytest

from planetgen.physics import oxygen_fugacity as fo2

# T K: [R1951] iron-wustite log10 fO2 at 1 bar.
IW_1BAR = {1500: -11.621, 1800: -8.571, 2000: -7.054, 2200: -5.817}


@pytest.mark.parametrize("temperature", sorted(IW_1BAR))
def test_the_reference_iron_wustite_agrees_with_the_research_at_one_bar(temperature):
    assert fo2.iw_log_fo2(temperature) == pytest.approx(IW_1BAR[temperature], abs=0.002)


@pytest.mark.parametrize("temperature", [1500.0, 2000.0, 3000.0])
def test_the_two_iron_phases_join_to_within_the_fit_at_the_boundary(temperature):
    boundary = -18.64 + 0.04359 * temperature - 5.069e-6 * temperature ** 2
    assert abs(fo2.iw_log_fo2(temperature, boundary + 1e-6) - fo2.iw_log_fo2(temperature, boundary - 1e-6)) < 0.03


def test_delta_iw_and_log_fo2_are_inverses():
    assert fo2.delta_iw(fo2.log_fo2(-1.4, 1700.0, 3.0), 1700.0, 3.0) == pytest.approx(-1.4)


@pytest.mark.parametrize(
    "delta, fraction",
    [(-1.26, 0.014), (-0.64, 0.02), (0.45, 0.037), (1.00, 0.05), (2.28, 0.10), (3.68, 0.20), (5.66, 0.44)],
)
def test_melt_iron_matches_the_research_table(delta, fraction):
    assert fo2.fe3_fraction(delta) == pytest.approx(fraction, abs=0.0025, rel=0.03)


def test_a_bad_temperature_raises():
    with pytest.raises(ValueError):
        fo2.iw_log_fo2(-1.0)


def test_every_constant_set_has_a_source_row():
    assert all(len(row) == 4 and all(row) for row in fo2.SOURCES)
    assert {row[2] for row in fo2.SOURCES} <= {"VERIFIED", "DERIVED", "CROSS-CHECKED", "STAND-IN"}


def test_the_graphite_buffer_is_the_boudouard_gas_with_the_oxygen_that_graphite_and_carbon_dioxide_leave():
    """GEN.1920: carbon dioxide and monoxide in equilibrium with graphite at 1,590.3 K and 1,661 bar (the body of GEN.1919): about 72 percent monoxide and an oxygen fugacity ten orders of magnitude under the crust's buffer."""
    from planetgen.physics import species_thermo as thermo
    temperature, pressure = 1590.3, 1661.4
    log_fo2 = fo2.graphite_buffer_log_fo2(temperature, pressure)
    k_boudouard = 10.0 ** thermo.log10_k({"CO": 2, "C(gr)": -1, "CO2": -1}, temperature)
    co2 = 10.0 ** (log_fo2 + thermo.log10_k({"CO2": 1, "C(gr)": -1, "O2": -1}, temperature))      # fO2 K = pCO2 for C + O2 = CO2
    assert (pressure - co2) ** 2 / co2 == pytest.approx(k_boudouard, rel=1e-9)
    assert 0.6 < (pressure - co2) / pressure < 0.8
    assert log_fo2 == pytest.approx(-10.36, abs=0.05)
    assert fo2.delta_iw(log_fo2, temperature) < 1.0       # the crust's magnetite-hematite buffer sits at IW+9.1 to IW+10.8 (-1.5 to +0.2 log10 bar here)


def test_the_graphite_buffer_keeps_a_finite_answer_where_the_gas_is_nearly_all_monoxide():
    for temperature in (300.0, 735.0, 1590.3, 3000.0, 5000.0):
        for pressure in (1e-4, 1.0, 1661.4):
            assert fo2.graphite_buffer_log_fo2(temperature, pressure) < 0.0
