# tests/test_greenhouse_validation.py

"""GEN.1854: the greenhouse table is measured live on the validation airs kept in the repository (`tests/fixtures/greenhouse_validation.json.gz`: airs of the generator the radiative-convective model solved, seeds 5000 to 5060 of 11-26,
and the hydrogen envelope and giant airs), so that its accuracy on today's airs cannot drift unseen again: the table of GEN.1796 had, and read 1.75 percent (clear cool airs) and 2.5 percent (all) on them while its summary said 1 and 2.
The summary test of `test_greenhouse_table.py` reads what the file states; this one reads what the table does."""

import gzip
import json
import os

import numpy as np
import pytest

from planetgen.physics import gases, greenhouse_table as gt

FIXTURE = os.path.join(os.path.dirname(__file__), "fixtures", "greenhouse_validation.json.gz")
HYDROGEN_RICH_SHARE = 0.1
"""float: The hydrogen share from which an air is stated apart (`fit_greenhouse_table.HYDROGEN_RICH_SHARE`)."""
COOL_K = 300.0
CLEAR_MEDIAN = 0.0105
"""float: The median relative error the clear cool airs may reach (the file before the refit of GEN.1854 read 0.0175 on them)."""


@pytest.fixture(scope="module")
def errors():
    with gzip.open(FIXTURE, "rt", encoding="utf-8") as handle:
        data = json.load(handle)

    def read(rows):
        model = np.array([row["model_k"] for row in rows])
        table = np.array([gt.warming(row["partials"], row["gravity"], row["flux"], row["aloft_share"], row["aloft_pressure_pa"]).surface_temperature_k for row in rows])
        return np.abs(table / model - 1.0), np.abs(table - model), model

    rows = [row for row in data["validation"] if row["partials"].get("H2", 0.0) / sum(row["partials"].values()) < HYDROGEN_RICH_SHARE]
    relative, kelvin, model = read(rows)
    classes = np.array([row["class"] for row in rows])
    envelope_relative, _kelvin, _model = read(data["envelope"])
    return {"relative": relative, "kelvin": kelvin, "model": model, "classes": classes, "envelope": envelope_relative}


def test_the_table_reads_the_airs_of_the_generator_within_what_the_file_states(errors):
    assert len(errors["relative"]) >= 1500 and len(errors["envelope"]) >= 300
    cool = errors["model"] < COOL_K
    assert cool.sum() >= 500
    assert np.percentile(errors["relative"][cool], 50) < 0.02
    assert np.percentile(errors["relative"], 50) < 0.02
    clear = cool & (errors["classes"] == "clear")
    assert clear.sum() >= 200
    assert np.percentile(errors["relative"][clear], 50) < CLEAR_MEDIAN
    assert np.percentile(errors["relative"][clear], 90) < 0.10
    assert np.percentile(errors["kelvin"][clear], 99) < 50.0
    for name in ("haze", "other_infrared_gases"):
        chosen = cool & (errors["classes"] == name)
        assert np.percentile(errors["relative"][chosen], 50) < 0.06, name
        assert np.percentile(errors["relative"][chosen], 90) < 0.30, name


def test_the_table_reads_the_hydrogen_envelopes_and_giants_within_what_the_file_states(errors):
    assert np.percentile(errors["envelope"], 50) < 0.05
    assert np.percentile(errors["envelope"], 90) < 0.20
    assert np.percentile(errors["envelope"], 99) < 0.40


DOUBLING_TOLERANCE = 0.01
"""float: How far twice the infrared-active gases may sit under the air as it is (`test_radiation_sweep.DOUBLING_TOLERANCE`; the rule is the same, the airs are kept)."""
THICK_BOUNDS = {"ocsxv": (0.05, 0.30), "coxv": (0.075, 0.40), "hotdv": (0.17, 0.55)}
"""dict: GEN.1894: `(median, 90th percentile)` of the relative error the table may reach on each set of thick airs the radiative-convective model solved and the fit never saw. `ocsxv` the airs of
3 bar and more with carbonyl sulfide (1 part in a thousand and more), `coxv` those with carbon monoxide (5 percent and more), `hotdv` the dense hot ones (10 bar and more, over 500 W/m2 absorbed). The table
read 8.4, 9.4 and 18.3 percent (medians) on them before the refit of GEN.1894, and reads 4.3, 6.5 and 15.7 now (90th percentiles 39.5, 64.5 and 51.0 before, 26, 37 and 51 now); the hot dense airs stay the table's weakest corner (the model does not converge above 100 MPa
and the fit has about 160 of them), which the bound for `hotdv` says. Source tier T9 (a test tolerance)."""
DIP_AIR = ({"CO2": 3097.747e3, "SO2": 192.253e3, "N2": 258.527e3, "OCS": 55.049e3, "Ar": 33.606e3, "CS2": 0.031e3, "CO": 0.018e3}, 14.2, 49.9)
"""tuple: GEN.1894: the air at which the table cooled the ground for twice the infrared-active gases, on the radiation sweep of Train 65 (a class W world of 3.1 MPa carbon dioxide, 55 kPa carbonyl sulfide, 1.45 g,
49.9 W/m2 absorbed), `(partials in Pa, gravity in m/s2, absorbed flux in W/m2)`."""
DIP_AIR_MODEL_K = {1.0: 460.7, 1.5: 495.1, 2.0: 520.6, 3.0: 558.6}
"""dict: GEN.1894: the radiative-convective model's surface temperature (K) of `DIP_AIR` with every infrared-active gas at 1, 1.5, 2 and 3 times its pressure (solved 11-28; the table read 278.6, 268.5, 264.4 and
265.7 K before the refit, 180 to 290 K cold and falling)."""


@pytest.fixture(scope="module")
def fixture_data():
    with gzip.open(FIXTURE, "rt", encoding="utf-8") as handle:
        return json.load(handle)


@pytest.mark.parametrize("name", sorted(THICK_BOUNDS))
def test_the_table_reads_the_thick_airs_the_fit_never_saw_within_the_bounds(fixture_data, name):
    """GEN.1894: the corners the table was wrong in (the carbonyl sulfide and carbon monoxide airs of 3 bar and more, the dense hot airs) on airs the fit never saw, against the model's own answers."""
    rows = fixture_data["thick"][name]
    assert len(rows) >= 30
    model = np.array([row["model_k"] for row in rows])
    table = np.array([gt.warming(row["partials"], row["gravity"], row["flux"], row["aloft_share"], row["aloft_pressure_pa"]).surface_temperature_k for row in rows])
    relative = np.abs(table / model - 1.0)
    median, ninetieth = THICK_BOUNDS[name]
    assert np.percentile(relative, 50) < median, name
    assert np.percentile(relative, 90) < ninetieth, name


def test_twice_the_infrared_active_gases_never_cools_the_ground_of_the_airs_of_the_sweep(fixture_data):
    """GEN.1894: the doubling rule of `test_radiation_sweep` on the airs that sweep drew on seeds 0 to 19 on the generator of Train 65, kept as they were (the sweep's own sample moves with every change of the
    generator and finds a fault of the table by luck: red on one head, green on the next). Never a clamp: the table reads each air and its doubled twin separately, as the generator does."""
    rows = fixture_data["sweep"]
    assert len(rows) >= 300
    problems = []
    for row in rows:
        partials = row["partials"]
        doubled = {formula: (2.0 * pa if gases.gas(formula).is_infrared_active else pa) for formula, pa in partials.items()}
        as_it_is = gt.warming(partials, row["gravity"], row["flux"]).surface_temperature_k
        with_more = gt.warming(doubled, row["gravity"], row["flux"]).surface_temperature_k
        if with_more < as_it_is * (1.0 - DOUBLING_TOLERANCE):
            problems.append((row["class"], row["seed"], round(as_it_is, 1), round(with_more, 1)))
    assert not problems, problems


def test_the_thick_cold_air_of_carbon_dioxide_and_carbonyl_sulfide_warms_with_more_gas_as_the_model_says():
    """GEN.1894: the air that went 278.6, 268.5, 264.4, 265.7 K for 1, 1.5, 2 and 3 times its infrared-active gases (the model: 460.7, 495.1, 520.6, 558.6) now rises with them, within 10 percent of the model."""
    partials, gravity, flux = DIP_AIR
    previous = 0.0
    for multiplier, model in sorted(DIP_AIR_MODEL_K.items()):
        scaled = {formula: (multiplier * pa if gases.gas(formula).is_infrared_active else pa) for formula, pa in partials.items()}
        table = gt.warming(scaled, gravity, flux).surface_temperature_k
        assert table > previous, multiplier
        assert table == pytest.approx(model, rel=0.10), multiplier
        previous = table
