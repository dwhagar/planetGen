# tests/test_event_record.py

"""GEN.2141 (pure half): the event record, its kinds, its forecast basis and its checks."""

import os
import pytest

from planetgen.db import orbital_events
from planetgen.physics import event_record as er


def _bodies():
    return [er.EventBody("a", "participant", "destroyed"), er.EventBody("b", "participant", "absorbed"), er.EventBody("c", "product", "created")]


def test_the_kinds_are_the_stored_ones_and_the_five_new_ones():
    assert er.KINDS == orbital_events.EVENT_KINDS
    assert er.NEW_KINDS == ("impact", "instability", "flyby", "hop", "secular_peak")
    assert set(er.STORED_KINDS) | set(er.NEW_KINDS) == set(er.KINDS)


def test_the_table_of_schema_v292_lists_every_kind_and_holds_every_column_of_a_record():
    schema = open(os.path.join(os.path.dirname(__file__), "..", "planetgen", "db", "schema.sql")).read()
    table = schema[schema.index("CREATE TABLE IF NOT EXISTS orbital_events ("):schema.index("CREATE TABLE IF NOT EXISTS orbital_event_bodies")]
    for kind in er.KINDS:
        assert f"'{kind}'" in table
    forecast = er.Forecast("integrated", 1.0e9, "kepler", "1e-9")
    columns = er.to_columns(er.make("impact", 4.5e7, _bodies(), {}, seed_string="s", forecast=forecast))
    for column in columns:
        assert column in table, column


def test_a_happened_event_has_a_time_on_the_body_clock_bodies_and_outcome_numbers():
    record = er.make("impact", 4.5e7, _bodies(), {"v_imp_kms": 11.2, "impact_parameter_km": 3000.0}, seed_string="s:1")
    assert record.number("v_imp_kms") == 11.2 and record.forecast is None
    assert er.to_columns(record)["event_age_yr"] == 4.5e7 and er.to_columns(record)["forecast_basis"] is None


def test_equal_records_are_equal_whatever_order_the_numbers_came_in():
    one = er.make("flyby", 10.0, _bodies(), {"b": 1.0, "a": 2.0})
    two = er.make("flyby", 10.0, _bodies(), {"a": 2.0, "b": 1.0})
    assert one == two


def test_an_integrated_fuse_names_its_integrator_and_grid_and_lies_inside_its_horizon():
    forecast = er.Forecast("integrated", 1.0e6, "ias15", "epsilon 1e-9")
    record = er.make("instability", 8.0e5, _bodies(), forecast=forecast)
    assert er.to_columns(record)["forecast_integrator"] == "ias15"
    with pytest.raises(er.EventRecordError, match="inside the horizon"):
        er.make("instability", 2.0e6, _bodies(), forecast=forecast)
    with pytest.raises(er.EventRecordError, match="names its integrator"):
        er.make("instability", 8.0e5, _bodies(), forecast=er.Forecast("integrated", 1.0e6))


def test_a_law_fuse_carries_its_seed():
    forecast = er.Forecast("law", 1.0e5)
    with pytest.raises(er.EventRecordError, match="seed"):
        er.make("collision", 5.0e9, _bodies(), forecast=forecast)
    assert er.make("collision", 5.0e9, _bodies(), seed_string="pair:7", forecast=forecast).forecast.basis == "law"


def test_bad_records_are_refused():
    with pytest.raises(er.EventRecordError):
        er.make("tea_party", 1.0, _bodies())
    with pytest.raises(er.EventRecordError):
        er.make("impact", -1.0, _bodies())
    with pytest.raises(er.EventRecordError):
        er.make("impact", 1.0, [])
    with pytest.raises(er.EventRecordError):
        er.make("impact", 1.0, [er.EventBody("a", "bystander", "destroyed")])
    with pytest.raises(er.EventRecordError):
        er.make("warning", 1.0, _bodies(), forecast=er.Forecast("law", 1.0), seed_string="x")
    with pytest.raises(er.EventRecordError):
        er.make("impact", 1.0, _bodies(), {"x": float("nan")})
