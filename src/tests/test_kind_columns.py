"""
GEN.565, DB.74 slices 1 and 2: the columns the ten kind tables share, and reading a kind's columns by name
"""

import pytest

from planetgen.db import kind_columns, kind_tables, store


def test_the_ten_kinds_are_the_registry_tables_in_three_families():
    assert len(kind_columns.KINDS) == 10 and len(set(kind_columns.KINDS)) == 10
    assert kind_columns.registry_agrees() == []
    assert set(kind_columns.KINDS) >= set(kind_tables.tables("body"))
    assert kind_columns.family_of("moons") == "planetary" and kind_columns.family_of("neutron_stars") == "stellar"
    with pytest.raises(ValueError):
        kind_columns.family_of("sectors")


def test_what_the_kinds_share_is_pinned_so_a_new_column_shows_where_it_belongs():
    """A column added to one kind changes these counts: say whether it belongs in the core (a name every family holds) or in a profile table."""
    assert len(kind_columns.shared()) == 368
    assert len(kind_columns.core_candidates()) == 36
    held = kind_columns.by_name()
    assert {name for name, tables in held.items() if len(tables) == len(kind_columns.KINDS)} >= {"id", "uid", "epoch_unix", "velocity_x_kms", "density_g_cm3"}


def test_the_only_name_two_kinds_declare_with_two_types_is_the_planet_class():
    """The core cannot hold a name with two types: `planet_class` is the one to settle before the split."""
    assert kind_columns.type_conflicts() == ["planet_class"]
    assert "planet_class" not in kind_columns.core_candidates()
    assert "mass_kg" in kind_columns.nullability_differs()


def test_a_column_is_asked_by_name_and_a_misspelling_is_an_error_before_the_database():
    assert kind_columns.home("planets", "mass_kg") == "planets"
    assert kind_columns.select_list("stars", ("id", "mass_kg")) == "id, mass_kg"
    with pytest.raises(ValueError):
        kind_columns.select_list("stars", ("mass_kgg",))
    with pytest.raises(ValueError):
        kind_columns.home("stars", "star_system_idd")


@pytest.mark.db
def test_read_returns_only_the_named_columns_of_the_asked_rows(mysql_config):
    conn = store.get_connection(mysql_config)
    try:
        assert kind_columns.read(conn, "planets", [], ("mass_kg",)) == {}
        assert kind_columns.read(conn, "planets", [999999999], ("mass_kg", "id")) == {}
    finally:
        conn.close()
