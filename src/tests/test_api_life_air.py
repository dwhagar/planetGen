# tests/test_api_life_air.py

"""UX.237: `GET /api/planets/<id>/life-air` and `/api/moons/<id>/life-air`, the data of the Life and air chart, worked out on request from the stored body."""

import copy

import pytest

from planetgen.db import store
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import biogenic_oxygen as bo
from planetgen.physics import life_air
from planetgen.util import draw
from tests.publicids import pid
from tests.test_api import client  # noqa: F401


def _living_planet_system(mysql_config, monkeypatch, client):
    """Saves a system whose first airy rocky planet has Class 1a life that made methane, then oxygen, and whose history the API gives with that methane in it; returns `(system_id, planet row id)`."""
    monkeypatch.setattr(life_air, "methane_flux_mol_yr", lambda body, life_class, supplies=None: 1.0e12)
    monkeypatch.setattr(bo, "profile_of", lambda body, *args, **kwargs: bo.Profile(1.0, 0.0, 0.3e9, 1.0, 1.0, 0.3))
    for attempt in range(40):
        config = SystemConfig()
        config.PLANETS = True
        config.MAX_PLANETS = True
        config.BINARY_SYSTEM = False
        with draw.bound(f"life-air-history:{attempt}"):      # TEST.709: the same systems every run, not a fresh draw that sometimes has no methane row
            system = StarSystem(system_config=config)
        for planet in system.primary.orbiters:
            if planet.body_type == "t" and (planet.atmospheric_pressure or 0) > 20000.0 and planet.greenhouse_factor is not None:
                bo.store_air(planet, {"N2": 70000.0, "CO2": 30000.0})
                system.star.age = 3.0
                planet.life_class, planet.life_class_variant, planet.life_stage = 1, "a", "first_producers"
                planet.life_living = None                   # the draw may have given the planet other classes; this one has only the forced class
                planet.life_age_first_producers_gyr, planet.life_age_abiogenesis_gyr = 0.5, 0.2
                if not bo.apply(planet, 2.0e19):      # Train 30 (GEN.1623 and the star table) redrew these systems: a draw whose air holds the oxygen already or cannot take it is the next planet's turn, not a failure
                    continue
                system_id = store.save_system(system, config, config=mysql_config)
                conn = store.get_connection(mysql_config)
                try:
                    conn.execute("UPDATE planets SET air_history = NULL WHERE star_system_id = ?", (system_id,))       # API.51: the draw kept a history (GEN.1745 slice 4b); these tests are of the air worked backwards, the stored one has tests below
                    conn.commit()
                    rows = conn.execute("SELECT id FROM planets WHERE star_system_id = ? AND life_class = 1", (system_id,)).fetchall()
                finally:
                    conn.close()
                if rows:
                    # TEST.709: whether the history holds a methane step depends on the air the draw gave the planet (its pressure and size set how much methane the air can hold and still show),
                    # so the planet is the first of these draws whose history does (Train 22 moved what the first draws give).
                    shown = client.get(f"/api/planets/{pid('planet', rows[0]['id'])}/life-air").get_json().get("life_air")
                    if shown and "CH4" in {gas["formula"] for gas in shown["gases"]}:
                        return system_id, rows[0]["id"]
    pytest.fail("no airy rocky planet in these draws")


def test_a_living_planets_air_history_has_the_steps_and_stages(client, mysql_config, monkeypatch):
    _system_id, planet_id = _living_planet_system(mysql_config, monkeypatch, client)
    response = client.get(f"/api/planets/{pid('planet', planet_id)}/life-air")
    assert response.status_code == 200, response.get_data(as_text=True)
    body = response.get_json()
    assert body["id"] == pid("planet", planet_id) and body["life_class_id"] == "1a"
    history = body["life_air"]
    assert history["age_gyr"] == pytest.approx(3.0) and history["producers_gyr"] == pytest.approx(0.5)
    assert history["rose_gyr"] == pytest.approx(0.8)
    gases = {gas["formula"]: gas["steps"] for gas in history["gases"]}
    assert set(gases) == {"O2", "CO2", "CH4"}
    assert gases["O2"][0][1] == 0.0 and gases["O2"][-1][1] > 0.0 and gases["CH4"][1][1] > 0.0 and gases["CH4"][-1][1] == pytest.approx(0.0, abs=1e-6)
    keys = [stage["key"] for stage in history["stages"]]
    assert keys[:2] == ["abiogenesis", "first_producers"] and all(stage["age_gyr"] <= 3.0 for stage in history["stages"])
    assert history["speculative"] is None


def test_a_planet_without_a_living_class_has_no_life_but_may_keep_the_record_of_its_air(client, mysql_config):
    """GEN.1878: `life_air` is `null` for a world with no living class AND no stored history (the route's documented rule, API.51); a lifeless world whose air is thick enough keeps an air history record (GEN.1745 slice 2), and then the answer is that record: its gases, shocks and temperatures, no classes and no stages of life."""
    config = SystemConfig()
    config.PLANETS = True
    config.MAX_PLANETS = True
    for attempt in range(40):
        with draw.bound(f"life-air-no-class-{attempt}"):      # TEST.737: fixed streams, the same system in every run
            system = StarSystem(system_config=config)
        if any(p.body_type != "a" and p.life_stage is None for p in system.primary.orbiters):
            break
    else:
        pytest.fail("none of 40 fixed streams drew a system with a planet that has no life stage")
    system_id = store.save_system(system, config, config=mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        planet_id = conn.execute("SELECT id, air_history FROM planets WHERE star_system_id = ? AND life_stage IS NULL LIMIT 1", (system_id,)).fetchone()
    finally:
        conn.close()
    assert planet_id is not None
    body = client.get(f"/api/planets/{pid('planet', planet_id['id'])}/life-air").get_json()
    assert body["life_class_id"] is None
    history = body["life_air"]
    if not planet_id["air_history"]:
        assert history is None
    else:
        assert history["source"] == "stored" and history["classes"] == [] and history["stages"] == [] and history["speculative"] is None and history["gases"]


def test_an_unknown_planet_or_moon_is_a_404(client):
    assert client.get(f"/api/planets/{pid('planet', 999999)}/life-air").status_code == 404
    assert client.get(f"/api/moons/{pid('moon', 999999)}/life-air").status_code == 404


def test_the_history_sums_every_class_stored_for_the_body_and_says_what_each_made(client, mysql_config, monkeypatch):  # noqa: F811
    _system_id, planet_id = _living_planet_system(mysql_config, monkeypatch, client)
    ages = [0.2, 0.5, 0.9, 1.5, 2.5]

    def entry(class_id, share):
        return {"life_class": class_id, "share": share, "stage": "first_producers", "milestone_age_gyr": 0.5, "system_age_gyr": 3.0, "animal_grade": 0,
                "complexity": 1.0, "ages": ages, "kinds": [3, 0, 0, 0]}

    monkeypatch.setattr(store, "body_living", lambda conn, ids, is_moon: {planet_id: [entry("1a", 0.6), entry("2", 0.4)]})
    history = client.get(f"/api/planets/{pid('planet', planet_id)}/life-air").get_json()["life_air"]
    assert [(one["life_class"], one["share"]) for one in history["classes"]] == [(1, 0.6), (2, 0.4)]
    assert all("by_class" in gas for gas in history["gases"])
    methane = next((gas for gas in history["gases"] if gas["formula"] == "CH4"), None)
    assert methane is not None and sum(one["share"] for one in methane["by_class"]) == pytest.approx(1.0, abs=1e-5)


def _store_history(mysql_config, planet_id):
    """Puts the record of `test_stored_air` in the `air_history` column of the planet (API.51: the column GEN.1745 slice 4b adds)."""
    from planetgen.physics import air_record
    from tests.test_stored_air import _record
    conn = store.get_connection(mysql_config)
    try:
        conn.execute("UPDATE planets SET air_history = ? WHERE id = ?", (air_record.pack(_record()), planet_id))
        conn.commit()
    finally:
        conn.close()


def test_a_planet_with_a_stored_air_history_answers_from_it_with_every_gas_and_keeps_its_classes(client, mysql_config, monkeypatch):  # noqa: F811
    _system_id, planet_id = _living_planet_system(mysql_config, monkeypatch, client)
    rebuilt = client.get(f"/api/planets/{pid('planet', planet_id)}/life-air").get_json()["life_air"]
    assert rebuilt["source"] == "rebuilt" and {gas["formula"] for gas in rebuilt["gases"]} == {"O2", "CO2", "CH4"}
    _store_history(mysql_config, planet_id)
    history = client.get(f"/api/planets/{pid('planet', planet_id)}/life-air").get_json()["life_air"]
    assert history["source"] == "stored" and history["age_gyr"] == pytest.approx(3.0)
    assert {gas["formula"] for gas in history["gases"]} == {"H2O", "CO2", "N2", "O2", "CH4", "Ar"}
    assert history["classes"] == rebuilt["classes"] and history["producers_gyr"] == rebuilt["producers_gyr"] and history["rose_gyr"] == rebuilt["rose_gyr"]
    assert [event["cause"] for event in history["events"]] == ["flood basalt"] and len(history["life_ages"]) == 2
    assert len(history["temperature_k"]) == len(history["pressure_kpa"]) == 4


def test_a_planet_with_a_stored_history_and_no_living_class_still_answers_from_it(client, mysql_config):  # noqa: F811
    config = SystemConfig()
    config.PLANETS = True
    config.MAX_PLANETS = True
    for attempt in range(40):
        with draw.bound(f"life-air-no-class-{attempt}"):
            system = StarSystem(system_config=config)
        if any(p.body_type != "a" and p.life_stage is None for p in system.primary.orbiters):
            break
    else:
        pytest.fail("none of 40 fixed streams drew a system with a planet that has no life stage")
    system_id = store.save_system(system, config, config=mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        planet_id = conn.execute("SELECT id FROM planets WHERE star_system_id = ? AND life_stage IS NULL LIMIT 1", (system_id,)).fetchone()["id"]
    finally:
        conn.close()
    _store_history(mysql_config, planet_id)
    body = client.get(f"/api/planets/{pid('planet', planet_id)}/life-air").get_json()
    assert body["life_class_id"] is None and body["life_air"]["source"] == "stored" and body["life_air"]["classes"] == []
