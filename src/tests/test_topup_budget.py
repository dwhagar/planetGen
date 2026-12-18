# tests/test_topup_budget.py

"""GEN.1913: what the light top-up fields hold: the small debris the sector's own systems threw out (`store.sector_planetesimals_ejected_kg`, GEN.1918), or the stand-in per solar mass where the
sector holds no generated system (`topup_stage.field_budget_kg`)."""

from types import SimpleNamespace

import pytest

from planetgen.generation import disk_ejection, topup_stage
from planetgen.physics import constants, topup_field
from planetgen.util import draw

EARTH = constants.EARTH_MASS_TO_KG


def test_a_disk_that_threw_nothing_out_leaves_no_debris():
    assert disk_ejection.debris_kg(0.0) == 0.0 and disk_ejection.expected_rogue_kg(0.0) == 0.0


def test_the_debris_is_what_the_bodies_of_rogue_mass_leave_of_the_ejected_mass():
    for ejected in (1e20, 1e23, 1e25, 3 * EARTH, 300 * EARTH):
        rogues, debris = disk_ejection.expected_rogue_kg(ejected), disk_ejection.debris_kg(ejected)
        assert 0.0 <= rogues <= ejected and debris == pytest.approx(ejected - rogues) and debris >= 0.0
    assert disk_ejection.debris_kg(1e20) == pytest.approx(1e20, rel=0.01)       # a light disk holds no body of rogue mass: all of it is debris
    assert disk_ejection.debris_kg(300 * EARTH) < 300 * EARTH


def test_the_rogues_drawn_average_to_the_expected_rogue_mass():
    ejected = 200 * EARTH
    totals = [disk_ejection.rogue_bodies(ejected, draw.Stream(f"budget-test:{i}"))[1] for i in range(400)]
    assert sum(totals) / len(totals) == pytest.approx(disk_ejection.expected_rogue_kg(ejected), rel=0.15)


def test_a_sector_with_systems_reads_what_they_threw_out(monkeypatch):
    monkeypatch.setattr(topup_stage.store, "count_systems_in_sector", lambda conn, sector_id: 3)
    monkeypatch.setattr(topup_stage.store, "sector_planetesimals_ejected_kg", lambda conn, sector_id: 1.5e23)
    budget, standin = topup_stage.field_budget_kg(None, 1, SimpleNamespace())
    assert not standin and budget == pytest.approx(1.5e23)


def test_a_sector_with_systems_that_threw_nothing_out_holds_no_fields_and_does_not_take_the_stand_in(monkeypatch):
    monkeypatch.setattr(topup_stage.store, "count_systems_in_sector", lambda conn, sector_id: 2)
    monkeypatch.setattr(topup_stage.store, "sector_planetesimals_ejected_kg", lambda conn, sector_id: 0.0)
    assert topup_stage.field_budget_kg(None, 1, SimpleNamespace()) == (0.0, False)


def test_a_sector_with_no_system_takes_the_stand_in_per_solar_mass_of_its_expected_stars(monkeypatch):
    monkeypatch.setattr(topup_stage.store, "count_systems_in_sector", lambda conn, sector_id: 0)
    monkeypatch.setattr(topup_stage.resident_mass, "expected_mass_kg", lambda profile: 7.0 * constants.SOLAR_MASS_TO_KG)
    budget, standin = topup_stage.field_budget_kg(None, 1, SimpleNamespace())
    assert standin and budget == pytest.approx(7.0 * topup_field.EJECTED_EARTH_PER_SOLAR_MASS * EARTH)


def test_the_rogues_level_does_not_limit_the_fields(monkeypatch):
    """The budget takes no level: the same sector gives the same fields at None and at Many (GEN.1913, Boss's rule that the level is the ceiling of planets)."""
    import inspect
    assert "level" not in inspect.signature(topup_stage.field_budget_kg).parameters
    assert "level" not in inspect.signature(topup_field.plan).parameters


@pytest.mark.fresh_database
def test_a_stored_system_gives_back_the_mass_it_threw_out(mysql_config, redis_server):
    """The star system row keeps `planetesimals_ejected_kg` (GEN.1918): what its giants threw out of their chaotic zones and the debris of what its disks ejected (g1913-185 is a 3 solar mass star whose giant ejected 3.1 Earth masses of disk, 3.5 before GEN.1983 halved the cold solids per radian)."""
    from planetgen.db import store
    from planetgen.galaxy import spherical
    from planetgen.galaxy.sector import SpaceSector
    from planetgen.generation.config import SystemConfig
    from planetgen.generation.system import StarSystem

    with draw.bound("g1913-185"):
        system = StarSystem(SystemConfig())
    made = [belt.scatter_fates["ejected"] * belt.primordial_mass_earth * EARTH for host in system.hosts for belt in host.orbiters
            if getattr(belt, "origin", None) == "outer-disk" and belt.scatter_fates and belt.scatter_fates["ejected"] > 0.0]
    assert made, "the seed no longer has a disk that threw mass out: pick another"
    address = (2609, 7, 32)
    x, y, z = spherical.sector_position_pc(*address, 4.0)
    position = {"center_x_pc": x, "center_y_pc": y, "center_z_pc": z, "galactic_radius_pc": (x * x + y * y + z * z) ** 0.5,
                "shell_index": address[0], "band_index": address[1], "wedge_index": address[2]}
    sector = SpaceSector("Debris Sector", edge_ly=13.0)
    sector.add_system(system, position=(0.0, 0.0, 0.0))
    store.save_sector(sector, config=mysql_config, galaxy_position=position)
    conn = store.get_connection(mysql_config)
    try:
        sector_id = store.kept_sector_id_at(conn, *address)
        assert store.count_systems_in_sector(conn, sector_id) == 1
        stored = store.sector_planetesimals_ejected_kg(conn, sector_id)
        assert system.planetesimals_ejected_kg > 0.0 and stored == pytest.approx(system.planetesimals_ejected_kg, rel=1e-9)
        system_id = conn.execute("SELECT id FROM star_systems WHERE sector_id = ?", (sector_id,)).fetchone()["id"]
        assert store.load_star_system(conn, system_id).planetesimals_ejected_kg == pytest.approx(system.planetesimals_ejected_kg, rel=1e-9)     # and the loaded system holds it again
        assert stored >= sum(disk_ejection.debris_kg(kg) for kg in made) > 0.0
        assert sum(disk_ejection.debris_kg(kg) for kg in made) / EARTH == pytest.approx(3.1, rel=0.1)
    finally:
        conn.close()
