# tests/test_gen1941_tiers_for_every_system.py

"""
GEN.1941: every system a galaxy sector's fill makes is made under the galaxy's own Class M abundance tier and comet abundance tier, when they are not science.
The sector's own (dim) systems always were (`FillContext.apply`); the pre-placed bright stars, the members of a group, the hypervelocity stars, the central stars of planetary nebulae and
the systems of remnants were made from the run's arguments alone, which carry no tier in a galaxy run, so they were made on science whatever the galaxy was planned with.
"""

import collections
from types import SimpleNamespace

import pytest

from planetgen.db import store
from planetgen.galaxy.profile import profile_at
from planetgen.galaxy.spherical import sector_position_pc
from planetgen.generation import bright_stars as brightStars
from planetgen.galaxy import dials, shape_draw
from planetgen.generation import run_galaxy, run_plan, run_sector, run_system, system_pass
from planetgen.generation.config import SystemConfig
from tests import test_bright_star_scatter as scatter_tests
from tests import test_gen1929_one_chart_config as one_chart

ABUNDANCE = "abundant"
COMET = "plentiful"
TIERED = scatter_tests.SHAPE._replace(abundance_tier=ABUNDANCE, comet_tier=COMET)
ADDRESS = (3, 0, 0)


def _fill(shape):
    center = sector_position_pc(*ADDRESS, scatter_tests.EDGE_PC)
    return brightStars.FillContext(profile_at(center, shape, scatter_tests.EDGE_PC, scatter_tests.SMALL_E_VALUE))


def _tiers(config):
    return getattr(config, "ABUNDANCE_TIER", None), getattr(config, "COMET_TIER", None)


def test_the_fill_gives_a_config_the_galaxys_tiers_and_a_galaxy_on_science_gives_it_nothing():
    assert _tiers(_fill(TIERED).apply_tiers(SystemConfig())) == (ABUNDANCE, COMET)
    on_science = _fill(scatter_tests.SHAPE).apply_tiers(SystemConfig())
    assert _tiers(on_science) == (None, None) and "ABUNDANCE_TIER" not in vars(on_science) and "COMET_TIER" not in vars(on_science)


def test_the_arguments_a_fill_hands_on_carry_the_tiers_and_the_callers_do_not_change():
    args = SimpleNamespace(sector_name=None)
    tiered = _fill(TIERED).args_with_tiers(args)
    assert (tiered.class_m, tiered.comet_abundance) == (ABUNDANCE, COMET)
    assert not hasattr(args, "class_m") and not hasattr(args, "comet_abundance")
    assert _fill(scatter_tests.SHAPE).args_with_tiers(args) is args       # science: nothing to add, so the arguments stand
    only_comets = _fill(scatter_tests.SHAPE._replace(comet_tier=COMET)).args_with_tiers(args)
    assert (getattr(only_comets, "class_m", None), only_comets.comet_abundance) == (None, COMET)


def test_every_system_a_sector_builds_from_its_arguments_is_built_under_the_galaxys_tiers(monkeypatch):
    seen = []
    real = run_system.build_system_config

    def watching(args):
        seen.append((args.class_m, args.comet_abundance))
        return real(args)

    monkeypatch.setattr(run_system, "build_system_config", watching)
    args = run_galaxy._default_generation_args()
    args.num_systems, args.density = 2, None
    _name, sector = run_sector.generate_sector(args, 30000.0, None, _fill(TIERED))
    assert seen and set(seen) == {(ABUNDANCE, COMET)}
    assert [_tiers(entry.system_config) for entry in sector.entries] == [(ABUNDANCE, COMET)] * len(sector.entries) and sector.entries


def test_the_stars_of_planetary_nebulae_and_remnants_are_made_under_the_tiers_the_arguments_carry(monkeypatch):
    made = []

    class Recorder:
        """Stands in for a system: it keeps the recipe it was asked for."""

        def __init__(self, system_config=None, **keywords):
            made.append(system_config)
            raise _Stop

    class _Stop(Exception):
        pass

    args = _fill(TIERED).args_with_tiers(SimpleNamespace(sector_name=None))
    monkeypatch.setattr(run_sector, "StarSystem", Recorder)
    with pytest.raises(_Stop):
        run_sector._add_planetary_nebula(SimpleNamespace(), args, SimpleNamespace(), 30000.0)
    monkeypatch.setattr(system_pass, "StarSystem", Recorder)
    entry = SimpleNamespace(system_seed="seed", phenomenon=SimpleNamespace(), phenomenon_type="black-hole", stored_plan=None)
    monkeypatch.setattr(system_pass, "_holds_planets", lambda _key: True)
    monkeypatch.setattr(system_pass.hosts, "holds_something", lambda *_a, **_k: True)
    with pytest.raises(_Stop):
        system_pass.run(SimpleNamespace(stage_counts=collections.defaultdict(int)), args, [entry], 30000.0)
    assert [_tiers(config) for config in made] == [(ABUNDANCE, COMET)] * 2


@pytest.mark.db
def test_a_pre_placed_star_is_built_under_the_galaxys_tiers_by_its_sectors_fill_and_by_charting_it_alone(mysql_config, monkeypatch):
    pins = shape_draw.pins_of(SimpleNamespace(**{**{row.dest: None for row in dials.LEVERS}, "comet_abundance": COMET}))       # the Census dial: a comet tier chosen; the Class M tier left on Auto reads back ticked (GEN.1832)
    store.save_galaxy_shape(scatter_tests.SHAPE, edge_pc=scatter_tests.EDGE_PC, outer_shell_index=8, expected_system_count_at_density_1=scatter_tests.SMALL_E_VALUE, config=mysql_config,
                            cell_star_ceiling=1e12, galaxy_seed=scatter_tests.SEED, pins=pins)
    store.replace_galaxy_shells(scatter_tests.EXTENTS, config=mysql_config)
    run_plan.scatter_bright_stars(scatter_tests._scatter_args(mysql_config, "--mass"))
    conn = store.get_connection(mysql_config)
    try:
        assert (store.get_galaxy_shape(conn).shape.abundance_tier, store.get_galaxy_shape(conn).shape.comet_tier) == (ABUNDANCE, COMET)
        star_id = conn.execute("SELECT id FROM bright_stars ORDER BY id LIMIT 1").fetchone()["id"]
    finally:
        conn.close()
    in_the_fill = one_chart._the_sector_fills_route(mysql_config, star_id)
    alone = one_chart._the_single_star_route(mysql_config, star_id, monkeypatch)
    assert _tiers(in_the_fill.system_config) == _tiers(alone.system_config) == (ABUNDANCE, COMET)
