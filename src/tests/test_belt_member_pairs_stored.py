# tests/test_belt_member_pairs_stored.py

"""GEN.2004 slice c: a belt member keeps the pair it is half of (`belt_pairs.PAIR_KEYS`) in the database, and the belt page and the member page show it."""

import pytest

from planetgen.db import store
from planetgen.generation.config import SystemConfig
from planetgen.generation.system import StarSystem
from planetgen.physics import belt_pairs
from planetgen.physics import belt_page
from planetgen.util import draw

from tests.fuzz_support import deterministic_entropy

PAIR_SEARCH_SEEDS = 30
"""int: The seeds searched (1 up to this) for a system whose belt holds a pair among its stored members."""


def _config():
    cfg = SystemConfig()
    cfg.STAR_TYPE = "G2V"
    cfg.PLANETS = True
    cfg.MOONS = False
    cfg.BINARY_SYSTEM = False
    return cfg


def _belts_with_pairs(system):
    return [belt for belt in system.primary.orbiters if belt.body_type == 'a' and any(member.get("pair_rank") is not None for member in belt.members)]


def test_a_member_with_a_partner_reads_as_a_pair_on_the_belt_page_and_one_without_reads_as_none():
    pair = {"rank": 3, "pair_rank": 5, "pair_separation_m": 2.0e6, "pair_period_s": 9.0e4, "pair_eccentricity": 0.3, "pair_offset_m": 1.0e6}
    shown = belt_page.pair_block(0x1234, pair)
    assert shown["partner_rank"] == 5 and shown["partner_designation"].endswith("5")
    assert shown["separation"]["unit"] == "m" and shown["period"]["unit"] == "s"
    assert shown["eccentricity"] == 0.3 and shown["offset"]["value"] == 1.0e6
    assert belt_page.pair_block(0x1234, {"rank": 4, **belt_pairs.no_pair()}) is None
    assert belt_page.pair_block(0x1234, {"rank": 4}) is None      # a member made on demand carries no pair fields


def test_a_saved_belt_reads_back_the_pairs_of_its_members(mysql_config):
    config = _config()
    with deterministic_entropy(2004):
        for seed in range(1, PAIR_SEARCH_SEEDS):
            draw.set_run_seed(seed)
            system = StarSystem(system_config=config)
            belts = _belts_with_pairs(system)
            if not belts:
                continue
            saved = store.save_system(system, config, config=mysql_config)
            with store.get_connection(mysql_config) as conn:
                loaded = store.load_star_system(conn, saved)
            read = [belt for belt in loaded.primary.orbiters if belt.body_type == 'a']
            kept = [belt for belt in system.primary.orbiters if belt.body_type == 'a']
            assert len(read) == len(kept)
            for before, after in zip(kept, read):
                assert len(after.members) == len(before.members)
                for was, got in zip(before.members, after.members):
                    for key in belt_pairs.PAIR_KEYS:
                        assert got[key] == pytest.approx(was[key]) if was[key] is not None else got[key] is None, (seed, key)
            return
    pytest.fail(f"no system of the first {PAIR_SEARCH_SEEDS - 1} seeds holds a belt with a pair among its members")
