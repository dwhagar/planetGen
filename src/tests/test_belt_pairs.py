# tests/test_belt_pairs.py

"""GEN.2004 slice b: the pairs of near-equal bodies among the stored members of a belt (`physics/belt_pairs.py`)."""

import random

import pytest

from planetgen.physics import belt_pairs, hosting_gate, small_body_pairs

STAR_KG = 1.989e30
SNOW_LINE_AU = 2.7


def _rows(count=120, distance_au=45.0, inclination_deg=2.0):
    """Members heaviest first, every one cold: radii fall slowly with rank (a steep size law), one density."""
    rows = []
    for n in range(1, count + 1):
        radius_km = 400.0 * n ** -0.12
        mass_kg = 4.0 / 3.0 * 3.14159265 * (radius_km * 1000.0) ** 3 * 1000.0
        rows.append({"rank": n, "mass_kg": mass_kg, "radius_km": radius_km, "distance_au": distance_au + 0.01 * n, "eccentricity": 0.02 + 0.001 * n,
                     "inclination_deg": inclination_deg, "node_deg": float(n), "periapsis_deg": 2.0 * n, "anomaly_deg": 3.0 * n})
    return rows


def _pairs(rows, seed=1):
    rng = random.Random(seed)
    return belt_pairs.pair_members(rows, STAR_KG, SNOW_LINE_AU, rng.random)


def test_every_row_gets_the_five_pair_keys():
    for row in _pairs(_rows()):
        assert all(key in row for key in belt_pairs.PAIR_KEYS)


def test_a_row_that_was_passed_in_is_not_changed():
    rows = _rows(30)
    before = [dict(row) for row in rows]
    _pairs(rows)
    assert rows == before


def test_the_pairs_are_symmetric_and_the_two_rows_share_the_heavier_ones_orbit():
    out = _pairs(_rows())
    by_rank = {row["rank"]: row for row in out}
    paired = [row for row in out if row["pair_rank"] is not None]
    assert paired
    for row in paired:
        other = by_rank[row["pair_rank"]]
        assert other["pair_rank"] == row["rank"]
        assert other["pair_separation_m"] == row["pair_separation_m"] and other["pair_period_s"] == row["pair_period_s"]
    heavier = {min(row["rank"], row["pair_rank"]) for row in paired}
    for rank in heavier:
        row = by_rank[rank]
        original = _rows()[rank - 1]
        assert {key: row[key] for key in belt_pairs.ORBIT_KEYS} == {key: original[key] for key in belt_pairs.ORBIT_KEYS}
        other = by_rank[row["pair_rank"]]
        assert {key: other[key] for key in belt_pairs.ORBIT_KEYS} == {key: original[key] for key in belt_pairs.ORBIT_KEYS}


def test_a_row_is_in_at_most_one_pair_and_the_mass_is_kept():
    rows = _rows()
    out = _pairs(rows)
    assert [row["mass_kg"] for row in out] == [row["mass_kg"] for row in rows]
    partners = [row["pair_rank"] for row in out if row["pair_rank"] is not None]
    assert len(partners) == len(set(partners))
    for row in out:
        if row["pair_rank"] is not None:
            assert out[row["pair_rank"] - 1]["pair_rank"] == row["rank"]


def test_the_ratio_of_the_two_radii_is_inside_the_laws_range():
    low, high = small_body_pairs.COLD_DIAMETER_RATIO_RANGE
    out = _pairs(_rows())
    for row in out:
        if row["pair_rank"] is not None and row["pair_rank"] > row["rank"]:
            ratio = out[row["pair_rank"] - 1]["radius_km"] / row["radius_km"]
            assert low <= ratio <= high


def test_the_separation_period_and_offsets_follow_the_two_masses():
    out = _pairs(_rows())
    row = next(row for row in out if row["pair_rank"] is not None and row["pair_rank"] > row["rank"])
    other = out[row["pair_rank"] - 1]
    assert row["pair_period_s"] == pytest.approx(small_body_pairs.period_s(row["pair_separation_m"], row["mass_kg"], other["mass_kg"]))
    assert row["pair_offset_m"] + other["pair_offset_m"] == pytest.approx(row["pair_separation_m"])
    assert row["pair_offset_m"] * row["mass_kg"] == pytest.approx(other["pair_offset_m"] * other["mass_kg"])
    assert row["pair_eccentricity"] == small_body_pairs.ECCENTRICITY


def test_the_share_of_the_bodies_in_pairs_is_about_a_fifth_of_the_objects():
    pairs = singles = 0
    for seed in range(40):
        out = _pairs(_rows(300), seed)
        pairs += sum(1 for row in out if row["pair_rank"] is not None) // 2
        singles += sum(1 for row in out if row["pair_rank"] is None)
    share = pairs / (pairs + singles)
    assert 0.17 < share < 0.23, share


def test_the_hot_and_the_inner_bodies_make_no_pairs():
    assert not any(row["pair_rank"] for row in _pairs(_rows(inclination_deg=12.0)))     # hot trans-neptunian
    assert not any(row["pair_rank"] for row in _pairs(_rows(distance_au=1.5)))          # inside the snow line
    assert not any(row["pair_rank"] for row in _pairs(_rows(distance_au=15.0)))         # a belt body, not yet trans-neptunian (10 snow lines = 27 AU)


def test_the_draws_do_not_depend_on_which_rows_were_claimed():
    class Counter:
        def __init__(self):
            self.n = 0
            self.rng = random.Random(3)

        def __call__(self):
            self.n += 1
            return self.rng.random()

    counter = Counter()
    belt_pairs.pair_members(_rows(50), STAR_KG, SNOW_LINE_AU, counter)
    assert counter.n == 50 * belt_pairs.DRAWS_PER_ROW


def test_the_same_stream_gives_the_same_pairs():
    assert _pairs(_rows(), 5) == _pairs(_rows(), 5)


def test_a_star_with_no_mass_is_refused():
    with pytest.raises(belt_pairs.BeltPairError):
        belt_pairs.pair_members(_rows(5), 0.0, SNOW_LINE_AU, random.Random(1).random)


def test_the_population_of_a_row_is_the_gates_own():
    row = _rows(1)[0]
    assert belt_pairs.population_of_row(row, SNOW_LINE_AU) == "trans-neptunian-cold"
    assert hosting_gate.population_of(row["radius_km"], True, row["distance_au"], SNOW_LINE_AU, row["inclination_deg"]) == "trans-neptunian-cold"
    assert hosting_gate.population_of(600.0, True, 45.0, SNOW_LINE_AU, 2.0) == "planet"


def test_a_belt_beyond_the_snow_lines_keeps_its_pairs_on_its_members():
    from planetgen.generation.belt import AsteroidBelt
    from planetgen.generation.system import StarSystem
    from planetgen.util import draw
    from tests.test_systems import make_config

    system = StarSystem(system_config=make_config("G2V", PLANETS=False))
    star = system.star
    with draw.bound(5):
        belt = AsteroidBelt(system.system_config, star, 42.0, 35.0, 49.0)
    belt.settle_to_mass(2e23)       # about the Kuiper belt's mass, kg
    members = belt.members
    assert members and all(all(key in row for key in belt_pairs.PAIR_KEYS) for row in members)
    by_rank = {row["rank"]: row for row in members}
    paired = [row for row in members if row["pair_rank"] is not None]
    assert paired, "a belt of this size holds cold members that pair"
    for row in paired:
        other = by_rank[row["pair_rank"]]
        assert other["pair_rank"] == row["rank"]
        assert {key: other[key] for key in belt_pairs.ORBIT_KEYS} == {key: row[key] for key in belt_pairs.ORBIT_KEYS}
        assert row["pair_separation_m"] > row["radius_km"] * 1000.0 + other["radius_km"] * 1000.0
