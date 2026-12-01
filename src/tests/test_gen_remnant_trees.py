"""
GEN.1893: a remnant row's stored tree is built. A scattered black hole or neutron star that has a companion stored its tree
(`scatter_companions.phenomenon_tree`, GEN.262); the fill builds the remnant as the head of that tree: the remnant stays the system's
primary with its own fields, its companion stars are the system's `member_stars` hanging in the stored nodes, the stars are made at
the age and [Fe/H] the tree was drawn at, and the build spends the row's members and nodes.
"""

import dataclasses

import pytest

from planetgen.db import orbit_trees, scatter_systems, store
from planetgen.galaxy.spherical import sector_position_pc
from planetgen.generation import run_galaxy, run_plan, scatter_companions, stored_trees
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena.compact_remnant import BlackHole, NeutronStar
from planetgen.generation.system import StarSystem
from planetgen.physics import constants, magnetism, radiation_field
from planetgen.util import draw
from planetgen.web.maps import systemscene
from tests import first_fill
from tests.test_bright_star_scatter import EDGE_PC, _scatter_args, _seed_galaxy, light_steps  # noqa: F401
from tests.test_gen_scatter_companions import EPOCH, PHEN, SHAPE, _hit_seeds, _phenomenon_row
from tests.test_gen_stored_trees import _stored

SOLAR = constants.SOLAR_MASS_TO_KG
MASS = {"neutron-star": 1.4, "black-hole": 12.0, "planetary-nebula": None}
SUBTYPE = {"neutron-star": None, "black-hole": "stellar", "planetary-nebula": None}


def _row_with_a_star(kind, shape=SHAPE, position_mpc=None, start=1, **place):
    """`(row, tree)` of a row of `kind` (at `position_mpc` when given, in the cell `place` names) whose tree, drawn in the galaxy of `shape`, holds a star
    the build can make, with every node a build can hold."""
    for seed in _hit_seeds(kind, SUBTYPE[kind], 400, state="star", start=start):
        row = _phenomenon_row(kind, SUBTYPE[kind], seed, mass=MASS[kind], **place)
        if position_mpc is not None:
            row = list(row)
            for axis, value in zip("xyz", position_mpc):
                row[PHEN[f"position_{axis}_mpc"]] = value
            row = tuple(row)
        tree = scatter_companions.phenomenon_tree(row, shape=shape)
        if tree is not None and stored_trees.plan(_with_what_the_row_keeps(_stored(tree), tree), EPOCH).complete \
                and any(member.kind in stored_trees.PAIR_STAR_KINDS for member in tree.members[1:]):
            return row, tree
    pytest.fail(f"no seed drew a {kind} with a star companion")


def _with_what_the_row_keeps(stored, tree):
    """`_stored` with the tree's age and [Fe/H] on its members, as `store_member_trees` writes them for a phenomenon row."""
    return scatter_systems.StoredTree(tuple(m._replace(tree_age_yr=tree.age_yr, tree_fe_h=tree.fe_h) for m in stored.members), stored.nodes)


def _remnant(kind, age_gy, seed=5):
    config = SystemConfig()
    config.POPULATION = "thin-disk"
    with draw.bound(seed):
        if kind == "neutron-star":
            return NeutronStar(config, galactic_center_dist_ly=26000.0, mass_solar=MASS[kind], age_gy=age_gy)
        return BlackHole(config, galactic_center_dist_ly=26000.0, mass_class="stellar", mass_solar=MASS[kind], age_gy=age_gy)


def _build(kind, tree, plan):
    config = SystemConfig()
    config.POPULATION = "thin-disk"
    with draw.bound(7):
        return StarSystem(config, galactic_center_dist_ly=26000.0, compact_remnant=_remnant(kind, tree.age_yr / 1.0e9), member_tree=plan)


# --- The scatter: a tree at its place's [Fe/H] ------------------------------------------------------------------------


def test_a_rows_tree_is_drawn_at_the_birth_fe_h_of_its_place_and_keeps_it():
    row, tree = _row_with_a_star("black-hole")
    fe_h = scatter_companions.phenomenon_fe_h(row, SHAPE)
    assert fe_h is not None and tree.fe_h == fe_h
    assert scatter_companions.phenomenon_fe_h(row, SHAPE) == fe_h        # a pure function of the row and the galaxy
    assert scatter_companions.phenomenon_fe_h(row, None) is None         # no galaxy: the reference composition
    alone = scatter_companions.phenomenon_tree(row)
    assert alone is None or alone.fe_h == 0.0


def test_the_place_gives_rows_of_one_seed_the_same_fe_h_wherever_their_seed_is_drawn_again():
    row, _tree = _row_with_a_star("neutron-star")
    twin = list(row)
    twin[PHEN["shell_index"]] += 1
    assert scatter_companions.phenomenon_fe_h(tuple(twin), SHAPE) == scatter_companions.phenomenon_fe_h(row, SHAPE)


def test_a_stored_tree_keeps_its_age_and_fe_h_on_every_member_of_a_phenomenon_row_and_none_on_a_star_row(mysql_config):
    row, tree = _row_with_a_star("black-hole")
    conn = store.get_connection(mysql_config)
    try:
        with conn:
            scatter_companions.insert_phenomenon_scatter(conn, [row], EPOCH, shape=SHAPE)
        row_id = conn.execute("SELECT id FROM phenomenon_scatter WHERE seed = ?", (row[PHEN["seed"]],)).fetchone()["id"]
        stored = scatter_systems.read_stored_trees(conn, "phenomenon_scatter", [row_id])[row_id]
        assert {(m.tree_age_yr, m.tree_fe_h) for m in stored.members} == {(tree.age_yr, tree.fe_h)}
        plan = stored_trees.plan(stored, EPOCH)
        assert plan.fe_h == tree.fe_h and {m.age_yr for m in plan.members} == {tree.age_yr}
    finally:
        conn.close()


# --- The build: the remnant heads its tree ---------------------------------------------------------------------------


@pytest.mark.parametrize("kind", ["neutron-star", "black-hole"])
def test_a_remnant_stays_the_primary_of_the_tree_it_heads_and_its_companion_stars_hang_in_the_stored_nodes(kind):
    _row, tree = _row_with_a_star(kind)
    plan = stored_trees.plan(_with_what_the_row_keeps(_stored(tree), tree), EPOCH)
    system = _build(kind, tree, plan)
    assert system.tree_built
    assert isinstance(system.star, (NeutronStar, BlackHole)) and system.stars[0] is system.star
    companions = [m for m in plan.lit_members if m.member_no != 0]
    assert len(system.member_stars) == len(companions) and system.stars[1:] == list(system.member_stars)
    assert system.binary_type is None and not system.secondary
    assert [slot for slot in system.star_slots] == [(plan.members[0].parent_node_no, plan.members[0].slot),
                                                    *((m.parent_node_no, m.slot) for m in companions)]
    assert len(system.orbit_nodes) == len(plan.nodes)
    assert all(abs(star.mass / SOLAR - m.mass_solar) <= 1e-6 * m.mass_solar for star, m in zip(system.member_stars, companions))
    assert all(star.metallicity_fe_h == tree.fe_h and star.age == system.star.age for star in system.member_stars)
    assert system.star.age == pytest.approx(tree.age_yr / 1.0e9)
    assert not any(d.member_no == 0 for d in system.dark_members)


def test_a_remnant_whose_row_missed_its_planet_roll_keeps_no_bodies_and_its_companions_keep_theirs():
    _row, tree = _row_with_a_star("black-hole")
    plan = stored_trees.plan(_with_what_the_row_keeps(_stored(tree), tree), EPOCH)
    config = SystemConfig()
    config.POPULATION = "thin-disk"
    config.PRIMARY_HOLDS_BODIES = False
    with draw.bound(7):
        system = StarSystem(config, galactic_center_dist_ly=26000.0, compact_remnant=_remnant("black-hole", tree.age_yr / 1.0e9), member_tree=plan)
    assert system.primary.orbiters == [] and system.tree_built and system.member_stars


def test_the_companions_of_a_remnant_see_its_light_and_a_pulsars_wind_through_the_radiation_field():
    _row, tree = _row_with_a_star("neutron-star")
    plan = stored_trees.plan(_with_what_the_row_keeps(_stored(tree), tree), EPOCH)
    config = SystemConfig()
    config.POPULATION = "thin-disk"
    remnant = _remnant("neutron-star", 0.001, seed=4)      # a young pulsar
    assert remnant.pulsar_type == "young" and remnant.spin_down_power_w > 0.0
    with draw.bound(7):
        system = StarSystem(config, galactic_center_dist_ly=26000.0, compact_remnant=remnant, member_tree=plan)
    assert system.tree_built and system.member_stars
    for member in system.member_stars:
        seen = {c.member_no: c for c in radiation_field.companions_of(member)}
        assert seen[0].star is remnant and not seen[0].dark          # the remnant is a source of the companion's bodies, the reader every other star goes through
        assert magnetism.wind_pressure_at(member, 1.0) > magnetism.wind_pressure_pa(member, 1.0)       # the pulsar wind adds to the companion's own


def test_a_tree_the_build_cannot_hold_builds_the_remnant_alone_and_spends_nothing():
    _row, tree = _row_with_a_star("black-hole")
    held = _with_what_the_row_keeps(_stored(tree), tree)
    odd = scatter_systems.StoredTree(held.members[:1] + (held.members[1]._replace(kind="wolf-rayet"),) + held.members[2:], held.nodes)
    plan = stored_trees.plan(odd, EPOCH)
    assert not plan.complete
    system = _build("black-hole", tree, plan)
    assert not system.tree_built and not system.member_stars and system.stars == [system.star]


# --- The fill: from the stored row to the saved system ---------------------------------------------------------------


@pytest.mark.parametrize("kind", ["black-hole", "neutron-star", "planetary-nebula"])
def test_a_fill_builds_a_remnant_row_from_its_stored_tree_and_spends_its_members_and_nodes(mysql_config, monkeypatch, kind):
    first_fill.without_the_deepest_floor(monkeypatch)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config, "--phenomenon-min-mass", "8"))      # records the scatter the fill reads
    address = (1, 0, 1)
    center = sector_position_pc(*address, EDGE_PC)
    conn = store.get_connection(mysql_config)
    try:
        shape = store.get_galaxy_shape(conn).shape
        row, tree = _row_with_a_star(kind, shape, tuple(round(value * 1000) for value in center), shell=address[0], band=address[1], wedge=address[2])
        with conn:
            scatter_companions.insert_phenomenon_scatter(conn, [row], EPOCH, shape=shape)
        row_id = conn.execute("SELECT id FROM phenomenon_scatter WHERE seed = ?", (row[PHEN["seed"]],)).fetchone()["id"]
        with conn:      # the sector holds this row alone, so the one remnant system the fill saves is the row's
            conn.execute("DELETE FROM phenomenon_scatter WHERE shell_index = ? AND band_index = ? AND wedge_index = ? AND id <> ?", (*address, row_id))
            for child in ("scatter_members", "scatter_nodes"):
                conn.execute(f"DELETE FROM {child} WHERE source = 2 AND source_id <> ?", (row_id,))
        stored = scatter_systems.read_stored_trees(conn, "phenomenon_scatter", [row_id])[row_id]
    finally:
        conn.close()
    plan = stored_trees.plan(stored, EPOCH)
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    run_galaxy.generate_and_save_sector_at(args, address, center, EDGE_PC)

    conn = store.get_connection(mysql_config)
    try:
        built = conn.execute("SELECT built_at FROM phenomenon_scatter WHERE id = ?", (row_id,)).fetchone()["built_at"]
        assert built is not None
        head = {"black-hole": "BH", "neutron-star": "NS", "planetary-nebula": "VII"}[kind]
        found = conn.execute("SELECT star_system_id FROM stars WHERE yerkes_class = ? AND role IN ('single', 'primary') ORDER BY id", (head,)).fetchall()
        assert found, "the remnant (or a nebula's central white dwarf) is the primary of a system"
        system_id = found[0]["star_system_id"]
        stars = conn.execute("SELECT role, yerkes_class, mass_kg, metallicity_fe_h FROM stars WHERE star_system_id = ? ORDER BY id", (system_id,)).fetchall()
        lit = [m for m in plan.lit_members if m.member_no != 0]
        if kind == "planetary-nebula":      # a central star with one companion is a pair: the tree's nodes hold it the pair's way
            assert len(stars) == 1 + len(lit)
        else:
            assert stars[0]["role"] == "single" and [s["role"] for s in stars[1:]] == ["member"] * len(lit)
        others = [s for s in stars[1:]] if kind != "planetary-nebula" else [s for s in stars if s["yerkes_class"] != "VII"]       # (a nebula's own central star is the hot white dwarf class)
        assert sorted((s["mass_kg"] / SOLAR for s in others), reverse=True) == pytest.approx(sorted((m.mass_solar for m in lit), reverse=True), rel=1e-6)
        assert all(s["metallicity_fe_h"] == pytest.approx(tree.fe_h) for s in others)
        assert len(orbit_trees.read_nodes(conn, system_id)) == len(plan.nodes)
        assert not scatter_systems.read_stored_trees(conn, "phenomenon_scatter", [row_id])
        loaded = store.load_star_system(conn, system_id)
        assert len(loaded.stars) == 1 + len(lit)
        if kind != "planetary-nebula":
            assert [type(s).__name__ for s in loaded.stars][0] in ("BlackHole", "NeutronStar")
        scene = systemscene.build_scene(conn, system_id)       # the system's page draws the remnant and its companions (slice 2: the pages read the same rows as any tree)
        assert len(scene["stars"]) == 1 + len(lit) and len(scene["tree"]) >= 1
        assert kind == "planetary-nebula" or loaded.star_slots == tuple((m.parent_node_no, m.slot) for m in (plan.members[0], *lit))
    finally:
        conn.close()
