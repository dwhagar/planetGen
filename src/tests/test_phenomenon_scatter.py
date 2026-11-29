"""
The galaxy-wide phenomenon scatter (GEN.100, `planetgen.generation.phenomenon_scatter`,
`planetgen plan`'s phenomena step and the fill in `generate_sector`): every
black hole, neutron star, planetary nebula, supernova remnant and
hypervelocity star lands inside a qualifying cell, the same seed gives the
same objects, a sector's fill builds each of its rows at the stored point
and rolls none of those kinds itself, and what was placed stays put.
"""

import argparse
import math
from statistics import NormalDist

import pytest

from planetgen import tuning
from planetgen.cli import generate as generate_cli
from planetgen.db import store
from planetgen.galaxy import remnant_density, density, remnant_distribution
from planetgen.galaxy.spherical import sector_address_at, sector_position_pc, wedge_count
from planetgen.generation import phenomenon_scatter as scatter
from planetgen.generation import run_galaxy, run_plan, run_sector
from planetgen.physics import black_hole_formation, stellar_evolution
from planetgen.physics.units import ly_to_pc
from tests import first_fill
from tests.toy_shape import toy_shape

EDGE_PC = ly_to_pc(tuning.DEFAULT_SECTOR_EDGE_LY)
SHAPE = toy_shape(
    disk_scale_length_pc=40.0, disk_scale_height_pc=12.0, bulge_scale_radius_pc=10.0,
    bulge_amplitude=2.0, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4,
)
E_VALUE = 600.0
EXTENTS = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 3), (5, 3), (6, 3), (7, 3), (8, 3)]
"""`(shell, highest band)` of the toy outline: a small ball, bands -3 to 3 from shell 3 out."""
BUSY_SHELL = 8
OTHER_SHELL = 7


def _shell(shell_index=BUSY_SHELL, seed=5, **kwargs):
    # A cut of 1 solar mass scatters every neutron star and black hole.
    kwargs.setdefault("min_mass_solar", 1.0)
    return list(scatter.scatter_shell(SHAPE, shell_index, dict(EXTENTS)[shell_index], EDGE_PC, E_VALUE, seed,
                                      **kwargs))


def _as_dict(row):
    return dict(zip(scatter.PHENOMENON_SCATTER_COLUMNS, row))


def test_the_columns_match_the_table_the_store_writes():
    assert scatter.PHENOMENON_SCATTER_COLUMNS == store.PHENOMENON_SCATTER_COLUMNS


def test_scattered_objects_sit_in_their_own_cell_inside_the_outline():
    rows = _shell()
    assert len(rows) > 50
    assert {row[3] for row in rows} <= set(scatter.SCATTERED_KINDS)
    outer = dict(EXTENTS)
    for row in map(_as_dict, rows):
        point = (row["position_x_mpc"] / 1000, row["position_y_mpc"] / 1000, row["position_z_mpc"] / 1000)
        address = (row["shell_index"], row["band_index"], row["wedge_index"])
        assert sector_address_at(point, EDGE_PC) == address
        assert address[0] == BUSY_SHELL and abs(address[1]) <= outer[address[0]]
        assert row["velocity_x_kms"] is None
        if row["kind"] == "black-hole":
            assert row["subtype"] in ("stellar", "intermediate")
        elif row["kind"] == "neutron-star":
            assert row["subtype"] in (None, scatter.MAGNETAR_SUBTYPE)
        else:
            assert row["subtype"] is None
        assert 0 <= row["seed"] < 2 ** 63


def test_the_same_seed_gives_the_same_objects_and_shells_are_independent():
    assert _shell(seed=11) == _shell(seed=11)
    assert _shell(seed=11) != _shell(seed=12)
    assert _shell(OTHER_SHELL, seed=11) == _shell(OTHER_SHELL, seed=11)


def test_skipped_addresses_get_nothing():
    rows = _shell()
    skip = {tuple(row[:3]) for row in rows[:5]}
    assert not [row for row in _shell(skip_addresses=skip) if tuple(row[:3]) in skip]


def test_each_kind_follows_its_rate_per_star():
    # Neutron stars outnumber black holes. The bound neutron stars are fixed by the census (0.004 per star), so the share of
    # the massive stars that fail is what is left of them: half the cap of `black_hole_formation.share_cap` for the
    # middle draw, 17.5% of the 0.71% of stars that are massive (the Chabrier function's), and the metallicity of the shell
    # then scales it. That gives about 1.5 neutron stars to a black hole in this scatter (1.6 until the old population's
    # metallicity followed its 3 to 13 Gy window, which raised the shells' metallicity and so the black holes' share; TEST.548):
    # the ratio is the model's, `shell_expected_by_class`, not a number of its own; a Poisson count sits well inside
    # 5 sigma of its mean over a scatter this size.
    rows, by_class, model = _class_counts_and_expectations(1.0)
    counts = {kind: sum(1 for row in rows if row[3] == kind) for kind in scatter.SCATTERED_KINDS}
    neutron, hole = ("neutron-star", None), ("black-hole", "stellar")
    assert by_class[neutron] > by_class[hole] > 0
    assert by_class[neutron] / by_class[hole] == pytest.approx(model[neutron] / model[hole], rel=0.03)
    expected = sum(scatter.shell_expected(SHAPE, shell_index, high, EDGE_PC, E_VALUE, 1.0)
                   for shell_index, high in EXTENTS)
    assert sum(counts.values()) == pytest.approx(expected, rel=0.15)


def test_the_nucleus_is_a_quasar_or_the_supermassive_black_hole_at_the_origin(monkeypatch):
    monkeypatch.setattr(tuning, "QUASAR_ACTIVE_NUCLEUS_CHANCE", 1.0)
    quasar = _as_dict(scatter.nucleus_row(9, SHAPE))
    assert quasar["kind"] == "quasar" and quasar["subtype"] is None
    monkeypatch.setattr(tuning, "QUASAR_ACTIVE_NUCLEUS_CHANCE", 0.0)
    hole = _as_dict(scatter.nucleus_row(9, SHAPE))
    assert hole["kind"] == "black-hole" and hole["subtype"] == scatter.NUCLEUS_SUBTYPE
    mass = density.central_black_hole_mass_solar(SHAPE)
    for row in (quasar, hole):
        assert row["mass_solar"] == mass          # either way the galaxy's own central black hole (GEN.402)
        assert (row["shell_index"], row["band_index"], row["wedge_index"]) == scatter.NUCLEUS_ADDRESS
        assert (row["position_x_mpc"], row["position_y_mpc"], row["position_z_mpc"]) == (0, 0, 0)
    assert scatter.nucleus_row(9, SHAPE) == scatter.nucleus_row(9, SHAPE)


REACH_SHELL = 65_535
"""int: The grid's default reach, 262 kpc at the default edge."""
REACH_PC = (REACH_SHELL + 0.5) * EDGE_PC


def _hypervelocity(seed, extents=EXTENTS, reach_shell=REACH_SHELL):
    return [_as_dict(row) for row in scatter.hypervelocity_rows(extents, EDGE_PC, seed, reach_shell)]


def test_hypervelocity_stars_fly_outward_from_the_center_at_their_speed():
    rows = list(scatter.hypervelocity_rows(EXTENTS, EDGE_PC, 4, REACH_SHELL))
    low, high = (n * REACH_PC / (tuning.HYPERVELOCITY_COUNT_RADIUS_KPC * 1000.0)
                 for n in tuning.HYPERVELOCITY_STARS_PER_GALAXY)
    assert low - 1 <= len(rows) <= high + 1
    assert rows == list(scatter.hypervelocity_rows(EXTENTS, EDGE_PC, 4, REACH_SHELL))
    speeds = tuning.HYPERVELOCITY_STAR_SPEED_RANGE_KMS
    for row in map(_as_dict, rows[:300]):
        point = (row["position_x_mpc"], row["position_y_mpc"], row["position_z_mpc"])
        velocity = (row["velocity_x_kms"], row["velocity_y_kms"], row["velocity_z_kms"])
        assert row["kind"] == "hypervelocity-star"
        assert speeds[0] * 0.999 <= math.sqrt(sum(v * v for v in velocity)) <= speeds[1] * 1.001
        assert sum(p * v for p, v in zip(point, velocity)) >= 0.0
        address = sector_address_at(tuple(value / 1000 for value in point), EDGE_PC)
        assert address == (row["shell_index"], row["band_index"], row["wedge_index"])


def test_hypervelocity_stars_are_placed_by_the_seed_alone_none_redrawn_for_the_outline():
    """GEN.238: the outline test is gone, so the number placed is the number wanted (a function of the seed and the
    reach), the stars lie uniformly in distance out to the reach, and almost all of them are beyond the outline."""
    rows = _hypervelocity(4)
    assert len(rows) == len(_hypervelocity(4, extents=[(0, 0)]))      # the disk's outline no longer matters
    assert len(rows) == len(_hypervelocity(4, extents=[(0, 0), (1, 1)], reach_shell=REACH_SHELL))
    distances = sorted(math.sqrt(row["position_x_mpc"] ** 2 + row["position_y_mpc"] ** 2 + row["position_z_mpc"] ** 2)
                       / 1000.0 for row in rows)
    count = len(distances)
    assert count > 1000 and distances[-1] <= REACH_PC
    # Uniform in distance: the share within each quarter of the reach is a quarter, to four standard errors.
    for quarter in (1, 2, 3):
        share = sum(d <= quarter * REACH_PC / 4 for d in distances) / count
        assert abs(share - quarter / 4) < 4 * math.sqrt(0.25 * 0.75 / count)
    outside = sum(row["shell_index"] > max(shell for shell, _ in EXTENTS) for row in rows)
    assert outside / count > 0.99
    # A different reach is a different, proportionally larger count: the density falls as r^-2.
    half = _hypervelocity(4, reach_shell=REACH_SHELL // 2)
    assert 0.35 < len(half) / count < 0.65


def test_the_special_rows_leave_out_filled_cells():
    rows = scatter.special_rows(EXTENTS, EDGE_PC, 4, SHAPE)
    assert tuple(rows[0][:3]) == scatter.NUCLEUS_ADDRESS
    left = scatter.special_rows(EXTENTS, EDGE_PC, 4, SHAPE, filled={scatter.NUCLEUS_ADDRESS})
    assert tuple(left[0][:3]) != scatter.NUCLEUS_ADDRESS
    assert len(left) == len(rows) - 1 or len(left) < len(rows)


def _scatter_args(mysql_config, *extra):
    """Parsed `planetgen scatter` arguments (`--mass` stands in when `extra` names no kind: the scatter functions take
    their kind from the function called); a `--phenomenon-min-mass` below the presets (1, to keep the tests'
    scatters small) is set after the parser has checked the rest."""
    from tests.test_bright_star_scatter import SCATTER_KINDS
    extra = list(extra or ("--phenomenon-min-mass", "1"))
    mass = None
    if "--phenomenon-min-mass" in extra:
        at = extra.index("--phenomenon-min-mass")
        mass = float(extra[at + 1])
        del extra[at:at + 2]
    if not any(kind in extra for kind in SCATTER_KINDS):
        extra.insert(0, "--mass")
    parser = argparse.ArgumentParser(prefix_chars='-+')
    generate_cli.add_scatter_arguments(parser)
    args = parser.parse_args([
        "--mysql-host", mysql_config.host, "--mysql-port", str(mysql_config.port),
        "--mysql-user", mysql_config.user, "--mysql-password", mysql_config.password,
        "--mysql-database", mysql_config.database, "--workers", "1",
        *extra,
    ])
    generate_cli.validate_scatter_args(args, parser)
    args.phenomenon_min_mass = mass
    return args


def test_the_mass_limit_must_be_a_preset(mysql_config):
    parser = argparse.ArgumentParser(prefix_chars='-+')
    generate_cli.add_scatter_arguments(parser)
    for value, ok in (("8", True), ("14", True), ("20", True), ("7", False), ("13", False), ("21", False)):
        args = parser.parse_args(["--mass", "--phenomenon-min-mass", value])
        if ok:
            generate_cli.validate_scatter_args(args, parser)
        else:
            with pytest.raises(SystemExit):
                generate_cli.validate_scatter_args(args, parser)
    assert parser.parse_args(["--mass"]).phenomenon_min_mass is None
    assert tuning.PHENOMENON_MIN_MASS_PRESETS[0] == 8.0 and tuning.PHENOMENON_MIN_MASS_SOLAR == 14.0


GALAXY_SEED = bytes.fromhex("c4ca4238a0b923820dcc509a6f75849b")
"""bytes: The galaxy seed every test here draws from. The toy galaxy reaches about 36 pc, so the number of
hypervelocity stars the scatter places (`round(log-uniform(1e3, 1e4) x reach / 100000)`) is 0 for about one seed in six,
and a test that needs one failed on that draw alone (TEST.238)."""


def _seed_galaxy(mysql_config):
    store.save_galaxy_shape(SHAPE, edge_pc=EDGE_PC, outer_shell_index=8,
                            expected_system_count_at_density_1=E_VALUE, config=mysql_config, cell_star_ceiling=1e12,
                            galaxy_seed=GALAXY_SEED)
    store.replace_galaxy_shells(EXTENTS, config=mysql_config)


def _rows(mysql_config, where="1 = 1"):
    conn = store.get_connection(mysql_config)
    try:
        return conn.execute(f"SELECT * FROM phenomenon_scatter WHERE {where} ORDER BY id").fetchall()
    finally:
        conn.close()


def test_the_scatter_lists_each_shells_phenomena_by_kind_like_the_star_scatter(mysql_config, monkeypatch):
    """Boss: the star scatter says what each shell got; the phenomena scatter gave only a final total."""
    from planetgen.util import log
    _seed_galaxy(mysql_config)
    messages = []
    monkeypatch.setattr(log, "normal", lambda message, *args, **kwargs: messages.append(message))
    summary = run_plan.scatter_phenomena(_scatter_args(mysql_config, "--workers", "1"))
    shell_lines = [m for m in messages if m.startswith("Phenomena, shell")]
    assert shell_lines and all(": placed " in m for m in shell_lines)
    assert all(" (unit " in m and " phenomena expected): placed " in m for m in shell_lines)
    assert any(m.startswith("Special phenomena: ") for m in messages)
    assert any(m.startswith("Phenomena landed in ") and " runs of shells." in m for m in messages)
    final = next(m for m in messages if m.startswith("Placed "))
    for label, count in summary["counts"].items():  # only what was created, like the star count
        assert f"{count:,} {label}" in final, label
    listed = {item.split(" ", 1)[1] for item in final.split(": ", 1)[1].split(";")[0].split(", ")}
    for label in scatter.EXPECTED_LABELS:  # whole labels: "magnetar neutron-star" is not a "neutron-star"
        assert (label in listed) == bool(summary["counts"].get(label)), label
    assert " 0 " not in final
    placed = sum(int(m.split(": placed ")[1].split(" phenomena:")[0].replace(",", "")) for m in shell_lines)   # "placed 2,032 phenomena: ..." (API.33)
    assert placed <= summary["total"]


def test_the_phenomena_line_counts_the_rows_to_place_not_the_progress_weight(mysql_config, monkeypatch):
    """GEN.397: the line said "about N to place" with the bar's weight (the expected rows plus a cost per band)."""
    from planetgen.util import log
    _seed_galaxy(mysql_config)
    messages = []
    monkeypatch.setattr(log, "normal", lambda message, *args, **kwargs: messages.append(message))
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    conn = store.get_connection(mysql_config)
    try:
        stored = store.get_galaxy_shape(conn).shape  # the run draws the structure from the stored galaxy seed
    finally:
        conn.close()
    expected = sum(scatter.shell_expected(stored, shell, high, EDGE_PC, E_VALUE, 1.0) for shell, high in EXTENTS)
    line = next(m for m in messages if m.startswith("Phenomena: about "))
    assert line.startswith(f"Phenomena: about {round(expected):,} phenomena to place in {len(EXTENTS):,} shells")
    weight = expected + run_plan.brightStars.BAND_WEIGHT_STARS * sum(2 * high + 1 for _shell, high in EXTENTS)
    assert round(weight) != round(expected)


def test_the_phenomena_lines_name_phenomena_and_the_units_add_up_to_the_total(mysql_config, monkeypatch):
    """PERF.194: the units' notes counted the bar's weight as "rows"; each now says the phenomena it is expected to place,
    and they add up to the stage line's total (to the rounding of each)."""
    import re
    from planetgen.util import log
    _seed_galaxy(mysql_config)
    messages = []
    monkeypatch.setattr(log, "normal", lambda message, *args, **kwargs: messages.append(message))
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    line = next(m for m in messages if m.startswith("Phenomena: about "))
    total = int(re.match(r"Phenomena: about ([\d,]+) phenomena to place", line).group(1).replace(",", ""))
    notes = {}
    for message in messages:
        found = re.search(r"\(unit ([\d,]+) of ([\d,]+), about ([\d,]+) phenomena expected\)", message)
        if found and message.startswith("Phenomena, "):
            notes[int(found.group(1).replace(",", ""))] = int(found.group(3).replace(",", ""))
    assert notes and abs(sum(notes.values()) - total) <= len(notes) + 1
    assert not any(" rows expected" in m or "to place in" in m and "phenomena to place" not in m for m in messages)


def test_a_plan_run_stores_the_scatter_and_its_seed_and_a_rerun_replaces_it(mysql_config):
    _seed_galaxy(mysql_config)
    summary = run_plan.scatter_phenomena(_scatter_args(mysql_config))
    stored = _rows(mysql_config)
    assert summary["total"] == len(stored) > 50
    kinds = {row["kind"] for row in stored}
    assert {"hypervelocity-star", "neutron-star"} <= kinds
    assert len([row for row in stored if row["shell_index"] == 0 and row["position_x_mpc"] == 0
                and row["kind"] in scatter.NUCLEUS_KINDS]) == 1
    conn = store.get_connection(mysql_config)
    try:
        seed = store.phenomenon_scatter_seed(conn)
    finally:
        conn.close()
    assert seed is not None

    assert {row["epoch_unix"] for row in stored if row["kind"] == "hypervelocity-star"} == {None}  # no orbit update yet
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    again = _rows(mysql_config)
    assert 50 < len(again)
    assert [row["id"] for row in again][0] == 1


def test_the_scatter_leaves_filled_sectors_out(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633)
    _seed_galaxy(mysql_config)
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 1
    address = (1, 0, 2)
    run_galaxy.generate_and_save_sector_at(args, address, sector_position_pc(*address, EDGE_PC), EDGE_PC)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    assert not _rows(mysql_config, "shell_index = 1 AND band_index = 0 AND wedge_index = 2")


def _busiest_cell(mysql_config, kind_filter):
    conn = store.get_connection(mysql_config)
    try:
        row = conn.execute(
            "SELECT shell_index, band_index, wedge_index, COUNT(*) AS n FROM phenomenon_scatter"
            f" WHERE {kind_filter} GROUP BY shell_index, band_index, wedge_index ORDER BY n DESC, shell_index LIMIT 1"
        ).fetchone()
    finally:
        conn.close()
    return (row["shell_index"], row["band_index"], row["wedge_index"])


def test_a_fill_builds_its_rows_at_their_stored_points_and_rolls_none_of_those_kinds(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633, TEST.422)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    address = _busiest_cell(mysql_config, "kind IN ('black-hole', 'neutron-star', 'supernova-remnant')")
    rows = store.phenomena_for_sector(store.get_connection(mysql_config), *address)
    assert rows
    wanted = {kind: sum(1 for row in rows if row["kind"] == kind) for kind in
              ("black-hole", "neutron-star", "supernova-remnant", "planetary-nebula", "hypervelocity-star")}

    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    position = sector_position_pc(*address, EDGE_PC)
    sector_id, _name, sector = run_galaxy.generate_and_save_sector_at(args, address, position, EDGE_PC)

    built = {}
    for entry in sector.phenomena:
        built[entry.phenomenon_type] = built.get(entry.phenomenon_type, 0) + 1
    for entry in sector.entries:       # a remnant that has companion stars or planets is the primary of a system (GEN.1893, `system_pass`), built all the same
        kind = {"BH": "black-hole", "NS": "neutron-star"}.get(getattr(getattr(entry.star_system, "star", None), "yerkes_class", None))
        if kind is not None:
            built[kind] = built.get(kind, 0) + 1
    for kind in ("black-hole", "neutron-star", "supernova-remnant"):
        assert built.get(kind, 0) == wanted[kind]
    assert built.get("nebula", 0) >= wanted["planetary-nebula"]
    hypervelocity = [entry for entry in sector.entries
                     if getattr(entry.star_system, "runaway_class", None) == "hypervelocity"]
    assert len(hypervelocity) == wanted["hypervelocity-star"]
    assert all(entry.star_system.runaway_speed_kms >= tuning.HYPERVELOCITY_STAR_SPEED_RANGE_KMS[0] * 0.999
               for entry in hypervelocity)
    # Every scatter row of the cell is now built.
    conn = store.get_connection(mysql_config)
    try:
        assert store.phenomena_for_sector(conn, *address) == []
        stored = conn.execute(
            "SELECT COUNT(*) AS n FROM phenomenon_scatter WHERE shell_index = ? AND band_index = ?"
            " AND wedge_index = ? AND built_at IS NOT NULL", address).fetchone()["n"]
    finally:
        conn.close()
    assert stored == len(rows)
    assert sector_id


def test_built_neutron_stars_sit_where_the_scatter_put_them(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633, TEST.422)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    address = _busiest_cell(mysql_config, "kind = 'neutron-star'")
    conn = store.get_connection(mysql_config)
    try:
        rows = [row for row in store.phenomena_for_sector(conn, *address) if row["kind"] == "neutron-star"]
    finally:
        conn.close()
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    run_galaxy.generate_and_save_sector_at(args, address, sector_position_pc(*address, EDGE_PC), EDGE_PC)
    conn = store.get_connection(mysql_config)
    try:
        stored = conn.execute(
            "SELECT center_x_pc, center_y_pc, center_z_pc FROM neutron_stars ORDER BY id").fetchall()
    finally:
        conn.close()
    assert len(stored) == len(rows)
    # Milliparsecs, both sides: sorting floats that differ in the last bit would order ties differently. A neutron star that is the primary of a
    # system (it has companion stars or planets, GEN.1893) is stored with the system's place and no center of its own, so it is not in `got`.
    want = sorted((row["position_x_mpc"], row["position_y_mpc"], row["position_z_mpc"]) for row in rows)
    got = sorted((round(row["center_x_pc"] * 1000), round(row["center_y_pc"] * 1000),
                  round(row["center_z_pc"] * 1000)) for row in stored if row["center_x_pc"] is not None)
    unplaced = sum(1 for row in stored if row["center_x_pc"] is None)
    remaining = list(want)
    for place in got:       # every placed star sits where its row put it
        remaining.remove(place)
    assert len(remaining) == unplaced


def test_the_same_row_builds_the_same_object(mysql_config):
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    address = _busiest_cell(mysql_config, "kind = 'black-hole'")
    conn = store.get_connection(mysql_config)
    try:
        row = [r for r in store.phenomena_for_sector(conn, *address) if r["kind"] == "black-hole"][0]
    finally:
        conn.close()

    def build():
        from planetgen.galaxy.sector import SpaceSector
        sector = SpaceSector(name="Probe")
        args = run_galaxy._default_generation_args(config=mysql_config)
        entry = run_sector._seeded_build(row["seed"], lambda: run_sector._build_scattered(
            sector, args, row, (0.0, 0.0, 0.0), 1000.0))
        return entry.phenomenon

    first, second = build(), build()
    assert first.mass == second.mass and first.mass_class == second.mass_class


def test_a_galaxy_with_no_scatter_still_rolls_its_own(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633, TEST.422)
    _seed_galaxy(mysql_config)
    conn = store.get_connection(mysql_config)
    try:
        assert store.phenomenon_scatter_seed(conn) is None
    finally:
        conn.close()
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    address = (0, 0, 0)
    _id, _name, sector = run_galaxy.generate_and_save_sector_at(
        args, address, sector_position_pc(*address, EDGE_PC), EDGE_PC)
    # The core sector's nucleus is rolled at fill, as before.
    assert [entry for entry in sector.phenomena if entry.phenomenon_type in ("quasar", "black-hole")]


def test_the_nucleus_row_builds_the_nucleus_and_the_fill_rolls_none(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633, TEST.422)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    address = scatter.NUCLEUS_ADDRESS
    _id, _name, sector = run_galaxy.generate_and_save_sector_at(
        args, address, sector_position_pc(*address, EDGE_PC), EDGE_PC)
    nuclei = [entry for entry in sector.phenomena if entry.phenomenon_type == "quasar"
              or (entry.phenomenon_type == "black-hole" and entry.phenomenon.mass_class == "supermassive")]
    assert len(nuclei) == 1


# --- The mass cut (GEN.166 to GEN.168) ---

def test_the_share_above_the_cut_follows_each_mass_law():
    # The neutron stars follow the slow pulsars' Gaussian (1.49 +- 0.19) held to 1.1 to 2.2.
    normal = NormalDist(1.49, 0.19)
    assert scatter.share_above("neutron-star", None, 2.0) == pytest.approx(
        (normal.cdf(2.2) - normal.cdf(2.0)) / (normal.cdf(2.2) - normal.cdf(1.1)))
    assert scatter.share_above("neutron-star", None, 20.0) == 0.0
    assert scatter.share_above("black-hole", "stellar", 10.0) == pytest.approx(10.0 / 15.0)
    assert scatter.share_above("black-hole", "stellar", 20.0) == 0.0
    assert scatter.share_above("black-hole", "intermediate", 20.0) == 1.0
    assert scatter.share_above("black-hole", "intermediate", 1e3) == pytest.approx(2.0 / 3.0)
    assert scatter.share_above("planetary-nebula", None, 1e9) == 1.0
    assert scatter.mass_range("black-hole", "stellar", 10.0, True) == (10.0, 20.0)
    assert scatter.mass_range("black-hole", "stellar", 10.0, False) == (5.0, 10.0)
    assert scatter.mass_range("neutron-star", None, 20.0, False) == (1.1, 2.2)
    assert scatter.mass_range("supernova-remnant", None, 20.0, True) is None
    # The stellar-mass black holes follow the metallicity (GEN.563); the intermediate-mass ones keep the rate they had,
    # 3e-6 of 7e-5 per pc^3 at the reference density.
    assert scatter.class_rate_per_star("black-hole", "stellar") == pytest.approx(remnant_density.base_rate_per_star())
    assert scatter.class_rate_per_star("black-hole", "intermediate") == pytest.approx(3.0e-6 * 7.0e-5 / 0.14)


def test_a_mass_range_truncates_the_remnant_mass_draw():
    from planetgen.generation.config import SystemConfig
    from planetgen.generation.phenomena.compact_remnant import BlackHole, NeutronStar
    for _ in range(50):
        assert 10.0 <= BlackHole(SystemConfig(), mass_class="stellar", mass_range=(10.0, 20.0)).mass_solar <= 20.0
        hole = BlackHole(SystemConfig(), mass_class="intermediate", mass_range=(1e3, 1e5))
        assert hole.mass_class == "intermediate" and hole.mass_solar >= 1e3
        assert 1.1 <= NeutronStar(SystemConfig(), mass_range=(1.1, 1.5)).mass_solar <= 1.5
    with pytest.raises(ValueError):
        BlackHole(SystemConfig(), mass_class="stellar", mass_range=(30.0, 40.0))


def test_the_default_cut_scatters_only_the_intermediate_mass_black_holes():
    rows = [row for shell_index, _high in EXTENTS for row in _shell(shell_index, seed=3, min_mass_solar=20.0)]
    kinds = {(row[3], row[4]) for row in rows}
    assert ("neutron-star", None) not in kinds
    assert ("black-hole", "stellar") not in kinds
    everything = [row for shell_index, _high in EXTENTS for row in _shell(shell_index, seed=3)]
    assert len(rows) < len(everything) / 20


def _class_counts_and_expectations(min_mass_solar):
    rows = [row for shell_index, _high in EXTENTS for row in _shell(shell_index, seed=3, min_mass_solar=min_mass_solar)]
    counts = {}
    for row in rows:
        counts[(row[3], row[4])] = counts.get((row[3], row[4]), 0) + 1
    expected = {}
    for shell_index, high in EXTENTS:
        for key, value in scatter.shell_expected_by_class(SHAPE, shell_index, high, EDGE_PC, E_VALUE,
                                                          min_mass_solar).items():
            expected[key] = expected.get(key, 0.0) + value
    return rows, counts, expected


def test_gen677_the_default_cut_scatters_stellar_black_holes_and_no_ordinary_neutron_star():
    """GEN.677: a run at the 14 solar mass cut placed about 86,000 black holes per shell pair and no neutron star that is
    not a magnetar. The cut is the reason, not the rates: every ordinary neutron star is under 2.2 solar masses and is
    drawn by the sector that holds it, while the 40% of the stellar black holes (5 to 20) above 14 are scattered; each
    class is placed at the count its model rate gives."""
    rows, counts, expected = _class_counts_and_expectations(tuning.PHENOMENON_MIN_MASS_SOLAR)
    assert ("neutron-star", None) not in counts
    assert counts[("black-hole", "stellar")] == pytest.approx(expected[("black-hole", "stellar")], rel=0.05)
    assert all(row[12] >= tuning.PHENOMENON_MIN_MASS_SOLAR for row in rows if (row[3], row[4]) == ("black-hole", "stellar"))
    # the share above the cut is the model's, and the rate behind it is the remnant model's per star
    assert scatter.share_above("black-hole", "stellar", 14.0) == pytest.approx(0.4)
    assert scatter.class_rate_per_star("black-hole", "stellar") == pytest.approx(remnant_density.base_rate_per_star())


def test_gen677_with_every_mass_scattered_both_remnant_classes_follow_their_model_counts():
    _rows, counts, expected = _class_counts_and_expectations(1.0)
    for key in (("black-hole", "stellar"), ("neutron-star", None)):
        assert counts[key] == pytest.approx(expected[key], rel=0.05), key
    # Neutron stars are what the black holes leave (GEN.554): per star the model has them in the ratio of the leavings, the
    # bound neutron stars fixed by the census and the failed share the rest of the massive stars (about 1.5 to 1 here, the model's)
    ratio = counts[("neutron-star", None)] / counts[("black-hole", "stellar")]
    assert ratio > 1.0
    assert ratio == pytest.approx(expected[("neutron-star", None)] / expected[("black-hole", "stellar")], rel=0.03)


def test_gen677_the_stage_line_says_what_the_cut_leaves_to_the_sectors():
    default = scatter.cut_summary(14.0)
    assert default.startswith("stellar black holes from 14 solar masses; the sectors draw the neutron stars (all under 2.2")
    assert "magnetars are scattered at every cut" in default
    assert scatter.cut_summary(1.0) == "all stellar black holes and all neutron stars"
    assert scatter.cut_summary(2.0) == "all stellar black holes and neutron stars from 2 solar masses"
    assert scatter.cut_summary(25.0).startswith("the sectors draw the stellar black holes (all under 20")


def test_the_sector_draws_what_the_scatter_left_below_the_cut():
    address, center = (2, 0, 3), sector_position_pc(2, 0, 3, EDGE_PC)
    first, _ = scatter.below_cut_draws(address, center, SHAPE, 5000.0, 20.0, 7)
    again, _ = scatter.below_cut_draws(address, center, SHAPE, 5000.0, 20.0, 7)
    assert first == again
    assert {(kind, subtype) for kind, subtype, _range, _count in first} <= {
        ("neutron-star", None), ("black-hole", "stellar")}
    for kind, subtype, mass_range, _count in first:
        assert mass_range == scatter.mass_range(kind, subtype, 20.0, False)
    # Below a cut under every mass law there is nothing left to draw.
    assert scatter.below_cut_draws(address, center, SHAPE, 5000.0, 1.0, 7)[0] == []
    # Over many sectors the counts follow the rate below the cut.
    cells = [(shell, band, wedge) for shell in range(2, 9) for band in range(-3, 4)
             for wedge in range(wedge_count(shell, band))]
    assert len(cells) > 1000
    total = sum(count for cell in cells for kind, _subtype, _range, count in
                scatter.below_cut_draws(cell, center, SHAPE, 100.0, 20.0, 7)[0] if kind == "neutron-star")
    mean = len(cells) * 100.0 * tuning.phenomenon_rate_per_star("neutron-star") * \
        remnant_distribution.placement_factor("neutron-star", center, SHAPE.disk_scale_height_pc)
    assert total == pytest.approx(mean, rel=0.2)


def test_a_scattered_black_hole_is_built_above_the_cut(mysql_config):
    from planetgen.galaxy.sector import SpaceSector
    row = {"kind": "black-hole", "subtype": "stellar", "seed": 99, "mass_solar": None}
    args = run_galaxy._default_generation_args(config=mysql_config)
    for seed in range(20):
        row["seed"] = seed
        entry = run_sector._seeded_build(seed, lambda: run_sector._build_scattered(
            SpaceSector(name="Probe"), args, row, (0.0, 0.0, 0.0), 1000.0, 12.0))
        assert entry.phenomenon.mass_solar >= 12.0 and entry.phenomenon.mass_class == "stellar"


def test_a_plan_records_its_cut_and_a_fill_draws_below_it(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633, TEST.422)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config, "--phenomenon-min-mass", "20"))
    conn = store.get_connection(mysql_config)
    try:
        seed, cut = store.phenomenon_scatter_settings(conn)
        kinds = {(row["kind"], row["subtype"]) for row in conn.execute("SELECT kind, subtype FROM phenomenon_scatter").fetchall()}
    finally:
        conn.close()
    assert cut == 20.0 and seed is not None
    assert ("neutron-star", None) not in kinds and ("black-hole", "stellar") not in kinds

    # Rates high enough that the sector surely draws some of each below the cut.
    bases = {kind: remnant_density.base_rate_per_star(kind) for kind in remnant_density.KINDS}
    monkeypatch.setattr(remnant_density, "base_rate_per_star", lambda kind="black-hole": 100.0 * bases[kind])
    monkeypatch.setattr(black_hole_formation, "share_cap", lambda unbound: 0.2)
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    address = (1, 0, 1)
    _id, _name, sector = run_galaxy.generate_and_save_sector_at(
        args, address, sector_position_pc(*address, EDGE_PC), EDGE_PC)
    neutron = [entry.phenomenon for entry in sector.phenomena if entry.phenomenon_type == "neutron-star"]
    stellar = [entry.phenomenon for entry in sector.phenomena if entry.phenomenon_type == "black-hole"
               and entry.phenomenon.mass_class == "stellar"]
    assert neutron and stellar
    assert all(1.1 <= remnant.mass_solar <= 2.2 for remnant in neutron)
    # The cut is in the anchor law's masses (GEN.554): a hole of a place with fewer metals than the sun's is stretched above 20.
    assert all(5.0 <= remnant.mass_solar <= tuning.BLACK_HOLE_MASS_TOP_SOLAR for remnant in stellar)


def test_a_scatter_without_a_flag_keeps_the_stored_cut(mysql_config):
    from tests.test_bright_star_scatter import _clear_args
    _seed_galaxy(mysql_config)
    run_plan.run_scatter(_scatter_args(mysql_config, "--mass", "--phenomenon-min-mass", "20"))   # the mass pass stores the cut
    args = _scatter_args(mysql_config, "--phenomena")
    assert args.phenomenon_min_mass is None
    run_plan.run_scatter(args)
    with pytest.raises(RuntimeError, match="clear-scatter --phenomena"):      # a scatter draws where none is stored
        run_plan.run_scatter(args)
    run_plan.run_clear_scatter(_clear_args(mysql_config, "--phenomena"))
    run_plan.run_scatter(args)
    conn = store.get_connection(mysql_config)
    try:
        assert store.phenomenon_scatter_settings(conn)[1] == 20.0
    finally:
        conn.close()


def test_phenomena_only_rescatters_at_a_new_cut(mysql_config):
    from tests.test_bright_star_scatter import _clear_args
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config, "--phenomenon-min-mass", "20"))
    few = len(_rows(mysql_config))
    run_plan.run_clear_scatter(_clear_args(mysql_config, "--phenomena"))
    args = _scatter_args(mysql_config, "--phenomenon-min-mass", "1", "--phenomena")
    run_plan.run_scatter(args)
    assert len(_rows(mysql_config)) > few
    conn = store.get_connection(mysql_config)
    try:
        assert store.phenomenon_scatter_settings(conn)[1] == 1.0
    finally:
        conn.close()


def test_a_scatter_with_no_stored_cut_draws_nothing_below_one(mysql_config, monkeypatch):
    first_fill.without_the_deepest_floor(monkeypatch)   # the toy galaxy's first fill would draw its thousands of stars (GEN.633, TEST.422)
    # A scatter recorded before v71 placed every mass: its sectors are
    # complete from their rows and draw no neutron star or black hole on top.
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config, "--phenomenon-min-mass", "20"))
    conn = store.get_connection(mysql_config)
    try:
        conn.execute("UPDATE galaxy_shape SET phenomenon_min_mass_solar = NULL")
        conn.commit()
    finally:
        conn.close()
    monkeypatch.setitem(tuning.PHENOMENON_RATE_SCALE, "neutron-star", 20.0)
    args = run_galaxy._default_generation_args(config=mysql_config)
    args.num_systems = 0
    address = (1, 0, 1)
    _id, _name, sector = run_galaxy.generate_and_save_sector_at(
        args, address, sector_position_pc(*address, EDGE_PC), EDGE_PC)
    # The galaxy's ejected neutron stars (GEN.238) are drawn in every cell whatever the scatter's cut.
    assert not [entry for entry in sector.phenomena if entry.phenomenon_type == "neutron-star"
                and getattr(entry.phenomenon, "ejecta_velocity_kms", None) is None]


def test_the_phenomenon_scatter_has_a_bar_that_ends_full(mysql_config, tmp_path, monkeypatch):
    """UX.83: the scatter reports a bar of its own (to the terminal and the Generate page's progress file)."""
    from planetgen.queue import progress_file

    monkeypatch.setenv(progress_file.ENV_VAR, str(tmp_path / "progress.json"))
    monkeypatch.setattr(tuning, "PROGRESS_BAR_SECONDS", 0.0)   # whatever stats a neighbouring test left, the bar draws at once
    reports = []
    real = progress_file.report

    def record(completed, total=None, description=None, **kwargs):
        reports.append((description, completed, total))
        real(completed, total, description, **kwargs)

    monkeypatch.setattr(progress_file, "report", record)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    bar = [report for report in reports if report[0].startswith("Phenomena (")]
    assert bar and bar[0][1] == 0 and bar[0][2] > 0
    assert bar[-1][0].startswith(f"Phenomena ({len(EXTENTS):,} of {len(EXTENTS):,} shells)")
    assert bar[-1][1] == pytest.approx(bar[-1][2])


def test_every_stage_of_the_phenomenon_scatter_draws_a_bar(mysql_config, tmp_path, monkeypatch):
    """UX.84: the shells, the special rows, their insert, the indexes and the stamp are each a step with a bar (the
    clear before them is the stage's `prepare`, which runs in a worker before anything is drawn)."""
    from planetgen.queue import progress_file

    monkeypatch.setenv(progress_file.ENV_VAR, str(tmp_path / "progress.json"))
    monkeypatch.setattr(tuning, "PROGRESS_BAR_SECONDS", 0.0)
    descriptions = []
    real = progress_file.report

    def record(completed, total=None, description=None, **kwargs):
        descriptions.append(description)
        real(completed, total, description, **kwargs)

    monkeypatch.setattr(progress_file, "report", record)
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    # The finishing unit's quarters are followed by polling, so a quick phase can pass between two looks: the bar it
    # opens with is always seen.
    for stage in ("Phenomena (", "Drawing the special phenomena"):
        assert any(text and text.startswith(stage) for text in descriptions), (stage, descriptions)


# --- The neutron star and black hole limit (GEN.195) ---

def _compact_args(mysql_config, stellar, compact):
    args = _scatter_args(mysql_config, "--phenomenon-min-mass", "1")
    args.phenomenon_min_mass = stellar
    args.compact_min_mass = compact
    return args


def test_the_compact_limit_must_be_a_preset_or_star():
    parser = argparse.ArgumentParser(prefix_chars='-+')
    generate_cli.add_scatter_arguments(parser)
    for value, ok in (("1", True), ("2", True), ("4", True), ("6", True), ("star", True), ("3", False),
                      ("8", False), ("0.5", False)):
        args = parser.parse_args(["--phenomena", "--compact-min-mass", value])
        if ok:
            generate_cli.validate_scatter_args(args, parser)
        else:
            with pytest.raises(SystemExit):
                generate_cli.validate_scatter_args(args, parser)
    assert parser.parse_args(["--phenomena"]).compact_min_mass is None
    assert parser.parse_args(["--phenomena", "--compact-min-mass", "star"]).compact_min_mass \
        == tuning.COMPACT_MIN_MASS_STAR


def test_the_galaxy_command_takes_the_compact_limit_too():
    parser = argparse.ArgumentParser(prefix_chars='-+')
    generate_cli.add_galaxy_arguments(parser)
    args = parser.parse_args(["--compact-min-mass", "2"])
    assert args.compact_min_mass == 2.0
    bad = parser.parse_args(["--compact-min-mass", "3"])
    with pytest.raises(SystemExit):
        generate_cli.validate_galaxy_args(bad, parser)


def test_stars_and_compact_objects_have_their_own_limits(mysql_config):
    """A compact limit of its own cuts the neutron stars and black holes while the stellar limit stays put."""
    conn = store.get_connection(mysql_config)
    try:
        args = _compact_args(mysql_config, 20.0, None)
        assert run_plan._stellar_mass_limit(args, conn) == 20.0 and run_plan._compact_mass_limit(args, conn) == 20.0
        args.compact_min_mass = tuning.COMPACT_MIN_MASS_STAR
        assert run_plan._compact_mass_limit(args, conn) == 20.0
        args.compact_min_mass = 2.0
        assert run_plan._stellar_mass_limit(args, conn) == 20.0 and run_plan._compact_mass_limit(args, conn) == 2.0
    finally:
        conn.close()


def test_the_compact_limit_alone_decides_the_neutron_stars_and_black_holes_placed(mysql_config):
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_compact_args(mysql_config, 20.0, 1.0))
    many = _rows(mysql_config, "kind IN ('neutron-star', 'black-hole')")
    run_plan.scatter_phenomena(_compact_args(mysql_config, 1.0, 6.0))
    few = _rows(mysql_config, "kind IN ('neutron-star', 'black-hole')")
    assert len(many) > len(few) > 0
    conn = store.get_connection(mysql_config)
    try:
        assert store.phenomenon_scatter_settings(conn)[1] == 6.0
    finally:
        conn.close()


def test_a_star_setting_compact_limit_follows_the_stellar_limit(mysql_config):
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_compact_args(mysql_config, 20.0, tuning.COMPACT_MIN_MASS_STAR))
    conn = store.get_connection(mysql_config)
    try:
        assert store.phenomenon_scatter_settings(conn)[1] == 20.0
    finally:
        conn.close()


@pytest.mark.parametrize("stellar", tuning.PHENOMENON_MIN_MASS_PRESETS)
@pytest.mark.parametrize("compact", tuning.COMPACT_MIN_MASS_PRESETS + (tuning.COMPACT_MIN_MASS_STAR,))
def test_the_central_black_hole_or_quasar_exists_whatever_the_limits(mysql_config, stellar, compact):
    """GEN.195, hard requirement: the nucleus ignores both limits, for every combination of the two."""
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_compact_args(mysql_config, stellar, compact))
    nuclei = _rows(mysql_config, "(kind = 'quasar') OR (kind = 'black-hole' AND subtype = 'supermassive')")
    assert len(nuclei) == 1
    assert (nuclei[0]["shell_index"], nuclei[0]["band_index"], nuclei[0]["wedge_index"]) == scatter.NUCLEUS_ADDRESS


def test_the_nucleus_row_does_not_depend_on_any_limit():
    assert scatter.special_rows(EXTENTS, EDGE_PC, 3, SHAPE)[0] == scatter.nucleus_row(3, SHAPE)
    assert scatter.nucleus_row(3, SHAPE)[3] in scatter.NUCLEUS_KINDS


def test_every_scattered_black_hole_and_neutron_star_stores_a_mass_inside_its_class_range():
    rows = [_as_dict(row) for row in _shell() + _shell(OTHER_SHELL)] + [_as_dict(scatter.nucleus_row(5, SHAPE))]
    ranges = {("neutron-star", None): tuning.NEUTRON_STAR_MASS_RANGE_SOLAR,
              ("black-hole", "stellar"): (tuning.BLACK_HOLE_MASS_RANGE_SOLAR[0], tuning.BLACK_HOLE_MASS_TOP_SOLAR),  # GEN.554: a metal-poor place stretches the span
              ("black-hole", "intermediate"): tuning.BLACK_HOLE_INTERMEDIATE_MASS_RANGE_SOLAR,
              ("black-hole", "supermassive"): (tuning.BLACK_HOLE_SUPERMASSIVE_MIN_MASS_SOLAR, float("inf"))}
    seen = set()
    for row in rows:
        key = (row["kind"], row["subtype"])
        if key in ranges:
            low, high = ranges[key]
            assert low <= row["mass_solar"] <= high, key
            seen.add(key)
        else:
            assert row["mass_solar"] is None, key
    assert ("neutron-star", None) in seen and ("black-hole", "stellar") in seen


def test_the_mass_respects_the_cut_and_repeats_with_the_seed():
    rows = [_as_dict(row) for row in _shell(min_mass_solar=12.0)]
    assert all(row["mass_solar"] >= 12.0 for row in rows if row["mass_solar"] is not None and not scatter.is_pair(row["kind"], row["subtype"]))
    assert all(row["mass_solar"] <= 12.0 for row in rows if scatter.is_pair(row["kind"], row["subtype"]))      # GEN.263: a compact pair is drawn below the cut
    assert _shell(seed=8) == _shell(seed=8)


def test_a_built_scattered_object_has_the_stored_mass(mysql_config):
    from planetgen.galaxy.sector import SpaceSector
    args = run_galaxy._default_generation_args(config=mysql_config)
    for kind, subtype, mass in (("black-hole", "stellar", 13.5), ("black-hole", "intermediate", 4321.0),
                                ("black-hole", "supermassive", 3e6), ("neutron-star", None, 1.77)):
        row = {"kind": kind, "subtype": subtype, "seed": 3, "mass_solar": mass}
        entry = run_sector._seeded_build(3, lambda: run_sector._build_scattered(
            SpaceSector(name="Probe"), args, row, (0.0, 0.0, 0.0), 1000.0))
        assert entry.phenomenon.mass_solar == mass


def test_the_map_sizes_scattered_points_by_their_stored_mass(mysql_config):
    from planetgen.db import query
    sizes = [query.scattered_point_size(mass) for mass in (1.4, 2.2, 5.0, 20.0, 100.0, 1e5, 1e6, 1e8)]
    assert sizes == sorted(sizes) and len(set(sizes)) == len(sizes)
    assert sizes[0] >= query.SCATTERED_SIZE_MIN and sizes[-1] == 1.0
    # A heavier object is bigger across the class edges: the heaviest neutron star under the lightest black hole.
    assert query.scattered_point_size(tuning.NEUTRON_STAR_MASS_RANGE_SOLAR[1]) \
        < query.scattered_point_size(tuning.BLACK_HOLE_MASS_RANGE_SOLAR[0])
    assert query.scattered_point_size(tuning.BLACK_HOLE_MASS_RANGE_SOLAR[1]) \
        < query.scattered_point_size(tuning.BLACK_HOLE_INTERMEDIATE_MASS_RANGE_SOLAR[0])
    assert query.scattered_point_size(tuning.BLACK_HOLE_INTERMEDIATE_MASS_RANGE_SOLAR[1]) \
        < query.scattered_point_size(tuning.BLACK_HOLE_SUPERMASSIVE_MIN_MASS_SOLAR)

    conn = store.get_connection(mysql_config)
    try:
        conn.execute("DELETE FROM phenomenon_scatter")
        rows = [("neutron-star", None, 1.5), ("black-hole", "stellar", 10.0), ("black-hole", "stellar", 18.0),
                ("black-hole", "intermediate", 5000.0), ("black-hole", "stellar", None)]
        for index, (kind, subtype, mass) in enumerate(rows):
            conn.execute(
                "INSERT INTO phenomenon_scatter (shell_index, band_index, wedge_index, kind, subtype, "
                "position_x_mpc, position_y_mpc, position_z_mpc, seed, mass_solar) VALUES (0, 0, ?, ?, ?, ?, 0, 0, 1, ?)",
                (index, kind, subtype, 1000 * index, mass))
        conn.commit()
        points = query.galaxy_scattered_points_in_box(conn, (-10, -10, -10), (10, 10, 10), EDGE_PC, 50, False)
    finally:
        conn.close()
    by_mass = {point["mass_solar"]: point["size"] for point in points}
    assert by_mass[1.5] < by_mass[10.0] < by_mass[18.0] < by_mass[5000.0]
    unstored = [point for point in points if point["mass_solar"] is None]
    assert unstored and unstored[0]["size"] == 0.55
    # MAP.111: an unbuilt scattered point is outside the filled sectors, so "Charted only" dims it.
    assert [point["charted"] for point in points] == [False] * len(points)
    # MAP.208: drawn as bright as a star of its mass (a black hole a little dimmer), a massless one as a
    # one solar mass star.
    by_mass = {point["mass_solar"]: point for point in points}
    assert by_mass[10.0]["map_luminosity_sol"] == pytest.approx(
        stellar_evolution.map_luminosity_sol(10.0) * tuning.BLACK_HOLE_MAP_BRIGHTNESS, rel=1e-3)
    assert by_mass[1.5]["map_luminosity_sol"] == pytest.approx(stellar_evolution.map_luminosity_sol(1.5), rel=1e-3)
    assert by_mass[1.5]["map_luminosity_sol"] < by_mass[10.0]["map_luminosity_sol"] < by_mass[5000.0]["map_luminosity_sol"]
    assert unstored[0]["map_luminosity_sol"] == pytest.approx(tuning.BLACK_HOLE_MAP_BRIGHTNESS, rel=1e-3)


def test_a_scattered_point_is_charted_once_its_sector_is_built(mysql_config):
    """MAP.111: a coarse tile lists built scattered points too; only those are charted, so "Charted only" keeps
    them lit and dims the unbuilt ones."""
    from planetgen.db import query
    conn = store.get_connection(mysql_config)
    try:
        conn.execute("DELETE FROM phenomenon_scatter")
        for wedge, built in ((0, "NULL"), (1, "NOW()")):
            conn.execute(
                "INSERT INTO phenomenon_scatter (shell_index, band_index, wedge_index, kind, subtype, "
                "position_x_mpc, position_y_mpc, position_z_mpc, seed, mass_solar, built_at) "
                f"VALUES (0, 0, ?, 'black-hole', 'supermassive', ?, 0, 0, 1, 4.0e6, {built})",
                (wedge, 1000 * wedge))
        conn.commit()
        points = query.galaxy_scattered_points_in_box(conn, (-10, -10, -10), (10, 10, 10), EDGE_PC, 50, True)
    finally:
        conn.close()
    assert sorted(point["charted"] for point in points) == [False, True]
    assert {point["name"] for point in points if point["charted"]} == {"Black hole"}


def _index_names(conn):
    return {row["name"] for row in conn.execute(
        "SELECT DISTINCT INDEX_NAME AS name FROM information_schema.STATISTICS"
        " WHERE TABLE_SCHEMA = DATABASE() AND TABLE_NAME = 'phenomenon_scatter'").fetchall()}


def test_the_hand_built_insert_stores_the_same_rows_as_the_drivers(mysql_config):
    """PERF.73: numpy numbers, None and quotes come out of the table as the driver's own escaping stores them."""
    import numpy

    rows = [
        (1, 2, 3, "neutron-star", None, 10, -20, 30, None, None, None, 2 ** 63 - 1, 1.4, None, None),
        (4, -5, 6, "hypervelocity-star", "it's", -7, 8, -9, 1.5, -2.25, 1e-7, 7, None, None, None),
        (numpy.int64(2), numpy.int16(3), numpy.int32(4), "black-hole", "super\\massive", numpy.int64(-1), numpy.int64(2),
         numpy.int64(3), numpy.float64(0.1), None, None, numpy.uint64(5), numpy.float64(12.5), None, numpy.int64(9)),
    ]
    conn = store.get_connection(mysql_config)
    try:
        assert store.insert_phenomenon_scatter(conn, rows, batch_size=2) == 3
        conn.commit()
        stored = [tuple(row.values()) for row in conn.execute(
            f"SELECT {', '.join(store.PHENOMENON_SCATTER_COLUMNS)} FROM phenomenon_scatter ORDER BY id").fetchall()]
    finally:
        conn.close()
    expected = [tuple(None if v is None else (v.item() if hasattr(v, "item") else v) for v in row) for row in rows]
    assert stored == expected


def test_the_scatter_indexes_come_off_while_it_writes_and_go_back_once(mysql_config):
    conn = store.get_connection(mysql_config)
    try:
        assert set(store.PHENOMENON_SCATTER_INDEXES) <= _index_names(conn)
        store.drop_phenomenon_scatter_indexes(conn)
        assert not set(store.PHENOMENON_SCATTER_INDEXES) & _index_names(conn)
        store.drop_phenomenon_scatter_indexes(conn)  # nothing left to drop is fine
        store.add_phenomenon_scatter_indexes(conn)
        store.add_phenomenon_scatter_indexes(conn)
        assert set(store.PHENOMENON_SCATTER_INDEXES) <= _index_names(conn)
        for name, columns in store.PHENOMENON_SCATTER_INDEXES.items():
            built = [row["COLUMN_NAME"] for row in conn.execute(
                "SELECT COLUMN_NAME FROM information_schema.STATISTICS WHERE TABLE_SCHEMA = DATABASE()"
                " AND TABLE_NAME = 'phenomenon_scatter' AND INDEX_NAME = ? ORDER BY SEQ_IN_INDEX", (name,)).fetchall()]
            assert built == columns.split(", ")
    finally:
        conn.close()


def test_the_indexes_are_built_one_at_a_time_and_each_one_is_reported(mysql_config):
    conn = store.get_connection(mysql_config)
    try:
        store.drop_phenomenon_scatter_indexes(conn)
        assert [name for name, _columns in store.missing_phenomenon_scatter_indexes(conn)] == list(
            store.PHENOMENON_SCATTER_INDEXES)
        built = []
        store.add_phenomenon_scatter_indexes(
            conn, on_index=lambda name: built.append((name, set(store.PHENOMENON_SCATTER_INDEXES) & _index_names(conn))))
        # After each report that index exists, and the ones still to come do not yet.
        assert [name for name, _present in built] == list(store.PHENOMENON_SCATTER_INDEXES)
        for position, (name, present) in enumerate(built):
            assert present == set(list(store.PHENOMENON_SCATTER_INDEXES)[:position + 1])
        assert not store.missing_phenomenon_scatter_indexes(conn)
        again = []
        store.add_phenomenon_scatter_indexes(conn, on_index=again.append)
        assert again == []
    finally:
        conn.close()


def test_a_finished_scatter_leaves_its_indexes_in_place(mysql_config):
    _seed_galaxy(mysql_config)
    run_plan.scatter_phenomena(_scatter_args(mysql_config))
    conn = store.get_connection(mysql_config)
    try:
        assert set(store.PHENOMENON_SCATTER_INDEXES) <= _index_names(conn)
    finally:
        conn.close()
