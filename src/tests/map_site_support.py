"""
The map pages served with no database (TEST.70): the Flask site with the
`apiclient` functions the Galaxy Map and Sector Map pages call (and
`tilecache`'s reads behind the Galaxy Map's nodes and drill-down stages)
answered from fixture data held here, on a local server for headless
Chromium. `tests/test_web_map_behaviour.py` drives it; any browser test
that needs a map without MySQL can use `map_site` the same way.

The fixture galaxy is a real density shape (`build_galaxy_shape`, the
numbers `tests/test_js_unit.py` uses) with a few generated sectors near
the core; the drill-down stages are worked out from those sectors with
the same block math `queryDb.galaxy_stage` uses (`drill_chain_of`), so
the map can be walked from the whole galaxy down to a sector. The Sector
Map's sector holds stars across the luminosity range, a binary, a
nebula, a neutron star and two rogue planets.
"""

import contextlib
import math
import os
import threading

import pytest
from tests.served import make_quiet_server

from planetgen.web.app import create_app
from planetgen.api.config import Config

from planetgen.web.lib import apiclient  # noqa: E402
from planetgen.web.lib import tilecache  # noqa: E402
from planetgen.galaxy.density import build_galaxy_shape, shape_with_terms  # noqa: E402
from planetgen.galaxy.drill import STAGE_LEVELS, STAGE_TOP, DrillBlock, drill_chain_of, format_drill_key, parse_stage_key  # noqa: E402
from planetgen.galaxy.skeleton import expected_system_count_at_density_1  # noqa: E402
from planetgen.physics.units import pc_to_ly  # noqa: E402
from planetgen.api.limiter import API_LIMIT_OFF, PAGE_LIMITS_OFF  # noqa: E402

DB = "planetgen_map_fixture"
EDGE_PC = 4.0
OUTER_SHELL = 3749
SOLAR_LUMINOSITY_W = 3.828e26
SUN_RADIUS_KM = 695700.0

SECTOR_ID = 7
"""The sector `/sector/<id>` shows: shell 1, band 0, wedge 1."""
BESIDE_ID = 11
"""The sector beside Fixture Prime (the next wedge of the same shell and band), with two systems, one of them across the edge from
Fixture Prime's Middling Sun to its east (MAP.329)."""

# (id, shell, band, wedge, name): generated sectors, all in the core so a
# walk down the drill-down from the whole galaxy reaches them.
SECTORS = [
    (SECTOR_ID, 1, 0, 1, "Fixture Prime"),
    (8, 8, 0, 3, "Fixture Second"),
    (9, 9, 0, 5, "Fixture Shell Nine"),
    (10, 9, 1, 4, "Fixture High"),
    (BESIDE_ID, 1, 0, 2, "Fixture Beside"),
]


def _star(star_type, temperature_k, radius_solar, luminosity_solar):
    return {
        "star_type": star_type, "temperature_k": temperature_k,
        "radius_km": radius_solar * SUN_RADIUS_KM, "luminosity_w": luminosity_solar * SOLAR_LUMINOSITY_W,
    }


# (id, name, x, y, z in mpc from the sector's center, stars): a red dwarf
# at the dim end, a Sun, a giant, a 1000 L_sun supergiant and a binary.
SYSTEMS = [
    (701, "Dimmest Dwarf", -1200.0, 300.0, -200.0, [_star("M8V", 2600.0, 0.11, 0.0003)]),
    (702, "Middling Sun", 400.0, -500.0, 300.0, [_star("G2V", 5772.0, 1.0, 1.0)]),
    (703, "Orange Giant", 900.0, 800.0, -600.0, [_star("K1III", 4500.0, 15.0, 90.0)]),
    (704, "Blue Beacon", -300.0, -900.0, 700.0, [_star("B1Ib", 21000.0, 25.0, 1000.0)]),
    (705, "Twin Lamps", 100.0, 1100.0, 100.0,
     [_star("F5V", 6500.0, 1.4, 3.0), _star("M2V", 3500.0, 0.4, 0.03)]),
    # MAP.302: the substellar end of the stars (a brown dwarf is drawn as a star), a little brighter than the dimmest dwarf so that one stays
    # the dimmest.
    (706, "Cold Ember", -700.0, 600.0, 900.0, [_star("L1V", 2200.0, 0.1, 0.00035)]),
]

BESIDE_SYSTEMS = [
    (711, "Across The Edge", -80.0, -2150.0, 300.0, [_star("K5V", 4400.0, 0.7, 0.2)]),
    (712, "Far Corner", -1500.0, 1400.0, -900.0, [_star("G8V", 5300.0, 0.9, 0.6)]),
]
"""(id, name, x, y, z in mpc from Fixture Beside's center, stars). The first is 0.6 pc east of Fixture Prime's Middling Sun."""


def systems_of(sector_id):
    """The fixture systems of a sector."""
    return SYSTEMS if sector_id == SECTOR_ID else BESIDE_SYSTEMS if sector_id == BESIDE_ID else []


PHENOMENA = [
    {"id": 31, "type": "nebula", "name": "Fixture Veil", "descriptor": "emission", "radius_ly": 1.2,
     "distance_ly": 3.0, "offset_x_ly": 2.5, "offset_y_ly": -2.0, "offset_z_ly": 1.0},
    {"id": 41, "type": "neutron_star", "name": "Fixture Pulsar", "descriptor": "pulsar", "radius_ly": 0.0,
     "distance_ly": 2.0, "offset_x_ly": -2.5, "offset_y_ly": -2.5, "offset_z_ly": -1.0},
    {"id": 51, "type": "rogue_planet", "name": "Fixture Wanderer", "descriptor": "frozen", "radius_ly": 0.0,
     "distance_ly": 1.5, "offset_x_ly": 1.5, "offset_y_ly": 2.5, "offset_z_ly": -1.5, "class": "T"},
    {"id": 52, "type": "rogue_planet", "name": "Fixture Drifter", "descriptor": "frozen", "radius_ly": 0.0,
     "distance_ly": 2.5, "offset_x_ly": -1.0, "offset_y_ly": 3.0, "offset_z_ly": 2.0, "class": "T"},
    # MAP.302: the rest of the kinds a sector holds, so a test finds one of each.
    {"id": 61, "type": "black_hole", "name": "Fixture Abyss", "descriptor": "quiescent", "radius_ly": 0.0,
     "distance_ly": 3.5, "offset_x_ly": 3.0, "offset_y_ly": 1.0, "offset_z_ly": -2.0, "mass_solar": 9.0},
    {"id": 71, "type": "asteroid_field", "name": "Fixture Scatter", "descriptor": "rocky", "radius_ly": 0.6,
     "distance_ly": 2.8, "offset_x_ly": -3.0, "offset_y_ly": 0.5, "offset_z_ly": 2.5},
    {"id": 81, "type": "supernova_remnant", "name": "Fixture Ember Shell", "descriptor": "shell", "radius_ly": 1.0,
     "distance_ly": 3.2, "offset_x_ly": 0.5, "offset_y_ly": -3.0, "offset_z_ly": -2.5},
    {"id": 91, "type": "interstellar_comet", "name": "Fixture Visitor", "descriptor": "icy", "radius_ly": 0.0,
     "distance_ly": 1.8, "offset_x_ly": 2.0, "offset_y_ly": 0.0, "offset_z_ly": 3.0},
    {"id": 101, "type": "quasar", "name": "Fixture Beacon", "descriptor": "radio-loud", "radius_ly": 0.0,
     "distance_ly": 3.8, "offset_x_ly": -2.0, "offset_y_ly": 3.0, "offset_z_ly": -2.5},
]


STAR_FIELD_CENTER_PC = (3000.0, 0.0, 0.0)
"""Where the Galaxy Map's fixture stars sit: a field 40 pc across, well
away from the generated sectors near the core."""


def _star_field():
    """The Galaxy Map's fixture stars (a node's `stars`, the
    `galaxy_bright_stars_in_box` shape), luminosities 1e-4 to 1e5 L_sun."""
    import random

    from planetgen.galaxy.spherical import sector_address_at

    rng = random.Random(87)
    stars = []
    for i in range(240):
        lum = 10 ** rng.uniform(-4.0, 5.0)
        x = STAR_FIELD_CENTER_PC[0] + rng.uniform(-20.0, 20.0)
        y = STAR_FIELD_CENTER_PC[1] + rng.uniform(-20.0, 20.0)
        z = STAR_FIELD_CENTER_PC[2] + rng.uniform(-6.0, 6.0)
        shell, band, wedge = sector_address_at((x, y, z), EDGE_PC)
        temperature = 2600.0 + 30000.0 * (math.log10(lum) + 4.0) / 9.0 * rng.uniform(0.6, 1.0)
        stars.append({
            "id": 9000 + i, "name": None,
            "x": x, "y": y, "z": z,
            "luminosity_sol": float("%.4g" % lum), "temperature_k": round(temperature),
            "radius_sol": float("%.3g" % (lum ** 0.35)), "star_type": "fixture",
            "shell_index": shell, "band_index": band, "wedge_index": wedge,
            # Every star "generated" (in a filled sector) so its panel links to a system page.
            "system_id": SYSTEMS[i % len(SYSTEMS)][0],
        })
    return stars


STAR_FIELD = _star_field()

NEBULA_CLOUD = {
    "type": "nebula", "id": 801, "name": "Fixture Cloud", "descriptor": "dark", "class": "D",
    "radius_pc": 30.0, "x": STAR_FIELD_CENTER_PC[0] - 45.0, "y": STAR_FIELD_CENTER_PC[1], "z": STAR_FIELD_CENTER_PC[2],
}
"""The Galaxy Map's fixture nebula: beside the star field, big enough to draw
from its shape mesh once the view is on that block (MAP.103)."""


FIXTURE_CLUSTERS = (
    {"id": 1, "uid": "FE81000A2B-0000005-001", "kind": "globular_cluster", "name": None, "component_id": 1,
     "center_pc": [STAR_FIELD_CENTER_PC[0] + 70.0, STAR_FIELD_CENTER_PC[1] + 40.0, STAR_FIELD_CENTER_PC[2] + 5.0], "extent_pc": 25.0},
    {"id": 2, "uid": "FE81000A2B-0000005-002", "kind": "globular_cluster", "name": "Fixture Ball", "component_id": 2,
     "center_pc": [STAR_FIELD_CENTER_PC[0] - 80.0, STAR_FIELD_CENTER_PC[1] - 60.0, STAR_FIELD_CENTER_PC[2]], "extent_pc": 25.0},
)
"""MAP.224: two fixture globular clusters beside the star field, one with no name yet and one named (the `/api/containers` rows)."""


SECTOR_CLUSTER = {"id": 3, "uid": "FE81000A2B-0000005-003", "kind": "globular_cluster", "name": "Fixture Sector Ball", "component_id": 3,
                  "center_pc": [3.5, 2.0, 0.0], "extent_pc": 1.5}
"""MAP.381: a fixture cluster inside the first sector (`sector_cluster_site` serves it; the other sites have none there)."""

CLUSTER_COMPONENT = {"mass_solar": 2.0e5, "age_gy": 11.0, "metallicity_fe_h": -1.2, "half_mass_radius_pc": 4.0, "tidal_radius_pc": 40.0,
                     "king_w0": 7, "core_collapsed": False}
"""MAP.381: the `component` the fixture cluster's container record carries (the ball's King profile is made from it)."""


NEBULA_OVER_THE_FIELD = {
    "type": "nebula", "id": 802, "name": "Fixture Pall", "descriptor": "dark", "class": "D",
    "radius_pc": 14.0, "x": STAR_FIELD_CENTER_PC[0], "y": STAR_FIELD_CENTER_PC[1], "z": STAR_FIELD_CENTER_PC[2],
}
"""A second fixture nebula, right over the star field, so a close view of that
block (all unfilled space: the generated sectors are in the core) is inside it."""
NEBULAE = (NEBULA_CLOUD, NEBULA_OVER_THE_FIELD)

SCATTERED_NEBULAE = (
    {"type": "planetary_nebula", "id": "s9001", "name": "Planetary nebula (uncharted)", "descriptor": "scattered", "luminosity_sol": 0.0,
     "scattered": True, "size": 0.4, "charted": False, "map_luminosity_sol": 0.0, "mass_solar": None,
     "x": STAR_FIELD_CENTER_PC[0] - 70.0, "y": STAR_FIELD_CENTER_PC[1] + 30.0, "z": STAR_FIELD_CENTER_PC[2]},
    {"type": "supernova_remnant", "id": "s9002", "name": "Supernova remnant (uncharted)", "descriptor": "scattered", "luminosity_sol": 0.0,
     "scattered": True, "size": 0.4, "charted": False, "map_luminosity_sol": 0.0, "mass_solar": None,
     "x": STAR_FIELD_CENTER_PC[0] + 80.0, "y": STAR_FIELD_CENTER_PC[1] - 30.0, "z": STAR_FIELD_CENTER_PC[2]},
)
"""Two scattered nebulae no sector has built (MAP.179): a node of 81 sectors or fewer lists the ones inside it among its `points`, as
the real node does, for the map to mark."""

FIELD_CLOUD = {
    "type": "nebula", "id": "field-1.2.3.4", "name": None, "descriptor": "dark", "class": "N", "radius_pc": 9.0, "field": True,
    "x": STAR_FIELD_CENTER_PC[0] + 60.0, "y": STAR_FIELD_CENTER_PC[1] + 40.0, "z": STAR_FIELD_CENTER_PC[2],
}
"""A cloud of the seed no sector has stored (MAP.178): a node of 81 sectors or fewer lists it among its clouds, with `field` set. It is not in
`NEBULAE`, so the tests that count the stored nebulae do not find it."""


def _nebula_group_field():
    """Sixty emission, reflection and diffuse nebulae spread over about 2 kpc round the star field: what the nodes list as
    their `nebula_regions` (MAP.176). They are not in `NEBULAE`, so no other test finds a new cloud."""
    import random

    from planetgen.galaxy.spherical import sector_address_at

    rng = random.Random(176)
    found = []
    for i in range(60):
        family, letter = (("emission", "H"), ("reflection", "R"), ("diffuse", "C"))[i % 3]
        x = STAR_FIELD_CENTER_PC[0] + rng.uniform(-1000.0, 1000.0)
        y = STAR_FIELD_CENTER_PC[1] + rng.uniform(-1000.0, 1000.0)
        z = STAR_FIELD_CENTER_PC[2] + rng.uniform(-40.0, 40.0)
        found.append({"family": family, "class": letter, "radius_pc": rng.uniform(8.0, 30.0), "x": x, "y": y, "z": z,
                      "address": sector_address_at((x, y, z), EDGE_PC)})
    return found


NEBULA_GROUP_FIELD = _nebula_group_field()
"""list: The fixture nebulae that only the nodes' `nebula_regions` list."""


def nebula_regions_of(block, field=None, limit=600):
    """What a real node of `block` lists as `nebula_regions` for `field` (default `NEBULA_GROUP_FIELD`): one group for each
    child block that holds a nebula center, largest volume first (`db.nodes.node_nebula_regions`); none for a block whose
    children are not a nebula level (above 729 or below 9)."""
    from planetgen.galaxy.drill import DRILL_STEP, drill_chain_of
    from planetgen.galaxy.nebula_blocks import LEVELS

    if block.m // DRILL_STEP not in LEVELS:
        return []
    groups = {}
    for nebula in NEBULA_GROUP_FIELD if field is None else field:
        chain = drill_chain_of(*nebula["address"])
        here = next(i for i, c in enumerate(chain) if c.m == block.m)
        if tuple(chain[here])[1:] != tuple(block)[1:]:
            continue
        groups.setdefault(chain[here + 1], []).append(nebula)
    listed = []
    for child, members in groups.items():
        volumes = [4.0 / 3.0 * math.pi * n["radius_pc"] ** 3 for n in members]
        total = sum(volumes)
        center = [sum(v * n[axis] for v, n in zip(volumes, members)) / total for axis in "xyz"]
        shares = {}
        for v, n in zip(volumes, members):
            shares[n["family"]] = shares.get(n["family"], 0.0) + v / total
        letters = {}
        for v, n in zip(volumes, members):
            letters[n["class"]] = letters.get(n["class"], 0.0) + v
        listed.append({
            "key": format_drill_key(child), "count": len(members), "volume_pc3": total, "center": center,
            "radius_pc": max(math.dist(center, [n[axis] for axis in "xyz"]) + n["radius_pc"] for n in members),
            "cover": 0.03 + 0.001 * min(len(members), 70),    # MAP.429: a stored share of the block, at or over the map's floor (3 percent), rising with the members
            "shares": shares, "class": max(letters, key=letters.get)})
    listed.sort(key=lambda region: (-region["volume_pc3"], region["key"]))
    return listed[:limit]


def nebula_volume_payload(key):
    """What `GET /api/galaxy/nebula-volume?key=` answers for the fixture's nebulae (the two clouds and the group field), sampled by
    the real sampler from a stand-in density (MAP.365)."""
    import base64

    from planetgen.db.nebula_volumes import inside_block
    from planetgen.galaxy import nebula_blocks, nebula_volume
    from planetgen.galaxy.drill import LANES_KEY, parse_node_key
    from planetgen.galaxy.nodecut import block_box
    from tests import nebula_density_stand_in as stand_in

    if key == LANES_KEY:      # MAP.430: the far-zoom gas lanes, sampled by the real lane sampler from a stand-in gas patch about the fixture's stars
        packed = nebula_volume.pack(nebula_volume.sample_lanes(stand_in.lane_density, 6000.0, nebula_blocks.FAMILIES.index("dark")))
        return {"key": key, "format": "NVOL1", "level": packed[5], "count": int.from_bytes(packed[6:10], "little"),
                "data": base64.b64encode(packed).decode("ascii")}
    block = parse_node_key(key)
    lo, hi = block_box(block, EDGE_PC)
    found = []
    for cloud in list(NEBULAE) + [dict(n, descriptor=n["family"]) for n in NEBULA_GROUP_FIELD]:
        gap = math.sqrt(sum(max(lo[i] - c, 0.0, c - hi[i]) ** 2 for i, c in enumerate((cloud["x"], cloud["y"], cloud["z"]))))
        if gap > cloud["radius_pc"]:
            continue
        family = cloud.get("family") or ("dark" if cloud.get("descriptor") == "dark" else "diffuse")
        found.append({"x": cloud["x"], "y": cloud["y"], "z": cloud["z"], "radius_pc": cloud["radius_pc"], "family": family})
    volume = nebula_volume.sample_group(found, inside_block(block, EDGE_PC), stand_in.density, stand_in.FORM_LEVEL,
                                        stand_in.MAX_DETAIL, nebula_blocks.FAMILIES)
    packed = nebula_volume.pack(volume)
    return {"key": key, "format": "NVOL1", "level": packed[5], "count": int.from_bytes(packed[6:10], "little"),
            "data": base64.b64encode(packed).decode("ascii")}


def single_nebula_volume_payload(nebula_id):
    """What `GET /api/nebulae/<id>/volume` answers for a fixture nebula: that one cloud sampled alone by the real sampler from the stand-in
    density, whole (MAP.142)."""
    import base64

    from planetgen.galaxy import nebula_blocks, nebula_volume
    from tests import nebula_density_stand_in as stand_in

    cloud = next((n for n in NEBULAE if int(n["id"]) == int(nebula_id)), None)
    if cloud is None:
        # A nebula of the fixture sector (`PHENOMENA`): at its offset from the sector's center.
        row = next((p for p in PHENOMENA if p["type"] == "nebula" and int(p["id"]) == int(nebula_id)), None)
        if row is None:
            raise apiclient.NotFoundError(f"No such nebula: {nebula_id}")
        center = _sector_center_pc(*next(s[1:4] for s in SECTORS if s[0] == SECTOR_ID))
        cloud = {"x": center[0] + row["offset_x_ly"] / 3.26156, "y": center[1] + row["offset_y_ly"] / 3.26156,
                 "z": center[2] + row["offset_z_ly"] / 3.26156, "radius_pc": row["radius_ly"] / 3.26156, "descriptor": row["descriptor"]}
    descriptor = cloud.get("descriptor")
    family = cloud.get("family") or (descriptor if descriptor in nebula_blocks.FAMILIES else "diffuse")
    volume = nebula_volume.sample_group(
        [{"x": cloud["x"], "y": cloud["y"], "z": cloud["z"], "radius_pc": cloud["radius_pc"], "family": family}], None,
        stand_in.density, stand_in.FORM_LEVEL, stand_in.MAX_DETAIL, nebula_blocks.FAMILIES)
    packed = nebula_volume.pack(volume)
    return {"id": int(nebula_id), "format": "NVOL1", "level": packed[5], "count": int.from_bytes(packed[6:10], "little"),
            "data": base64.b64encode(packed).decode("ascii")}


def cloud_volume_payload(x, y, z, radius_pc, family):
    """What `GET /api/galaxy/cloud-volume` answers on the fixture site: the cloud with that sphere sampled alone by the real sampler from the
    stand-in density (MAP.392)."""
    import base64

    from planetgen.galaxy import nebula_blocks, nebula_volume
    from tests import nebula_density_stand_in as stand_in

    volume = nebula_volume.sample_group(
        [{"x": float(x), "y": float(y), "z": float(z), "radius_pc": float(radius_pc), "family": family}], None,
        stand_in.density, stand_in.FORM_LEVEL, stand_in.MAX_DETAIL, nebula_blocks.FAMILIES)
    packed = nebula_volume.pack(volume)
    return {"format": "NVOL1", "level": packed[5], "count": int.from_bytes(packed[6:10], "little"),
            "data": base64.b64encode(packed).decode("ascii")}


def _point(kind, mass_solar, **fields):
    """A fixture point as a node lists it: its mass and the luminosity of a star of it (MAP.208), and its
    own light as a small number."""
    from planetgen.physics.stellar_evolution import phenomenon_map_luminosity_sol

    return {"type": kind, **fields, "mass_solar": mass_solar, "luminosity_sol": 0.02,
            "map_luminosity_sol": float("%.4g" % phenomenon_map_luminosity_sol(kind, mass_solar))}


POINT_FIELD = [
    _point("black_hole", 12.0, id=61, name="Fixture Maw", descriptor="accreting",
           x=STAR_FIELD_CENTER_PC[0] - 12.0, y=9.0, z=0.0),
    _point("neutron_star", 1.4, id=41, name="Fixture Pulsar", descriptor="millisecond",
           x=STAR_FIELD_CENTER_PC[0] + 11.0, y=3.0, z=0.0),
    _point("quasar", 4.0e6, id=71, name="Fixture Beacon", descriptor="radio-loud",
           x=STAR_FIELD_CENTER_PC[0] + 4.0, y=14.0, z=0.0),
]
"""The Galaxy Map's fixture point phenomena (a node's `points`, MAP.80),
among the fixture stars."""


def _hole_field():
    """MAP.339: black holes for the near-field rule, all seeded, round the fixture's star field `STAR_FIELD_CENTER_PC` and below it
    (a view from above looks down on them): thirty light ones within 12 pc of it across a wide and shallow patch, a hundred and fifty light ones from 120 pc to 2.5 kpc
    out, and three heavy ones far out (5,000, 200,000 and a million solar masses), the lightest at 400 pc."""
    import random

    rng = random.Random(339)
    cx, cy, cz = STAR_FIELD_CENTER_PC
    holes = []
    for i in range(30):
        holes.append(_point("black_hole", round(rng.uniform(6.0, 9.0), 2), id=3000 + i, name=f"Near Hole {i}", descriptor="stellar",
                            x=cx + rng.uniform(-12.0, 12.0), y=cy + rng.uniform(-3.0, 3.0), z=cz - rng.uniform(0.0, 2.0)))
    for i in range(150):
        reach = rng.uniform(120.0, 2500.0)
        angle = rng.uniform(0.0, 2.0 * math.pi)
        holes.append(_point("black_hole", round(rng.uniform(6.0, 9.0), 2), id=3100 + i, name=f"Far Hole {i}", descriptor="stellar",
                            x=cx + reach * math.cos(angle) * 0.3, y=cy + reach * math.sin(angle) * 0.3, z=cz - reach))
    for i, (mass, depth) in enumerate(((5.0e3, 400.0), (2.0e5, 2500.0), (1.0e6, 2900.0))):
        holes.append(_point("black_hole", mass, id=3300 + i, name=f"Heavy Hole {i}", descriptor="intermediate",
                            x=cx + 6.0 * (i + 1), y=cy - 4.0 * (i + 1), z=cz - depth))
    return holes


HOLE_FIELD = _hole_field()
"""list: The black holes of the `holes` site (MAP.339)."""


GLOW_EXTRA_SOL = 2.0e6
"""The light, in solar luminosities, a fixture node holds beyond the stars it lists (the glow's, MAP.266)."""


WORLD_FIELD = [
    {"id": 9001, "name": "Fixture Eden", "worlds": 2, "score": 0.82,
     "x": STAR_FIELD_CENTER_PC[0] + 6.0, "y": -6.0, "z": 2.0},
    {"id": 9002, "name": "Fixture Rest", "worlds": 1, "score": 0.55,
     "x": STAR_FIELD_CENTER_PC[0] - 5.0, "y": -9.0, "z": -3.0},
]
"""The Galaxy Map's fixture systems with a habitable world (the `habitable` reason of a node's `interests`, MAP.220, MAP.303), among
the fixture stars: `worlds` of them, the best rated `score` (Fixture Eden Green, Fixture Rest Yellow)."""

GIANT_FIELD = [
    {"id": 9003, "name": "Fixture Jove", "giants": 3,
     "x": STAR_FIELD_CENTER_PC[0] + 1.0, "y": 8.0, "z": 1.0},
    {"id": 9001, "name": "Fixture Eden", "giants": 1,
     "x": STAR_FIELD_CENTER_PC[0] + 6.0, "y": -6.0, "z": 2.0},
]
"""The Galaxy Map's fixture systems with a gas giant (the `gas-giant` reason, MAP.305): Fixture Jove only, and Fixture Eden, which
also holds the habitable worlds, so a system with two reasons is among them."""


BARREN_FIELD = [
    {"id": 9004, "name": "Fixture Rock", "reason": "uninhabitable", "n": 2, "x": STAR_FIELD_CENTER_PC[0] - 2.0, "y": 5.0, "z": -1.0},
    {"id": 9001, "name": "Fixture Eden", "reason": "uninhabitable", "n": 1, "x": STAR_FIELD_CENTER_PC[0] + 6.0, "y": -6.0, "z": 2.0},
    {"id": 9002, "name": "Fixture Rest", "reason": "inhabited", "n": 1, "score": 0.55, "x": STAR_FIELD_CENTER_PC[0] - 5.0, "y": -9.0, "z": -3.0},
    {"id": 9005, "name": "Fixture Belt", "reason": "asteroid-field", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 9.0, "y": -2.0, "z": 4.0},
]
"""The fixture systems with the other reasons (MAP.321): Fixture Rock holds barren worlds only, Fixture Eden a barren one besides its
habitable ones and its gas giant (so three reasons name it, the habitable one first), Fixture Rest an inhabited world (the inhabited
one names it before the habitable one does), Fixture Belt a belt."""


CLASS_FIELD = [
    {"id": 9001, "name": "Fixture Eden", "letter": "K", "n": 2, "x": STAR_FIELD_CENTER_PC[0] + 6.0, "y": -6.0, "z": 2.0},
    {"id": 9001, "name": "Fixture Eden", "letter": "O", "n": 1, "x": STAR_FIELD_CENTER_PC[0] + 6.0, "y": -6.0, "z": 2.0},
    {"id": 9002, "name": "Fixture Rest", "letter": "K", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 5.0, "y": -9.0, "z": -3.0},
    {"id": 9004, "name": "Fixture Rock", "letter": "G", "n": 2, "x": STAR_FIELD_CENTER_PC[0] - 2.0, "y": 5.0, "z": -1.0},
    {"id": 9003, "name": "Fixture Jove", "letter": "J", "n": 3, "x": STAR_FIELD_CENTER_PC[0] + 1.0, "y": 8.0, "z": 1.0},
    {"id": 9007, "name": "Fixture Dawn", "reason": "lifeclass-2", "n": 2, "x": STAR_FIELD_CENTER_PC[0] + 8.0, "y": 3.0, "z": -2.0},
    {"id": 9008, "name": "Fixture Ember", "reason": "lifeclass-6", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 8.0, "y": 2.0, "z": 3.0},
]
"""The fixture systems with a planet or moon of a class (the `class-` reasons, MAP.220), listed only by the nodes of 3 shells or fewer as the
server does: Fixture Eden holds two class K worlds and a class O one, Fixture Rest a class K one, Fixture Rock two class G, Fixture Jove
three class J (gas giants). An entry with a `reason` and no `letter` is a life class one (`lifeclass-`, MAP.351): two worlds with class 2
life in Fixture Dawn, one with class 6 life in Fixture Ember."""


LIFE_FIELD = [
    {"id": 9001, "name": "Fixture Eden", "reason": "life", "n": 2, "x": STAR_FIELD_CENTER_PC[0] + 6.0, "y": -6.0, "z": 2.0},
    {"id": 9002, "name": "Fixture Rest", "reason": "life", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 5.0, "y": -9.0, "z": -3.0},
    {"id": 9002, "name": "Fixture Rest", "reason": "sentient", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 5.0, "y": -9.0, "z": -3.0},
    {"id": 9002, "name": "Fixture Rest", "reason": "civilization", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 5.0, "y": -9.0, "z": -3.0,
     "tech": 2.1, "band": "Industrial"},
    {"id": 9007, "name": "Fixture Dawn", "reason": "civilization", "n": 2, "x": STAR_FIELD_CENTER_PC[0] + 8.0, "y": 3.0, "z": -2.0,
     "tech": 4.8, "band": "Gravitic"},
    {"id": 9008, "name": "Fixture Ember", "reason": "civilization", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 8.0, "y": 2.0, "z": 3.0},
    {"id": 9004, "name": "Fixture Rock", "reason": "life", "n": 1, "x": STAR_FIELD_CENTER_PC[0] - 2.0, "y": 5.0, "z": -1.0},
    {"id": 9003, "name": "Fixture Jove", "reason": "life", "n": 1, "x": STAR_FIELD_CENTER_PC[0] + 1.0, "y": 8.0, "z": 1.0},
    {"id": 9003, "name": "Fixture Jove", "reason": "sentient", "n": 1, "x": STAR_FIELD_CENTER_PC[0] + 1.0, "y": 8.0, "z": 1.0},
]
"""The fixture systems with a world with life (the `life`, `sentient` and `civilization` reasons, MAP.311): life in Fixture Eden, Fixture Rest,
Fixture Rock and Fixture Jove, sentient life in Fixture Rest and Fixture Jove, a civilization in Fixture Rest (Industrial, level 2.1), Fixture Dawn
(Gravitic, 4.8; two of them) and Fixture Ember (its species not drawn yet, so no band; MAP.344)."""


GRAVITY_ZONES = 16
"""int: The zones along one side of the fixture's gravity grid (the real grid's)."""


def gravity_payload(mode="pull", field="total"):
    """
    The body of `GET /api/sectors/<id>/gravity` for the fixture sector (MAP.168): a 16-zone grid with one well at its middle and one saddle point
    beside it, in the answer's shape (`api.gravity.payload`), with no database. The `total` field adds a large even slope to the stars' wells
    (the smooth galaxy), so a test sees that the colors come from the `centered` field and the numbers from the `total`.
    """
    zones = GRAVITY_ZONES
    center = _sector_center_pc(*next(s[1:4] for s in SECTORS if s[0] == SECTOR_ID))
    edge = EDGE_PC
    values = []
    for i in range(zones):
        for j in range(zones):
            for k in range(zones):
                d = math.dist((i, j, k), (7.5, 7.5, 7.5)) + 0.5
                well = 1.0 / (d * d)
                slope = 1000.0 * (i + j + k) if field == "total" else 0.0
                values.append(float(f"{well + slope:.4g}"))
    return {
        "mode": mode, "field": field, "unit": {"pull": "m/s^2", "depth": "m^2/s^2", "tidal": "1/s^2"}[mode], "zones": zones,
        "zone_edge_pc": edge / zones, "edge_pc": edge, "center_pc": list(center), "origin_pc": [c - edge / 2.0 for c in center],
        "order": "x-major", "values": values, "minimum": min(values), "maximum": max(values),
        "smooth": {"level": 0.0, "span": 1000.0 * 3 * (zones - 1) if field == "total" else 0.0},
        "saddles": [{"zone": [11, 7, 7], "position_pc": [center[0] + (11.5 - zones / 2) * edge / zones,
                                                        center[1] + (7.5 - zones / 2) * edge / zones, center[2] + (7.5 - zones / 2) * edge / zones]}],
        "stamp": "fixture",
    }


def interests_of(worlds, giants, barren=(), classes=(), life=()):
    """A node's `interests` for fixture `worlds` (`WORLD_FIELD` shape) and `giants` (`GIANT_FIELD` shape), as the server lists them:
    one entry per system with a `reasons` dict."""
    from planetgen.physics import habitability

    systems = {}
    for world in worlds:
        entry = systems.setdefault(world["id"], {"id": world["id"], "name": world["name"], "x": world["x"], "y": world["y"],
                                                 "z": world["z"], "reasons": {}})
        score = world.get("score", 0.8)
        entry["reasons"]["habitable"] = {"n": world["worlds"], "score": score, "tier": habitability.tier(score)}
    for giant in giants:
        entry = systems.setdefault(giant["id"], {"id": giant["id"], "name": giant["name"], "x": giant["x"], "y": giant["y"],
                                                 "z": giant["z"], "reasons": {}})
        entry["reasons"]["gas-giant"] = {"n": giant["giants"]}
    for other in barren:
        entry = systems.setdefault(other["id"], {"id": other["id"], "name": other["name"], "x": other["x"], "y": other["y"],
                                                 "z": other["z"], "reasons": {}})
        entry["reasons"][other["reason"]] = {"n": other["n"]}
        if other["reason"] == "uninhabitable":
            entry["reasons"][other["reason"]].update(score=0.1, tier="Red")
        if other["reason"] == "inhabited":
            entry["reasons"][other["reason"]].update(score=other["score"], tier=habitability.tier(other["score"]))
    for world in classes:
        entry = systems.setdefault(world["id"], {"id": world["id"], "name": world["name"], "x": world["x"], "y": world["y"],
                                                 "z": world["z"], "reasons": {}})
        entry["reasons"][world.get("reason") or "class-" + world["letter"]] = {"n": world["n"]}
    for other in life:
        entry = systems.setdefault(other["id"], {"id": other["id"], "name": other["name"], "x": other["x"], "y": other["y"],
                                                 "z": other["z"], "reasons": {}})
        entry["reasons"][other["reason"]] = {"n": other["n"]}
        if other.get("band"):
            entry["reasons"][other["reason"]].update(tech=other["tech"], band=other["band"])
    return list(systems.values())


HALO_CENTER_PC = (4000.0, 1500.0, 9500.0)
"""Where the halo fixture's loose group of stars sits (MAP.243): a satellite-galaxy-like group far beyond the fixture
galaxy's outline (the test checks that it is), above the plane."""


def _halo_field():
    """A loose group of stars and one black hole beyond the outline: what the halo and a satellite galaxy leave there
    (`halo=True` on `FixtureApi`)."""
    import random

    rng = random.Random(243)
    stars = []
    for i in range(40):
        lum = 10 ** rng.uniform(1.0, 4.0)
        stars.append({
            "id": 12000 + i, "name": None,
            "x": HALO_CENTER_PC[0] + rng.uniform(-60.0, 60.0), "y": HALO_CENTER_PC[1] + rng.uniform(-60.0, 60.0),
            "z": HALO_CENTER_PC[2] + rng.uniform(-60.0, 60.0),
            "luminosity_sol": float("%.4g" % lum), "temperature_k": 4200 + 100 * i,
            "radius_sol": float("%.3g" % (lum ** 0.35)), "star_type": "G",
            # Ten stars of a satellite galaxy (tier 2), ten of the halo (tier 1) and the rest of neither (MAP.252).
            "tier": 2 if i < 10 else (1 if i < 20 else 0),
        })
    black_hole = _point("black_hole", 9.0, id=62, name="Fixture Outlier", descriptor="stellar",
                        x=HALO_CENTER_PC[0], y=HALO_CENTER_PC[1] + 25.0, z=HALO_CENTER_PC[2])
    return stars, [black_hole]


HALO_STARS, HALO_POINTS = _halo_field()


def galaxy_shape():
    """The stored shape `GET /api/galaxy/shape` would return."""
    shape = shape_with_terms(build_galaxy_shape(2800.0, 350.0, 200.0, 1.0, 2, math.radians(15.0), 0.4))
    shape.update({
        "edge_pc": EDGE_PC, "outer_shell_index": OUTER_SHELL,
        "expected_system_count_at_density_1": expected_system_count_at_density_1(pc_to_ly(EDGE_PC)),
    })
    return shape


def _sector_center_pc(shell, band, wedge):
    from planetgen.galaxy.spherical import sector_position_pc

    return sector_position_pc(shell, band, wedge, EDGE_PC)


def _dense_field():
    """TEST.368: the dense region the map's zoom, label, pick and infobox tests fly into (no scatter, as Boss skips it to
    see filled space): a tight cluster of stars at the middle of the fixture's first sector with a looser halo of stars
    round it, a few of them named, six rogue planets, a neutron star and a black hole among them, and systems with
    habitable worlds. Returns `(stars, points, worlds, center)`; all seeded."""
    import random

    from planetgen.galaxy.spherical import sector_address_at

    center = _sector_center_pc(1, 0, 1)
    rng = random.Random(368)
    stars = []
    for i in range(DENSE_CLUSTER_STARS + DENSE_HALO_STARS):
        if i < DENSE_CLUSTER_STARS:
            # A Plummer-like cluster: a radius drawn from the cumulative mass, in a random direction.
            u = rng.uniform(0.02, 0.98)
            radius = DENSE_CLUSTER_SCALE_PC / math.sqrt(u ** (-2.0 / 3.0) - 1.0)
        else:
            radius = DENSE_HALO_RADIUS_PC * rng.random() ** (1.0 / 3.0)
        z = rng.uniform(-1.0, 1.0)
        phi = rng.uniform(0.0, 2.0 * math.pi)
        flat = math.sqrt(1.0 - z * z)
        x, y, zz = (center[0] + radius * flat * math.cos(phi), center[1] + radius * flat * math.sin(phi), center[2] + radius * z)
        lum = 10 ** rng.uniform(-3.5, 3.5)
        temperature = 2600.0 + 30000.0 * (math.log10(lum) + 3.5) / 7.0 * rng.uniform(0.6, 1.0)
        shell, band, wedge = sector_address_at((x, y, zz), EDGE_PC)
        stars.append({
            "id": 20000 + i, "name": f"Dense {i}" if i % 9 == 0 else None, "x": x, "y": y, "z": zz,
            "luminosity_sol": float("%.4g" % lum), "temperature_k": round(temperature),
            "radius_sol": float("%.3g" % (lum ** 0.35)), "star_type": "fixture",
            "shell_index": shell, "band_index": band, "wedge_index": wedge,
            "system_id": SYSTEMS[i % len(SYSTEMS)][0],
        })
    # MAP.300, MAP.380: two bright stars 0.05 pc apart, side by side across the view, in the cell beside the first sector (no generated sector
    # there, so its stars are all the galaxy's to draw: the first sector's cell hands its stars to the sector scene as the camera nears).
    for k, side in enumerate((-1, 1)):
        stars.append({
            "id": DENSE_PAIR_IDS[k], "name": None, "x": center[0] + side * DENSE_PAIR_GAP_PC / 2, "y": center[1] - 1.8, "z": center[2],
            "luminosity_sol": 30.0 - 10.0 * k, "temperature_k": 6000, "radius_sol": 2.0, "star_type": "fixture",
            "shell_index": 1, "band_index": 0, "wedge_index": 0, "system_id": DENSE_PAIR_SYSTEM,    # MAP.428: one system of its own, a wide pair
        })
    points = [
        _point("neutron_star", 1.4, id=141, name="Dense Pulsar", descriptor="millisecond",
               x=center[0] + 0.6, y=center[1] - 0.4, z=center[2] + 0.2),
        _point("black_hole", 9.0, id=161, name="Dense Maw", descriptor="stellar",
               x=center[0] - 2.5, y=center[1] + 1.5, z=center[2] - 0.5),
    ]
    for i in range(6):
        points.append(_point("rogue_planet", 0.00003, id=151 + i, name=f"Dense Wanderer {i + 1}", descriptor="frozen",
                             x=center[0] + 3.0 * math.cos(i), y=center[1] + 3.0 * math.sin(i), z=center[2] + 0.4 * i - 1.0))
    worlds = [{"id": 29001 + i, "name": f"Dense Eden {i + 1}", "worlds": 1 + i % 2,
               "x": center[0] + 0.9 * math.cos(2 * i), "y": center[1] + 0.9 * math.sin(2 * i), "z": center[2] + 0.3 * i - 0.6}
              for i in range(5)]
    return stars, points, worlds, center


DENSE_PAIR_IDS = (23000, 23001)
DENSE_PAIR_SYSTEM = 23500    # the pair's one system (the dense stars take their systems from SYSTEMS in turn, so no other star is in it)
DENSE_PAIR_GAP_PC = 0.05
DENSE_CLUSTER_STARS = 2200
DENSE_HALO_STARS = 800
DENSE_CLUSTER_SCALE_PC = 0.6
DENSE_HALO_RADIUS_PC = 8.0
DENSE_STARS, DENSE_POINTS, DENSE_WORLDS, DENSE_CENTER_PC = _dense_field()
"""The dense fixture region (TEST.368): `DENSE_CLUSTER_STARS` stars in a cluster of scale `DENSE_CLUSTER_SCALE_PC` and
`DENSE_HALO_STARS` in a halo of `DENSE_HALO_RADIUS_PC`, centered on `DENSE_CENTER_PC` (the middle of the fixture's first
sector, a filled one), with points (rogue planets, a neutron star, a black hole) and habitable-world systems."""


def close_pair_center():
    """The middle of the dense region's close pair (`DENSE_PAIR_IDS`, `DENSE_PAIR_GAP_PC` apart), in parsecs."""
    return (DENSE_CENTER_PC[0], DENSE_CENTER_PC[1] - 1.8, DENSE_CENTER_PC[2])


def dense_region_query(dist_pc=30.0, at=None):
    """The address (`?cam=`) of a view of the dense region (of `at`, a point, instead) from `dist_pc` parsecs, looking down the z axis."""
    x, y, z = at or DENSE_CENTER_PC
    return f"?cam={x:.6f},{y:.6f},{z:.6f},{dist_pc:.6f},0,0,0,1"


def sector_detail(sector_id=SECTOR_ID):
    """`GET /api/sectors/<id>` for the fixture sector."""
    _id, shell, band, wedge, name = next(s for s in SECTORS if s[0] == sector_id)
    cx, cy, cz = _sector_center_pc(shell, band, wedge)
    systems = []
    for system_id, system_name, x, y, z, stars in systems_of(sector_id):
        systems.append({
            "id": system_id, "name": system_name, "is_binary": int(len(stars) > 1), "binary_type": None,
            "stars": stars, "quadrant": "+x+y+z", "location": f"{name} -- near the middle",
            "center_distance_ly": round(math.sqrt(x * x + y * y + z * z) / 306.6, 2),
            "position_x_mpc": x, "position_y_mpc": y, "position_z_mpc": z,
        })
    return {
        "id": sector_id, "name": name, "edge_mpc": EDGE_PC * 1000.0, "edge_ly": pc_to_ly(EDGE_PC),
        "shell_index": shell, "band_index": band, "wedge_index": wedge, "placed": True,
        "center_x_pc": cx, "center_y_pc": cy, "center_z_pc": cz,
        "systems": systems,
        "phenomena": [dict(p) for p in PHENOMENA] if sector_id == SECTOR_ID else [],
        "neighbors": [],
    }


REGION_NAMES = {(0, 0, 0): "Fixture Beez Region", (1, 0, 0): "Fixture Zarh Region"}
"""The name of each charted 9-block of the fixture (API.35), by its `(shell, band, wedge)`: the two the fixture's four sectors
fall in, both of the one 81-block family `REGION_FAMILY`."""
REGION_FAMILY = "Fixture Reach"
REGION_RADIUS_PC = 12.0
"""What the node of a charted 9-block carries beside its name (`extent`, MAP.319): a sphere of `REGION_RADIUS_PC` pc about its
first generated sector."""
REGION_OUTLINE_SECTORS = 780
"""How many sectors the outline of a 9-block holds, about (the share charted, `charted`, MAP.314)."""


REGION_INHABITED = {"9.0.0.0": {"systems": 2, "worlds": 3, "score": 1.2, "tier": "Blue"}}
"""What the fixture's charted-regions list says of the inhabited worlds in a region (MAP.321 c), by the region's cell key."""


def charted_regions():
    """The fixture's charted regions, `{(shell, band, wedge): {"key", "name", "parent", "center", "radius", "sectors", "percent"}}`
    in the shape the node list of MAP.314 has (`region_stats.node_regions`): one per 9-block that holds a fixture sector."""
    from planetgen.db import region_stats
    from planetgen.galaxy.drill import format_drill_key

    found = {}
    for sector in SECTORS:
        cell = region_stats.region_cell(sector[1:4])
        entry = found.setdefault(tuple(cell)[1:], {
            "key": format_drill_key(cell), "name": REGION_NAMES[tuple(cell)[1:]], "parent": REGION_FAMILY,
            "center": list(_sector_center_pc(*sector[1:4])), "radius": REGION_RADIUS_PC, "sectors": 0, "percent": 0.0})
        entry["sectors"] += 1
        entry["percent"] = round(100.0 * entry["sectors"] / REGION_OUTLINE_SECTORS, 3)
    return found

UNCHARTED_CELL = (1, 0, 0)
"""A cell of the core no sector was generated in, where the fixture's scatters left a bright star, a black
hole and a nebula (MAP.162)."""

SECTOR_STATS = {
    SECTOR_ID: (900, 1200, 4.5, 3000.0, 14, 2.4e33),
    8: (40, 60, 0.5, 900.0, 3, 1.2e32),
    9: (0, 0, None, 0.0, 0, 0.0),
    10: (6, 8, 11.0, 4.0, 1, 3.0e31),
    BESIDE_ID: (2, 2, 3.0, 5.0, 0, 1.0e29),
}
"""Each fixture sector's stored systems, stars, mean star age (Gy), summed
luminosity (DB.14), habitable worlds (MAP.143) and total mass in kilograms (DB.108, MAP.322): a dense average one, a young
bright one, one with no stars and a sparse old one. The masses order the sectors Prime, High, Second, Shell Nine."""


def galaxy_stage(at=None):
    """`queryDb.galaxy_stage` over `SECTORS`, with no database."""
    chains = [(s, [b for b in drill_chain_of(s[1], s[2], s[3]) if b.m <= STAGE_TOP]) for s in SECTORS]
    if not at:
        counts = {}
        for s, chain in chains:
            counts.setdefault(chain[0], []).append(s[0])
        return {"at": None, "child_m": 243, "children": _children(counts), "sectors": None}
    block = parse_stage_key(at)
    level = STAGE_LEVELS[:-1].index(block.m)
    inside = [(s, chain) for s, chain in chains if chain[level] == block]
    child_m = STAGE_LEVELS[level + 1]
    counts = {}
    for s, chain in inside:
        counts.setdefault(chain[level + 1], []).append(s[0])
    sectors = None
    if child_m == 1:
        sectors = [{"shell": s[1], "band": s[2], "wedge": s[3], "id": s[0], "name": s[4],
                    "system_count": len(systems_of(s[0])), "stats": _stats([s[0]])}
                   for s, _chain in inside]
    return {"at": format_drill_key(block), "child_m": child_m, "children": _children(counts), "sectors": sectors}


def _stats(ids):
    """`queryDb._stage_stats` over these fixture sectors."""
    rows = [SECTOR_STATS[i] for i in ids]
    stars = sum(r[1] for r in rows)
    return {"systems": sum(r[0] for r in rows), "expected_systems": 0.0, "stars": stars,
            "mean_age_gy": sum(r[2] * r[1] for r in rows if r[1]) / stars if stars else None,
            "luminosity_sol": sum(r[3] for r in rows), "habitable_worlds": sum(r[4] for r in rows),
            "mass_kg": sum(r[5] for r in rows)}


COVER_SHARES = (0.0, 0.002, 0.01, 0.02, 0.08)


def cover_of_fixture_cell(shell, band, wedge):
    """The nebula cover (a share of the cell) the fixture gives the cell at this address: every step of the colour in turn, and none."""
    return COVER_SHARES[(shell * 7 + band * 3 + wedge) % len(COVER_SHARES)]


def _children(counts):
    return [{"shell": b.shell, "band": b.band, "wedge": b.wedge, "generated": len(ids), "stats": _stats(ids)}
            for b, ids in sorted(counts.items(), key=lambda item: (item[0].shell, -item[0].band, item[0].wedge))]


def system_scene_payload(system_id):
    """The 3D system view's scene (`GET /api/systems/<id>/scene`) for a fixture
    system: a close pair with two planets (one with a moon), a belt and two
    comets, built from the hand-made scene of `test_body_positions.py`."""
    from tests.test_body_positions import AU_KM, sample_scene

    name = next((n for sid, n, *_rest in SYSTEMS + BESIDE_SYSTEMS if sid == int(system_id)), None)
    if name is None:
        raise apiclient.NotFoundError(f"No such system: {system_id}")
    scene = sample_scene()
    colors = ["#ffd9a0", "#9fb8ff", "#5f8a72", "#d9a441", "#8a7a66", "#c9d6e0", "#b9d6e8", "#b9d6e8"]
    n = 0
    for index, star in enumerate(scene["stars"], start=1):
        star.update(id=index, kind="star", name=f"{name} {'AB'[index - 1]}", role="primary" if index == 1 else "secondary",
                    star_type="G2V", radius_km=695700.0 * (1.0 if index == 1 else 0.6), mass_kg=2e30,
                    temperature_k=5772.0, luminosity_w=3.8e26, color=colors[n])
        n += 1
    for index, planet in enumerate(scene["planets"], start=1):
        planet.update(id=index, kind="planet", name=f"{name} {'I' * index}", planet_class="F" if index == 1 else "J",
                      radius_km=6371.0 if index == 1 else 69911.0, mass_kg=6e24, color=colors[n],
                      # MAP.321: the first planet is an inhabited Green world, the second a gas giant
                      habitable=index == 1, inhabited=index == 1, body_type="t" if index == 1 else "g",
                      phi4=0.82 if index == 1 else None, tier="Green" if index == 1 else None,
                      # MAP.343: the first planet has life, a sentient species and a civilization, the gas giant none
                      life_microbial=3 if index == 1 else None, life_flora=2 if index == 1 else None, life_fauna=None,
                      life_sentient=2 if index == 1 else None, life_stage="technological_civilization" if index == 1 else None)
        n += 1
        for moon_index, moon in enumerate(planet["moons"], start=1):
            moon.update(id=moon_index, kind="moon", name=f"{planet['name']} {'abc'[moon_index - 1]}", planet_class="D",
                        radius_km=1737.0, mass_kg=7e22, color=colors[n], habitable=False, inhabited=False,
                        body_type="t", phi4=0.1, tier="Red",
                        # MAP.343: the first moon of the first planet holds microbial life only
                        life_microbial=1 if (index == 1 and moon_index == 1) else 0, life_flora=None, life_fauna=None, life_sentient=None,
                        life_stage=None)
            n += 1
    for index, comet in enumerate(scene["comets"], start=1):
        comet.update(id=index, kind="comet", name=f"{name} Comet {index}", radius_km=5.0, color="#b9d6e8", is_active=True)
    scene["belts"] = [{"ref": "belt:1", "id": 1, "kind": "belt", "name": None, "body_type": "a", "around": "barycenter",
                       "inner_km": 2.5 * AU_KM, "outer_km": 3.2 * AU_KM, "distance_km": 2.8 * AU_KM}]
    scene["system"] = {"id": int(system_id), "ref": f"system:{int(system_id)}", "name": name, "is_binary": True,
                       "binary_configuration": "close", "heliopause_au": 120.0}
    scene["epoch"] = None
    scene["epoch_unix"] = None
    return scene


LARGE_DISK_STARS = 30000
LARGE_CLUSTERS = 40
LARGE_CLUSTER_STARS = 300
LARGE_CORE_STARS = 4000
LARGE_CORE_SCALE_PC = 25.0
LARGE_CENTER_PC = STAR_FIELD_CENTER_PC
"""MAP.249: the large synthetic galaxy's size. `LARGE_DISK_STARS` stars spread over an exponential disk (scale 2800 pc,
350 pc thick), `LARGE_CLUSTERS` clusters of `LARGE_CLUSTER_STARS` among them and one core cluster of `LARGE_CORE_STARS`
(scale `LARGE_CORE_SCALE_PC`) at `LARGE_CENTER_PC`, where the benchmark dives: every level of the dive there lists the
node's full budget of stars (`nodes.NODE_STARS`, `NODE_SECTOR_STARS`), as a real galaxy's does."""


def _large_field():
    """MAP.249: the stars of a large synthetic galaxy (seeded), with their sector addresses and drill-down indexes (see
    `LARGE_*`). Luminosities run 1e-4 to 1e5 L_sun with the faint end far commoner, as in a real population."""
    import random

    from planetgen.galaxy.spherical import sector_address_at

    rng = random.Random(249)
    centers = []
    for _ in range(LARGE_CLUSTERS):
        radius = min(12000.0, rng.expovariate(1.0 / 2800.0))
        angle = rng.uniform(0.0, 2.0 * math.pi)
        centers.append((radius * math.cos(angle), radius * math.sin(angle), rng.uniform(-300.0, 300.0), rng.uniform(6.0, 40.0)))
    stars = []
    count = LARGE_DISK_STARS + LARGE_CLUSTERS * LARGE_CLUSTER_STARS + LARGE_CORE_STARS
    for i in range(count):
        if i < LARGE_DISK_STARS:
            radius = min(14000.0, rng.expovariate(1.0 / 2800.0))
            angle = rng.uniform(0.0, 2.0 * math.pi)
            x, y, z = radius * math.cos(angle), radius * math.sin(angle), rng.choice((-1, 1)) * rng.expovariate(1.0 / 350.0)
        else:
            if i < count - LARGE_CORE_STARS:
                cx, cy, cz, scale = centers[(i - LARGE_DISK_STARS) // LARGE_CLUSTER_STARS]
            else:
                (cx, cy, cz), scale = LARGE_CENTER_PC, LARGE_CORE_SCALE_PC
            x, y, z = cx + rng.gauss(0.0, scale), cy + rng.gauss(0.0, scale), cz + rng.gauss(0.0, scale / 3.0)
        lum = 10 ** (-4.0 + 9.0 * rng.random() ** 2.5)
        shell, band, wedge = sector_address_at((x, y, z), EDGE_PC)
        stars.append({
            "id": 100000 + i, "name": None, "x": x, "y": y, "z": z,
            "luminosity_sol": float("%.4g" % lum), "temperature_k": round(2600.0 + 30000.0 * (math.log10(lum) + 4.0) / 9.0 * rng.uniform(0.6, 1.0)),
            "radius_sol": float("%.3g" % (lum ** 0.35)), "star_type": "fixture",
            "shell_index": shell, "band_index": band, "wedge_index": wedge, "system_id": SYSTEMS[i % len(SYSTEMS)][0],
        })
    return stars


def _bucketed(stars):
    """The stars of every drill-down block, brightest first: `{DrillBlock: [star, ...]}` (a node's stars are the first
    `NODE_STARS` of its block's)."""
    from planetgen.db.nodes import ancestor_at
    from planetgen.galaxy.drill import DRILL_LEVELS

    memo = {}
    buckets = {}
    for star in stars:
        address = (star["shell_index"], star["band_index"], star["wedge_index"])
        for m in DRILL_LEVELS:
            buckets.setdefault(ancestor_at(address, m, memo), []).append(star)
    for bucket in buckets.values():
        bucket.sort(key=lambda star: -star["luminosity_sol"])
    return buckets


FAR_BUBBLE = (250000.0, 30000.0, 800.0, 150.0)
"""tuple: A superbubble's center and radius (pc) of the `far` site, 250 kpc from the galaxy's middle (MAP.240)."""

FAR_OWNED_PC = [(250000.0 + dx, 30000.0 + dy, 800.0 + dz) for dx, dy, dz in
                ((0.0, 0.0, 0.0), (2400.0, -300.0, 20.0), (-3100.0, 1700.0, 5.0), (4200.0, 2200.0, -60.0), (-4800.0, -4100.0, 90.0))]
"""list: The systems of the `far` site's polity, spread over several kiloparsecs round its capital."""

class FixtureApi:
    """The `apiclient`/`tilecache` reads the map pages make."""

    def __init__(self, halo=False, dense=False, large=False, far=False, holes=False, sector_cluster=False):
        self.far = far
        self.dense = dense
        self.sector_cluster = sector_cluster
        self.shape = galaxy_shape()
        self.stars = STAR_FIELD + (HALO_STARS if halo else []) + (DENSE_STARS if dense else [])
        self.buckets = None
        if large:
            self.stars = self.stars + _large_field()
            self.buckets = _bucketed(self.stars)
        self.points = POINT_FIELD + (HALO_POINTS if halo else []) + (DENSE_POINTS if dense else []) + (HOLE_FIELD if holes else [])
        self.worlds = WORLD_FIELD + (DENSE_WORLDS if dense else [])
        self._addresses = {}
        self._memo = {}

    def get_galaxy_sectors(self, db):
        out = []
        for sector_id, shell, band, wedge, name in SECTORS:
            cx, cy, cz = _sector_center_pc(shell, band, wedge)
            out.append({"id": sector_id, "name": name, "x": cx, "y": cy, "z": cz,
                        "galactic_radius_pc": math.hypot(cx, cy, cz), "shell_index": shell,
                        "system_count": len(systems_of(sector_id))})
        return out

    def get_galaxy_shape(self, db):
        return self.shape

    def get_superbubbles(self, db):
        return [dict(zip(("x", "y", "z", "radius_pc"), FAR_BUBBLE))] if self.far else []

    def get_containers(self, db, kind=None):
        if kind != "globular_cluster":
            return []
        found = [dict(cluster) for cluster in FIXTURE_CLUSTERS]
        return found + [dict(SECTOR_CLUSTER)] if self.sector_cluster else found

    def get_container(self, db, printed_id):
        """One fixture cluster with the `component` the container API gives (MAP.381: the ball's profile reads it)."""
        for cluster in [*FIXTURE_CLUSTERS, SECTOR_CLUSTER]:
            if cluster["uid"] == printed_id:
                return dict(cluster, component=dict(CLUSTER_COMPONENT))
        raise apiclient.NotFoundError(f"no container {printed_id}")

    def get_polities(self, db, limit=None, offset=None):
        if self.far:
            return {"items": [{"id": 1, "name": "Far Dominion", "color": "#cc6633", "government": "Republic", "system_count": len(FAR_OWNED_PC)}],
                    "total": 1, "limit": limit, "offset": offset}
        return {"items": [], "total": 0, "limit": limit, "offset": offset}

    def get_territories(self, db):
        """MAP.240: a polity and its systems 250 kpc out, the dots spread over several kiloparsecs."""
        return {"polities": [{"id": 1, "capital_pc": list(FAR_BUBBLE[:3]), "reach_ly": 500.0}],
                "points": [{"x": x, "y": y, "z": z, "color": "#cc6633"} for x, y, z in FAR_OWNED_PC]}

    def auth_me(self, cookie_header):
        """Nobody is signed in, unless the browser sends a session cookie (UX.127's admin Generate buttons)."""
        return {"username": "fixture-admin", "must_change_credentials": False} if cookie_header else None

    def get_galaxy_nebula_cover(self, db, at=None, g=None):
        """`GET /api/galaxy/nebula-cover` over the fixture cells (MAP.177): a share from `COVER_SHARES` for every cell a stage or a
        window shows, by its address, so the map's Nebula cover colour has every step to draw; a sector's cells have none. The real
        API is not asked for a database that does not exist."""
        if g is not None:
            window = self.get_galaxy_window(db, at, g)
            child_m, cells = window["child_m"], window["cells"]
        else:
            stage = galaxy_stage(at or None)
            child_m, cells = stage["child_m"], [[c["shell"], c["band"], c["wedge"]] for c in stage["children"]]
        if child_m == 1:
            return {"at": at, "child_m": 1, "cells": []}
        return {"at": at, "child_m": child_m,
                "cells": [[*cell, cover_of_fixture_cell(*cell)] for cell in sorted(cells) if cover_of_fixture_cell(*cell) > 0]}

    def get_galaxy_charted_regions(self, db):
        """`GET /api/galaxy/charted-regions` over `SECTORS`: one region per 9-block that holds a fixture sector (`charted_regions`),
        its share charted the sectors it holds over what its outline holds, by share charted (MAP.316)."""
        from planetgen.db import region_stats
        from planetgen.galaxy.drill import parse_node_key

        out = []
        for region in charted_regions().values():
            cell = parse_node_key(region["key"])
            capacity = region_stats.capacity_of(cell)
            out.append({"key": region["key"], "m": cell.m, "shell": cell.shell, "band": cell.band, "wedge": cell.wedge,
                        "center": region["center"], "radius": region["radius"], "sector_count": region["sectors"],
                        "capacity": capacity, "share": region["sectors"] / capacity, "clumps": 1,
                        "name": region["name"], "parent": region["parent"],
                        **({"inhabited": REGION_INHABITED[region["key"]]} if region["key"] in REGION_INHABITED else {})})
        return {"regions": sorted(out, key=lambda r: (-r["share"], r["key"])), "edge_pc": EDGE_PC}

    def get_galaxy_changes(self, db, since=None):
        return {"stamp": "00000000000000f1", "state": "s", "full": since is None, "nodes": []}

    def _address(self, item):
        """The grid address of a fixture star or point (worked out once)."""
        found = self._addresses.get(id(item))
        if found is None:
            from planetgen.galaxy.spherical import sector_address_at
            found = self._addresses[id(item)] = sector_address_at((item["x"], item["y"], item["z"]), EDGE_PC)
        return found

    def get_galaxy_nodes(self, db, node_keys):
        from planetgen.db.nodes import NODE_SECTOR_STARS, NODE_STARS, address_in_block
        from planetgen.galaxy.drill import parse_node_key
        from planetgen.galaxy.nodecut import block_box

        nodes = {}
        for key in node_keys:
            block = parse_node_key(key)
            lo, hi = block_box(block, EDGE_PC)
            if self.buckets is None:
                stars = [star for star in self.stars if address_in_block(self._address(star), block, self._memo)]
                lit = stars
            else:
                lit = self.buckets.get(DrillBlock(*block), [])
                stars = lit[:NODE_SECTOR_STARS if block.m == 1 else NODE_STARS]
            points = [point for point in self.points if address_in_block(self._address(point), block, self._memo)]
            if block.m <= 81:
                points += [point for point in SCATTERED_NEBULAE if address_in_block(self._address(point), block, self._memo)]
            worlds = [system for system in self.worlds
                      if address_in_block(self._address(system), block, self._memo)] if block.m <= 81 else []
            giants = [system for system in GIANT_FIELD
                      if address_in_block(self._address(system), block, self._memo)] if block.m <= 81 else []
            barren = [system for system in BARREN_FIELD
                      if address_in_block(self._address(system), block, self._memo)] if block.m <= 81 else []
            classed = [system for system in CLASS_FIELD
                       if address_in_block(self._address(system), block, self._memo)] if block.m <= 3 else []
            living = [system for system in LIFE_FIELD
                      if address_in_block(self._address(system), block, self._memo)] if block.m <= 81 else []
            # Like the real node: every cloud whose sphere reaches into the block's box.
            clouds = []
            for cloud in NEBULAE + ((FIELD_CLOUD,) if block.m <= 81 else ()):
                nearest = [min(max(cloud[axis], lo[i]), hi[i]) for i, axis in enumerate("xyz")]
                if math.dist(nearest, [cloud[axis] for axis in "xyz"]) <= cloud["radius_pc"]:
                    clouds.append(cloud)
            # The light of the unlisted stars (MAP.266's glow): GLOW_EXTRA_SOL on top of the listed stars', centered on them.
            lights = {"stars": len(lit), "star_luminosity_sol": sum(star["luminosity_sol"] for star in lit)}
            if lit:
                lights["star_luminosity_sol"] += GLOW_EXTRA_SOL
                weight = sum(star["luminosity_sol"] for star in lit)
                lights["star_center"] = [sum(star["luminosity_sol"] * star[axis] for star in lit) / weight for axis in "xyz"]
                lights["star_temperature_k"] = 5200
            nodes[key] = {"aggregate": {"generated": 0, "stats": None, "lights": lights}, "placed": [],
                          "clouds": clouds, "stars": stars, "generated": None, "points": points,
                          "interests": interests_of(worlds, giants, barren, classed, living)}
            grouped = nebula_regions_of(block)
            if grouped:
                nodes[key]["nebula_regions"] = grouped    # MAP.176
            # API.35: a 9-block holding a generated sector is a charted region, named with its family.
            regions = charted_regions()
            if block.m == 9 and tuple(block)[1:] in regions:
                region = regions[tuple(block)[1:]]
                nodes[key].update(name=region["name"], parent=region["parent"])
                nodes[key]["extent"] = {"center": region["center"], "radius": region["radius"]}
                nodes[key]["charted"] = {"sectors": region["sectors"], "percent": region["percent"]}
            elif block.m in (27, 81, 243):
                # MAP.314: the charted regions inside a node of these sizes, most sectors first.
                from planetgen.galaxy.drill import drill_parent, parse_node_key
                inside = []
                for region in regions.values():
                    ancestor = parse_node_key(region["key"])
                    while ancestor.m < block.m:
                        ancestor = drill_parent(ancestor)
                    if ancestor == block:
                        inside.append(region)
                if inside:
                    nodes[key]["regions"] = sorted(inside, key=lambda r: (-r["sectors"], r["key"]))
        return {"nodes": nodes, "edge_pc": EDGE_PC, "has_shape": True}

    def get_galaxy_stage(self, db, at=None):
        return dict(galaxy_stage(at), edge_pc=EDGE_PC)

    def get_galaxy_window(self, db, at, g):
        """`queryDb.galaxy_window` over `SECTORS`: the cells of the window that hold a fixture sector."""
        from planetgen.galaxy.window import check_width, parse_window_key, window_cells

        center = parse_window_key(at)
        width = check_width(g)
        cells = window_cells(center, EDGE_PC, width)
        wanted = {(c.shell, c.band, c.wedge) for c in cells}
        level = STAGE_LEVELS.index(center.m)
        counts = {}
        for s in SECTORS:
            cell = [b for b in drill_chain_of(s[1], s[2], s[3]) if b.m <= STAGE_TOP][level]
            if (cell.shell, cell.band, cell.wedge) in wanted:
                counts.setdefault(cell, []).append(s[0])
        children = _children(counts)
        return {"at": format_drill_key(center), "g": width, "child_m": center.m,
                "cells": [[c.shell, c.band, c.wedge] for c in cells], "children": children, "sectors": None}

    def get_population_status(self, db):
        return dict(apiclient.POPULATION_NONE)

    def get_galaxy_locate(self, db, q):
        return []

    def get_galaxy_nebula_volume(self, db, key):
        return nebula_volume_payload(key)

    def get_nebula_volume(self, db, nebula_id):
        return single_nebula_volume_payload(nebula_id)

    def get_cloud_volume(self, db, x, y, z, radius_pc, family):
        return cloud_volume_payload(x, y, z, radius_pc, family)

    def get_sector(self, db, sector_id):
        if int(sector_id) not in [s[0] for s in SECTORS]:
            raise apiclient.NotFoundError(f"No such sector: {sector_id}")
        return sector_detail(int(sector_id))

    def get_sector_facilities(self, db, sector_id):
        return []

    def get_sector_gravity(self, db, sector_id, mode="pull", field="total"):
        """`GET /api/sectors/<id>/gravity` for the fixture sector (MAP.168): `gravity_payload`'s grid; the other sectors have none."""
        if int(sector_id) != SECTOR_ID:
            raise apiclient.NotFoundError(f"No such sector: {sector_id}")
        return gravity_payload(mode, field)

    def get_system_scene(self, db, system_id):
        return system_scene_payload(system_id)

    def get_system(self, db, system_id):
        """`GET /api/systems/<id>` for a habitable fixture system: just what the Galaxy Map's card reads, its three
        nearest neighbours among the fixture's habitable systems (MAP.296)."""
        world = next((w for w in self.worlds if str(w["id"]) == str(system_id)), None)
        if world is None:
            raise apiclient.NotFoundError(f"No such system: {system_id}")
        others = sorted((w for w in self.worlds if w is not world),
                        key=lambda w: math.dist((w["x"], w["y"], w["z"]), (world["x"], world["y"], world["z"])))[:3]
        return {"id": world["id"], "name": world["name"], "nearest_neighbors": [
            {"id": w["id"], "name": w["name"],
             "distance_ly": pc_to_ly(math.dist((w["x"], w["y"], w["z"]), (world["x"], world["y"], world["z"])))}
            for w in others]}

    def get_bright_stars_in_cell(self, db, shell_index, band_index, wedge_index):
        return []

    def get_uncharted_sector(self, db, shell_index, band_index, wedge_index):
        """`GET /api/galaxy/uncharted`: `UNCHARTED_CELL` holds a bright star and a black hole and a
        nebula that no sector was made for; every other cell is empty (MAP.162)."""
        from planetgen.galaxy.spherical import provisional_sector_designation

        address = (shell_index, band_index, wedge_index)
        cx, cy, cz = _sector_center_pc(*address)
        generated = next((s[0] for s in SECTORS if s[1:4] == address), None)
        cell = {"shell_index": shell_index, "band_index": band_index, "wedge_index": wedge_index,
                "designation": provisional_sector_designation(*address), "center_pc": [cx, cy, cz],
                "edge_pc": EDGE_PC, "sector_id": generated, "stars": [], "scattered": []}
        if address == UNCHARTED_CELL and not self.dense:
            # (The dense site's stars crowd this cell: they are its field, which the wheel is run in on without an Uncharted sector opening.)
            cell["stars"] = [{"id": 1, "x": cx + 0.5, "y": cy + 0.4, "z": cz, "luminosity_sol": 9000.0,
                              "temperature_k": 22000.0, "radius_sol": 6.0, "star_type": "B2V"}]
            cell["scattered"] = [
                {"id": 1, "kind": "black-hole", "subtype": "stellar", "type": "black_hole",
                 "x": cx - 0.6, "y": cy, "z": cz + 0.3},
                {"id": 2, "kind": "planetary-nebula", "subtype": None, "type": "nebula",
                 "x": cx, "y": cy - 0.7, "z": cz - 0.2},
            ]
        return cell


_APICLIENT = ("get_territories", "get_galaxy_sectors", "get_galaxy_shape", "get_polities", "get_superbubbles", "get_containers", "get_container", "auth_me", "get_galaxy_locate",
              "get_sector", "get_sector_facilities", "get_bright_stars_in_cell", "get_population_status",
              "get_galaxy_changes", "get_galaxy_nebula_cover", "get_galaxy_nebula_volume", "get_nebula_volume", "get_cloud_volume", "get_system_scene",
              "get_uncharted_sector", "get_system", "get_galaxy_charted_regions", "get_sector_gravity")
_TILECACHE = ("get_galaxy_changes", "get_galaxy_nodes", "get_galaxy_stage", "get_galaxy_window")


class _SiteConfig(Config):
    WEB_DATABASE = DB
    SESSION_COOKIE_SECURE = False
    SECRET_KEY = "map-fixture-secret"
    RATELIMIT_PAGES = PAGE_LIMITS_OFF
    RATELIMIT_DEFAULT = API_LIMIT_OFF   # fixtures and pages call the API from one address (TEST.385)


class _Served:
    """A local server for the map pages over one `FixtureApi`, and what routes the process's API calls to it."""

    def __init__(self, api, tmp_path_factory):
        self.api = api
        self.tiles = tmp_path_factory.mktemp("tiles")
        with self.routed():
            app = create_app(_SiteConfig)
        app.testing = True
        self.server = make_quiet_server("127.0.0.1", 0, app, threaded=True)
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()
        self.url = f"http://127.0.0.1:{self.server.server_port}"

    @contextlib.contextmanager
    def routed(self):
        """The API client and the tile cache answer from this site's `FixtureApi` while the block runs."""
        patch = pytest.MonkeyPatch()
        try:
            for name in _APICLIENT:
                patch.setattr(apiclient, name, getattr(self.api, name))
            for name in _TILECACHE:
                patch.setattr(tilecache, name, getattr(self.api, name))
            patch.setattr(tilecache, "PRUNE_PROBABILITY", 0.0)
            # TEST.844: the nodes and stages the site's server wrote for an earlier test are not there for this one. The fixture's stamp never changes, so
            # nothing would ever stale them, and the next test read them back where a fresh server would have built them from the fixture's answer (a
            # test that asked for "no star outside this block" then saw the stars an earlier view had made it write). The stamp files and the folders stay.
            for folder, _folders, files in os.walk(self.tiles):
                if os.path.basename(folder) != "" and os.path.dirname(folder) != str(self.tiles):
                    for name in files:
                        if name != "stamp.json":
                            with contextlib.suppress(FileNotFoundError):    # a tile the last test's server is still writing is renamed under the walk
                                os.remove(os.path.join(folder, name))
            patch.setenv("PLANETGEN_TILE_CACHE_DIR", str(self.tiles))
            patch.delenv("PLANETGEN_CACHE_MAX_MB", raising=False)
            yield
        finally:
            patch.undo()

    def stop(self):
        self.server.shutdown()
        self.thread.join(timeout=10)


_SERVED = {}
"""dict: The running sites by name, each started at the first test that needs it and stopped when pytest ends."""


def _serve(name, api_arguments, request, tmp_path_factory):
    """
    Serves the map pages over a `FixtureApi(**api_arguments)` on a local server, started once; yields its base URL with
    the process's API calls routed to it for the test (TEST.394). The sites patch the same functions, so a site that
    stayed routed after its test would answer the next test's pages from its own worlds.
    """
    served = _SERVED.get(name)
    if served is None:
        served = _SERVED[name] = _Served(FixtureApi(**api_arguments), tmp_path_factory)
        request.config.add_cleanup(served.stop)
    with served.routed():
        yield served.url


@pytest.fixture()
def map_site(request, tmp_path_factory):
    """The base URL of a local server for the map pages, on fixture data."""
    yield from _serve("map", {}, request, tmp_path_factory)


@pytest.fixture()
def far_site(request, tmp_path_factory):
    """The base URL of a local server for the map pages with a superbubble, a polity and a job's made sectors 100 to 250 kpc out."""
    yield from _serve("far", {"far": True}, request, tmp_path_factory)


@pytest.fixture()
def sector_cluster_site(request, tmp_path_factory):
    """`map_site` with a globular cluster inside the first sector (MAP.381)."""
    yield from _serve("sector_cluster", {"sector_cluster": True}, request, tmp_path_factory)


@pytest.fixture()
def halo_site(request, tmp_path_factory):
    """`map_site` with a loose group of stars and a black hole beyond the galaxy's outline (MAP.243)."""
    yield from _serve("halo", {"halo": True}, request, tmp_path_factory)


@pytest.fixture()
def holes_site(request, tmp_path_factory):
    """`map_site` with a hundred and eighty black holes round the star field, near and far, light and heavy (MAP.339)."""
    yield from _serve("holes", {"holes": True}, request, tmp_path_factory)


@pytest.fixture()
def dense_site(request, tmp_path_factory):
    """`map_site` with a dense region of stars, points and habitable-world systems in the first sector (TEST.368); open it
    at `dense_region_query()`."""
    yield from _serve("dense", {"dense": True}, request, tmp_path_factory)


@pytest.fixture()
def large_site(request, tmp_path_factory):
    """`map_site` with a large synthetic galaxy of tens of thousands of stars (MAP.249): the nodes carry their real
    budgets, brightest stars first; the benchmark dives into `LARGE_CENTER_PC`."""
    yield from _serve("large", {"large": True}, request, tmp_path_factory)


__all__ = ["map_site", "holes_site", "HOLE_FIELD", "halo_site", "dense_site", "large_site", "LARGE_CENTER_PC", "dense_region_query", "DENSE_STARS", "DENSE_POINTS", "DENSE_WORLDS", "DENSE_CENTER_PC", "HALO_CENTER_PC", "HALO_STARS", "HALO_POINTS", "DrillBlock", "SECTOR_ID", "BESIDE_ID", "BESIDE_SYSTEMS", "SYSTEMS", "PHENOMENA", "SECTORS", "UNCHARTED_CELL"]
