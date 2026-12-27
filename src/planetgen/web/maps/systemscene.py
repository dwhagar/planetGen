# planetgen/web/maps/systemscene.py

"""
The 3D system view's data (MAP.69): one star system as JSON that a client
can draw with orbits in three dimensions.

`GET /api/systems/<id>/scene` returns `build_scene`'s dict. Where the flat
System Map (`systemmap.py`) is drawn in Python as SVG with log-scaled
distances and no z, this keeps every number real: kilometers, the orbit
elements the database stores, and the position each body had at `epoch`
(the time `planetgen.cli.orbits` last advanced the orbits). A client moves
bodies to any other time: a planet or moon from its state vector
(`position_km`, `velocity_kms`, `epoch_unix`), a pair's second star from its
elements (`period_years`, `phase_deg`); that is MAP.70.

Every object carries a `ref` of the form `kind:id` (`star:3`, `planet:12`,
`moon:40`, `belt:5`, `comet:8`) and an `orbit` naming what it goes round:

    {"around": ref or "barycenter", "distance_km", "period_years",
     "inclination_deg", "ascending_node_deg", "phase_deg"}

for a binary pair's circular orbit (which also carries `secondary_mass_fraction`), the same without `phase_deg` and with
`eccentricity`, `arg_periapsis_deg`, `position_km`, `velocity_kms` and `epoch_unix` for a planet or moon (its
state, and the ellipse read off it, `_orbit`), or for a comet the
Kepler elements (`kepler`: perihelion, eccentricity, argument of
periapsis, mean anomaly). `position_km` is the object's position relative
to what it goes round, as stored; the scene's frame has the system's
barycenter (a single star: the star) at the origin, except a wide binary,
whose second star orbits the first and whose own bodies orbit each star. A close pair that hangs below another orbit
of the tree (a third star far out) has its bodies go round `node:N`, the pair's center of mass, not the barycenter.

`tree` (GEN.311) is the stored tree of orbits the stars hang in: `nodes` (`physics.system_tree.OrbitNode` as dicts,
each the relative orbit of its slot-1 child about its slot-0 child, with its own epoch), `members` (one per star: `ref`,
`member_no`, `parent_node_no`, `slot`, `mass_solar`) and `origin`, the ref of the star at the origin (a wide binary's
first star) or `None` for the barycenter. `physics.body_positions.positions_at` places the stars from it.

A star, planet or moon carries `look` (MAP.287), the same body look record the System Map's `data-look` holds
(`bodylook.star_look`, `bodylook.planet_look`), which the client colors and paints the sphere from; a comet carries
`color`, its nucleus color. A planet that was made from a belt (GEN.1510) also carries `made_from_belt` (GEN.1511): the `ref` of the belt, the body's `rank` there and the `designation` it had
(`<belt ID>.<rank hex>`); no other planet has the key. A belt row that is a trojan region of a giant (GEN.1150) also carries `region` (MAP.433): `host` (the giant's ref), `point`, `amplitude_deg`, `phase_deg`, `libration_period_years`,
`half_arc_deg` and `mean_inclination_deg`; the view draws it as an arc about the giant's L4 or L5 (`systemview3d.js`); no other belt has the key.
"""

import dataclasses
import math
from datetime import datetime, timezone

from planetgen.db import orbit_trees, query
from planetgen.galaxy import object_uid
from planetgen.physics import body_state, habitability, state_vectors, trojan_overlay, trojans
from planetgen.physics import constants as pc
from planetgen.web.maps.bodylook import comet_nucleus_color, member_look, planet_look, star_look
from planetgen.web.maps.systemmap import _TROJAN_MIN_HALF_ARC_DEG, finite_row, put_star_facts
from planetgen.physics import system_bodies as ledger
from planetgen.physics import unit_registry as units
from planetgen.util import settings

_kg_to_msun = units.converter("kg", "Msun")
"""callable: Kilograms to solar masses (`unit_registry.converter`)."""

_au_to_km = units.converter("au", "km")
"""callable: Astronomical units to kilometers (`unit_registry.converter`)."""


def _xyz(row, prefix="position_", suffix="_km"):
    """The x, y and z columns `<prefix><axis><suffix>` of `row` as a list of floats, a missing one as 0.0."""
    values = [row.get(f"{prefix}{axis}{suffix}") for axis in "xyz"]
    return [0.0 if v is None else float(v) for v in values]


def _orbit(row, around):
    """A planet's or moon's orbit from its `planets`/`moons` row (GEN.289): the elements the row keeps (the orbit's
    semi-major axis, period and plane) and the state vector that is the body, in km and km/s relative to what it goes
    round, with the epoch (Unix seconds, or None before the first orbit update) the state is true at. A client moves the
    state with `kepler.universal_step` (`physics/body_state.py`, `static/orbitpositions.js`).

    The path the browser draws is the ellipse of the state (GEN.727): `eccentricity` and `arg_periapsis_deg` are read off the state
    (`state_vectors.elements_from_state`), so a pull that changed the orbit changes the drawn path with it; a circle has 0 and 0."""
    position, velocity = _xyz(row), _xyz(row, "velocity_", "_kms")
    eccentricity = arg_periapsis_deg = 0.0
    inclination_deg, ascending_node_deg = row["orbital_inclination_deg"], row["orbital_ascending_node_deg"]
    try:
        elements = state_vectors.elements_from_state(position, velocity, body_state.mu_km3_s2(row["distance_km"], row["period_years"]))
        if elements["kind"] == "elliptical":
            eccentricity, arg_periapsis_deg = elements["eccentricity"], math.degrees(elements["arg_periapsis"])
            # MAP.425: the plane too. A moon's stored inclination and node are measured in its planet's equator (GEN.1352), its stored state is in the star's frame;
            # the ring drawn from the columns then lay in another plane than the moon, which the state puts on its own.
            inclination_deg, ascending_node_deg = math.degrees(elements["inclination"]), math.degrees(elements["ascending_node"])
    except ValueError:
        pass   # a body with no motion yet has no ellipse to draw: its orbit is the circle of its distance
    return {
        "around": around,
        "distance_km": row["distance_km"], "period_years": row["period_years"],
        "inclination_deg": inclination_deg,
        "ascending_node_deg": ascending_node_deg,
        "eccentricity": eccentricity, "arg_periapsis_deg": arg_periapsis_deg,
        "position_km": position, "velocity_kms": velocity,
        "epoch_unix": row.get("epoch_unix"),
    }


def _pair_around(tree, stars):
    """What a close pair's own bodies go round: the pair's center of mass. That is the barycenter when the pair is the root
    of the tree of orbits, else the node it hangs in (`node:N`), which a further star holds the pair's center away from the
    barycenter of."""
    roles = {f"star:{star['id']}": star["role"] for star in stars}
    nodes = {member["parent_node_no"] for member in tree["members"] if roles.get(member["ref"]) in ("primary", "secondary")}
    if len(nodes) != 1:
        return "barycenter"
    node_no = nodes.pop()
    parent = next((node["parent_node_no"] for node in tree["nodes"] if node["node_no"] == node_no), None)
    return "barycenter" if parent is None else f"node:{node_no}"


def _star_around(planet_or_belt, stars, system, pair_around="barycenter"):
    """What a planet or belt goes round: its own star in a wide binary, a
    single-star system or a further star of the tree (GEN.332), else the close pair's center of mass; the node of an inner pair for the planets round it."""
    if planet_or_belt.get("host_node_id") is not None:        # the planets of an inner pair node go round the node's center of mass (GEN.332, slice A)
        return f"node:{planet_or_belt['host_node_id']}"
    star_id = planet_or_belt.get("star_id")
    if system["binary_configuration"] == "close" and not any(
            s["id"] == star_id and s["role"] == "member" for s in stars):    # a member star's own planets (GEN.332)
        return pair_around
    if star_id is not None and any(s["id"] == star_id for s in stars):
        return f"star:{star_id}"
    return f"star:{stars[0]['id']}" if stars else "barycenter"


def _offset_km(row):
    """A star row's stored place in the whole tree (`offset_*_au`), in km."""
    return [_au_to_km(row[f"offset_{axis}_au"] or 0.0) for axis in "xyz"]


def _stars(conn, system_id, stars, row):
    """The scene's stars, positioned in the system frame."""
    offsets = {r["id"]: r for r in conn.execute(
        "SELECT id, offset_x_au, offset_y_au, offset_z_au FROM stars WHERE star_system_id = ?", (system_id,)).fetchall()}
    in_tree = any(star["role"] == "member" for star in stars)    # a pair inside a larger tree sits where the tree puts it
    pair = orbit_trees.pair_places_km(conn, system_id) if row["is_binary"] else None    # GEN.640: the pair is the tree's node, as the update last left it
    primary_xyz, secondary_xyz, mutual_xyz = (pair["primary_km"], pair["secondary_km"], pair["mutual_km"]) if pair else ([0.0] * 3,) * 3
    out = []
    for star in stars:
        ref = f"star:{star['id']}"
        item = {
            "ref": ref, "id": star["id"], "kind": "star", "name": star["name"], "role": star["role"],
            "star_type": star["star_type"], "radius_km": star["radius_km"], "mass_kg": star["mass_kg"],
            "temperature_k": star["temperature_k"], "luminosity_w": star["luminosity_w"], "look": star_look(finite_row(star)),
            "position_km": [0.0, 0.0, 0.0], "orbit": None,
        }
        if row["is_binary"] and star["role"] == "secondary":
            if row["binary_configuration"] == "close":
                item["position_km"] = _offset_km(offsets[star["id"]]) if in_tree else secondary_xyz
            else:
                item["position_km"] = mutual_xyz
            item["orbit"] = {
                "around": "barycenter" if row["binary_configuration"] == "close" else f"star:{stars[0]['id']}",
                "distance_km": pair["node"].separation_km,
                "period_years": pair["node"].period_years,
                "inclination_deg": pair["node"].inclination_deg,
                "ascending_node_deg": pair["node"].ascending_node_deg,
                "phase_deg": pair["node"].mean_anomaly_deg,
                "secondary_mass_fraction": pair["secondary_mass_fraction"],
            }
        elif star["role"] == "member":    # GEN.630: a star beyond the pair, at the offset its row stores
            item["position_km"] = _offset_km(offsets[star["id"]])
        elif row["is_binary"] and row["binary_configuration"] == "close":
            item["position_km"] = _offset_km(offsets[star["id"]]) if in_tree else primary_xyz
        out.append(item)
    return out


def _tree(conn, system_id, stars, row):
    """The scene's `tree`: the system's `orbit_nodes` and where each star hangs in them, the node and the slot its row
    stores (a pair's primary is slot 0, its secondary slot 1), in the order of its id."""
    nodes = orbit_trees.read_nodes(conn, system_id)
    places = {r["id"]: r for r in conn.execute(
        "SELECT id, parent_node_id, slot FROM stars WHERE star_system_id = ?", (system_id,)).fetchall()}
    members = []
    for number, star in enumerate(sorted(stars, key=lambda s: s["id"])):
        parent, slot = places[star["id"]]["parent_node_id"], places[star["id"]]["slot"] or 0
        members.append({"ref": f"star:{star['id']}", "member_no": number, "parent_node_no": parent, "slot": slot,
                        "mass_solar": _kg_to_msun(star["mass_kg"])})
    origin = members[0]["ref"] if row["binary_configuration"] == "wide" else None
    return {"nodes": [dataclasses.asdict(node) for node in nodes], "members": members, "origin": origin}


def _planet(planet, around, kind="planet", parent=None):
    """The scene's record of a planet, or of a moon (`kind="moon"`, `parent` the ref of its planet): its ref, name, class, size, `look`, `orbit` about
    `around`, stored position, and the habitability and life numbers the map's symbols and reasons to look read (MAP.321, MAP.343)."""
    item = {
        "ref": f"{kind}:{planet['id']}", "id": planet["id"], "kind": kind, "name": planet["name"],
        "planet_class": planet.get("planet_class"), "radius_km": planet["radius_km"], "mass_kg": planet.get("mass_kg"),
        "look": planet_look(finite_row(planet), kind), "orbit": _orbit(planet, around),
        "position_km": _xyz(planet),
        "habitable": bool(planet.get("habitable")), "inhabited": bool(planet.get("inhabited")),
        # The symbol a body carries on the Galaxy Map (MAP.321): terrestrial or gas giant, its overall habitability and the color of it.
        "body_type": planet.get("body_type"), "phi4": planet.get("phi4"),
        "tier": habitability.tier(planet["phi4"]) if planet.get("phi4") is not None else None,
        # What the map's reasons to look read (MAP.343, as `db.interests.REASONS` does for the Galaxy Map): the stored life scores (0 none to 9
        # abundant, None for no score) and the stage of the timeline, kept for a class that can carry life only.
        "life_microbial": planet.get("life_microbial"), "life_flora": planet.get("life_flora"),
        "life_fauna": planet.get("life_fauna"), "life_sentient": planet.get("life_sentient"),
        "life_stage": planet.get("life_stage"),
        # The life class that lives on the body, as one id such as "1a" or None (MAP.351, `interests.LIFE_CLASS_PREFIX`).
        "life_class_id": planet.get("life_class_id"),
    }
    if parent is not None:
        item["parent"] = parent
    return item


_MEMBER_COLUMNS = ("member_rank, mass_kg, radius_km, distance_km, eccentricity, inclination_deg, ascending_node_deg, arg_periapsis_deg, mean_anomaly_deg, taxon, density_g_cm3, "
                   "rock_fraction, metal_fraction, water_fraction, ice_fraction, status")
"""str: The `belt_members` columns `_belt_members` reads, as the column list of its SELECT."""


def _belt_members(conn, belt, limit=None):
    """
    The heaviest `limit` bodies a belt stores (MAP.414; `limit` is the `web.belt_bodies_drawn` setting unless given, MAP.415), each with its designation, radius, `look` (`bodylook.member_look`, its id the designation, so the page of the body
    (MAP.413) and this view draw the same one) and `position_km`: where its stored orbit puts it, relative to what the belt goes round, at the belt's epoch.
    A body that has since become a moon is no longer in the belt and is left out.
    """
    if limit is None:
        limit = settings.get_settings().web.belt_bodies_drawn
    if limit <= 0:
        return []
    uid = belt.get("uid")
    if uid is None:
        belt_id = None
    elif isinstance(uid, str):
        belt_id = object_uid.parse_id(uid)      # `query.system_detail` prints the column as the text the site shows (`_with_printed_uid`)
    else:
        belt_id = object_uid.from_bytes(bytes(uid))
    out = []
    rows = conn.execute(f"SELECT {_MEMBER_COLUMNS} FROM belt_members WHERE belt_id = ? AND status <> 'moon' ORDER BY member_rank LIMIT {int(limit)}", (belt["id"],)).fetchall()
    for row in rows:
        member = dict(row)
        rank = member["member_rank"]
        designation = object_uid.designation(belt_id, rank) if belt_id is not None else f"{belt['id']}.{rank:04X}"
        a_au = member["distance_km"] / pc.AU_TO_KM
        position_au = ledger.relative_position_au(a_au, min(max(member["eccentricity"], 0.0), 0.999999), member["inclination_deg"], member["ascending_node_deg"],
                                                  member["arg_periapsis_deg"], member["mean_anomaly_deg"])
        member["id"] = designation
        out.append({"designation": designation, "rank": rank, "radius_km": member["radius_km"], "look": member_look(member),
                    "position_km": [axis * pc.AU_TO_KM for axis in position_au]})
    return out


def _belt_of(planet, belts):
    """
    The belt a promoted planet was made from (GEN.1510, GEN.1511) as `{ref, rank, designation}` (`designation` is the one the body had in the belt), or `None` for any other planet.
    The belt is the `belt_order`-th of its star's belts in orbital order, as `db.query` counts them.
    """
    if planet.get("belt_rank") is None or planet.get("belt_order") is None:
        return None
    of_star = sorted((belt for belt in belts if belt.get("star_id") == planet.get("star_id") and belt.get("lagrange_point") is None), key=lambda belt: (belt["orbital_index"], belt["id"]))
    if planet["belt_order"] >= len(of_star) or of_star[planet["belt_order"]].get("uid") is None:
        return None
    belt = of_star[planet["belt_order"]]
    return {"ref": f"belt:{belt['id']}", "rank": planet["belt_rank"], "designation": object_uid.designation(object_uid.parse_id(belt["uid"]), planet["belt_rank"])}


def _region(belt, planets, stars):
    """
    What the 3D view needs to draw a trojan region (GEN.1150, MAP.433) as an arc about its giant's L4 or L5 and not as a ring: the giant's `host` ref, the point, the libration (`amplitude_deg`, `phase_deg`, the phase at Unix time zero, and
    its `libration_period_years`, `None` for a pair that holds no tadpole), the half width of the arc in degrees and the region's mean inclination. `None` for a plain belt.
    """
    if belt.get("lagrange_point") is None:
        return None
    host = next((planet for planet in planets if planet["id"] == belt.get("parent_id")), None)
    star = None if host is None else next((one for one in stars if one["id"] == host.get("star_id")), None)
    mu = None if host is None or star is None else trojan_overlay.mass_parameter(host.get("mass_kg"), star.get("mass_kg"))
    period = None if mu is None or not host.get("period_years") else trojans.libration_period(host["period_years"], mu)
    amplitude = belt.get("libration_amplitude_deg") or 0.0
    return {"host": None if host is None else f"planet:{host['id']}", "point": belt["lagrange_point"], "amplitude_deg": amplitude, "phase_deg": belt.get("libration_phase_deg") or 0.0,
            "libration_period_years": period, "half_arc_deg": max(amplitude, _TROJAN_MIN_HALF_ARC_DEG), "mean_inclination_deg": belt.get("mean_inclination_deg") or 0.0}


def _belt(belt, around, members=(), region=None):
    """The scene's record of a belt: its ref and name, what it goes round, its inner and outer edge and its distance in km, its drawn `members`
    (`_belt_members`), and `region` (`_region`) for a trojan region alone."""
    item = {
        "ref": f"belt:{belt['id']}", "id": belt["id"], "kind": "belt", "name": belt.get("name"),
        "body_type": belt.get("body_type"), "around": around,
        "inner_km": belt["lower_limit_km"], "outer_km": belt["upper_limit_km"], "distance_km": belt["distance_km"],
        "members": list(members),
    }
    if region is not None:       # MAP.433: only a trojan region has the key
        item["region"] = region
    return item


def _comet(comet, around):
    """The scene's record of a comet: its ref and name, its radius (half the nucleus diameter), `color` (the nucleus color), whether it is active,
    its stored position and its `orbit`, whose `kepler` holds the stored elements."""
    return {
        "ref": f"comet:{comet['id']}", "id": comet["id"], "kind": "comet", "name": comet["name"],
        "radius_km": comet["nucleus_diameter_km"] / 2, "color": comet_nucleus_color(comet), "is_active": bool(comet["is_active"]),
        "orbit": {
            "around": around, "type": comet["orbit_type"],
            "kepler": {
                "perihelion_distance_km": comet["perihelion_distance_km"], "eccentricity": comet["eccentricity"],
                "inclination_deg": comet["inclination_deg"], "arg_periapsis_deg": comet["arg_periapsis_deg"],
                "ascending_node_deg": comet["ascending_node_deg"],
                "period_years": comet["orbital_period_years"], "mean_anomaly_deg": comet["mean_anomaly_deg"],
                "parabolic_mean_anomaly": comet["parabolic_mean_anomaly"],
                "primary_mass_solar": comet["primary_mass_solar"],
            },
        },
        "position_km": _xyz(comet),
    }


def _epoch(conn):
    """When the stored phases were last advanced, as (ISO UTC text, Unix
    seconds), or (None, None) when `planetgen.cli.orbits` has never run."""
    row = conn.execute(
        "SELECT UNIX_TIMESTAMP(last_updated_at) AS unix FROM orbit_simulation_state WHERE id = 1"
    ).fetchone()
    if row is None or row["unix"] is None:
        return None, None
    unix = int(row["unix"])
    return datetime.fromtimestamp(unix, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), unix


def build_scene(conn, system_id):
    """
    One system's 3D scene.

    Args:
        conn (planetgen.db.store.Connection): An open, read-only connection.
        system_id (int): The `star_systems.id`.

    Returns:
        dict: `system` (id, name, ref, binary facts, heliopause), `epoch`
            and `epoch_unix`, then `stars`, `tree`, `planets` (each with its
            `moons`), `belts` and `comets`, as described in the module
            docstring.

    Raises:
        ValueError: If no such system exists.
    """
    detail = query.system_detail(conn, system_id)
    row = dict(conn.execute("SELECT * FROM star_systems WHERE id = ?", (system_id,)).fetchone())
    stars = detail["stars"]
    put_star_facts(stars, detail["planets"], detail.get("belts") or ())
    tree = _tree(conn, system_id, stars, row)
    pair_around = _pair_around(tree, stars)
    planets = []
    for planet in detail["planets"]:
        item = _planet(planet, _star_around(planet, stars, row, pair_around))
        item["moons"] = [_planet(moon, item["ref"], kind="moon", parent=item["ref"]) for moon in planet["moons"]]
        made_from = _belt_of(planet, detail["belts"])
        if made_from is not None:      # GEN.1511: a planet made from a belt names it
            item["made_from_belt"] = made_from
        planets.append(item)
    epoch, epoch_unix = _epoch(conn)
    return {
        "system": {
            "id": detail["id"], "ref": f"system:{detail['id']}", "name": detail["name"],
            "is_binary": bool(detail["is_binary"]), "binary_configuration": detail["binary_configuration"],
            "heliopause_au": detail["heliopause_au"],
        },
        "epoch": epoch, "epoch_unix": epoch_unix,
        "stars": _stars(conn, system_id, stars, row),
        "tree": tree,
        "planets": planets,
        "belts": [_belt(b, _star_around(b, stars, row, pair_around), _belt_members(conn, b), _region(b, detail["planets"], stars)) for b in detail["belts"]],
        "comets": [_comet(c, _star_around(c, stars, row, pair_around)) for c in detail["comets"]],
    }
