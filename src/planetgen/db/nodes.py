# planetgen/db/nodes.py

"""
The sector-block nodes of the single-space Galaxy Map (MAP.260, docs/design-drafts single-space-map-zoom section 2.3).

A node is a block of the ladder (`galaxy.drill`: a sector, or a block of 3 to 177,147 shells) and what the map needs
to draw it before it opens it into its children:

* `aggregate`: what is stored about the block as a whole, which needs no object read: the sums of its generated
  sectors (`stats`, `galaxy_block_stats`) and the light of the pre-placed objects nothing was built from (`lights`,
  `galaxy_block_lights`, MAP.259). Its nebula cover is not in it: the cover changes without a sector changing, so it is
  read live beside the node (`query.galaxy_nebula_cover`, as a stage's is), never from the node cache;
* `stars`, `generated`, `points`, `clouds` and `interests` (the star systems worth a mark: a habitable world, a gas giant, MAP.305,
  `query.galaxy_system_interests_in_box`; none for a block bigger than `COARSE_ABOVE`; a block of `CLASS_ABOVE` shells or fewer also lists, for each planet class, the systems with a planet or moon of it, `query.galaxy_class_interests_in_box`, MAP.220): the brightest objects of each kind inside the block, `NODE_*` of
  each (a sector lists every object it holds up to a larger budget), in the ranking `db.query` gives every box list
  (`query.galaxy_bright_stars_in_box`, `galaxy_generated_stars_in_box`, `galaxy_point_phenomena_in_box`,
  `galaxy_scattered_points_in_box`, `galaxy_clouds_in_box`: one key for every block, so a child lists every object
  of its parent that lies inside it, MAP.154), with the unlisted rest summed in the aggregate's lights;
* `nebula_regions` (MAP.173): the child blocks of the block that hold nebulae, largest volume first, from the stored
  aggregates (`db.nebula_blocks`); the individual nebulae are `clouds`;
* `placed`: the generated sectors of a level-3 block or of a sector, for the cell under the pointer and the charted
  tint;
* the charted regions: the node of a region (`region_stats.LEVEL`) that holds a generated sector carries its `name`
  and `parent` under the naming key in force (none while no key is, API.35), its `extent` (MAP.319) and how much of it
  is `charted` (MAP.314), and a node of `region_stats.LABEL_LEVELS` lists the charted regions inside it as `regions`,
  for the map to name them from a distance (MAP.314).

An object is a member of the block it lies in: a pre-placed star and a generated star by the address of its sector,
a point by the sector its position falls in (`spherical.sector_address_at`). The node readers take a box, so a block
is read by its bounding box (`block_box`) and the objects outside the block itself are dropped (`address_in_block`);
each reader is asked for `POOL` times the budget first so the cut still has `NODE_*` of them to keep.

Every part of a node depends only on its key, the database's contents and the naming key in force (GEN.70), and
`query.galaxy_content_stamp` changes with any of them, so the node cache keys each node by key and stamp.
"""

import math

from planetgen.db import block_lights, field_clouds, nebula_blocks, query, region_stats
from planetgen.galaxy import spherical
from planetgen.names import naming_key
from planetgen.galaxy.nodecut import block_box
from planetgen.galaxy.drill import (
    DRILL_STEP, DrillBlock, drill_children, drill_parent, format_drill_key, parse_node_key)
from planetgen.physics.units import ly_to_pc

NODE_STARS = 96
"""int: Most pre-placed bright stars a block node lists (design section 2.3: K about 96)."""

NODE_GENERATED_STARS = 96
"""int: Most stars of generated systems a block node lists."""

NODE_POINTS = 60
"""int: Most point phenomena (placed and scattered together) a block node lists."""

NODE_CLOUDS = 120
"""int: Most nebulae and supernova remnants a block node lists."""

NODE_NEBULA_POINTS = 60
"""int: Most scattered planetary nebulae and supernova remnants (not yet built into a sector) a block node lists beside its
`points`, for the map to mark (MAP.179)."""

NODE_NEBULA_REGIONS = 600
"""int: Most nebula regions a block node lists (MAP.173), largest volume first. A block's regions are its children that hold a
nebula's center (27 at most for a block of the ladder), so the budget only bites where the ladder is made finer."""

NODE_SECTOR_STARS = 300
"""int: Most pre-placed stars a sector node lists."""

NODE_SECTOR_GENERATED_STARS = 1200
"""int: Most generated stars a sector node lists (a sector holds a few hundred; only one deep in the bulge more)."""

NODE_SECTOR_POINTS = 200
"""int: Most point phenomena a sector node lists."""

NODE_CLASS_SYSTEMS = 8
"""int: Most star systems a block node lists for each planet class (the `class-` interest reasons, MAP.220)."""

NODE_SECTOR_CLASS_SYSTEMS = 60
"""int: Most star systems a sector node lists for each planet class."""

CLASS_ABOVE = 3
"""int: The biggest block (shells) whose node lists the planet class reasons: a bigger block has too many systems for a mark each, and the
twenty classes would multiply what it carries."""

NODE_PLACED_MAX = 250
"""int: Most generated sectors the `placed` list of a level-3 block lists (it holds at most a few dozen)."""

POOL = 4
"""int: How many times a node's budget each reader is asked for, because those outside the block itself are dropped."""

PLACED_LEVELS = (DRILL_STEP, 1)
"""tuple: The levels that list their generated sectors."""

COARSE_ABOVE = 81
"""int: A block bigger than this lists only the biggest classes of scattered points and no placed point phenomena."""

MAX_NODES_PER_REQUEST = 128
"""int: Most nodes one request may ask for."""


def ancestor_at(address, m, memo=None):
    """The block of size `m` that holds the sector `address` (`(shell, band, wedge)`), by walking `drill_parent`;
    `memo` (a dict) keeps the walks of a request."""
    if memo is not None and (address, m) in memo:
        return memo[(address, m)]
    block = DrillBlock(1, *address)
    while block.m < m:
        block = drill_parent(block)
        if memo is not None:
            memo[(address, block.m)] = block
    return block


def address_in_block(address, block, memo=None):
    """Whether the sector `address` lies in `block` (a sector is in itself)."""
    if address is None or any(value is None for value in address):
        return False
    return ancestor_at(tuple(address), block.m, memo) == DrillBlock(*block)


def _star_address(star):
    """The `(shell, band, wedge)` of a star row's sector (a pre-placed or a generated star)."""
    return (star["shell_index"], star["band_index"], star["wedge_index"])


def _point_address(point, edge_pc):
    """The `(shell, band, wedge)` of the sector a row's `x`, `y`, `z` (parsecs, the galaxy frame) falls in
    (`spherical.sector_address_at`)."""
    return spherical.sector_address_at((point["x"], point["y"], point["z"]), edge_pc)


def _stats(conn, block):
    """`{"generated", "stats"}` of the block's generated sectors (the stored row of a bigger block, the sector's own
    figures for a sector), or `None` when it holds none."""
    if block.m == 1:
        where, params = query._sectors_where([block])
        row = conn.execute(f"SELECT {query._STAGE_LOOK_SUMS} FROM ({query._stage_sectors_with_stats(where)}) placed",
                           params).fetchone()
        if not row or not row["n"]:
            return None
        counts = {}
        query._add_stage_sums(counts, None, row)
        return {"generated": counts[None][0], "stats": query._stage_stats(counts[None])}
    return query.galaxy_block_stats(conn, block.m, [(block.shell, block.band, block.wedge)]).get(
        (block.shell, block.band, block.wedge))


def _lights(conn, block):
    """The stored light of the block's pre-placed objects, as the center of light and the mean temperature that the
    sums give (`block_lights`), or `None` when the block holds none or its aggregate is not kept (a sector's)."""
    if block.m == 1:
        return None
    row = conn.execute(
        f"SELECT {', '.join(block_lights.SUMS)} FROM galaxy_block_lights WHERE m = ? AND shell_index = ?"
        " AND band_index = ? AND wedge_index = ?", (block.m, block.shell, block.band, block.wedge)).fetchone()
    if row is None:
        return None
    lights = {"stars": int(row["star_count"]), "points": int(row["point_count"])}
    for kind in ("star", "point"):
        total = float(row[f"{kind}_luminosity_sol"])
        lights[f"{kind}_luminosity_sol"] = total
        if total > 0:
            lights[f"{kind}_center"] = [round(float(row[f"{kind}_lp{axis}"]) / total, 3) for axis in "xyz"]
    if float(row["star_luminosity_sol"]) > 0:
        lights["star_temperature_k"] = round(float(row["star_lt"]) / float(row["star_luminosity_sol"]))
    return lights


def node_aggregate(conn, block):
    """What is stored about a block as a whole: `generated` and `stats` of its generated sectors (`_stats`) and `lights`
    (`_lights`), each only when there is something."""
    aggregate = {}
    stats = _stats(conn, block)
    if stats is not None:
        aggregate.update(stats)
    lights = _lights(conn, block)
    if lights is not None:
        aggregate["lights"] = lights
    return aggregate


def _budgets(block):
    """`(stars, generated, points)`: how many of each kind a node of `block` lists."""
    if block.m == 1:
        return NODE_SECTOR_STARS, NODE_SECTOR_GENERATED_STARS, NODE_SECTOR_POINTS
    return NODE_STARS, NODE_GENERATED_STARS, NODE_POINTS


def _outer_shell(conn):
    """The outermost shell anything is placed in: the outline's (`galaxy_shell`), or before a plan was made the
    furthest shell of a pre-placed star or a sector; 0 when nothing is placed at all."""
    outer = conn.execute("SELECT MAX(shell_index) AS shell FROM galaxy_shell").fetchone()["shell"]
    if outer is not None:
        return int(outer)
    found = [row["shell"] for row in (
        conn.execute("SELECT MAX(shell_index) AS shell FROM bright_stars").fetchone(),
        conn.execute("SELECT MAX(shell_index) AS shell FROM sectors").fetchone()) if row["shell"] is not None]
    return max(int(shell) for shell in found) if found else 0


def node_nebula_regions(conn, block, limit=NODE_NEBULA_REGIONS):
    """
    The nebula regions of a block node (MAP.173): the children of `block` that hold the center of at least one nebula, each
    a fixed-grid group, so a parent's groups are exactly the union of its children's (the nesting of the star lists, MAP.154)
    and the map needs no clustering. A list of `{"key", "count", "volume_pc3", "center", "radius_pc", "cover", "shares", "class"}`: the
    child's node key, its nebulae, their summed volume (pc3), the volume-weighted center `[x, y, z]` and the radius that
    reaches the outer edge of its members (pc), the child block's stored cover (the share of it inside a nebula, MAP.429: the map draws a group by it), the share of that volume in each family (the families that hold any), and the
    class with the most volume. Largest volume first, ties by the key, at most `limit`. Read from `nebula_block_stats`
    (`db.nebula_blocks`), so the list comes from the seed's field and the stored nebulae and needs no sector. Empty for a block whose
    children are not stored there (a level-3 block's are sectors: it lists its single nebulae in `clouds`, and so does every node).
    """
    if block.m // DRILL_STEP not in nebula_blocks.LEVELS:
        return []
    children = [child for _shell, group in drill_children(block) for child in group]
    found = nebula_blocks.read(conn, block.m // DRILL_STEP, [(c.shell, c.band, c.wedge) for c in children])
    listed = []
    for child in children:
        row = found.get((child.shell, child.band, child.wedge))
        if row is None or not row["count"] or row["centroid"] is None:
            continue
        listed.append({
            "key": format_drill_key(child), "count": int(row["count"]), "volume_pc3": float(row["volume_pc3"]),
            "center": [float(v) for v in row["centroid"]], "radius_pc": float(row["bound_radius_pc"]), "cover": float(row["cover"]),
            "shares": {family: share for family, share in row["shares"].items() if share > 0},
            "class": row["dominant_class"]})
    listed.sort(key=lambda region: (-region["volume_pc3"], region["key"]))
    return listed[:limit]


def galaxy_nodes(conn, node_keys):
    """
    The contents of each requested node: the interactive Galaxy Map's data source once its cut is made of nodes
    (MAP.261). Every part of the result depends only on its key, the database's contents and the naming key in force,
    so a caller can cache each node by key and stamp (`query.galaxy_content_stamp`).

    Args:
        conn (planetgen.db.store.Connection): An open, read-only connection.
        node_keys (list[str]): `m.shell.band.wedge` keys (`drill.parse_node_key`), at most `MAX_NODES_PER_REQUEST`.

    Returns:
        dict: `nodes` (`{key: {"aggregate", "stars", "generated", "points", "clouds", "interests", "nebula_regions", "placed"}}`, `nebula_regions` only for a block with nebulae in it and a
            finer level, `placed` only for
            a level-3 block and a sector; a charted region's node also carries `name`, `parent`, `extent` and
            `charted`, and a node of `region_stats.LABEL_LEVELS` with a charted region inside lists them as `regions`;
            `incomplete` names the pieces a statement limit cut; a key asked in another spelling than
            `format_drill_key`'s is answered under both), `edge_pc` (the sector edge, parsecs) and `has_shape`
            (whether the galaxy has a plan, `query.get_galaxy_shape`).

    Raises:
        ValueError: On a malformed key or too many keys.
    """
    parsed = [(key, parse_node_key(key)) for key in dict.fromkeys(node_keys)]
    if len(parsed) > MAX_NODES_PER_REQUEST:
        raise ValueError(f"at most {MAX_NODES_PER_REQUEST} nodes per request, got {len(parsed)}")
    skeleton = query.get_galaxy_shape(conn)
    edge_pc = skeleton.edge_pc if skeleton is not None else ly_to_pc(query.DEFAULT_SECTOR_EDGE_LY)
    margins = query._cloud_margins_pc(conn) if parsed else {}
    outer = _outer_shell(conn) if parsed else None
    reach_pc = None if outer is None else (int(outer) + 1) * edge_pc
    sample = []
    memo = {}

    def brightest():
        """The brightest pre-placed stars (`query.galaxy_brightest_stars`), read at the first box that asks and kept
        for the rest of the request."""
        if not sample:
            sample.append(query.galaxy_brightest_stars(conn))
        return sample[0]

    nodes = {}
    for key, block in parsed:
        lo, hi = block_box(block, edge_pc)
        if reach_pc is not None:     # nothing is placed past the outline: a root block reads the galaxy, not its own reach
            lo = tuple(max(v, -reach_pc) for v in lo)
            hi = tuple(min(v, reach_pc) for v in hi)
        incomplete = []

        def piece(name, compute, default):
            """`compute()` under the time limit of a node's piece (`query._tile_piece`): `default`, and `name` added to
            the node's `incomplete`, when the database stops it."""
            return query._tile_piece(conn, incomplete, name, compute, default)

        def inside(address):
            """Whether the sector `address` lies in this node's block (`address_in_block`, with the request's memo)."""
            return address_in_block(address, block, memo)

        aggregate = piece("aggregate", lambda: node_aggregate(conn, block), {})
        stars_limit, generated_limit, points_limit = _budgets(block)
        stars = piece("stars", lambda: query._top_by_key([
            star for star in query.galaxy_bright_stars_in_box(
                conn, lo, hi, edge_pc, limit=stars_limit * POOL, brightest=brightest)
            if inside(_star_address(star))], stars_limit), [])
        generated = []
        generated_sectors = int(aggregate.get("generated") or 0)
        if generated_sectors:
            allowance = None if block.m == 1 else max(1, int(math.ceil(
                query.SECTOR_ALLOWANCE_FUDGE * generated_limit / float(generated_sectors))))
            generated = piece("generated", lambda: [
                star for star in query.galaxy_generated_stars_in_box(
                    conn, lo, hi, 0.0, generated_sectors, limit=generated_limit * POOL, per_sector=allowance)
                if inside(_star_address(star))][:generated_limit], [])
        coarse = block.m > COARSE_ABOVE
        points = [] if coarse else piece("points", lambda: [
            point for point in query.galaxy_point_phenomena_in_box(conn, lo, hi, limit=points_limit * POOL)
            if inside(_point_address(point, edge_pc))], [])
        scattered = piece("scattered", lambda: [
            point for point in query.galaxy_scattered_points_in_box(
                conn, lo, hi, edge_pc, points_limit * POOL, coarse)
            if inside(_point_address(point, edge_pc))], [])
        points = (points + scattered)[:points_limit]
        if not coarse:    # MAP.179: the scattered nebulae, marked from far away; a coarse node's 'points' keep to the biggest holes
            points += piece("nebula_points", lambda: [
                point for point in query.galaxy_scattered_nebulae_in_box(conn, lo, hi, edge_pc, NODE_NEBULA_POINTS)
                if inside(_point_address(point, edge_pc))], [])
        interest_systems = [] if coarse else piece("interests", lambda: [
            system for system in query.galaxy_system_interests_in_box(conn, lo, hi, limit=points_limit * POOL)
            if inside(_point_address(system, edge_pc))][:points_limit], [])
        if block.m <= CLASS_ABOVE:
            class_systems = piece("class-interests", lambda: [
                system for system in query.galaxy_class_interests_in_box(
                    conn, lo, hi, NODE_SECTOR_CLASS_SYSTEMS if block.m == 1 else NODE_CLASS_SYSTEMS)
                if inside(_point_address(system, edge_pc))], [])
            interest_systems = _with_class_reasons(interest_systems, class_systems)
        clouds = piece("clouds", lambda: sorted(
            query.galaxy_clouds_in_box(conn, lo, hi, max_clouds=NODE_CLOUDS, margins=margins)
            + field_clouds.field_clouds_in_box(conn, lo, hi, NODE_CLOUDS),    # MAP.178: the seed's clouds no sector has stored yet
            key=lambda cloud: (-cloud["radius_pc"], cloud["type"], cloud.get("field", False), cloud["id"]))[:NODE_CLOUDS], [])
        node = {"aggregate": aggregate, "stars": stars, "generated": generated, "points": points, "clouds": clouds,
                "interests": interest_systems}
        grouped = piece("nebula_regions", lambda: node_nebula_regions(conn, block), [])
        if grouped:
            node["nebula_regions"] = grouped    # MAP.173: the groups of the nebulae inside, beside the single `clouds`
        if block.m in PLACED_LEVELS:
            node["placed"] = piece("placed", lambda: [
                sector for sector in query.galaxy_sectors_in_box(conn, lo, hi, limit=NODE_PLACED_MAX * POOL)
                if inside((sector["shell_index"], sector["band_index"], sector["wedge_index"]))][:NODE_PLACED_MAX], [])
        if block.m == region_stats.LEVEL:
            region = region_stats.region_row(conn, block)
            if region is not None:   # API.35, MAP.319: charted regions only
                node.update(region_stats.labels(block, naming_key.active_key(), edge_pc) or {})
                node["extent"] = region_stats.extent_of(region)
                node["charted"] = region_stats.charted_of(region)
        elif block.m in region_stats.LABEL_LEVELS:
            listed = region_stats.node_regions(conn, block, naming_key.active_key(), edge_pc)
            if listed:   # MAP.314: the charted regions inside, for the map to name from a distance
                node["regions"] = listed
        if incomplete:
            node["incomplete"] = incomplete
        nodes[format_drill_key(block)] = node
        if key != format_drill_key(block):
            nodes[key] = nodes[format_drill_key(block)]
    return {"nodes": nodes, "edge_pc": edge_pc, "has_shape": skeleton is not None}


def _with_class_reasons(systems, class_systems):
    """`systems` (a node's `interests`) with the class reasons of `class_systems` added to the system they belong to; a system only a
    class listed is added as it is."""
    found = {system["id"]: system for system in systems}
    for system in class_systems:
        if system["id"] in found:
            found[system["id"]]["reasons"].update(system["reasons"])
        else:
            found[system["id"]] = system
    return list(found.values())


def all_node_keys(conn):
    """
    The key of every node the Galaxy Map can ask for (PERF.233): every block of every level that holds a generated
    sector or a pre-placed object (`populated_node_keys` to level 1), then the node of each generated sector, the
    biggest blocks first and, within a level, in key order. The map's address space is 23.9 billion cells; only these
    are nodes.

    Returns:
        list[str]: `m.shell.band.wedge` keys, each once.
    """
    keys = populated_node_keys(conn, 1)
    seen = set(keys)
    rows = conn.execute("SELECT shell_index, band_index, wedge_index FROM sectors WHERE shell_index IS NOT NULL "
                        "AND band_index IS NOT NULL AND wedge_index IS NOT NULL "
                        "ORDER BY shell_index, band_index, wedge_index").fetchall()
    for r in rows:
        key = format_drill_key(DrillBlock(1, r["shell_index"], r["band_index"], r["wedge_index"]))
        if key not in seen:
            seen.add(key)
            keys.append(key)
    keys.sort(key=lambda key: -int(key.split(".", 1)[0]))      # stable: key order holds within a level
    return keys


def populated_node_keys(conn, floor_m):
    """
    The keys of the nodes a visit is likely to open, for the warm-up (MAP.260): every block of level `floor_m` and
    above that holds a generated sector (`galaxy_block_stats`) or a pre-placed object nothing was built from
    (`galaxy_block_lights`), the biggest blocks first and, within a level, in key order.

    Args:
        conn: A connection to the database.
        floor_m (int): The finest level listed, a level of `DRILL_LEVELS`. The block tables hold no level-1 rows
            (`drill.STORED_LEVELS`), so 1 lists what `DRILL_STEP` does: `all_node_keys` passes 1 and adds the
            sectors' own nodes itself, and the warm-up passes `web.warmup.NODE_WARM_FLOOR`.

    Returns:
        list[str]: `m.shell.band.wedge` keys, each once.
    """
    rows = conn.execute(
        "SELECT m, shell_index, band_index, wedge_index FROM galaxy_block_stats WHERE m >= ? UNION "
        "SELECT m, shell_index, band_index, wedge_index FROM galaxy_block_lights WHERE m >= ? "
        "ORDER BY m DESC, shell_index, band_index, wedge_index", (floor_m, floor_m)).fetchall()
    return [format_drill_key(DrillBlock(r["m"], r["shell_index"], r["band_index"], r["wedge_index"])) for r in rows]
