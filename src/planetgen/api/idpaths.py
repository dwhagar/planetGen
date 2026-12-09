# planetgen/api/idpaths.py

"""
Where each API answer carries an object ID (API.23).

`ID_PATHS` maps an endpoint name to the rules `ids.translate` applies to its JSON answer: the row ids
found at those places leave the API as printed IDs. A path is dotted keys with `[]` for each list level;
a trailing `{}` renames the keys of that object, and a `*` stands for any one key (`nodes.*.placed[].id`).
The value of a rule is the kind of object the id names, or one of the kinds `ids.translate` works out from
the answer itself: `by-kind` (the row's own `kind`), `phenomenon` (the row's `type`), `ref` (a `kind:id`
reference) and `navkey` (a NAV node). Keys in `ids.KEY_KINDS` (`sector_id`, `star_system_id`, `system_id`,
`capital_system_id`, `ref` and the rest of that table) are translated wherever they appear in an answer that has rules,
so they are not repeated here. An endpoint absent from the table answers no object IDs (an entry with no rules still gets those keys).

Only the kinds in `ids.ACTIVE_KINDS` are translated (every kind has been since API.23 stage 2).
"""

_NEAREST = {"nearest[].id": "system"}
"""dict: The rule of an answer with a `nearest` list: each entry's `id` is a system's."""

_BODIES = {
    "stars[].id": "star",
    "planets[].id": "planet",
    "planets[].moons[].id": "moon",
    "belts[].id": "belt",
    "comets[].id": "comet",
}
"""dict: The rules of an answer that lists a system's bodies: its stars, its planets with their moons, its belts and
its comets."""

ID_PATHS = {
    "api.sectors": {"items[].id": "sector"},
    "api.sector_detail": {
        "id": "sector",
        "systems[].id": "system",
        "systems[].nearest[].id": "system",
        "systems[].inside.id": "phenomenon",
        "phenomena[].inside.id": "phenomenon",
        "phenomena[].id": "phenomenon",
        "phenomena[].nearest[].id": "system",
    },
    "api.systems": {"items[].id": "system"},
    "api.generated": {"items[].id": "by-kind"},
    "api.system_detail": {
        "id": "system",
        "nearest_neighbors[].id": "system",
        "sector_siblings[].id": "system",
        "inside.id": "phenomenon",
        **_BODIES,
    },
    "api.system_description": {},
    "api.free_moon_description": {},
    "api.system_scene": {
        "system.id": "system",
        **_BODIES,
        "stars[].orbit.around": "ref",
        "tree.origin": "ref",
        "planets[].orbit.around": "ref",
        "planets[].moons[].orbit.around": "ref",
        "planets[].moons[].parent": "ref",
        "belts[].around": "ref",
        "comets[].orbit.around": "ref",
    },
    "api.system_bodies_route": {
        "system_id": "system",
        "bodies[].id": "by-kind",
        "bodies[].ref": "ref",
        "bodies[].parent": "ref",
        "bodies[].belt": "ref",
        "belts[].belt": "ref",
    },
    "api.phenomena": {"items[].id": "phenomenon"},
    "api.phenomenon": {"id": "phenomenon", "inside.id": "phenomenon", **_NEAREST},
    "api.phenomenon_contents": {"items[].id": "by-kind"},
    "api.container_contents": {"items[].id": "by-kind", "container.id": "by-kind"},
    "api.uncharted_phenomenon": {"target.id": "by-kind"},
    "api.object_sheet_route": {},
    "api.object_children_route": {"items[].id": "by-kind"},
    "api.object_ref_route": {"id": "by-kind", "siblings[]": "ref"},
    "api.nav": {
        "route.path[]": "navkey",
        "route.stop_places[].node": "navkey",
        "route.hops[].from": "navkey",
        "route.hops[].to": "navkey",
        "route.positions{}": "navkey",
        "route.graph.nodes[].id": "navkey",
        "route.graph.edges[].from": "navkey",
        "route.graph.edges[].to": "navkey",
        "route.graph.more{}": "navkey",
        "legs[].from": "ref",
        "legs[].to": "ref",
        # The adjusted course (course-avoidance.md section 7) names the objects it goes round and through by reference: whole, per hop and per leg (API.58).
        **{f"{where}.{path}": kind
           for where in ("adjusted", "route.hops[].adjusted", "legs[].adjusted")
           for path, kind in (("avoided[]", "ref"), ("ignored_below_resolution[]", "ref"), ("names{}", "ref"), ("waypoints[].ref", "ref"),
                              ("passed_through[].ref", "ref"), ("passed_through[].id", "by-kind"))},
    },
    "api.nav_chart": {},
    "api.near": {"rows[].id": "by-kind"},
    "api.galaxy_sectors": {"items[].id": "sector"},
    "api.galaxy_stage_route": {"sectors[].id": "sector"},
    "api.galaxy_nodes_route": {
        "nodes.*.placed[].id": "sector",
        "nodes.*.generated[].id": "star",
        "nodes.*.clouds[].id": "phenomenon",
        "nodes.*.points[].id": "phenomenon",
        "nodes.*.interests[].id": "system",
    },
    "api.galaxy_bright_stars_in_cell": {},
    "api.nebula_surroundings_route": {},
    "api.uncharted_systems": {},
    "api.uncharted_system": {},
    "api.galaxy_phenomena": {"items[].id": "phenomenon"},
    "api.galaxy_locate_route": {"matches[].id": "by-kind"},
    "api.search": {
        "results.sectors.rows[].id": "sector",
        "results.systems.rows[].id": "system",
    },
    "api.nebula_volume_route": {"id": "nebula"},
    "population.polity_detail": {"systems[].id": "system"},
    "population.territories": {"points[].id": "system"},
    "api.system_text": {"id": "system"},
    "api.system_sky_route": {},
    "api.system_sky_band_route": {},
    "api.sector_gravity": {"sector_id": "sector"},
    "api.create_sector": {"id": "sector"},
    "api.create_system": {"id": "system"},
    "api.update_system": {"id": "system"},
    # Answers whose only IDs are the keys every endpoint with rules translates (`star_system_id`, `sector_id`).
    "api.job_status_route": {},
    "api.sector_facilities": {"items[].id": "facility", "facilities[].id": "facility"},
    "api.system_facilities": {"items[].id": "facility", "facilities[].id": "facility"},
    "api.facility": {"id": "facility"},
    "api.create_facility": {"id": "facility"},
    "api.update_facility": {"id": "facility"},
    "api.facility_list": {"items[].id": "facility"},
    "api.suggest_facility_ratings": {"facility.id": "facility"},
    "api.suggest_all_facility_ratings": {},
    "api.object_list": {"items[].sector_id": "sector", "items[].system_id": "system", "items[].source_id": "by-kind"},
    "api.galaxy_cell": {},
    "api.galaxy_profile": {},
    "api.galaxy_uncharted_sector": {},
    "api.rename_star": {"id": "star"},
    "api.rename_planet": {"id": "planet"},
    "api.rename_moon": {"id": "moon"},
    "population.polity_list": {},
    "population.species_list": {},
    "population.species_detail": {},
    "population.system_owner": {},
    "edits.regenerate_planet": {},
    "edits.regenerate_moon": {},
    "edits.regenerate_belt": {},
    "edits.change_system_star": {},
    "population.planet_species": {},
    "population.planet_habitable_species": {"id": "planet"},
    "population.moon_habitable_species": {"id": "moon"},
    "population.system_habitable_species": {"bodies[].id": "by-kind"},
    "population.species_habitable_in_system": {"unaided[].id": "by-kind", "equipped[].id": "by-kind"},
    "population.species_habitable_in_sector": {"unaided[].id": "by-kind", "equipped[].id": "by-kind"},
}
"""dict: Endpoint name -> `{path: kind}` rules for `ids.translate`."""
