# planetgen/db/galaxy_digest.py

"""
What a galaxy is, as one digest per table (OPS.236, OPS.444): the engine's kill tests and the engine soak compare the galaxy a disturbed run made with the one an undisturbed run made. The digest leaves out what the database itself gives a row (its
numbers), so two databases that hold the same galaxy give the same digests.
"""

import hashlib


def digest_of_galaxy(config):
    """What the galaxy is, without the numbers the database gave it: the charted sectors, the systems, stars and planets by their own columns, in an order of their own, the rogue planets by the cell they landed in, and how many paths join the sectors (a rogue planet in a cell nobody charted gets a sector row of its own, GEN.1111, which is not a sector the run made)."""
    from planetgen.db import store
    db = store.get_connection(config)
    try:
        queries = {
            "sectors": "SELECT s.shell_index, s.band_index, s.wedge_index, s.name, s.center_x_pc, s.center_y_pc, s.center_z_pc FROM sectors s JOIN chart_ledger c ON c.shell_index = s.shell_index "
                       "AND c.band_index = s.band_index AND c.wedge_index = s.wedge_index ORDER BY s.shell_index, s.band_index, s.wedge_index",
            "systems": "SELECT cell_key, name, galaxy_x_pc, galaxy_y_pc, galaxy_z_pc, is_binary FROM star_systems ORDER BY cell_key, name",
            "stars": "SELECT y.cell_key, y.name AS system_name, s.role, s.mass_kg, s.temperature_k, s.luminosity_w FROM stars s JOIN star_systems y ON y.id = s.star_system_id ORDER BY y.cell_key, y.name, s.role, s.mass_kg",
            "planets": "SELECT y.cell_key, y.name AS system_name, p.orbital_index, p.body_type, p.planet_class, p.mass_kg, p.radius_km, p.distance_km, p.atmospheric_pressure_pa "
                       "FROM planets p JOIN star_systems y ON y.id = p.star_system_id ORDER BY y.cell_key, y.name, p.orbital_index, p.body_type, p.mass_kg",
        }
        found = {}
        for name, query in queries.items():
            sha, count = hashlib.sha256(), 0
            for row in db.execute(query).fetchall():
                sha.update(repr(tuple(row.values())).encode())
                count += 1
            found[name] = (count, sha.hexdigest())
        found["paths"] = db.execute("SELECT COUNT(*) AS n FROM sector_paths").fetchone()["n"]
        sha = hashlib.sha256()
        rogues = db.execute("SELECT s.shell_index, s.band_index, s.wedge_index, r.event_index, r.mass_kg, r.radius_km FROM rogue_planets r JOIN sectors s ON s.id = r.sector_id "
                            "ORDER BY s.shell_index, s.band_index, s.wedge_index, r.event_index, r.mass_kg").fetchall()
        for row in rogues:
            sha.update(repr(tuple(row.values())).encode())
        found["rogues"] = (len(rogues), sha.hexdigest())
        return found
    finally:
        db.close()
