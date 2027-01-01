# planetgen/db/system_tracks.py

"""
The stored planets of a star system as the tracks the crossing screen reads (GEN.2135 loader half; the screen itself is `physics/collision_screen.py`).

`tracks_of_system` reads a system's `planets` rows (semi-major axis `distance_km`, `eccentricity`, `radius_km`, `mass_kg`) and the mass each one orbits: its own
star's mass when `star_id` names one, and the combined mass of the system's stars for a planet of a close pair (whose `star_id` is NULL, it orbits their shared
center). A row the screen cannot use (a non-positive size, an eccentricity outside 0 to below 1) is skipped and counted, never repaired.

`screen_system` returns the system's crossing pairs. It reads only: no row is written and nothing is drawn.
"""

from planetgen.physics import collision_screen

M_PER_KM = 1000.0
"""float: Meters in a kilometer; the rows are in kilometers, the screen works in meters."""


def tracks_of_system(conn, star_system_id):
    """
    The system's planets as `collision_screen.Track`s, in id order, and the number of rows skipped because the screen cannot use them.

    Returns:
        tuple: `(tracks, skipped)`.
    """
    star_mass = {row["id"]: row["mass_kg"] for row in conn.execute("SELECT id, mass_kg FROM stars WHERE star_system_id = ?", (star_system_id,)).fetchall()}
    pair_mass = sum(star_mass.values())
    tracks, skipped = [], 0
    rows = conn.execute("SELECT id, star_id, distance_km, eccentricity, radius_km, mass_kg FROM planets WHERE star_system_id = ? ORDER BY id",
                        (star_system_id,)).fetchall()
    for row in rows:
        primary = star_mass.get(row["star_id"], pair_mass) if row["star_id"] is not None else pair_mass
        try:
            tracks.append(collision_screen.Track(f"planet:{row['id']}", row["distance_km"] * M_PER_KM, row["eccentricity"], row["radius_km"] * M_PER_KM,
                                                 row["mass_kg"], primary))
        except (collision_screen.ScreenError, TypeError):
            skipped += 1
    return tracks, skipped


def screen_system(conn, star_system_id):
    """The system's crossing pairs as `(key, key)` tuples (`collision_screen.crossing_pairs`) and the number of rows skipped: `(pairs, skipped)`."""
    tracks, skipped = tracks_of_system(conn, star_system_id)
    return collision_screen.crossing_pairs(tracks), skipped
