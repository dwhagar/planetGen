# planetgen/generation/sector_context.py

"""
The stellar context a system made inside a stored sector is drawn under (extracted from the API's system routes for GEN.229).

A system made for a galaxy-placed sector after the sector was filled (an admin's regeneration of one system, the re-roll of an unstable wide binary) is given what a sector
fill gives it: the sector's stellar population and, once a bright-star scatter ran, its dim-star cap (its own backfill level and mass, GEN.44, GEN.187), as
`brightStars.FillContext` applies them, and the distance of the sector from the galactic center for the star's metallicity.
"""

from planetgen.db import scatter_systems, store
from planetgen.galaxy import seed as galaxySeed
from planetgen.galaxy.frame import galactic_radius_pc
from planetgen.galaxy.profile import profile_at, sector_profile
from planetgen.galaxy.spherical import sector_position_pc
from planetgen.generation import bright_stars as brightStars
from planetgen.generation import run_sector
from planetgen.physics.units import pc_to_ly


def apply_sector_context(conn, sector_id, system_config):
    """
    Gives `system_config` the stellar population of a galaxy-placed sector, as a sector fill would.

    Args:
        conn (store.Connection): An open connection to the galaxy.
        sector_id (int): The sector the system is (to be) filed in.
        system_config (SystemConfig): The recipe, changed in place.

    Returns:
        float or None: The sector's distance from the galactic center, light-years; `None` for a sector outside the galaxy.

    Raises:
        ValueError: There is no such sector.
    """
    placement = store.get_sector_galaxy_position(conn, sector_id)
    if placement is None:
        return None
    skeleton = store.get_galaxy_shape(conn)
    if skeleton is not None:
        address = (placement["shell_index"], placement["band_index"], placement["wedge_index"])
        level = store.bright_star_fill_level(conn, *address)
        mass_limit = store.bright_star_fill_mass_limit(conn, *address)
        center = (placement["center_x_pc"], placement["center_y_pc"], placement["center_z_pc"])
        profile = profile_at(center, skeleton.shape, skeleton.edge_pc, skeleton.expected_system_count_at_density_1,
                             address=address)
        brightStars.FillContext(profile, min_luminosity_sol=level, star_mass_limit_sol=mass_limit).apply(system_config)
    return pc_to_ly(placement["galactic_radius_pc"])


def build_scattered_star_system(conn, row, args):
    """
    Builds the system around one stored bright star on its own (GEN.1929, `POST /api/uncharted-systems/<id>/generate`): the build its sector's fill makes of the row
    (`run_sector.build_bright_star_system`), over a fill context of the star's own sector (its profile, so the place's terms are the sector's; the stored tree and cluster of the row), under the
    galaxy's seed and shape and at the sector's distance from the galactic center, so charting one star is charting its sector for that star.

    Args:
        conn (store.Connection): An open connection to the galaxy.
        row (dict): The star's `bright_stars` row.
        args (argparse.Namespace): The generation options (`run_galaxy._default_generation_args`: a job has no command line).

    Returns:
        tuple: `(StarSystem, SystemConfig)`.

    Raises:
        ValueError: The galaxy has no stored shape (nothing to take the place from).
    """
    skeleton = store.get_galaxy_shape(conn)
    if skeleton is None:
        raise ValueError("the galaxy has no stored shape to build a scattered star in")
    address = (row["shell_index"], row["band_index"], row["wedge_index"])
    clusters = {each.id: each for each in store.get_galaxy_components(conn, kind="cluster", ids=[row["cluster_id"]])} if row.get("cluster_id") is not None else {}
    fill = brightStars.FillContext(sector_profile(address, skeleton), [row], clusters=clusters,
                                   member_trees=scatter_systems.read_stored_trees(conn, "bright_stars", [row["id"]]),
                                   orbit_epoch_unix=store.get_orbit_epoch_unix(conn))
    center_pc = sector_position_pc(*address, skeleton.edge_pc)
    with galaxySeed.seeded(store.get_galaxy_seed(conn), "sector", address, disk_scale_length_pc=skeleton.shape.disk_scale_length_pc, shape=skeleton.shape):
        return run_sector.build_bright_star_system(args, fill, row, pc_to_ly(galactic_radius_pc(center_pc)))
