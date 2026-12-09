# planetgen/generation/phenomena/builders.py

"""
The sector-roll builders of the phenomena registry (GEN.250): one function
per kind that a sector rolls, each taking `(config, galactic_center_dist_ly)`
and returning the new object. `registry.Kind.builder` names them; only black
holes and neutron stars use the distance (their Hill sphere and galactic
orbit, and a neutron star's chance of being a pulsar).

Two of the functions, `build_nebula` and `build_quasar`, belong to kinds that
no sector rolls (a nebula grows around a sector's own hot stars, the quasar is
the one nucleus row). Their registry rows name them all the same; the roll,
which reads only the rows with `sector_roll`, never calls them.
"""

from planetgen.generation import collision_field
from planetgen.util import draw
from planetgen.generation.phenomena.compact_remnant import BlackHole, NeutronStar
from planetgen.generation.phenomena.nebula import Nebula
from planetgen.generation.phenomena.quasar import Quasar
from planetgen.generation.phenomena.rogue import InterstellarComet, RoguePlanet
from planetgen.generation.phenomena.supernova_remnant import SupernovaRemnant


def build_black_hole(config, galactic_center_dist_ly):
    """A black hole, stellar-mass or (by `BLACK_HOLE_INTERMEDIATE_MASS_CHANCE`) intermediate-mass, as the class rolls it."""
    return BlackHole(config, galactic_center_dist_ly=galactic_center_dist_ly)


def build_neutron_star(config, galactic_center_dist_ly):
    """A neutron star; the distance also sets how likely it is to be a young pulsar."""
    return NeutronStar(config, galactic_center_dist_ly=galactic_center_dist_ly)


def build_nebula(config, galactic_center_dist_ly):
    """A nebula of a class drawn by frequency from every family. Not called by the sector roll (see the module docstring)."""
    return Nebula(config)


def build_planetary_nebula(config, galactic_center_dist_ly):
    """A nebula of the `planetary` family, its class drawn within the family."""
    return Nebula(config, nebula_type="planetary")


def build_molecular_cloud(config, galactic_center_dist_ly):
    """A molecular cloud: a nebula of the `dark` family, its class drawn within the family."""
    return Nebula(config, nebula_type="dark")


def build_supernova_remnant(config, galactic_center_dist_ly):
    """A supernova remnant, everything about it drawn by the class."""
    return SupernovaRemnant(config)


def build_brown_dwarf(config, galactic_center_dist_ly):
    """A free-floating brown dwarf: `RoguePlanet` makes nothing else today (a planet a system threw out is built by that system)."""
    return RoguePlanet(config)


def build_comet(config, galactic_center_dist_ly):
    """An interstellar comet."""
    return InterstellarComet(config)


def build_asteroid_field(config, galactic_center_dist_ly):
    """The field a sector's roll for the kind puts there: one that two colliding rogue planets left (GEN.1103, `collision_field`); the draw is repeated until a collision leaves a field."""
    key = repr(draw.random())
    for attempt in range(collision_field.MAX_ATTEMPTS):
        field = collision_field.collided_field(config, f"{key}:{attempt}")
        if field is not None:
            return field
    raise RuntimeError(f"no collision of two rogue planets left a field in {collision_field.MAX_ATTEMPTS} draws")


def build_quasar(config, galactic_center_dist_ly):
    """A quasar. Not called by the sector roll (see the module docstring)."""
    return Quasar(config)
