# planetgen/generation/run_phenomenon.py

"""
Run Phenomenon
==============

The `phenomenon` command: one exotic stellar phenomenon (a black hole,
neutron star, nebula, supernova remnant, rogue planet, interstellar comet
or asteroid field, and a quasar when `--type quasar` asks for one), on
demand. `generate_phenomenon` is also what rolls a stored phenomenon again
for the web's admin (`api/edits.regenerate_phenomenon_job`). A sector's own
phenomena are not made here: its fill builds them (`run_sector`, the
builders the phenomena registry names) and takes only `TYPE_LABELS` from
this module, for its summary line.
"""


import json
import sys

from planetgen import describe
from planetgen.db import store
from planetgen import tuning as program_constants
from planetgen.util import draw
from planetgen.util import log
from planetgen.generation.phenomena.asteroid_field import AsteroidField
from planetgen.generation.phenomena.compact_remnant import BlackHole, NeutronStar
from planetgen.generation.config import SystemConfig
from planetgen.generation.phenomena.nebula import Nebula
from planetgen.generation.phenomena.quasar import Quasar
from planetgen.generation.phenomena.rogue import InterstellarComet, RoguePlanet
from planetgen.generation.phenomena.supernova_remnant import SupernovaRemnant
from planetgen.generation.system import StarSystem
from planetgen.generation import run_common


TYPE_LABELS = {
    "black-hole": "black hole",
    "neutron-star": "neutron star",
    "nebula": "nebula",
    "supernova-remnant": "supernova remnant",
    "rogue-planet": "free-floating brown dwarf",   # GEN.2017: `RoguePlanet` makes only a brown dwarf; a planet with no star comes from a system's losses (`starless_host`)
    "comet": "interstellar comet",
    "asteroid-field": "asteroid field",
    "quasar": "quasar",
}
"""dict: `--type` value -> human-readable label, used in the `phenomenon`
subcommand's own status output (not part of the generated phenomenon's
own text)."""


def generate_phenomenon(phenomenon_type, system_config, anchor_system, name=None):
    """
    Builds one generated phenomenon object for `phenomenon_type`.

    Args:
        phenomenon_type (str): One of `program_constants.PHENOMENON_TYPE_CHOICES`.
        system_config (SystemConfig): The shared config to generate with.
        anchor_system (bool): Only consulted for `"black-hole"`/
            `"neutron-star"` -- if True, wraps the generated compact
            remnant in a full `StarSystem` (see
            `StarSystem.__init__`'s `compact_remnant` parameter) instead
            of returning it standalone.
        name (str, optional): An explicit name for the phenomenon (or, for
            an anchored system, for the compact remnant itself).

    Returns:
        The generated phenomenon: a `BlackHole`, `NeutronStar`, `StarSystem`
        (only when `anchor_system` is True), `Nebula`, `SupernovaRemnant`,
        `RoguePlanet`, `InterstellarComet`, `AsteroidField`, or `Quasar`.

    Raises:
        ValueError: If `phenomenon_type` isn't one of the recognized choices.
    """
    if phenomenon_type == "black-hole":
        remnant = BlackHole(system_config, name=name)
        return StarSystem(system_config=system_config, compact_remnant=remnant) if anchor_system else remnant
    if phenomenon_type == "neutron-star":
        remnant = NeutronStar(system_config, name=name)
        return StarSystem(system_config=system_config, compact_remnant=remnant) if anchor_system else remnant
    if phenomenon_type == "nebula":
        return Nebula(system_config, name=name)
    if phenomenon_type == "supernova-remnant":
        return SupernovaRemnant(system_config, name=name)
    if phenomenon_type == "rogue-planet":
        return RoguePlanet(system_config, name=name)
    if phenomenon_type == "comet":
        return InterstellarComet(system_config, name=name)
    if phenomenon_type == "asteroid-field":
        return AsteroidField(system_config, name=name)
    if phenomenon_type == "quasar":
        return Quasar(system_config, name=name)

    raise ValueError(f"Unknown phenomenon type: {phenomenon_type!r}")


def _write_description(phenomenon, args):
    """Writes the phenomenon's (or its anchored system's) description in `args.format` to `args.output` ('-' is stdout)."""
    document = (describe.describe(phenomenon) if isinstance(phenomenon, StarSystem)
                else describe.describe_phenomenon(phenomenon))
    text = json.dumps(document) if args.format == describe.DOCUMENT_FORMAT else describe.render(document, args.format)
    if args.output == "-":
        sys.stdout.write(text if text.endswith("\n") else text + "\n")
        return
    try:
        with open(args.output, "w", encoding="utf-8") as f:
            f.write(text)
    except OSError as exc:
        log.error(f"The description could not be written to {args.output}: {exc.strerror or exc}")
        raise SystemExit(1)
    log.normal(f"Wrote {TYPE_LABELS.get(args.type, 'phenomenon')} '{phenomenon.name}' to {args.output} (not saved to the database).")


def run_phenomenon(args):
    """
    Generates one exotic phenomenon and saves it to the database.

    Args:
        args (argparse.Namespace): Validated arguments (`command ==
            "phenomenon"`).
    """
    phenomenon_type = args.type or draw.choice(program_constants.RANDOM_PHENOMENON_TYPE_CHOICES)

    if args.sector_id is not None:
        # Checked before generating anything, as a clean one-line error.
        conn = store.get_connection(store.mysql_config_from_args(args))
        try:
            store.get_sector_galaxy_position(conn, args.sector_id)
        except ValueError as exc:
            log.error(f"Bad --sector-id {args.sector_id}: {exc}")
            raise SystemExit(1) from exc
        finally:
            conn.close()

    system_config = SystemConfig()
    if args.num_orbits is not None:
        system_config.NUM_ORBITS = args.num_orbits

    phenomenon = generate_phenomenon(phenomenon_type, system_config, args.anchor_system, name=args.name)

    if args.output:      # UX.298: described and written, never saved (the same as `planetgen system --output`)
        return _write_description(phenomenon, args)

    mysql_config = store.mysql_config_from_args(args)
    phenomenon_id = store.save_phenomenon(phenomenon, system_config, phenomenon_type, config=mysql_config,
                                         sector_id=args.sector_id)
    run_common.RUN_COUNTS["phenomena"] += 1
    log.normal(f"Saved {TYPE_LABELS[phenomenon_type]} to the database (id={phenomenon_id}, "
               f"{mysql_config.database}@{mysql_config.host}:{mysql_config.port}).")
