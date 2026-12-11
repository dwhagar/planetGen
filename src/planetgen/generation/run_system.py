# planetgen/generation/run_system.py

"""
Run System
==========

The `system` command: one star system, built from `SystemConfig` (the
tri-state `+name`/`-name` options and `--system-file`). The sector
command builds each of its systems through `build_system_config`.
"""

import json
import sys

from planetgen.db import store
from planetgen import tuning as program_constants
from planetgen.util import log
from planetgen.generation import condition_request, limits
from planetgen.generation.config import SystemConfig
from planetgen.generation.star import STAR_TYPE_PATTERN
from planetgen.generation.system import StarSystem
from planetgen import describe
from planetgen.physics import oddities
from planetgen.db import render
from planetgen.db.render import render_star_system
from planetgen.generation import followed, run_common
from planetgen.queue import commands, redisqueue, runrecord, units, wrapper
from planetgen.util import draw


DOCUMENT_FORMAT = describe.DOCUMENT_FORMAT
"""str: The `--format` that writes the system's Document itself (`describe.describe`) as JSON, not a page rendered from it."""

OUTPUT_FORMATS = (*render.FORMATS, DOCUMENT_FORMAT)
"""tuple: The formats `--output` writes: the text formats of `db.render`, then the Document itself."""

# Tri-state options settable with `+name` (force True) / `-name` (force False), and the system file's keys of the same
# names: `(option name, the SystemConfig attribute it sets, what it asks for in words)`.
TRISTATE_OPTIONS = [
    ("habitable_world", "HABITABLE_WORLD", "a habitable world"),
    ("asteroid_belt", "ASTEROID_BELT", "an asteroid belt"),
    ("comets", "COMETS", "a star-bound comet"),
    ("large_star", "LARGE_STAR", "a large, massive star"),
    ("moons", "MOONS", "moons on every planet"),
    ("max_planets", "MAX_PLANETS", "the maximum number of orbital objects"),
    ("intelligent_life", "INTELLIGENT_LIFE", "intelligent life on a planet"),
    ("binary_system", "BINARY_SYSTEM", "a binary star system"),
    ("wide_binary", "WIDE_BINARY", "an S-type (wide) binary instead of a P-type (close) one"),
    ("planets", "PLANETS", "at least one planet or asteroid belt"),
]


ODDS_OPTIONS = ("habitable_world", "intelligent_life")
"""tuple: The options that raise the odds of their outcome and force nothing (GEN.1130): the system may come out without it and says so."""


def load_system_file(path):
    """
    Loads a system generation specification from a JSON file.

    The JSON file may contain any of the following keys, each corresponding
    to a `SystemConfig` attribute of the same name (see that class's
    docstrings for details): `star_type`, `name`, `age`, `num_orbits`,
    `slots`, `habitable_world`, `asteroid_belt`, `comets`, `large_star`, `moons`,
    `max_planets`, `intelligent_life`, `binary_system`, `wide_binary`,
    `stars`, `max_stars`, `planets`; and `flavor_chance_system`,
    `flavor_chance_planet` and `max_planet_flavor`, which set this run's
    flavor text chances (`apply_system_file`). Any other key is ignored.

    `slots`, if present, is a list whose entries are either `null` or an
    object with a required `"type"` ("planet" or "asteroid_belt") and, for
    planets, optional `"conditions"` (a list of `{"quantity", "min" | "lt" |
    "equals"}` entries, or the text `condition_request.parse` reads; GEN.688)
    and `"moons"` (an exact moon count) keys, e.g.:

        {
          "star_type": "G2V",
          "num_orbits": 5,
          "habitable_world": true,
          "slots": [
            {"type": "planet", "conditions": "mass_earth>=0.5, mass_earth<2", "moons": 1},
            {"type": "asteroid_belt"},
            null,
            {"type": "planet", "conditions": "mass_earth>=100", "moons": 4},
            null
          ]
        }

    Args:
        path (str): Path to the JSON system specification file.

    Returns:
        dict: The parsed JSON content.
    """
    import json
    with open(path, 'r') as f:
        return json.load(f)


def apply_system_file(system_config, data):
    """
    Applies a system specification (as loaded by `load_system_file`) onto a
    `SystemConfig` instance. Each value is set as it comes: the command line
    and the system form check them first (`system_file_problem`, GEN.2055).
    The flavor keys change the `tuning` flavor chances for the whole process.

    Args:
        system_config (SystemConfig): The config object to update in place.
        data (dict): The parsed JSON system specification.
    """
    simple_keys = [
        "star_type", "name", "age", "num_orbits", "slots",
        "habitable_world", "asteroid_belt", "comets", "large_star", "moons",
        "max_planets", "intelligent_life", "binary_system", "wide_binary",
        "stars", "max_stars", "planets",
    ]
    key_to_attr = {key: key.upper() for key in simple_keys}

    for key, attr in key_to_attr.items():
        if key in data:
            setattr(system_config, attr, data[key])

    if "flavor_chance_system" in data and data["flavor_chance_system"] is not None:
        program_constants.FLAVOR_CHANCE_SYSTEM = data["flavor_chance_system"]

    if "flavor_chance_planet" in data and data["flavor_chance_planet"] is not None:
        program_constants.FLAVOR_CHANCE_PLANET = data["flavor_chance_planet"]

    if data.get("max_planet_flavor"):
        program_constants.MAX_FLAVOR_TOTAL = 99
        program_constants.FLAVOR_CHANCE_PLANET = 1


def apply_tier_arguments(system_config, args):
    """Gives `system_config` the Class M abundance tier (`--class-m`) and the comet abundance tier (`--comet-abundance`) the arguments carry, if any (GEN.1941: a sector's fill puts the galaxy's own tiers on its arguments, `FillContext.args_with_tiers`)."""
    if getattr(args, "class_m", None) is not None:
        system_config.ABUNDANCE_TIER = args.class_m
    if getattr(args, "comet_abundance", None) is not None:
        system_config.COMET_TIER = args.comet_abundance
    return system_config


def build_system_config(args):
    """
    Builds a fully-configured `SystemConfig` from parsed command-line
    arguments: a `--system-file` JSON spec (if given) sets the baseline,
    then any explicitly-given tri-state or value option on the command
    line overrides it, then the cross-option normalization rules
    (intelligent life implies a habitable world; a habitable world plus
    an asteroid belt implies a large star) are applied last.

    Shared by the `system` and `sector` subcommands (`iter_sector_configs`
    calls this once per system in the sector), so the two can never
    silently drift apart on what a given set of options actually means.

    Args:
        args (argparse.Namespace): Parsed arguments (from the `system`
            subcommand, or a namespace shaped the same way, as
            `iter_sector_configs` builds for each system in a sector).

    Returns:
        SystemConfig: The resolved configuration.

    Raises:
        SystemExit: If a habitable world and an asteroid belt are both
                   forced while a large star is explicitly forbidden
                   (`-large_star`): that combination has no room to be
                   satisfied.
    """
    system_config = SystemConfig()

    if args.system_file:
        file_data = load_system_file(args.system_file)
        apply_system_file(system_config, file_data)

    # Command-line tri-state options override anything set by --system-file.
    for name, attr, _description in TRISTATE_OPTIONS:
        value = getattr(args, name)
        if value is not None:
            setattr(system_config, attr, value)

    # Command-line value options override anything set by --system-file.
    if args.star_type is not None:
        system_config.STAR_TYPE = args.star_type
    if args.num_orbits is not None:
        system_config.NUM_ORBITS = args.num_orbits
    apply_tier_arguments(system_config, args)
    conditions = request_conditions(getattr(args, "class_letter", None), getattr(args, "condition", None))
    if conditions:
        system_config.CONDITIONS = conditions
    if getattr(args, "force_life_class", None):
        system_config.FORCE_LIFE_CLASS = args.force_life_class.lower()

    if getattr(args, "weirdness_dial", None) is not None:
        system_config.WEIRDNESS_DIAL = args.weirdness_dial
    if getattr(args, "force_oddities", None):
        system_config.FORCE_ODDITIES = forced_oddity_ids(args.force_oddities)
    if args.name is not None:
        system_config.NAME = args.name
    if args.age is not None:
        system_config.AGE = args.age
    # `--stars` is for a single system only (sector and galaxy parsers refuse it), `--max-stars` is shared (GEN.267).
    if getattr(args, "stars", None) is not None:
        system_config.STARS = args.stars
    if getattr(args, "max_stars", None) is not None:
        system_config.MAX_STARS = args.max_stars

    # A sector or galaxy run's --prevalence (GEN.52), the last one given
    # for a feature winning.
    for feature, percent in getattr(args, "prevalence", None) or ():
        system_config.PREVALENCE[feature] = percent

    if args.flavor_chance_system is not None:
        program_constants.FLAVOR_CHANCE_SYSTEM = args.flavor_chance_system

    if args.flavor_chance_planet is not None:
        program_constants.FLAVOR_CHANCE_PLANET = args.flavor_chance_planet

    if args.max_planet_flavor:
        program_constants.MAX_FLAVOR_TOTAL = 99
        program_constants.FLAVOR_CHANCE_PLANET = 1

    # Either intelligent-life option implies +habitable_world (docs/reference/cli.md): +intelligent_life raises the odds of a
    # civilization, -intelligent_life forbids one, and both raise the odds of a habitable world.
    if system_config.INTELLIGENT_LIFE is not None:
        system_config.HABITABLE_WORLD = True

    if system_config.HABITABLE_WORLD is True and system_config.ASTEROID_BELT is True:
        if system_config.LARGE_STAR is False:
            log.error("A habitable world and an asteroid belt together need a large star, so -large_star cannot be combined with +habitable_world and +asteroid_belt.")
            raise SystemExit(1)
        system_config.LARGE_STAR = True

    return system_config


SYSTEM_FILE_AGES = ("young", "old")
"""tuple: The ages a system file's `age` may name, the choices of `--age` (`null` leaves the age to chance)."""

SLOT_TYPES = ("planet", "asteroid_belt")
"""tuple: The kinds of body a system file's slot may ask for (`StarSystem.generate_slot_object`); a slot with no `type` is a planet."""


def name_problem(name, label, limit=store.SYSTEM_NAME_MAX_LENGTH):
    """
    What is wrong with a chosen name, in words that start with `label` (`--name`, or a system file's `name`), or `None`. `None` and
    an empty name are no name: one is drawn. A name must be text with a character that is not white space: a system's stars are named
    from the first word of its name (`names.tree_names`), so a blank one ended the naming of the whole system (GEN.2054). A system's
    name must also fit the database with room for the planets and moons named after it (`limit`; `None` checks no length).
    """
    if not name:
        return None
    if not isinstance(name, str):
        return f"{label} {name!r} is not text."
    if not name.strip():
        return f"{label} has nothing but white space in it; give a name, or leave it out to draw one."
    if limit is not None and len(name) > limit:
        return f"{label} is {len(name)} characters; a system name can be at most {limit}."
    return None


def system_file_problem(data):
    """
    What is wrong with the values of a system file (`load_system_file`), or `None` (GEN.2055): `apply_system_file` sets each key on
    the config as it comes, so each is checked here first, by the rules of its command-line option, for `planetgen system
    --system-file` (`cli.generate.validate_system_args`) and the system form's file box alike (`web.system_page.system_request`).
    Unchecked, a yes/no given as text was read as yes (`"planets": "no"` built planets and stored the request for them), an age
    other than young or old failed the save after the whole system was built, and a flavor chance given as text or a slot list of
    the wrong shape stopped the run. The star counts are checked with the command line's own values (`stars_problem`), which win.

    Returns:
        str or None: The first problem, naming the key and its value.
    """
    for key, _attr, _words in TRISTATE_OPTIONS:
        value = data.get(key)
        if value is not None and not isinstance(value, bool):
            return f"{key} {value!r} must be true, false or null."
    value = data.get("max_planet_flavor")
    if value is not None and not isinstance(value, bool):
        return f"max_planet_flavor {value!r} must be true, false or null."
    value = data.get("age")
    if value is not None and value not in SYSTEM_FILE_AGES:
        return f"age {value!r} must be \"young\", \"old\" or null."
    value = data.get("star_type")
    if value is not None and not (isinstance(value, str) and STAR_TYPE_PATTERN.fullmatch(value.upper())):
        return f"star_type {value!r} is not a spectral type (e.g. G2V)."
    value = data.get("num_orbits")
    if value is not None and not (isinstance(value, int) and not isinstance(value, bool) and 0 <= value <= limits.MAX_NUM_ORBITS):
        return f"num_orbits {value!r} must be a whole number from 0 to {limits.MAX_NUM_ORBITS}."
    problem = name_problem(data.get("name"), "name")
    if problem:
        return problem
    for key in ("flavor_chance_system", "flavor_chance_planet"):
        value = data.get(key)
        if value is not None and (isinstance(value, bool) or not isinstance(value, (int, float)) or not 0.0 <= value <= 1.0):
            return f"{key} {value!r} must be a number from 0 to 1."
    return _slots_problem(data.get("slots"))


def _slots_problem(slots):
    """What is wrong with a system file's `slots` (`system_file_problem`), or `None`: a list whose entries are `null` or an object
    asking for a body of `SLOT_TYPES`, with `moons` a whole number of 0 or more and its conditions as `condition_request.slot_conditions`
    reads them."""
    if slots is None:
        return None
    if not isinstance(slots, list):
        return f"slots {slots!r} must be a list whose entries are objects or null."
    for number, slot in enumerate(slots, 1):
        if slot is None:
            continue
        if not isinstance(slot, dict):
            return f"slot {number} ({slot!r}) must be an object or null."
        if slot.get("type", "planet") not in SLOT_TYPES:
            return f"slot {number}'s type {slot.get('type')!r} must be \"planet\" or \"asteroid_belt\"."
        moons = slot.get("moons")
        if moons is not None and (isinstance(moons, bool) or not isinstance(moons, int) or moons < 0):
            return f"slot {number}'s moons {moons!r} must be a whole number of 0 or more."
        try:
            condition_request.slot_conditions(slot)
        except ValueError as exc:
            return f"slot {number}: {exc}."
    return None


def max_stars_problem(max_stars):
    """
    Why `max_stars` (`--max-stars`, the system file's `max_stars`) is not allowed, or `None`: it is a whole number from 1
    to `tuning.MAX_STARS_CEILING`. `None` (left out) is fine.
    """
    if max_stars is None:
        return None
    if isinstance(max_stars, bool) or not isinstance(max_stars, int) or not 1 <= max_stars <= program_constants.MAX_STARS_CEILING:
        return f"max_stars {max_stars!r} must be a whole number from 1 to {program_constants.MAX_STARS_CEILING}."
    return None


def stars_problem(stars, max_stars, binary_system, wide_binary):
    """
    Why a forced star count (`--stars N`, GEN.267) cannot be met, or `None`: `stars` is not a whole number of at least 1,
    is more than the cap in force (`max_stars`, else `tuning.MAX_STARS_DEFAULT`) or than any system may hold
    (`tuning.MAX_STARS_CEILING`), or contradicts the pair options. One star is a single star, so `+binary_system` and
    `+wide_binary` (a companion of the wide kind) have none to apply to; two or more stars are not a single star, so
    `-binary_system` contradicts them. `+binary_system` with three or more stars stands: the system is a binary only in
    having a companion, and the member-tree host (GEN.630) decides what the rest of the tree is. `-wide_binary` with one
    star stands: no companion is of the wide kind.

    Args:
        stars (int or None): The forced count, `None` when left to chance.
        max_stars (int or None): The cap, `None` for the default.
        binary_system, wide_binary (bool or None): The tri-state options.

    Returns:
        str or None: The message.
    """
    if stars is None:
        return None
    if isinstance(stars, bool) or not isinstance(stars, int) or stars < 1:
        return f"stars {stars!r} must be a whole number of at least 1."
    cap = program_constants.MAX_STARS_DEFAULT if max_stars is None else max_stars
    if stars > program_constants.MAX_STARS_CEILING:
        return f"stars {stars} is more than any system may hold ({program_constants.MAX_STARS_CEILING})."
    if stars > cap:
        return f"stars {stars} is more than the cap of {cap} stars; raise the cap with --max-stars (at most {program_constants.MAX_STARS_CEILING})."
    if stars == 1 and binary_system is True:
        return "stars 1 is a single star, which +binary_system contradicts."
    if stars == 1 and wide_binary is True:
        return "stars 1 is a single star, which has no companion for +wide_binary."
    if stars > 1 and binary_system is False:
        return f"stars {stars} is more than one star, which -binary_system contradicts."
    return None


def single_system_conflict(system_config):
    """
    The contradiction in a single system's resolved options, or `None`:
    `-planets` (no planets or belts at all) with anything that needs a
    planet or a belt (GEN.50), and a forced star count the cap or the pair
    options rule out (`stars_problem`). `validate_system_args` already
    rejects these on the command line; this also catches them from a
    `--system-file`.

    Args:
        system_config (SystemConfig): The resolved configuration.

    Returns:
        str or None: The error message.
    """
    problem = max_stars_problem(system_config.MAX_STARS) or stars_problem(
        system_config.STARS, system_config.MAX_STARS, system_config.BINARY_SYSTEM, system_config.WIDE_BINARY)
    if problem:
        return problem
    if system_config.PLANETS is not False:
        return None
    forced = [flag for attr, flag in (("MOONS", "+moons"), ("MAX_PLANETS", "+max_planets"),
                                      ("HABITABLE_WORLD", "+habitable_world"),
                                      ("ASTEROID_BELT", "+asteroid_belt"))
              if getattr(system_config, attr) is True]
    if system_config.NUM_ORBITS:
        forced.append("num_orbits")
    if system_config.SLOTS:
        forced.append("slots")
    if not forced:
        return None
    return f"-planets cannot be combined with {', '.join(forced)}."


class SystemFollower(followed.Follower):
    """
    The one system of a `system` run as its one stage (PERF.119, PERF.202): the `generate-system` command's one unit
    generates it, and this side keeps what the unit says (`result`) for the caller to log or write.
    """

    key = "system"
    label = "Generate a system"

    def __init__(self, args):
        """Keeps the run's arguments; `result` is `None` until the one unit comes back."""
        super().__init__(args)
        self.result = None

    def params(self):
        """The parameters of the `system` command's one step for these arguments (`commands.build_steps`)."""
        return commands.build_steps("system", self.args)[0].params

    def on_result(self, unit, result):
        """Keeps what the unit came back with (`system_do`'s `finish` piece)."""
        self.result = result


def run_system(args):
    """
    Generates one star system and saves it to the database, or, with
    `--output`, writes its page to a file (or stdout) and touches no
    database at all. (The admin site's one-off system page draws its
    system in its own process with `one_off` instead,
    `src/planetgen/web/system_page.py`.)

    The run is one command through the wrapper (PERF.119, `generate-system`, one unit): a worker generates the system
    and this process says what it made. With `--output` nothing is saved, so the run is a maintenance one and does not
    take the generation slot.

    A forced option the system can't meet is never saved silently
    (GEN.49): contradictory options are refused up front, and a system
    still missing a forced body after `SINGLE_SYSTEM_GENERATION_ATTEMPTS`
    whole systems is kept without it and saved with a warning, or, under
    `--strict` (GEN.81), ends the run with an error, saving nothing.

    Args:
        args (argparse.Namespace): Validated arguments (`command ==
            "system"`).

    Raises:
        SystemExit: On contradictory options, when the run cannot start or
            is stopped (no work queue, the generation slot busy, a stop asked
            for), when the `--output` file cannot be written, or, under
            `--strict`, when no attempt met every forced option.
    """
    system_config = build_system_config(args)
    conflict = single_system_conflict(system_config)
    if conflict:
        log.error(f"{conflict[:1].upper()}{conflict[1:]}")
        raise SystemExit(1)

    # With `--output` the run names no database: it touches no galaxy, and its plan rows go to the configured control database (`planrows.control_connection`).
    args.database = None if args.output else wrapper.database_args(store.mysql_config_from_args(args))
    args.run_seed = draw.getrandbits(128)
    follower = SystemFollower(args)
    try:
        followed.run_followed(args, [follower], follower.label, workers=1, galaxy=False,
                              kind=runrecord.MAINTENANCE if args.output else runrecord.GENERATION,
                              starter_only=bool(args.output))        # the text is for this process to print or write: a run whose command was killed is ended, not carried on (TEST.930)
    except (redisqueue.Unavailable, runrecord.Busy, units.RunStopped) as exc:
        log.error(f"The system could not be generated: {exc}")
        raise SystemExit(1)
    result = follower.result
    if result["warning"]:
        run_common._refuse_or_warn(args, result["warning"])
    if result.get("asked"):
        log.normal(result["asked"])
    if args.output:
        text = result["text"]
        if args.output == "-":
            sys.stdout.write(text if text.endswith("\n") else text + "\n")
        else:
            try:
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write(text)
            except OSError as exc:
                log.error(f"The system page could not be written to {args.output}: {exc.strerror or exc}")
                raise SystemExit(1)
            log.normal(f"Wrote system '{result['name']}' to {args.output} (not saved to the database).")
        return
    run_common.RUN_COUNTS["systems"] += 1
    mysql_config = store.mysql_config_from_args(args)
    log.normal(f"Saved system '{result['name']}' to the database (star_system_id={result['star_system_id']}, "
               f"{mysql_config.database}@{mysql_config.host}:{mysql_config.port}).")


def request_conditions(letter, texts):
    """
    The conditions a request on the command line or a form names, as the tuple `SystemConfig.CONDITIONS` takes (empty when it names none): the class letter `letter` typed as
    the conditions of its row of the class table (`condition_request.conditions_of_class`) and every text of `texts` read by `condition_request.parse`, all of them together.
    `condition_request.ConditionError` (a `ValueError`) says what could not be read.
    """
    conditions = list(condition_request.conditions_of_class(letter)) if letter else []
    for text in texts or ():
        conditions.extend(condition_request.parse(text))
    return condition_request.checked(conditions) if conditions else ()


def class_request_problem(letter, life_class, texts=None):
    """What is wrong with a request for a class letter, conditions and a life class (GEN.688, GEN.1620), or `None`: the letter must be a planet class, each of the `texts` must read
    as conditions (`condition_request.parse`), the life class an id of `physics/life_classes.py` or a bare number of one."""
    from planetgen.physics import life_classes
    try:
        request_conditions(letter, texts)
    except condition_request.ConditionError as error:
        return str(error)
    numbers = {one.rstrip("abc") for one in life_classes.IDS}
    if life_class and life_class.lower() not in life_classes.IDS and life_class not in numbers:
        return f"{life_class!r} is not a life class; the classes are {', '.join(life_classes.IDS)} (or just the number)"
    return None


def class_request_report(system, system_config):
    """
    What a request for conditions (`--class`, `--condition`, GEN.688) or a life class (`--force-life-class`, GEN.1620) came to, in plain words, or `None`
    with no request. The conditions are judged on the finished bodies, so the report names each planet or moon that meets them, or says that no body does.
    """
    lines = []
    conditions = system_config.CONDITIONS
    if conditions:
        asked = f"Conditions asked for ({condition_request.words(conditions)})"
        held = [body for planet in system.all_planets for body in (planet, *getattr(planet, "moons", ()))
                if getattr(body, "body_type", None) != "a" and condition_request.meets(body, conditions)]
        if not held:
            lines.append(f"{asked}: no body of this system meets them.")
        for body in held:
            lines.append(f"{asked}: {body.name} meets them.")
    life = system_config.FORCE_LIFE_CLASS
    if life:
        held = system.bodies_with_life_class(life)
        if not held:
            lines.append(f"Life class {life} asked for: no body of this system holds life of that class.")
        for body in held:
            lines.append(f"Life class {life} asked for: {body.name} holds it (class {body.life_class}{body.life_class_variant or ''}).")
    return "\n".join(lines) or None


def forced_oddity_ids(text):
    """The oddity ids a `--force-oddities` text names, as a tuple (upper case, in the order given). Raises `ValueError` for an unknown id."""
    ids = tuple(part.strip().upper() for part in text.split(",") if part.strip())
    unknown = [one for one in ids if one not in oddities.BY_ID]
    if unknown:
        raise ValueError(f"unknown oddity id {', '.join(unknown)}; the ids are {', '.join(oddities.BY_ID)}")
    return ids


def expand_system(params):
    """The cut of a `system` run (PERF.119; `generate-system`): one unit of cost 1."""
    return commands.Expansion([({"database": params["database"], "args": params["args"],
                                 "run_seed": params["run_seed"]}, 1.0)], {"systems": 1})


def system_pieces(unit_args, cursor):
    """The two pieces of a `system` unit (OPS.202), after `cursor`: the system is generated (the tries of GEN.81), then it is rendered or saved."""
    return [{"run": "generate"}, {"run": "finish"}][cursor:]


def _draw_system(args, ctx):
    """The `generate` piece's work: draws the system (the tries of GEN.81) and leaves it, its config and the warning in `ctx.state` for the `finish` piece."""
    system_config = build_system_config(args)
    attempts = program_constants.SINGLE_SYSTEM_GENERATION_ATTEMPTS
    ctx.step("Tries", attempts)
    warning = None
    for attempt in range(1, attempts + 1):
        system = StarSystem(system_config=system_config)
        ctx.advance(1)
        if not system.unmet_requirements:
            break
    else:
        star = f"--star-type {system_config.STAR_TYPE}" if system_config.STAR_TYPE else "the drawn star"
        # GEN.81: the last try is kept, without the body it had no room for.
        warning = (f"No system with {' and '.join(system.unmet_requirements)} came out of {attempts} tries for "
                   f"{star}; the last one is kept without it. Hot, short-lived and very large stars often have "
                   f"no room for one.")
    ctx.state["system"], ctx.state["system_config"], ctx.state["warning"] = system, system_config, warning


def _output_text(system, args):
    """The page of `system` in `args.format` (`--output`): the Document as JSON, or the text a renderer writes of it."""
    return json.dumps(describe.describe(system)) if args.format == DOCUMENT_FORMAT else render_star_system(system, args.format)


class _NoEngine:
    """What the pieces of a `system` unit ask of the engine's context (`state`, `step`, `advance`), with no engine behind it: nothing is stored or counted."""

    def __init__(self):
        """An empty `state`, which the `generate` piece fills for the caller to read."""
        self.state = {}

    def step(self, label, total):
        """The second level of the bar: nothing shows it."""

    def advance(self, amount):
        """A step forward on the second level of the bar: nothing counts it."""


def one_off(args):
    """
    The one-off system's page for the admin site (`--output`, no database): drawn in this process by the same piece a `system` unit draws it with (`_draw_system`, the tries of GEN.81), on a stream of its
    own, and rendered as `_output_text` does. No run is made, so the process needs no supervisor and no template of its own: the site's light job calls this from the warm one (OPS.244).

    Returns:
        dict: `text` (the page), `name`, `warning` (a forced body no try gave, else `None`) and `asked` (what came of a class request, else `None`).

    Raises:
        ValueError: The options contradict each other (what `planetgen system` says, then exits 1).
    """
    system_config = build_system_config(args)
    conflict = single_system_conflict(system_config)
    if conflict:
        raise ValueError(f"{conflict[:1].upper()}{conflict[1:]}")
    ctx = _NoEngine()
    with draw.bound(draw.Stream(draw.fresh_seed())):
        _draw_system(args, ctx)
        system, system_config, warning = ctx.state["system"], ctx.state["system_config"], ctx.state["warning"]
        return {"text": _output_text(system, args), "name": system.name, "warning": warning, "asked": class_request_report(system, system_config)}


def system_do(unit_args, piece, ctx):
    """
    One piece of the unit of a `system` run (OPS.202): the `generate` piece draws the system on a stream seeded from the run's (so it is the same at any worker count), up to
    `SINGLE_SYSTEM_GENERATION_ATTEMPTS` tries, and counts the tries into the second level; the `finish` piece renders it (`--output`) or saves it, on the same stream, which the unit keeps
    (`ctx.kept`) between its two pieces.

    The unit resumes (OPS.264): the save writes the unit's cursor past the `finish` piece in its own transaction (`engine.Context.commit_piece_in`), so a unit run again after the save does not
    save the system twice, and a unit that starts at the `finish` piece (the `generate` piece's cursor was stored, its state is gone) draws the system again from the run's stream, which gives the
    system it drew before.

    Returns:
        dict: The `generate` piece's is `{}`; the `finish` piece's is `warning` (the message of a system that kept no forced body, which the starter refuses or logs by `--strict`, else `None`),
            `name`, `asked`, and either `text` (the page, with `--output`) or `star_system_id`.
    """
    from planetgen.generation import run_galaxy
    args = run_galaxy._sector_args_of(unit_args)
    with draw.bound(ctx.kept("stream", lambda: draw.Stream(unit_args["run_seed"]))):
        if piece["run"] == "generate":
            _draw_system(args, ctx)
            return {}
        if "system" not in ctx.state:
            _draw_system(args, ctx)
        system, system_config, warning = ctx.state["system"], ctx.state["system_config"], ctx.state["warning"]
        asked = class_request_report(system, system_config)      # GEN.1620: said by the starter beside the result
        if warning and run_common._strict(args):
            return {"warning": warning, "name": system.name, "text": None, "star_system_id": None, "asked": asked}
        if args.output:
            return {"warning": warning, "name": system.name, "text": _output_text(system, args), "star_system_id": None, "asked": asked}
        result = {"warning": warning, "name": system.name, "text": None, "star_system_id": None, "asked": asked}

        def commit_with_cursor(conn, system_id):
            """The system's rows and the unit's cursor past this piece in one transaction (OPS.264)."""
            result.update(name=system.name, star_system_id=system_id)
            ctx.commit_piece_in(conn, result)

        store.save_system(system, system_config, config=store.mysql_config_from_args(args), also=commit_with_cursor)
        return result


def system_gather(unit_args, results, ctx):
    """The unit's result: the `finish` piece's."""
    return results[-1]
