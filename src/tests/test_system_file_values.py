# tests/test_system_file_values.py

"""
GEN.2055: `run_system.apply_system_file` sets each value of a system file on the config as it comes, and only the file's
`star_type`, `num_orbits` and (GEN.2054) `name` were checked first. A yes/no given as text was read as yes (`"planets": "no"`
built planets and stored the request for them), an age other than young or old failed the save after the whole system was
built, and a flavor chance given as text or a slot list of the wrong shape stopped the run with a traceback. Each value is now
held to the rules of its option by one function, `run_system.system_file_problem`, before anything runs: `planetgen system
--system-file` refuses the file with the key and its value (exit 2), and the system form's file box refuses it the same way.
The file's `name` goes through the one name rule of `--name` (`run_system.name_problem`). No database: these parse options.
"""

import json
import math

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

from planetgen.cli import generate as generate_cli
from planetgen.generation import run_system
from planetgen.generation.limits import MAX_NUM_ORBITS
from planetgen.web import system_page
from planetgen.web.generate_page import FormError
from tests.fuzz_support import scaled
from tests.test_examples import EXAMPLE_FILES
from tests.test_fuzz_utils_and_config import json_value

BAD = [
    ({"planets": "no"}, "planets 'no' must be true, false or null."),
    ({"habitable_world": "no"}, "habitable_world 'no' must be true, false or null."),
    ({"binary_system": 1}, "binary_system 1 must be true, false or null."),
    ({"moons": 3}, "moons 3 must be true, false or null."),
    ({"max_planet_flavor": "yes"}, "max_planet_flavor 'yes' must be true, false or null."),
    ({"age": "ancient"}, 'age \'ancient\' must be "young", "old" or null.'),
    ({"age": 5}, 'age 5 must be "young", "old" or null.'),
    ({"star_type": "Q9"}, "star_type 'Q9' is not a spectral type (e.g. G2V)."),
    ({"num_orbits": 2.5}, f"num_orbits 2.5 must be a whole number from 0 to {MAX_NUM_ORBITS}."),
    ({"num_orbits": MAX_NUM_ORBITS + 1}, f"num_orbits {MAX_NUM_ORBITS + 1} must be a whole number from 0 to {MAX_NUM_ORBITS}."),
    ({"name": "   "}, "name has nothing but white space in it; give a name, or leave it out to draw one."),
    ({"name": 5}, "name 5 is not text."),
    ({"flavor_chance_system": "high"}, "flavor_chance_system 'high' must be a number from 0 to 1."),
    ({"flavor_chance_planet": 5}, "flavor_chance_planet 5 must be a number from 0 to 1."),
    ({"flavor_chance_planet": -0.1}, "flavor_chance_planet -0.1 must be a number from 0 to 1."),
    ({"flavor_chance_planet": True}, "flavor_chance_planet True must be a number from 0 to 1."),
    ({"flavor_chance_system": math.nan}, "flavor_chance_system nan must be a number from 0 to 1."),
    ({"slots": 5}, "slots 5 must be a list whose entries are objects or null."),
    ({"slots": "abc"}, "slots 'abc' must be a list whose entries are objects or null."),
    ({"slots": [None, 5]}, "slot 2 (5) must be an object or null."),
    ({"slots": [{"type": "moon"}]}, "slot 1's type 'moon' must be \"planet\" or \"asteroid_belt\"."),
    ({"slots": [{"moons": -1}]}, "slot 1's moons -1 must be a whole number of 0 or more."),
    ({"slots": [{"moons": "two"}]}, "slot 1's moons 'two' must be a whole number of 0 or more."),
    ({"slots": [{"moons": 1.5}]}, "slot 1's moons 1.5 must be a whole number of 0 or more."),
    ({"slots": [{"planet_class": "M"}]}, 'slot 1: a slot no longer names a class letter ("planet_class")'),
    ({"slots": [{"type": "asteroid_belt", "conditions": 5}]}, "slot 1: conditions is a list of {quantity, min | lt | equals} entries"),
    ({"slots": [{"conditions": "mass_earth>>1"}]}, "slot 1: cannot read 'mass_earth>>1'"),
    ({"slots": [{"conditions": [{"quantity": 5, "min": 1}]}]}, "slot 1: 5 is not a quantity a request can name"),
]
"""(file, words): a value each option refuses, and the words that refuse it (after the file's path, or "The system file's")."""

BAD_IDS = [f"{next(iter(data))}={next(iter(data.values()))!r}"[:40] for data, _words in BAD]

GOOD = [
    {},
    {"planets": True, "habitable_world": None, "comets": False, "max_planet_flavor": True},
    {"age": "young"},
    {"age": None, "star_type": None, "num_orbits": None, "name": None, "slots": None},
    {"flavor_chance_system": 0, "flavor_chance_planet": 1.0},
    {"name": ""},
    {"name": "Voran", "num_orbits": MAX_NUM_ORBITS},
    {"slots": []},
    {"slots": [None, {"type": "asteroid_belt"}, {"moons": 0}, {"conditions": [{"quantity": "mass_earth", "min": 1}]},
               {"type": "planet", "conditions": "mass_earth>=1, mass_earth<10", "moons": 12}]},
]
"""Files each option takes: an empty name and `null` leave a value to chance, as on the command line."""

FILE_KEYS = sorted({"star_type", "name", "age", "num_orbits", "slots", "stars", "max_stars", "flavor_chance_system",
                    "flavor_chance_planet", "max_planet_flavor"} | {key for key, _attr, _words in run_system.TRISTATE_OPTIONS})
"""Every key `run_system.apply_system_file` reads."""


def _parse(*argv):
    """The parsed arguments of `planetgen <argv>`, checked as `generate_cli.validate_command` checks the command's own options."""
    parser, command_parsers = generate_cli.build_parser()
    args = parser.parse_args(list(argv))
    validate = {"system": generate_cli.validate_system_args, "phenomenon": generate_cli.validate_phenomenon_args}[args.command]
    validate(args, command_parsers[args.command])
    return args


def _refused(capsys, *argv):
    """The usage error `planetgen <argv>` ends with (exit status 2, before anything is generated)."""
    with pytest.raises(SystemExit) as stopped:
        _parse(*argv)
    assert stopped.value.code == 2
    return capsys.readouterr().err


def _file(tmp_path, data):
    path = tmp_path / "system.json"
    path.write_text(json.dumps(data))
    return str(path)


@pytest.mark.parametrize("data, words", BAD, ids=BAD_IDS)
def test_a_bad_value_is_named_with_its_key(data, words):
    assert run_system.system_file_problem(data).startswith(words)


@pytest.mark.parametrize("data, words", BAD, ids=BAD_IDS)
def test_the_system_command_refuses_the_file_before_it_runs(data, words, tmp_path, capsys):
    path = _file(tmp_path, data)
    assert f"--system-file {path!r}: {words}" in _refused(capsys, "system", "--system-file", path)


@pytest.mark.parametrize("data, words", BAD, ids=BAD_IDS)
def test_the_system_form_refuses_the_file_in_the_same_words(data, words):
    with pytest.raises(FormError) as refused:
        system_page.system_request({"system_file": json.dumps(data)})
    assert str(refused.value).startswith(f"The system file's {words}")


@pytest.mark.parametrize("data", GOOD, ids=[json.dumps(data)[:40] for data in GOOD])
def test_a_good_file_is_taken_as_before(data, tmp_path):
    assert run_system.system_file_problem(data) is None
    assert _parse("system", "--system-file", _file(tmp_path, data)).system_file


@pytest.mark.parametrize("path", EXAMPLE_FILES, ids=lambda path: path.rsplit("/", 1)[-1])
def test_every_example_file_is_taken(path):
    assert run_system.system_file_problem(run_system.load_system_file(path)) is None
    assert _parse("system", "--system-file", path).system_file == path


def test_the_forms_example_is_taken():
    assert run_system.system_file_problem(json.loads(system_page.SYSTEM_FILE_EXAMPLE)) is None


def test_the_first_bad_value_is_the_one_named():
    assert run_system.system_file_problem({"age": "ancient", "slots": 5}).startswith("age 'ancient'")


def test_one_rule_judges_a_name_given_on_the_command_line_or_in_the_file(tmp_path, capsys, monkeypatch):
    """GEN.2054's name rule is the one the file's name is held to: `run_system.name_problem`, not a second copy."""
    monkeypatch.setattr(run_system, "name_problem", lambda name, label, limit=None: f"{label} judged by name_problem" if name else None)
    assert "--name judged by name_problem" in _refused(capsys, "system", "--name", "Voran")
    assert "--name judged by name_problem" in _refused(capsys, "phenomenon", "--name", "Voran")
    path = _file(tmp_path, {"name": "Voran"})
    assert f"--system-file {path!r}: name judged by name_problem" in _refused(capsys, "system", "--system-file", path)
    with pytest.raises(FormError, match="The system file's name judged by name_problem"):
        system_page.system_request({"system_file": json.dumps({"name": "Voran"})})


@settings(max_examples=scaled(200))
@given(data=st.dictionaries(st.sampled_from(FILE_KEYS), json_value, max_size=5))
@example(data={"flavor_chance_planet": math.inf})
@example(data={"slots": [{"conditions": [{"quantity": ["mass_earth"], "min": 1}]}]})
@example(data={"slots": [{"type": ["planet"]}]})
def test_any_file_is_judged_without_raising(data):
    """Whatever JSON a file holds, the check answers in words that start with the key at fault, or takes the file."""
    problem = run_system.system_file_problem(data)
    assert problem is None or problem.startswith(tuple(data) + ("slot",))
