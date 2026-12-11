# tests/test_blank_system_names.py

"""
GEN.2054: a system's stars are named from the first word of its name (`names.tree_names.name_tree`), so a chosen name of only white
space ended the naming of the whole system (IndexError at `system_name.split()[0]`): `planetgen system --name '  '` and a system
file's name held the run, `phenomenon --anchor-system --name '  '` ended in a traceback, and `POST /api/systems` answered "list index
out of range". Each place a system's name is chosen now refuses one in words, as a rename does; an empty name is still no name (one is
drawn), and a name with a letter in it is taken as it was. No database: these parse options and request bodies.
"""

import json

import pytest

from planetgen.api.common import ApiError
from planetgen.api.schemas import SystemCreate, parse_body
from planetgen.cli import generate as generate_cli
from planetgen.db import store

BLANK = ["   ", "\r\n", "\t", "   "]
"""Names with no character but white space: `str.split()` gives no word of any of them."""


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


def _system_file(tmp_path, name):
    path = tmp_path / "system.json"
    path.write_text(json.dumps({"name": name}))
    return str(path)


@pytest.mark.parametrize("name", BLANK)
def test_the_system_command_refuses_a_name_of_only_white_space(name, capsys):
    assert "--name has nothing but white space in it" in _refused(capsys, "system", "--name", name)


@pytest.mark.parametrize("anchor", [[], ["--type", "neutron-star", "--anchor-system"], ["--type", "black-hole", "--anchor-system"]],
                         ids=["alone", "neutron star system", "black hole system"])
@pytest.mark.parametrize("name", BLANK)
def test_the_phenomenon_command_refuses_a_name_of_only_white_space(name, anchor, capsys):
    assert "--name has nothing but white space in it" in _refused(capsys, "phenomenon", *anchor, "--name", name)


@pytest.mark.parametrize("name,words", [
    ("   ", "name has nothing but white space in it"),
    ("\r\n", "name has nothing but white space in it"),
    (5, "name 5 is not text"),
    (["Voran"], "name ['Voran'] is not text"),
    ("N" * (store.SYSTEM_NAME_MAX_LENGTH + 1), f"name is {store.SYSTEM_NAME_MAX_LENGTH + 1} characters"),
], ids=["spaces", "line break", "number", "list", "too long"])
def test_a_system_files_name_is_held_to_the_rules_of_name(tmp_path, capsys, name, words):
    assert words in _refused(capsys, "system", "--system-file", _system_file(tmp_path, name))


@pytest.mark.parametrize("name", BLANK)
def test_the_api_refuses_a_recipe_name_of_only_white_space(name):
    with pytest.raises(ApiError) as refused:
        parse_body(SystemCreate, {"name": name})
    assert refused.value.status_code == 400
    assert "'name' has nothing but white space in it" in refused.value.message


@pytest.mark.parametrize("name", ["", "Voran", " Voran ", "Voran Major", "N" * store.SYSTEM_NAME_MAX_LENGTH])
def test_an_empty_name_or_one_with_a_letter_is_taken_as_before(name, tmp_path):
    assert _parse("system", "--name", name).name == name
    assert _parse("phenomenon", "--type", "neutron-star", "--anchor-system", "--name", name).name == name
    _parse("system", "--system-file", _system_file(tmp_path, name))
    assert parse_body(SystemCreate, {"name": name}).name == name
