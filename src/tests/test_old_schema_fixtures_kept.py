"""TEST.929: a fixture stays while a test loads it by number.

`db_schema_support.load_old_schema(config, N)` and `downgrade_to(config, N)` read `fixtures/old_schemas/schema_v<N>.sql.gz`. Train 73's merge of
PR 7707 dropped `schema_v283.sql.gz` while `test_migration_nebula_radius_indexes.py` still loaded it, and the test went red on main. TEST.729 had
deleted 84 fixtures counting only one of the two loaders. This static guard reads every test module, finds each call that names a version (a number, a
module constant of the module, `alembic_runner.BASELINE_VERSION`, `migration_number("name")` with an optional `- k`, or the numbers of a
`parametrize("version", [...])` list of a module that passes a variable) and requires the fixture file and its line in the README of the folder.
"""

import ast
import pathlib
import re

from planetgen.db import alembic_runner

from tests import db_schema_support

TESTS = pathlib.Path(__file__).resolve().parent
FOLDER = TESTS / "fixtures" / "old_schemas"
LOADERS = ("load_old_schema", "downgrade_to")
"""tuple: The two helpers that read a fixture by number."""


def _called(node):
    func = node.func
    return func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)


def _constants(tree):
    """`{name: int}` for the module-level `NAME = <int>` of a test module."""
    found = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, int):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    found[target.id] = node.value.value
    return found


def _value(node, constants):
    """The version a call's second argument names, or `None` when it is a variable (a parametrized test)."""
    if isinstance(node, ast.Constant) and isinstance(node.value, int):
        return node.value
    if isinstance(node, ast.Name):
        if node.id == "BASELINE_VERSION":
            return alembic_runner.BASELINE_VERSION
        return constants.get(node.id)
    if isinstance(node, ast.Attribute) and node.attr == "BASELINE_VERSION":
        return alembic_runner.BASELINE_VERSION
    if isinstance(node, ast.Call) and _called(node) == "migration_number" and node.args and isinstance(node.args[0], ast.Constant):
        return db_schema_support.migration_number(node.args[0].value)
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Sub, ast.Add)):
        left, right = _value(node.left, constants), _value(node.right, constants)
        if left is not None and right is not None:
            return left - right if isinstance(node.op, ast.Sub) else left + right
    return None


def _parametrized_versions(tree):
    """The integers of every `parametrize("version", [..])` list in the module."""
    found = set()
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and _called(node) == "parametrize" and len(node.args) >= 2
                and isinstance(node.args[0], ast.Constant) and node.args[0].value == "version"
                and isinstance(node.args[1], (ast.List, ast.Tuple))):
            found.update(item.value for item in node.args[1].elts if isinstance(item, ast.Constant) and isinstance(item.value, int))
    return found


def versions_in(tree):
    """`[version]` for every fixture the module `tree` asks for by number (a variable's value comes from the module's `parametrize("version", [...])` lists)."""
    constants = _constants(tree)
    found, variable = [], False
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and _called(node) in LOADERS and len(node.args) >= 2:
            version = _value(node.args[1], constants)
            if version is None:
                variable = True
            else:
                found.append(version)
    if variable:
        found += sorted(_parametrized_versions(tree))
    return found


def versions_loaded_by_number():
    """`{version: [test file, ...]}` for every fixture a test module asks for by number."""
    found = {}
    for path in sorted(TESTS.glob("test_*.py")):
        for version in versions_in(ast.parse(path.read_text(encoding="utf-8"))):
            found.setdefault(version, []).append(path.name)
    return found


def test_the_walk_finds_the_calls_it_is_meant_to_find():
    found = versions_loaded_by_number()
    assert alembic_runner.BASELINE_VERSION in found and len(found) >= 10, sorted(found)


def test_every_fixture_a_test_loads_by_number_is_in_the_folder_and_its_readme():
    readme = (FOLDER / "README.md").read_text(encoding="utf-8")
    listed = {int(number) for number in re.findall(r"^- v(\d+):", readme, flags=re.MULTILINE)}
    missing = {version: files for version, files in versions_loaded_by_number().items() if not (FOLDER / f"schema_v{version}.sql.gz").exists()}
    unlisted = {version: files for version, files in versions_loaded_by_number().items()
                if (FOLDER / f"schema_v{version}.sql.gz").exists() and version not in listed and version != alembic_runner.BASELINE_VERSION}
    assert not missing, f"a test loads these old schemas by number but the fixture is gone (restore schema_v<N>.sql.gz from the commit before the change): {missing}"
    assert not unlisted, f"these fixtures have no `- v<N>:` line in {FOLDER.name}/README.md: {unlisted}"


def test_the_walk_reads_the_forms_the_tests_use():
    source = (
        "import pytest\n"
        "OLD = 214\n"
        "@pytest.mark.parametrize('version', [131, 9999])\n"
        "def test_a(mysql_config, version):\n"
        "    load_old_schema(mysql_config, version)\n"
        "def test_b(mysql_config):\n"
        "    load_old_schema(mysql_config, alembic_runner.BASELINE_VERSION)\n"
        "    load_old_schema(mysql_config, migration_number('object_id_names') - 1)\n"
        "    downgrade_to(mysql_config, OLD)\n"
        "    load_old_schema(mysql_config, 283)\n"
    )
    assert sorted(versions_in(ast.parse(source))) == sorted([
        alembic_runner.BASELINE_VERSION, db_schema_support.migration_number("object_id_names") - 1, 214, 283, 131, 9999])


def test_a_version_with_no_fixture_file_is_the_failure_the_guard_reports():
    """The guard's own check, on a version no folder holds: it is the one named as missing."""
    gone = max(db_schema_support.old_schema_versions()) + 1000
    loaded = versions_in(ast.parse(f"def test_x(mysql_config):\n    load_old_schema(mysql_config, {gone})\n"))
    assert [version for version in loaded if not (FOLDER / f"schema_v{version}.sql.gz").exists()] == [gone]
