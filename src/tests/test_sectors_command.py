"""PERF.123 (slice B): `planetgen sectors` generates sectors in the galaxy's modes and nothing else; `link`, `backfill` and
`settle` then do the stages after them for the sectors saved since the run's start time."""

import sys

import pytest

from planetgen.cli import generate
from planetgen.generation import stages
from planetgen.queue import commands, wrapper
from tests.bughunt_support import mysql_argv
from tests.test_galaxy_gen import _charted_sectors, _plan_wide_galaxy

pytestmark = [pytest.mark.db, pytest.mark.usefixtures("unit_density_plans")]


def _args(*argv):
    parser, command_parsers = generate.build_parser()
    args = parser.parse_args(list(argv))
    generate.validate_shared_generation_args(args, command_parsers[args.command])
    generate.validate_sectors_args(args, command_parsers[args.command])
    return args


def _main(monkeypatch, mysql_config, *argv):
    monkeypatch.setattr(sys, "argv", ["generate", *argv, *mysql_argv(mysql_config)])
    generate.main()


def test_the_stages_of_a_sectors_run_are_the_sectors_alone():
    assert [stage.key for stage in stages.for_command("sectors", _args("sectors"))] == ["start", "neighborhood", "run-blocks"]      # OPS.304: and the block totals brought up to them
    assert [stage.key for stage in stages.for_command("sectors", _args("sectors", "--shell", "1"))] == ["sectors", "run-blocks"]
    assert [step.kind for step in wrapper.steps_for("sectors", _args("sectors", "--shell", "1"))] == ["generate-sectors", "refresh-run-blocks"]
    assert [step.kind for step in wrapper.steps_for("sectors", _args("sectors"))] == [
        "generate-start-sector", "generate-neighborhood", "refresh-run-blocks"]
    assert all(step.kind in commands.REGISTRY for step in wrapper.steps_for("sectors", _args("sectors")))


def test_the_sector_options_are_the_same_on_sectors_and_galaxy_and_neither_leaves_a_later_stage_out(capsys):
    sectors_help = generate.build_parser()[1]["sectors"].format_help()
    galaxy_help = generate.build_parser()[1]["galaxy"].format_help()
    for option in ("--shell", "--band", "--wedge", "--shells", "--course", "--center-sector",
                   "--radius-pc", "--neighborhoods", "--estimate-only", "--limit"):
        assert option in sectors_help and option in galaxy_help, option
    for option in ("--then-scatter", "--no-settle", "--backfill-from"):
        assert option not in galaxy_help and option not in sectors_help, option
    with pytest.raises(SystemExit):
        generate.build_parser()[0].parse_args(["sectors", "--then-scatter"])


def test_a_sectors_run_takes_the_density_of_the_plan_not_a_flat_ten_systems():
    args = _args("sectors", "--shell", "3", "--band", "0", "--wedge", "0")
    assert args.num_systems is None and args.density is None


def test_the_modes_are_refused_the_same_way_on_sectors():
    with pytest.raises(SystemExit):
        _args("sectors", "--course", "a", "b", "--shell", "1")
    with pytest.raises(SystemExit):
        _args("sectors", "--band", "0")


def test_sectors_saves_the_sectors_and_says_how_to_link_them_and_the_later_stages_do_the_rest(
        mysql_config, monkeypatch, redis_server, capsys):
    _plan_wide_galaxy(mysql_config)
    _main(monkeypatch, mysql_config, "sectors", "--shell", "1", "--band", "0", "--num-systems", "1")
    out = capsys.readouterr().out
    assert len(_charted_sectors(mysql_config)) == 12
    assert "Run started at " in out and "planetgen link --since" in out
    assert _count(mysql_config, "sector_paths") == 0, "the paths wait for 'planetgen settle'"
    _main(monkeypatch, mysql_config, "settle", "--since", "2000-01-01 00:00:00")
    assert _count(mysql_config, "sector_paths") > 0


def _count(mysql_config, table):
    from planetgen.db import store
    conn = store.get_connection(mysql_config)
    try:
        return conn.execute(f"SELECT COUNT(*) AS n FROM {table}").fetchone()["n"]
    finally:
        conn.close()


def _planned_params(mysql_config, *argv):
    from planetgen.generation import run_common, run_galaxy
    args = _args("sectors", *argv)
    return args, {"database": wrapper.database_args(mysql_config), "args": run_galaxy._sector_args_json(args),
                  "edge_pc": run_common._edge_pc(), "items": [], "planned": "addresses"}


def test_a_span_is_cut_into_the_sectors_the_outline_holds_less_those_that_exist_and_up_to_the_limit(mysql_config):
    from planetgen.generation import run_galaxy
    _plan_wide_galaxy(mysql_config)
    args, params = _planned_params(mysql_config, "--shells", "1:2", "--bands", "0", "--num-systems", "1")
    bounds = run_galaxy._BatchDensity(mysql_config).bounds
    wanted = [index for address in args.span.addresses(bounds) for index in address]
    assert wanted and run_galaxy.planned_items(params) == (wanted, [])
    first = run_galaxy.expand_generate_sectors(params)
    assert [index for unit, _cost in first.units for index in unit["items"]] == wanted
    _args_limited, limited = _planned_params(mysql_config, "--shells", "1:2", "--bands", "0", "--limit", "3",
                                             "--num-systems", "1")
    assert run_galaxy.planned_items(limited) == (wanted[:9], [])


def test_a_block_is_cut_into_its_sectors_the_outline_holds_inner_shells_first_less_those_that_exist(mysql_config):
    """GEN.310: the cut of a `--block` run names the block's sectors from the arguments alone (the key is plain JSON)."""
    from planetgen.galaxy import drill
    from planetgen.generation import run_galaxy
    _plan_wide_galaxy(mysql_config)
    block = drill.drill_chain_of(30, 0, 0)[-2]
    key = drill.format_drill_key(block)
    args, params = _planned_params(mysql_config, "--block", key, "--num-systems", "1")
    assert args.block == key
    bounds = run_galaxy._BatchDensity(mysql_config).bounds
    wanted = [address for address in drill.block_addresses(block) if bounds.qualifies(address[0], address[1])]
    assert wanted and [a[0] for a in wanted] == sorted(a[0] for a in wanted)
    assert run_galaxy.planned_items(params) == ([index for address in wanted for index in address], [])
    _args_limited, limited = _planned_params(mysql_config, "--block", key, "--limit", "4", "--num-systems", "1")
    assert run_galaxy.planned_items(limited) == ([index for address in wanted[:4] for index in address], [])


def test_a_shell_run_hands_its_stage_the_arguments_that_name_the_sectors_not_the_sectors(
        mysql_config, monkeypatch, redis_server):
    _plan_wide_galaxy(mysql_config)
    seen = []
    real = wrapper.plan_steps

    def spy(args, parts):
        seen.extend((key, params) for key, _label, params in parts)
        return real(args, parts)

    monkeypatch.setattr(wrapper, "plan_steps", spy)
    _main(monkeypatch, mysql_config, "sectors", "--shell", "1", "--band", "0", "--limit", "2", "--num-systems", "1")
    [(key, params), (after, _later)] = seen           # OPS.304: and the block totals brought up to them, a stage with no items of its own
    assert key == "sectors" and params["items"] == [] and params["planned"] == "addresses" and after == "run-blocks"
    assert len(_charted_sectors(mysql_config)) == 2


def _planned_starts(mysql_config, seed, *argv):
    """The stages `galaxy`/`sectors` plans for a random start, drawn from the run's seed `seed`."""
    from planetgen.generation import run_common, run_galaxy
    from planetgen.util import draw
    args = _args("sectors", "--num-systems", "1", *argv, *mysql_argv(mysql_config))
    draw.set_run_seed(seed)
    with run_common._generation_progress(disable=True) as progress:
        return run_galaxy._plan_random_start(args, run_common._edge_pc(), progress)


def test_the_start_stage_picks_its_random_start_from_the_runs_seed(mysql_config):
    from planetgen.generation import run_galaxy
    _plan_wide_galaxy(mysql_config)
    seeds = [1, 2, 3, 4, 5]
    picks = {}
    for seed in seeds:
        start, neighborhood = _planned_starts(mysql_config, seed)
        assert [start.key, neighborhood.key] == ["start", "neighborhood"]
        assert len(start.items) == 3 and neighborhood.extra["centers"] == [start.items]
        picks[seed] = start.items
        again, _neighborhood = _planned_starts(mysql_config, seed)
        assert again.items == start.items, "the same seed, the same start"
    assert len({tuple(items) for items in picks.values()}) > 1, "another seed picks another start"
    expansion = run_galaxy.expand_generate_sectors(
        {**_planned_starts(mysql_config, 1)[0].params(), "database": wrapper.database_args(mysql_config)})
    assert [unit["items"] for unit, _cost in expansion.units] == [picks[1]]


def test_each_of_several_neighborhoods_has_its_own_start_and_keeps_away_from_the_ones_before(mysql_config):
    from planetgen.generation import run_common
    from planetgen.galaxy.spherical import sector_position_pc
    _plan_wide_galaxy(mysql_config)
    edge_pc = run_common._edge_pc()
    start, neighborhood = _planned_starts(mysql_config, 7, "--neighborhoods", "2")
    first, second = start.items[:3], start.items[3:]
    assert len(second) == 3 and second != first and neighborhood.extra["centers"] == [first, second]
    here, there = (sector_position_pc(*place, edge_pc) for place in (first, second))
    assert sum((a - b) ** 2 for a, b in zip(here, there)) ** 0.5 >= 2 * 12.0 - 1e-6   # the default radius, twice
