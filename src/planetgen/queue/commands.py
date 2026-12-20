# planetgen/queue/commands.py

"""
Commands, and the step list the wrapper builds from a request (PERF.118, docs/design/operations/redis-and-the-work-queue.md
5.12 and docs/design/architecture/command-inventory.md).

**A command is a kind in `REGISTRY`.** It does one thing and nothing else: it does not know what ran before it, what
runs after it or where it sits in the order. A command that gives units is queued as a stage of them: `pieces` and `do`,
the engine's loop over the pieces of a unit (OPS.191, `queue/engine.py`), which every registered command gives today, or a
`unit` function of its own, the way before it. Its `expand` cuts the stage into those units when the stage starts, from its
`params` (plain JSON) and the database alone. A command that gives neither `pieces` nor `unit` is *inline*
(`CommandSpec.inline`): it runs in the process that started the run. PERF.106 to PERF.108 and PERF.121 to
PERF.128 turned the stages into units one at a time, and none is inline now; the inline path stays for a command
that has no units to give. Every command the wrapper can name is registered here, so a list can be printed and
checked without running anything.

**A step is a command and its parameters.** `build_steps` is the wrapper's pure function: the arguments of
`planetgen galaxy` or `planetgen plan` in, the ordered `Step`s that will run out. A stage the request does not
select is not in the list (it is never "skipped"), and the same arguments give the same list every time. The order
lives only in that list, which is data; no command reads it.

**A unit is a chunk of a command.** `run_alone` runs one unit from its JSON arguments with nothing else around it
(`planetgen command run`), for a test or a rerun.
"""

import importlib
from dataclasses import dataclass, field


SPLIT_BYTE_IDENTICAL = "byte-identical"
"""str: The split flag (`CommandSpec.split`) of a command whose output is the same at any legal cut of its stage: the queue engine may choose the cut (OPS.161, PERF.260)."""

SPLIT_SUGGESTED = "suggested"
"""str: The split flag of a command whose output depends on the cut, and the default: the engine uses the command's suggested split exactly."""


ONE_UNIT = ("planetgen.queue.breakpoints", "whole_job")
"""tuple: The `breaks` of a command whose stage is one unit by nature (OPS.196: it was the `whole` flag): one item and no cut (`breakpoints.whole_job`), so the suggested split is the only split."""


@dataclass(frozen=True)
class CommandSpec:
    """
    A registered command. `unit` and `expand` are `(module, function)` pairs (what Redis holds can pick a command
    but never names a function): `unit(args, report)` does one unit and returns a JSON-able result; `expand(params)`
    returns the `Expansion` of the command's stage. `needs_cluster_field` is true for a command whose units read the galaxy's shape first thing: the process that cuts its stage
    makes the cluster field a file first (`wrapper._ensure_cluster_field`) so every unit reads the file instead of building the field (OPS.369: the per-worker `warm` hook this
    replaced saved a unit nothing once that file was there, 0.03 s against 4.4 s). A command that gives neither `unit` nor `pieces` is inline (`inline`): its step runs in the process that
    started the run (no registered command is inline now). `kind` is the command's name, its key in `REGISTRY` and the command a unit's row in the job ledger names (`engine_jobs.command`);
    `summary` says in words what it does (a test holds every command to one).

    The work a stage does that is not a unit (PERF.172) is a command of its own (OPS.260), an `EndCommand` in `END_COMMANDS` named `conclude-<kind>` or `finish-<kind>`: the `conclude` row of the
    stage's end runs `conclude(params, plan, results, seconds)` once when its last unit is done, before the next stage is cut (stores what the stage drew as a whole) and returns a JSON-able dict the
    process following the run reads (`wrapper.run`'s `on_stage_done`); the `finish` row runs `finish(params, plan, results, seconds)` and returns the metrics the stage's row is stored with. A
    failure in a conclusion fails the run. The unit that completes the stage runs both; a cut that gives no unit at all is ended by the process that cut it (`wrapper._conclude_empty_stage`).

    The unit-length ceiling (PERF.155, `queue.unit_ceiling_seconds`): a command whose stage is one
    unit by nature declares it (`breaks=ONE_UNIT`), which the ceiling does not hold; any other queued command is cut into units and declares in
    `unit_seconds` how long its longest unit runs at the default galaxy size, which a test holds to the ceiling. A
    unit that runs longer than the ceiling anyway is written to the run's log.

    The named resources (OPS.232, `queue/tokens.py`): `tokens` are the names a unit of the command must hold while it runs besides memory and cores (`tokens.MYSQL_WRITE` for a command that writes so much
    that two at once only slow each other down); the gate lets one claim hold a name at a time.

    The break points (OPS.161): `breaks`, when given, is a `(module, function)` pair; `breaks(params)` returns the command's `breakpoints.Declaration` for a stage with those
    parameters (the suggested split, where a cut may fall, the split flag, what the command depends on), which the queue engine reads to choose the stage's cut (`splitter`). A
    command that is one unit by nature (`ONE_UNIT`) declares so: one item, no cut. One that declares nothing keeps its typed split and runs in plan order (`declaration` is `None`).
    `split` is the command's split flag, which `declaration` puts in what it returns: `SPLIT_SUGGESTED` (the default: the output depends on the cut, so the engine keeps the suggested split
    exactly) or `SPLIT_BYTE_IDENTICAL` (the same output at any legal cut, so the engine may choose it, PERF.260).

    **The engine owns the loop of a command with `pieces` and `do` (OPS.191, `queue/engine.py`).** Instead of a `unit` function that loops, counts and checks for itself, the command gives
    `pieces(args, cursor)`, the JSON-able list of the pieces of one unit that come after `cursor` (the pieces already done: the ledger cursor, OPS.219; a run again after a passing failure goes on from it), and `do(args, piece, ctx)`, which
    does one piece and returns a JSON-able result or `None`. The engine counts pieces done of pieces in all into the unit's beat and honors a cancel and a pause between two pieces; `ctx` is the one
    object a piece is handed (`engine.Context`: the database, `ctx.commit()`, `ctx.sql`). The unit's result is the list of the pieces' results in order, or, when the command gives
    `gather(args, results, ctx)`, what that makes of them (`ctx.state` is what the pieces left for it). `pieces` and `do` replace `unit`: a command has one or the other. A command with `unit` runs as before until its family converts it.

    **Windows (OPS.240).** A command whose stage has more units than the ledger should hold at once (a sector for each unit, whatever the galaxy's size) gives `window(later, start, count)`: the `(args, cost)` of units `start`
    up to `start + count`, which the stage's spawner writes as rows a window at a time (`planrows.spawn_window`); `later` is the JSON-able `Expansion.later` its `expand` gave, from which any process can say them.

    **Checkpoints (OPS.219).** A command with `resumes` true says its unit may be started again after the pieces an earlier attempt finished: the engine stores the number of finished pieces and what each returned
    with the data (`ctx.commit()`), and an attempt that follows starts at `pieces(args, cursor)` and hands `gather` the stored results beside its own. That holds only where (1) `pieces(args, cursor)` is the same list less its
    first `cursor` whatever the database holds by then (a list read from what is not yet done would skip the wrong pieces), (2) no piece reads what an earlier piece left in `ctx.state` that `ctx.kept` would not make again, and
    (3) a piece is safe to run again from its start (the engine stores the cursor after every piece, and a piece that wrote through a connection of its own committed that first). A command that does not say so starts from its first piece, as before.
    """

    kind: str
    summary: str
    unit: tuple = None
    expand: tuple = None
    needs_cluster_field: bool = False
    unit_seconds: float = None
    breaks: tuple = None
    split: str = SPLIT_SUGGESTED
    pieces: tuple = None
    do: tuple = None
    gather: tuple = None
    resumes: bool = False
    tokens: tuple = ()
    window: tuple = None

    def __post_init__(self):
        """
        Refuses a command whose parts do not go together: `resumes` or `gather` without `pieces`, `pieces` without `do` or `do` without `pieces`, `pieces` beside a `unit` function, and `window` without `expand`.

        Raises:
            ValueError: One of those; the message names the command and the rule it breaks.
        """
        if self.resumes and self.pieces is None:
            raise ValueError(f"command {self.kind!r}: `resumes` is about the engine's loop over pieces, so it needs `pieces`")
        if (self.pieces is None) != (self.do is None):
            raise ValueError(f"command {self.kind!r}: `pieces` and `do` go together")
        if self.pieces is not None and self.unit is not None:
            raise ValueError(f"command {self.kind!r}: a unit is its own `unit` function or the engine's loop over `pieces` and `do`, not both")
        if self.gather is not None and self.pieces is None:
            raise ValueError(f"command {self.kind!r}: `gather` makes the result of the engine's loop, so it needs `pieces`")
        if self.window is not None and self.expand is None:
            raise ValueError(f"command {self.kind!r}: `window` writes the later units of a stage its `expand` cut, so it needs `expand`")

    @property
    def one_unit(self):
        """Whether the command's stage is one unit by nature (`ONE_UNIT`): the unit-length ceiling does not hold it, and there is no cut to make."""
        return self.breaks == ONE_UNIT

    @property
    def inline(self):
        """Whether the command gives no units, neither a `unit` function nor the engine's `pieces`: its steps are not queued as stages (`wrapper.queued` leaves them out). No registered command is inline today."""
        return self.unit is None and self.pieces is None


@dataclass
class Expansion:
    """
    What a command's `expand` gives: the `units` as `(args, cost)` pairs, in unit order (JSON-able arguments and the
    predicted cost the stage's bar and ETA use), and `plan`, a JSON-able summary of the stage that any process
    following the run reads the units' results by. `split` is the `splitter.Decision` the cut was made from, when the command's `expand` asked the queue
    engine for it (OPS.161); it is written to the stage's plan and the run's log when the stage opens.

    A stage of a command with `window` (OPS.240) gives only its first window as `units`: `total` is how many units the stage has in all (`None` is `len(units)`), `cost` their total predicted cost (`None` is the sum of
    the units' costs) and `later` what the command's `window` needs to say the others (`None` for a stage with every unit in `units`).
    """

    units: list = field(default_factory=list)
    plan: dict = field(default_factory=dict)
    split: object = None
    total: int = None
    cost: float = None
    later: dict = None


@dataclass(frozen=True)
class Step:
    """
    One step of a run: stage `key` (the name the bars, the stats and the Generate page know it by), the command
    `kind` that does it, its `label` and its `params` (a flat JSON dict).
    """

    key: str
    kind: str
    label: str
    params: dict = field(default_factory=dict)

    def as_dict(self):
        """The step as a plain JSON dict (`key`, `kind`, `label`, `params`): the form the run record keeps a run's steps in (`wrapper.run`)."""
        return {"key": self.key, "kind": self.kind, "label": self.label, "params": dict(self.params)}

    @classmethod
    def from_dict(cls, data):
        """The step a dict of `as_dict` describes, as `runrecord.read_steps` gives them back; `params` missing or `None` is no parameters."""
        return cls(data["key"], data["kind"], data["label"], dict(data.get("params") or {}))


def _commands(*specs):
    """`{kind: spec}` of the commands given, in the order given (`REGISTRY` is written with it)."""
    return {spec.kind: spec for spec in specs}


REGISTRY = _commands(
    CommandSpec("scatter-mass", "Scatter the massive stars: one unit per run of shells",
                pieces=("planetgen.generation.run_plan", "scatter_shells_pieces"), do=("planetgen.generation.run_plan", "scatter_shells_do"),
                gather=("planetgen.generation.run_plan", "scatter_shells_gather"),
                expand=("planetgen.generation.run_plan", "expand_scatter_mass"),
                needs_cluster_field=True,
                unit_seconds=10, resumes=True),
    CommandSpec("plan-skeleton", "Plan the galaxy's density skeleton: one unit",
                pieces=("planetgen.generation.run_plan", "skeleton_pieces"), do=("planetgen.generation.run_plan", "plan_skeleton_do"),
                gather=("planetgen.generation.run_plan", "plan_skeleton_result"),
                expand=("planetgen.generation.run_plan", "expand_plan_skeleton"), breaks=ONE_UNIT),
    CommandSpec("scatter-phenomena", "Scatter the phenomena: one unit per run of shells",
                pieces=("planetgen.generation.run_plan", "scatter_phenomena_pieces"), do=("planetgen.generation.run_plan", "scatter_phenomena_do"),
                gather=("planetgen.generation.run_plan", "scatter_phenomena_gather"),
                expand=("planetgen.generation.run_plan", "expand_scatter_phenomena"),
                needs_cluster_field=True,
                unit_seconds=6, resumes=True),
    CommandSpec("write-special-phenomena", "Draw and write the special phenomena (the nucleus and the hypervelocity stars) and the below-cut neutron stars and black holes of the backfill rings, with their classes, one unit",
                pieces=("planetgen.generation.run_plan", "write_special_pieces"), do=("planetgen.generation.run_plan", "write_special_do"),
                gather=("planetgen.generation.run_plan", "write_special_result"),
                expand=("planetgen.generation.run_plan", "expand_write_special_phenomena"), breaks=ONE_UNIT, resumes=True),
    CommandSpec("build-phenomenon-indexes", "Build the phenomenon table's indexes, one at a time, and stamp the hypervelocity stars' epoch, one unit",
                pieces=("planetgen.generation.run_plan", "build_phenomenon_indexes_pieces"), do=("planetgen.generation.run_plan", "build_phenomenon_indexes_do"),
                gather=("planetgen.generation.run_plan", "build_phenomenon_indexes_gather"),
                expand=("planetgen.generation.run_plan", "expand_build_phenomenon_indexes"), breaks=ONE_UNIT, resumes=True),
    CommandSpec("record-phenomenon-scatter", "Record the finished phenomena scatter: its seed, mass cut and epoch, one unit",
                pieces=("planetgen.generation.run_plan", "record_phenomenon_scatter_pieces"), do=("planetgen.generation.run_plan", "record_phenomenon_scatter_do"),
                gather=("planetgen.generation.run_plan", "record_phenomenon_scatter_gather"),
                expand=("planetgen.generation.run_plan", "expand_record_phenomenon_scatter"), breaks=ONE_UNIT),
    CommandSpec("scatter-luminosity", "Scatter the bright stars: one unit per run of shells",
                pieces=("planetgen.generation.run_plan", "scatter_shells_pieces"), do=("planetgen.generation.run_plan", "scatter_shells_do"),
                gather=("planetgen.generation.run_plan", "scatter_shells_gather"),
                expand=("planetgen.generation.run_plan", "expand_scatter_luminosity"),
                needs_cluster_field=True,
                unit_seconds=5, resumes=True),
    CommandSpec("scatter-backfill", "Scatter the massive stars from the neighborhood: one unit per run of sectors",
                pieces=("planetgen.generation.run_galaxy", "backfill_pieces"), do=("planetgen.generation.run_galaxy", "backfill_do"),
                gather=("planetgen.generation.run_galaxy", "backfill_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_backfill_bright_stars"),
                needs_cluster_field=True,
                unit_seconds=12, resumes=True),
    CommandSpec("scatter-band", "Add the dimmer band of bright stars: one unit per run of shells",
                pieces=("planetgen.generation.run_plan", "scatter_shells_pieces"), do=("planetgen.generation.run_plan", "scatter_shells_do"),
                gather=("planetgen.generation.run_plan", "scatter_shells_gather"),
                expand=("planetgen.generation.run_plan", "expand_scatter_band"),
                needs_cluster_field=True,
                unit_seconds=30, resumes=True),
    CommandSpec("refresh-block-lights", "Make the Galaxy Map's block light totals again: one unit",
                pieces=("planetgen.generation.run_plan", "refresh_block_lights_pieces"), do=("planetgen.generation.run_plan", "refresh_block_lights_do"),
                gather=("planetgen.generation.run_plan", "refresh_block_lights_result"),
                expand=("planetgen.generation.run_plan", "expand_refresh_block_lights"), breaks=ONE_UNIT),
    CommandSpec("refresh-run-blocks", "Bring the Galaxy Map's block totals up to what a galaxy run stored: one unit",
                pieces=("planetgen.generation.run_galaxy", "refresh_run_blocks_pieces"), do=("planetgen.generation.run_galaxy", "refresh_run_blocks_do"),
                gather=("planetgen.generation.run_galaxy", "refresh_run_blocks_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_refresh_run_blocks"), breaks=ONE_UNIT, resumes=True),
    CommandSpec("fill-map-luminosity", "Fill the map luminosity: one unit per run of ids",
                pieces=("planetgen.generation.run_plan", "fill_map_luminosity_pieces"), do=("planetgen.generation.run_plan", "fill_map_luminosity_do"),
                gather=("planetgen.generation.run_plan", "fill_map_luminosity_gather"),
                expand=("planetgen.generation.run_plan", "expand_fill_map_luminosity"),
                unit_seconds=2, resumes=True, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("rescore-habitability", "Re-score the habitability: one unit per run of ids",
                pieces=("planetgen.generation.run_plan", "rescore_habitability_pieces"),
                do=("planetgen.generation.run_plan", "rescore_habitability_piece"),
                gather=("planetgen.generation.run_plan", "stale_systems_result"),
                expand=("planetgen.generation.run_plan", "expand_rescore_habitability"),
                unit_seconds=25),
    CommandSpec("refill-effect-ledger", "Refill the effect ledger: one unit per run of ids",
                pieces=("planetgen.generation.run_plan", "refill_effect_ledger_pieces"),
                do=("planetgen.generation.run_plan", "refill_effect_ledger_piece"),
                gather=("planetgen.generation.run_plan", "stale_systems_result"),
                expand=("planetgen.generation.run_plan", "expand_refill_effect_ledger"),
                unit_seconds=25),
    CommandSpec("clean-nebula-field", "Clean up the nebula field: one unit",
                pieces=("planetgen.generation.run_plan", "clean_nebula_field_pieces"), do=("planetgen.generation.run_plan", "clean_nebula_field_do"),
                gather=("planetgen.generation.run_plan", "clean_nebula_field_gather"),
                expand=("planetgen.generation.run_plan", "expand_clean_nebula_field"), breaks=ONE_UNIT),
    CommandSpec("clear-scatter", "Clear one scatter's stored rows: one unit",
                pieces=("planetgen.generation.run_plan", "clear_scatter_pieces"), do=("planetgen.generation.run_plan", "clear_scatter_do"),
                gather=("planetgen.generation.run_plan", "clear_scatter_gather"),
                expand=("planetgen.generation.run_plan", "expand_clear_scatter"), breaks=ONE_UNIT),
    CommandSpec("empty-phenomenon-scatter", "Empty the earlier phenomenon scatter before it is drawn again: one unit",
                pieces=("planetgen.generation.run_plan", "empty_phenomenon_scatter_pieces"), do=("planetgen.generation.run_plan", "empty_phenomenon_scatter_do"),
                gather=("planetgen.generation.run_plan", "empty_phenomenon_scatter_gather"),
                expand=("planetgen.generation.run_plan", "expand_empty_phenomenon_scatter"), breaks=ONE_UNIT),
    CommandSpec("drop-phenomenon-indexes", "Take the phenomenon table's indexes off before the shells go in: one unit",
                pieces=("planetgen.generation.run_plan", "drop_phenomenon_indexes_pieces"), do=("planetgen.generation.run_plan", "drop_phenomenon_indexes_do"),
                gather=("planetgen.generation.run_plan", "drop_phenomenon_indexes_gather"),
                expand=("planetgen.generation.run_plan", "expand_drop_phenomenon_indexes"), breaks=ONE_UNIT),
    CommandSpec("clear-bright-stars", "Empty the earlier bright stars before a scatter draws them again: one unit",
                pieces=("planetgen.generation.run_plan", "clear_bright_stars_pieces"), do=("planetgen.generation.run_plan", "clear_bright_stars_do"),
                gather=("planetgen.generation.run_plan", "clear_bright_stars_gather"),
                expand=("planetgen.generation.run_plan", "expand_clear_bright_stars"), breaks=ONE_UNIT),
    CommandSpec("store-scatter-limits", "Store the limits the star scatter will run at, before the backfill that draws what its passes leave out: one unit",
                pieces=("planetgen.generation.run_plan", "store_scatter_limits_pieces"), do=("planetgen.generation.run_plan", "store_scatter_limits_do"),
                expand=("planetgen.generation.run_plan", "expand_store_scatter_limits"), breaks=ONE_UNIT),
    CommandSpec("empty-nebula-field", "Empty the nebula field table before it is drawn again: one unit",
                pieces=("planetgen.generation.run_plan", "empty_nebula_field_pieces"), do=("planetgen.generation.run_plan", "empty_nebula_field_do"),
                gather=("planetgen.generation.run_plan", "empty_nebula_field_gather"),
                expand=("planetgen.generation.run_plan", "expand_empty_nebula_field"), breaks=ONE_UNIT),
    CommandSpec("draw-nebula-field", "Draw the nebula field: one unit per slab of cells",
                pieces=("planetgen.generation.run_plan", "draw_nebula_field_pieces"), do=("planetgen.generation.run_plan", "draw_nebula_field_do"),
                gather=("planetgen.generation.run_plan", "draw_nebula_field_gather"),
                expand=("planetgen.generation.run_plan", "expand_draw_nebula_field"),
                needs_cluster_field=True,
                unit_seconds=6, resumes=True),
    CommandSpec("generate-start-sector", "Generate the starting sector: one unit per sector, written in windows",
                pieces=("planetgen.generation.run_galaxy", "generate_sectors_pieces"), do=("planetgen.generation.run_galaxy", "generate_sectors_do"),
                gather=("planetgen.generation.run_galaxy", "generate_sectors_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_generate_sectors"),
                needs_cluster_field=True,
                window=("planetgen.generation.run_galaxy", "sector_window"),
                unit_seconds=20),
    CommandSpec("generate-neighborhood", "Generate the neighborhood: one unit per sector, written in windows",
                pieces=("planetgen.generation.run_galaxy", "generate_sectors_pieces"), do=("planetgen.generation.run_galaxy", "generate_sectors_do"),
                gather=("planetgen.generation.run_galaxy", "generate_sectors_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_generate_sectors"),
                needs_cluster_field=True,
                window=("planetgen.generation.run_galaxy", "sector_window"),
                unit_seconds=20),
    CommandSpec("generate-sectors", "Generate the sectors: one unit per sector, written in windows",
                pieces=("planetgen.generation.run_galaxy", "generate_sectors_pieces"), do=("planetgen.generation.run_galaxy", "generate_sectors_do"),
                gather=("planetgen.generation.run_galaxy", "generate_sectors_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_generate_sectors"),
                needs_cluster_field=True,
                window=("planetgen.generation.run_galaxy", "sector_window"),
                unit_seconds=20),
    CommandSpec("link-neighbors", "Link the neighbors: one unit per run of sectors",
                pieces=("planetgen.generation.run_galaxy", "link_neighbors_pieces"), do=("planetgen.generation.run_galaxy", "link_neighbors_do"),
                gather=("planetgen.generation.run_galaxy", "link_neighbors_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_link_neighbors"),
                unit_seconds=90, resumes=True, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("generate-unplaced-sector", "Generate the unplaced sectors of a `sector` run: one unit per run of sectors",
                pieces=("planetgen.generation.run_sector", "unplaced_sectors_pieces"), do=("planetgen.generation.run_sector", "unplaced_sectors_do"),
                gather=("planetgen.generation.run_sector", "unplaced_sectors_gather"),
                expand=("planetgen.generation.run_sector", "expand_unplaced_sectors"),
                unit_seconds=20, resumes=True),
    CommandSpec("generate-system", "Generate one system (`planetgen system`): one unit",
                pieces=("planetgen.generation.run_system", "system_pieces"), do=("planetgen.generation.run_system", "system_do"),
                gather=("planetgen.generation.run_system", "system_gather"),
                expand=("planetgen.generation.run_system", "expand_system"), breaks=ONE_UNIT, resumes=True),
    CommandSpec("scan-species", "Scan the planets for species, after the last one scanned (or all of them for a rescan), one unit",
                pieces=("planetgen.generation.run_population", "scan_species_pieces"), do=("planetgen.generation.run_population", "population_do"),
                gather=("planetgen.generation.run_population", "scan_species_gather"),
                expand=("planetgen.generation.run_population", "expand_population"), breaks=ONE_UNIT),
    CommandSpec("date-civilizations", "Drop the species without a civilization, date the civilizations and found or dissolve the polities, one unit",
                pieces=("planetgen.generation.run_population", "date_civilizations_pieces"), do=("planetgen.generation.run_population", "population_do"),
                gather=("planetgen.generation.run_population", "date_civilizations_gather"),
                expand=("planetgen.generation.run_population", "expand_population"), breaks=ONE_UNIT),
    CommandSpec("refresh-technology", "Refresh the map's civilization rows with their most advanced species' technology level, one unit",
                pieces=("planetgen.generation.run_population", "refresh_technology_pieces"), do=("planetgen.generation.run_population", "population_do"),
                gather=("planetgen.generation.run_population", "refresh_technology_gather"),
                expand=("planetgen.generation.run_population", "expand_population"), breaks=ONE_UNIT),
    CommandSpec("count-population", "Count the species, the spacefaring ones and the polities, one unit",
                pieces=("planetgen.generation.run_population", "count_population_pieces"), do=("planetgen.generation.run_population", "population_do"),
                gather=("planetgen.generation.run_population", "count_population_gather"),
                expand=("planetgen.generation.run_population", "expand_population"), breaks=ONE_UNIT),
    CommandSpec("run-territories", "Recompute the territories: which polity owns which system, one unit",
                pieces=("planetgen.generation.run_population", "territories_pieces"), do=("planetgen.generation.run_population", "territories_do"),
                gather=("planetgen.generation.run_population", "territories_gather"),
                expand=("planetgen.generation.run_population", "expand_territories"), breaks=ONE_UNIT),
    CommandSpec("reset-galaxy", "Reset the galaxy: wipe every content table of the database, one unit",
                pieces=("planetgen.cli.reset", "reset_galaxy_pieces"), do=("planetgen.cli.reset", "reset_galaxy_do"),
                gather=("planetgen.cli.reset", "reset_galaxy_gather"),
                expand=("planetgen.cli.reset", "expand_reset_galaxy"), breaks=ONE_UNIT),
    CommandSpec("check-math", "Check the math against known answers, one unit",
                pieces=("planetgen.physics.mathcheck", "check_math_pieces"),
                do=("planetgen.physics.mathcheck", "check_math_piece"),
                gather=("planetgen.physics.mathcheck", "check_math_gather"),
                expand=("planetgen.physics.mathcheck", "expand_check_math"), breaks=ONE_UNIT),
    CommandSpec("check-datasets", "Check where each dataset stands, fetching nothing: the data check, one unit",
                pieces=("planetgen.cli.datasets", "check_datasets_pieces"),
                do=("planetgen.cli.datasets", "check_datasets_piece"),
                gather=("planetgen.cli.datasets", "check_datasets_gather"),
                expand=("planetgen.cli.datasets", "expand_check_datasets"), breaks=ONE_UNIT),
    CommandSpec("settle-sector-paths", "Save the sector paths: one unit per run of sectors",
                pieces=("planetgen.generation.run_galaxy", "save_sector_paths_pieces"), do=("planetgen.generation.run_galaxy", "save_sector_paths_do"),
                gather=("planetgen.generation.run_galaxy", "save_sector_paths_gather"),
                expand=("planetgen.generation.run_galaxy", "expand_save_sector_paths"),
                unit_seconds=20, resumes=True, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("warm-cluster-field", "Make the galaxy's cluster field: the mean system mass of each age in small parts, "
                "then the field as a file",
                pieces=("planetgen.galaxy.field_job", "pieces_field"),
                do=("planetgen.galaxy.field_job", "do_field"), gather=("planetgen.galaxy.field_job", "gather_field"),
                expand=("planetgen.galaxy.field_job", "expand_field"), unit_seconds=5),
    CommandSpec("warm-object-index", "Build or refresh the object index: one row per object of every kind the site lists",
                pieces=("planetgen.web.warmup", "pieces_warm_object_index"),
                do=("planetgen.web.warmup", "do_warm_object_index"), gather=("planetgen.web.warmup", "gather_warm_object_index"),
                expand=("planetgen.web.warmup", "expand_warm_object_index"), breaks=ONE_UNIT),
    CommandSpec("warm-galaxy-map", "Warm the Galaxy Map's opening view, its shape, sectors and phenomena",
                pieces=("planetgen.web.warmup", "pieces_warm_galaxy_map"),
                do=("planetgen.web.warmup", "do_warm_galaxy_map"), gather=("planetgen.web.warmup", "gather_warm_galaxy_map"),
                expand=("planetgen.web.warmup", "expand_warm_galaxy_map"), breaks=ONE_UNIT),
    CommandSpec("warm-galaxy-nodes", "Warm the Galaxy Map's sector-block nodes: every populated block down to level 243",
                pieces=("planetgen.web.warmup", "pieces_warm_galaxy_nodes"),
                do=("planetgen.web.warmup", "do_warm_galaxy_nodes"), gather=("planetgen.web.warmup", "gather_warm_galaxy_nodes"),
                expand=("planetgen.web.warmup", "expand_warm_galaxy_nodes"),
                needs_cluster_field=True,
                unit_seconds=64, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("warm-galaxy-deep-nodes", "Warm the Galaxy Map's deep nodes: the zoom run in to the center",
                pieces=("planetgen.web.warmup", "pieces_warm_galaxy_deep_nodes"),
                do=("planetgen.web.warmup", "do_warm_galaxy_deep_nodes"), gather=("planetgen.web.warmup", "gather_warm_galaxy_deep_nodes"),
                expand=("planetgen.web.warmup", "expand_warm_galaxy_deep_nodes"),
                needs_cluster_field=True,
                unit_seconds=64, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("warm-lists", "Warm the first page of every list, and its counts",
                pieces=("planetgen.web.warmup", "pieces_warm_lists"),
                do=("planetgen.web.warmup", "do_warm_lists"), gather=("planetgen.web.warmup", "gather_warm_lists"),
                expand=("planetgen.web.warmup", "expand_warm_lists"),
                breaks=ONE_UNIT),
    CommandSpec("warm-sectors", "Warm every sector page: one unit per slice of the listing",
                pieces=("planetgen.web.warmup", "pieces_warm_sectors"),
                do=("planetgen.web.warmup", "do_warm_sectors"), gather=("planetgen.web.warmup", "gather_warm_sectors"),
                expand=("planetgen.web.warmup", "expand_warm_sectors"),
                needs_cluster_field=True,
                unit_seconds=75, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("warm-systems", "Warm every system page: one unit per slice of the listing",
                pieces=("planetgen.web.warmup", "pieces_warm_systems"),
                do=("planetgen.web.warmup", "do_warm_systems"), gather=("planetgen.web.warmup", "gather_warm_systems"),
                expand=("planetgen.web.warmup", "expand_warm_systems"),
                needs_cluster_field=True,
                unit_seconds=75, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("warm-phenomena", "Warm every phenomenon page: one unit per slice of the listing",
                pieces=("planetgen.web.warmup", "pieces_warm_phenomena"),
                do=("planetgen.web.warmup", "do_warm_phenomena"), gather=("planetgen.web.warmup", "gather_warm_phenomena"),
                expand=("planetgen.web.warmup", "expand_warm_phenomena"),
                needs_cluster_field=True,
                unit_seconds=75, split=SPLIT_BYTE_IDENTICAL),
    CommandSpec("warm-search", "Warm the search page",
                pieces=("planetgen.web.warmup", "pieces_warm_search"),
                do=("planetgen.web.warmup", "do_warm_search"), gather=("planetgen.web.warmup", "gather_warm_search"),
                expand=("planetgen.web.warmup", "expand_warm_search"),
                breaks=ONE_UNIT),
    CommandSpec("check-revision", "Check the schema revision records and that the tables match the models",
                pieces=("planetgen.db.check", "check_revision_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_revision_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-tables", "Check every table (CHECK TABLE ... QUICK)",
                pieces=("planetgen.db.check", "check_tables_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_tables_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-tables-extended", "Check every table thoroughly (CHECK TABLE ... EXTENDED, slow)",
                pieces=("planetgen.db.check", "check_tables_extended_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_tables_extended_gather"),
                expand=("planetgen.db.check", "expand_check"), breaks=ONE_UNIT),
    CommandSpec("check-orphans", "Check that every row has its parent",
                pieces=("planetgen.db.check", "check_orphans_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_orphans_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-ids", "Check that the id blocks are ahead of every id",
                pieces=("planetgen.db.check", "check_ids_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_ids_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-values", "Check that columns hold values a generator could write",
                pieces=("planetgen.db.check", "check_values_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_values_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-counts", "Check that each sector's stats count its systems",
                pieces=("planetgen.db.check", "check_counts_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_counts_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-version-keys", "Check that every sector has a well formed version key",
                pieces=("planetgen.db.check", "check_version_keys_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_version_keys_gather"),
                expand=("planetgen.db.check", "expand_check"), breaks=ONE_UNIT),
    CommandSpec("check-storage", "Check that every sealed sector still hashes to its storage checksum",
                pieces=("planetgen.db.check", "check_storage_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_storage_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("check-systems", "Check every star system against the validation rules (slow)",
                pieces=("planetgen.db.check", "check_systems_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_systems_gather"),
                expand=("planetgen.db.check", "expand_check_systems"), breaks=ONE_UNIT),
    CommandSpec("check-object-index", "Check that the object index holds every object as the tables do",
                pieces=("planetgen.db.check", "check_object_index_pieces"),
                do=("planetgen.db.check", "check_piece"),
                gather=("planetgen.db.check", "check_object_index_gather"), expand=("planetgen.db.check", "expand_check"),
                breaks=ONE_UNIT),
    CommandSpec("end-map-rebuild-maintenance", "Open the site again after the sector-grid switch closed it",
                pieces=("planetgen.web.warmup", "pieces_end_map_rebuild"),
                do=("planetgen.web.warmup", "do_end_map_rebuild"), gather=("planetgen.web.warmup", "gather_end_map_rebuild"),
                expand=("planetgen.web.warmup", "expand_end_map_rebuild"), breaks=ONE_UNIT),
)
"""dict: Every command the wrapper can name, by kind."""


@dataclass(frozen=True)
class EndCommand:
    """
    A command of the end of a stage (OPS.260): the work a stage does when its last unit is done that is not a unit. `role` is `conclude` or `finish` (the end rows of `planrows`), `kind` the
    command whose stage it ends, `function` the `(module, function)` pair called as `function(params, plan, results, seconds)`. Its name, the command of its row in the ledger, is
    `<role>-<kind>`.
    """

    role: str
    kind: str
    function: tuple

    @property
    def name(self):
        """The command of the end's row in the ledger: `<role>-<kind>`, as in `conclude-scatter-mass`."""
        return f"{self.role}-{self.kind}"


def _end_commands(*commands_):
    """`{(role, kind): end}` of the end commands given (`END_COMMANDS` is written with it)."""
    return {(end.role, end.kind): end for end in commands_}


END_COMMANDS = _end_commands(
    EndCommand("conclude", "scatter-mass", ("planetgen.generation.run_plan", "conclude_scatter_pass")),
    EndCommand("conclude", "scatter-phenomena", ("planetgen.generation.run_plan", "conclude_scatter_phenomena")),
    EndCommand("conclude", "scatter-luminosity", ("planetgen.generation.run_plan", "conclude_scatter_pass")),
    EndCommand("conclude", "scatter-backfill", ("planetgen.generation.run_galaxy", "conclude_backfill")),
    EndCommand("conclude", "rescore-habitability", ("planetgen.generation.run_plan", "conclude_rescore_habitability")),
    EndCommand("conclude", "draw-nebula-field", ("planetgen.generation.run_plan", "conclude_draw_nebula_field")),
    EndCommand("conclude", "warm-cluster-field", ("planetgen.galaxy.field_job", "conclude_field")),
    EndCommand("finish", "warm-galaxy-nodes", ("planetgen.web.warmup", "finish_warm_galaxy_nodes")),
    EndCommand("finish", "warm-galaxy-deep-nodes", ("planetgen.web.warmup", "finish_warm_galaxy_deep_nodes")),
    EndCommand("finish", "warm-sectors", ("planetgen.web.warmup", "finish_warm_sectors")),
    EndCommand("finish", "warm-systems", ("planetgen.web.warmup", "finish_warm_systems")),
    EndCommand("finish", "warm-phenomena", ("planetgen.web.warmup", "finish_warm_phenomena")),
)
"""dict: `(role, kind)` to the `EndCommand` that ends the stage of `kind` in that role. A stage whose kind has none ends that way with nothing of its own (`finish` still stores the stage's statistics)."""


def requires_of(kind):
    """The kinds of command `kind` waits for (OPS.238: from what it needs, `needs.requires_of`), `()` for none."""
    from planetgen.queue import needs
    return needs.requires_of(kind)


def required_stage_keys(steps, index):
    """The keys of the earlier steps of `steps` that step `index` waits for (`needs.required_stage_keys`)."""
    from planetgen.queue import needs
    return needs.required_stage_keys(steps, index)


def validate_order(steps):
    """Refuses a list of steps in which a step comes before a step that makes what it needs (`needs.validate_order`)."""
    from planetgen.queue import needs
    return needs.validate_order(steps)


KIND_OF_STAGE = {
    "mass": "scatter-mass", "skeleton": "plan-skeleton", "phenomena": "scatter-phenomena",
    "luminosity": "scatter-luminosity", "backfill": "scatter-backfill", "band": "scatter-band",
    "map-luminosity": "fill-map-luminosity", "habitability": "rescore-habitability", "ledger": "refill-effect-ledger",
    "nebula-field": "clean-nebula-field", "nebula-draw": "draw-nebula-field", "nebula-clear": "empty-nebula-field",
    "phenomena-clear": "empty-phenomenon-scatter", "phenomena-unindex": "drop-phenomenon-indexes",
    "scatter-limits": "store-scatter-limits", "mass-clear": "clear-bright-stars", "luminosity-clear": "clear-bright-stars", "start": "generate-start-sector",
    "neighborhood": "generate-neighborhood", "clear-mass": "clear-scatter", "clear-luminosity": "clear-scatter",
    "clear-phenomena": "clear-scatter", "clear-nebula-field": "clear-scatter",
    "sectors": "generate-sectors", "link": "link-neighbors", "species": "scan-species", "civilizations": "date-civilizations",
    "technology": "refresh-technology", "population": "count-population",
    "territories": "run-territories", "settle": "settle-sector-paths", "phenomena-special": "write-special-phenomena",
    "phenomena-index": "build-phenomenon-indexes", "phenomena-record": "record-phenomenon-scatter",
    "block-lights": "refresh-block-lights", "run-blocks": "refresh-run-blocks",
    "unplaced": "generate-unplaced-sector", "system": "generate-system",
}
"""dict: The command that does each stage of `generation/stages.py`."""


KIND_OF_WARM_FAMILY = {family: f"warm-{family}" for family in
                       ("cluster-field", "object-index", "galaxy-map", "lists", "galaxy-nodes", "galaxy-deep-nodes", "sectors", "systems",
                        "phenomena", "search")}
"""dict: The command that warms each cache family (`web/warmup.FAMILIES`), the steps of `planetgen warm`."""

KIND_OF_CHECK = {name: f"check-{name}" for name in (
    "revision", "tables", "tables-extended", "orphans", "ids", "values", "counts", "version-keys", "storage", "systems",
    "object-index")}
"""dict: The command that does each database check (`db/check.CHECKS`), the steps of `planetgen check-db`, in order."""

DEFAULT_CHECKS = ("revision", "tables", "orphans", "ids", "values", "counts", "version-keys", "storage")
"""tuple: The checks `planetgen check-db` runs when none is named: every check but the two slow ones."""

DEEP_CHECKS = ("revision", "tables-extended", "orphans", "ids", "values", "counts", "version-keys", "storage", "systems")
"""tuple: The list of the slow checks: the default one with the thorough table check and the star systems."""

END_MAP_REBUILD = "end-map-rebuild-maintenance"
"""str: The command that opens the site after a full warm-up; the last step of a list that warms every family."""


def spec(kind):
    """The registered command `kind`.

    Raises:
        KeyError: No such command.
    """
    return REGISTRY[kind]


def declaration(kind, params=None):
    """
    The break points command `kind` declares for a stage with `params` (OPS.161, `breakpoints.Declaration`), or `None` when it declares none, which keeps its typed split. A
    command that is one unit by nature (`ONE_UNIT`) declares one item and no cut. A command that names no `after` takes the kinds it needs (`needs.requires_of`) as its dependencies.

    Raises:
        KeyError: No such command.
    """
    import dataclasses
    command = REGISTRY[kind]
    if command.breaks is None:
        return None
    found = _function(command.breaks)(params or {})
    return dataclasses.replace(found, split=command.split, after=found.after or requires_of(kind))


def _function(pair):
    """The function a `(module, function)` pair names; its module is imported now if it was not yet."""
    module, name = pair
    return getattr(importlib.import_module(module), name)


def unit_function(kind):
    """The function that runs one unit of `kind`.

    Raises:
        KeyError: No such command.
        ValueError: The command has no `unit` function: it is inline, or its units run through the engine's loop over `pieces` and `do` (`engine.run`), as every registered command's do today.
    """
    command = REGISTRY[kind]
    if command.unit is None:
        raise ValueError(f"command {kind!r} is inline: it has no units yet" if command.pieces is None
                         else f"command {kind!r} runs through the engine's loop (`engine.run`), not a unit function")
    return _function(command.unit)


def pieces_function(kind):
    """The function that lists the pieces of a unit of `kind` after a cursor (`CommandSpec.pieces`), or `None` for a command that has its own `unit` function.

    Raises:
        KeyError: No such command.
    """
    command = REGISTRY[kind]
    return None if command.pieces is None else _function(command.pieces)


def do_function(kind):
    """The function that does one piece of a unit of `kind` (`CommandSpec.do`), or `None`.

    Raises:
        KeyError: No such command.
    """
    command = REGISTRY[kind]
    return None if command.do is None else _function(command.do)


def gather_function(kind):
    """The function that makes a unit's result of its pieces' results (`CommandSpec.gather`), or `None` (the list of them is the result).

    Raises:
        KeyError: No such command.
    """
    command = REGISTRY[kind]
    return None if command.gather is None else _function(command.gather)


def _hook(kind, name):
    """The optional function `name` (`warm`) of command `kind`, or `None`."""
    pair = getattr(REGISTRY[kind], name)
    return None if pair is None else _function(pair)



def end_command(kind, role):
    """The `EndCommand` that ends the stage of `kind` in `role` (`conclude` or `finish`), or `None` for a command that has none."""
    return END_COMMANDS.get((role, kind))


def end_function(kind, role):
    """The function of the end command of `kind` in `role`, or `None` for a command that has none (`END_COMMANDS`)."""
    end = end_command(kind, role)
    return None if end is None else _function(end.function)


def end_name(kind, role):
    """The command of the ledger row that ends the stage of `kind` in `role`: its end command's name, else `role` itself."""
    end = end_command(kind, role)
    return role if end is None else end.name


def window_function(kind):
    """The function that says units `start` up to `start + count` of a stage of `kind` that was cut into windows (`CommandSpec.window`).

    Raises:
        KeyError: No such command.
        ValueError: The command has no windows.
    """
    command = REGISTRY[kind]
    if command.window is None:
        raise ValueError(f"command {kind!r} writes no windows of units")
    return _function(command.window)


def expand_function(kind):
    """The function that cuts a stage of `kind` into units (`Expansion`).

    Raises:
        KeyError: No such command.
        ValueError: The command has no expansion (it is inline, or its stage is one unit given directly).
    """
    command = REGISTRY[kind]
    if command.expand is None:
        raise ValueError(f"command {kind!r} cannot be cut into units")
    return _function(command.expand)


STAGED_COMMANDS = ("galaxy", "sectors", "plan", "scatter", "clear-scatter", "fill-map-luminosity", "rescore-habitability",
                   "refill-effect-ledger", "clean-nebula-field", "link", "backfill", "settle", "population", "territories")
"""tuple: The commands whose stages (`generation/stages.py`) the wrapper turns into steps."""


def build_steps(command, args):
    """
    The steps a `planetgen galaxy`, `plan`, `warm`, `check-db`, `sector` or `system` run with the parsed `args` will take, in order:
    exactly the commands the request selects (the stages of `generation.stages`, the cache families of
    `web/warmup`, or the checks of `db/check`), each with the settings that shape it. A pure function of the
    arguments.

    Raises:
        ValueError: For any other command, a cache family or a check that does not exist, or a setting for a
            command that is not in the list.
    """
    if command == "warm":
        return validate_order(_warm_steps(args))
    if command == "check-db":
        return validate_order(_check_steps(args))
    if command in ONE_COMMAND_RUNS:
        return [_one_command_step(command, args)]
    from planetgen.generation import stages
    if command not in STAGED_COMMANDS:
        raise ValueError(f"the wrapper builds steps for {', '.join(STAGED_COMMANDS + ONE_COMMAND_RUNS)}, warm and check-db, not {command!r}")
    return validate_order([Step(stage.key, KIND_OF_STAGE[stage.key], stage.label, stages.stage_settings(stage.key, args))
                           for stage in stages.for_command(command, args) if stage.skip is None])


ONE_COMMAND_RUNS = ("sector", "system")
"""tuple: The commands that are a run of one command (PERF.119): `planetgen sector` and `planetgen system`."""


def _one_command_step(command, args):
    """
    The one step of a `planetgen sector` or `planetgen system` run: the generation arguments as plain JSON
    (`run_galaxy._sector_args_json`), the database (`args.database`, `wrapper.database_args`) and the seed the run's
    draws come from (`args.run_seed`, drawn by the starter, which keeps this function pure).
    """
    from planetgen.generation import run_galaxy
    params = {"database": args.database, "args": run_galaxy._sector_args_json(args), "run_seed": args.run_seed}
    if command == "sector":
        count = getattr(args, "num_sectors", None) or 1
        params["count"] = count
        return Step("unplaced", "generate-unplaced-sector", f"Sectors ({count} unplaced)", params)
    return Step("system", "generate-system", "Generate a system", params)


def _check_steps(args):
    """
    The steps of `planetgen check-db`: one command for each check named (`args.checks`, `DEFAULT_CHECKS` when none),
    in the order of `KIND_OF_CHECK`, each with the database (`args.database`, `wrapper.database_args`) and only the
    settings it takes: the scope (`args.shell`, `args.sector`) for the value, count, version-key and systems checks,
    and `wide_binaries` for the systems check.

    Raises:
        ValueError: A check that does not exist, or `--wide-binaries` with no systems check in the list.
    """
    asked = list(getattr(args, "checks", None) or DEFAULT_CHECKS)
    unknown = [name for name in asked if name not in KIND_OF_CHECK]
    if unknown:
        raise ValueError(f"no such check {unknown[0]!r}; one of {', '.join(KIND_OF_CHECK)}")
    scope = {"shells": list(args.shell or ()), "addresses": [list(address) for address in args.sector or ()]}
    steps = []
    for name in KIND_OF_CHECK:
        if name not in asked:
            continue
        params = {"database": args.database}
        if name in ("values", "counts", "version-keys", "storage", "systems"):
            params.update(scope)
        if name == "systems":
            params["wide_binaries"] = bool(args.wide_binaries)
        steps.append(Step(name, KIND_OF_CHECK[name], f"Check {name}", params))
    if getattr(args, "wide_binaries", False) and "systems" not in asked:
        raise ValueError("--wide-binaries is for the systems check")
    return steps


def _warm_steps(args):
    """
    The steps of `planetgen warm`: one command for each cache family asked for (`args.families`, every family when
    none), in the order of `web/warmup.FAMILIES`, each with the site's database (`args.database`) and, for the
    pages of objects, the most to warm (`args.cap`). A list of every family ends with the command that opens the site
    after the sector-grid switch: it is the list, not any family, that knows the maps are then rebuilt.
    """
    from planetgen.web import warmup
    asked = list(getattr(args, "families", None) or ())
    families = warmup.expand_phases(asked) if asked else list(warmup.FAMILIES)
    settings = {"database": args.database, "cap": getattr(args, "cap", None)}
    if getattr(args, "index_mode", None):
        settings["index_mode"] = args.index_mode
    steps = [Step(family, KIND_OF_WARM_FAMILY[family], f"Warm {family}: {warmup.FAMILIES[family]}", dict(settings))
             for family in families]
    if len(families) == len(warmup.FAMILIES):
        steps.append(Step("reopen", END_MAP_REBUILD, "Open the site after the map rebuild", {}))
    return steps


def run_alone(kind, args, report=None):
    """
    Runs one unit of `kind` from its JSON `args` and nothing else, as a worker would: a test or a rerun of one chunk
    of work (`planetgen command run`).

    Args:
        report (callable, optional): Called with `(done, estimate)` as the unit works.

    Returns:
        The unit's JSON-able result.
    """
    from planetgen.queue import engine         # the engine reads the registry, so it imports this file
    return engine.run(kind, args, report or (lambda done, estimate: None))
