# planetgen/queue/wrapper.py

"""
The wrapper of a `planetgen galaxy` or `planetgen plan` run (PERF.118, docs/design/operations/redis-and-the-work-queue.md 5.12):
the one place that knows the order of the run's commands, and the only code that starts one.

* **It selects.** `steps` is `commands.build_steps` for the parsed arguments: the commands that will run, in order,
  and nothing else; a command the request does not ask for is not in the list.
* **It has the run started** (`run`): the supervisor writes the run record (OPS.211: `runline.start_when_free` leaves the ask
  and `supervisor.RunStarts` calls `runrecord.start_run`) with that list and a stage for each step that is queued
  (`queued`), and the whole run is written as rows of the job ledger before its first stage opens (`planrows.record_plan`,
  OPS.238). Each stage is cut into its units by its command's `expand`, from the step's parameters and the database
  alone (`commands.Expansion`); the cut and a JSON summary of it (`plan`) are recorded as rows (`planrows.record_cut`)
  before any unit is handed out.
* **The done set is the barrier.** The unit that completes a stage ends it and queues the opening of the next
  (`units._end_stage`, `units.enqueue_open`); the job that opens it calls `advance`, which cuts the stage from the run
  record (`runrecord.read_steps`) and releases its units to the supervisor's launcher, so the order is read from data
  and no command knows what comes next. The starter calls `advance` for the first stage.
* **The starter follows** (`run`): it reads each stage's plan (`planrows.read_plan`), tells the caller (`on_plan`), and
  follows the units' results and progress (`units.follow_stage`). It is a client: a second process can follow the same
  run from the run record alone (`follow`).

A step whose command is inline (`commands.CommandSpec.inline`) is not queued and has no stage in the run record; the
process that started the run does it, between the queued stages. No registered command is inline now (PERF.106 to
PERF.108 and PERF.121 to PERF.128 gave each its units), so every step of a run is a stage.
"""

import importlib
import json
import os
import time
from dataclasses import asdict

import redis

from planetgen.datasets import fetch
from planetgen.queue import commands, planrows, profiletime, progress_file, redisqueue, resumed, runline, runrecord, runstore, splitter, stagetimes, supervisor, units, workers
from planetgen.util import log, logrecord, secrets_mask
from planetgen.util.settings import get_settings
from planetgen.util.format import format_duration_seconds, format_megabytes


JOB_ENV = "PLANETGEN_JOB_ID"
"""str: The variable a Generate page job's runner sets for its steps (`web.job_runner.JOB_ENV`): the run records the
job it belongs to, so the page finds the job's runs (PERF.99)."""


def database_args(mysql_config):
    """The database a unit opens, as plain JSON: its name, host, port and user. Never the password; a worker reads
    that from its own settings."""
    return {"host": mysql_config.host, "port": mysql_config.port, "user": mysql_config.user,
            "database": mysql_config.database}


def steps_for(command, args):
    """The steps of a `galaxy`, `plan`, `scatter` or one-stage run for the parsed `args` (`commands.build_steps`): the same list for the
    same arguments."""
    return commands.build_steps(command, args)


def step_for(args, key, label, params):
    """
    The step for stage `key` of the run `args` asks for, with `params` (what the stage needs besides the request's own
    settings: the database, and values worked out from the stored galaxy), and the run's whole list with it.

    The list is `steps_for` when `args` came from `planetgen galaxy` or `planetgen plan`. A stage that runs although
    the request does not select it (a luminosity redo with no scatter stored yet needs the massive stars too) is added
    to the list in its place, before the luminosity pass; arguments from neither command give a list of that step.
    """
    steps, listing = plan_steps(args, [(key, label, params)])
    return steps[0], listing


def plan_steps(args, parts, settings=None):
    """
    The steps of a run that follows several stages (PERF.172), and the run's whole list with them: `parts` is
    `(key, label, params)` for each stage the run queues, in order, `params` what the stage needs besides the request's
    own settings (`step_for` for one). A stage the request's list holds takes that step's label and settings; one it
    does not (a luminosity redo with no scatter stored yet needs the massive stars too) is added to the list before the
    luminosity pass, where `step_for` puts it. `settings` (`{key: settings}`, PERF.203) are the settings of the stages of a run of
    several commands, each the ones its own command was given, in place of `stages.stage_settings(key, args)` of the run's.

    Returns:
        tuple: `(steps, listing)`.
    """
    from planetgen.generation import stages
    command = getattr(args, "command", None)
    listing = steps_for(command, args) if command in commands.STAGED_COMMANDS else []
    steps = []
    for key, label, params in parts:
        found = next((step for step in listing if step.key == key), None)
        own = (settings or {}).get(key)
        steps.append(commands.Step(key, commands.KIND_OF_STAGE[key], found.label if found else label,
                                   {**(found.params if found else own if own is not None
                                       else stages.stage_settings(key, args)), **params}))
    by_key = {step.key: step for step in steps}
    listing = [by_key.pop(item.key, item) if item.key in by_key else item for item in listing]
    if by_key:
        later = next((index for index, item in enumerate(listing) if item.key == "luminosity"), len(listing))
        listing = listing[:later] + list(by_key.values()) + listing[later:]
    return steps, listing


def queued(steps):
    """The steps of `steps` that are queued as stages of units (the rest are inline), in order."""
    return [step for step in steps if not commands.spec(step.kind).inline]


CLUSTER_FIELD_SAY_SECONDS = 15.0
"""float: How often the making of the cluster field in an opening says how many of its parts are done (and always at its first and last part)."""


def _ensure_cluster_field(params, say=None, clock=time.monotonic):
    """
    Before a stage whose workers read the galaxy's shape (`CommandSpec.needs_cluster_field`) is cut: makes the cluster field a file in the
    state folder (`galaxy.field_job.ensure_file`) so every worker reads it instead of building it again. Best effort: when
    it cannot be made here, the workers build it themselves, as before.

    `say(text)`, when given, is told how far the making is (its parts done of all, and how many were made and how many were already kept), every `CLUSTER_FIELD_SAY_SECONDS`: the making was silent for as
    long as it lasted, and a galaxy's field took hours with the log saying nothing.
    """
    named = params.get("database")
    if not isinstance(named, dict):
        return
    last = [None]

    def progress(done, total, built, cached):
        """Says the parts done at the first, the last and every `CLUSTER_FIELD_SAY_SECONDS`."""
        now = clock()
        if say is None or (0 < done < total and last[0] is not None and now - last[0] < CLUSTER_FIELD_SAY_SECONDS):
            return
        last[0] = now
        say(f"making the cluster field: {logrecord.counting_text('Part', f'{done:,}', f'{total:,}')} done ({built:,} worked out, {cached:,} kept from before)")
    try:
        from planetgen.db import store
        from planetgen.galaxy import field_job
        if say is None:
            field_job.ensure_file(store.MySQLConfig.from_args(named))
        else:
            field_job.ensure_file(store.MySQLConfig.from_args(named), progress)
    except Exception as exc:  # noqa: BLE001 -- the workers meet the same problem themselves
        log.warning(f"The cluster field could not be made ahead of the stage: {exc}")


def _expand(conn, run_id, index):
    """
    Cuts stage `index` of the run into its units, records the cut, begins the stage and queues the units. The
    step comes from the run record, so any process can do this.

    The cut is the *opening* of the stage (PERF.252). Since PERF.254 it is a job of its own (`units.run_opening_on`: a row of the ledger the launcher hands out, `planrows.queue_opening`,
    claiming `claims.CUT_MB`); the run record names the stage being opened (`runrecord.begin_opening`) while it lasts, and the log says that it is opening and
    how much memory the process holds after each step, since the stage's own start line is written only when the cut is done.

    Returns:
        int: How many units the stage queued.
    """
    runrecord.begin_opening(conn, run_id, index)
    try:
        return _open(conn, run_id, index)
    finally:
        runrecord.end_opening(conn, run_id)


def _say_opening(conn, run_id, index, text, held):
    """Logs one step of an opening with the memory the process holds after it (`units.resident_mb`); returns the most it has held so far."""
    now = units.resident_mb()
    held = max(held, now)
    runrecord.log(conn, run_id, f"Opening stage {index + 1}: {text}" + (f" (this process holds {format_megabytes(now)}, at most {format_megabytes(held)} so far)" if now else ""),
                  kind="stage.opening", stage=index, peak_mb=round(held) if held else None)
    return held


def _open(conn, run_id, index):
    """
    The cut itself (`_expand` says what it is for): reads the step of stage `index` from the run record, resolves its deferred parameters, has the command's `expand` cut it (a command with a
    `window` into its first window only, OPS.240), records the cut as rows (`planrows.record_cut`), begins the stage and releases its unit rows to the launcher (`planrows.release_units`).

    A stage a run before finished (`FINISHED_BY`) opens and ends at once. A run that carries on from another (`resumed.RESUMES_FROM`) takes the units that run did as done (`resumed.carry`) and, when
    those are all of them, ends the stage here. A stage of no unit whose command has a `conclude` is concluded here (`_conclude_empty_stage`).

    Returns:
        int: How many units the caller waits for: the units left to run; the stage's whole count when a run before did every one (the end of the stage queues the next opening); 0 for a stage with
        no unit, which `advance` ends.

    Raises:
        ValueError: The cut has more than `units.MAX_UNITS` units.
    """
    stages = runrecord.declared_stages(conn, run_id)
    key = stages[index]["key"]
    step = next(commands.Step.from_dict(item) for item in runrecord.read_steps(conn, run_id) if item["key"] == key)
    started = time.time()       # the stage's time counts from before it was cut: reading the galaxy is part of it
    if step.params.get(FINISHED_BY):
        _carry_finished_stage(conn, run_id, index, step, started)
        return 0
    held = _say_opening(conn, run_id, index, f"{stages[index]['label']} is being cut into its units", 0.0)
    if _is_referred_to(runrecord.read_steps(conn, run_id), key):
        runrecord.set_opened_clock(conn, run_id, index, _database_clock(step.params))
    params = resolve_params(conn, run_id, step.params)
    prior = params.pop(resumed.RESUMES_FROM, None)
    if commands.spec(step.kind).needs_cluster_field:       # its workers read the galaxy's shape first thing: make the field once
        field_said = [held]

        def say_field(text):
            """One line of the opening about the cluster field, with the memory the process holds."""
            field_said[0] = _say_opening(conn, run_id, index, text, field_said[0])
        say_field("checking the cluster field")
        _ensure_cluster_field(params, say_field)
        held = _say_opening(conn, run_id, index, "the cluster field is ready", field_said[0])
    windowed = commands.spec(step.kind).window is not None        # OPS.240: a stage of a command that writes its units a window at a time is cut to its first window
    if windowed:
        params.update(window=planrows.stage_window(conn, run_id, index), run_id=run_id, stage=key)      # the window, and what names the stage's item file
        window = params["window"]
    held = _say_opening(conn, run_id, index, "reading the stored galaxy and working out the units", held)
    expansion = commands.expand_function(step.kind)(params)
    total = len(expansion.units) if expansion.total is None else int(expansion.total)
    held = _say_opening(conn, run_id, index, f"cut into {total:,} unit(s) after {format_duration_seconds(time.time() - started)}", held)
    cost = sum(unit_cost for _args, unit_cost in expansion.units) if expansion.cost is None else expansion.cost
    if expansion.split is not None:             # OPS.161: the cut the queue engine chose, fixed with the plan so a restarted unit has the same one
        splitter.announce(conn, run_id, index, expansion.split)
    if len(expansion.units) > units.MAX_UNITS:
        raise ValueError(f"a stage queues at most {units.MAX_UNITS} units, not {len(expansion.units)}")
    rows = planrows.record_cut(conn, run_id, index, step.kind, expansion.units, cost, expansion.plan,       # OPS.216: the plan is rows, cut and marked done in one transaction
                               split=None if expansion.split is None else expansion.split.as_dict(),
                               total=total, later=expansion.later, window=window if windowed else None, prior=prior)
    runrecord.set_stage_size(conn, run_id, index, total, cost)
    runrecord.begin_stage(conn, run_id, index, now=started)
    _log_released(conn, run_id, index, step)
    carried = resumed.carry(conn, run_id, index, prior, step.kind, rows, expansion.units) if prior else resumed.Carried()
    if carried.done:
        _say_carried(conn, run_id, index, prior, carried, total)
    left = total - len(carried.done)
    if carried.done and not left:
        resumed.settle(conn, run_id, index, carried)            # every unit is done: the stage ends as the unit that completes a stage ends it, its conclusion reading the stored results
        from planetgen.queue import wrapper as this
        units._end_stage(conn, run_id, index, this)
        return total         # the next opening is queued by the end: the caller waits for it as it does for units
    if not total and commands.end_command(step.kind, planrows.CONCLUDE) is not None:
        _conclude_empty_stage(conn, run_id, index, stage_label(conn, run_id, index))
        return 0
    resumed.settle(conn, run_id, index, carried)
    if prior and not commands.spec(step.kind).resumes:        # the rows hold the cut's arguments: a unit that cannot resume is told so on them
        planrows.add_to_unit_args(conn, run_id, index, {resumed.AGAIN: True})
    planrows.release_units(conn, run_id, index, skip=sorted(carried.done))      # OPS.228: the supervisor's launcher hands the units out
    return left


def _end_held(conn, earlier):
    """
    OPS.222: a run that carries on from a held one (OPS.221) ends the held run, canceled and said so: its unfinished units are this run's now, and a held run left to "Retry held" would do them a second time.
    A run the earlier one failed or canceled is already over and is left as it is.
    """
    from planetgen.queue import runcontrol
    found = runrecord.read_run(conn, earlier)
    if found is not None and found["state"] == runrecord.HELD:
        runcontrol.cancel_run(conn, earlier, who="the run that carries it on")


def _say_carried(conn, run_id, index, prior, carried, total):
    """OPS.222: the run's log says how many units of the stage the run it carries on from had done, and how many of the others start after pieces it finished."""
    text = f"{len(carried.done):,} of {total:,} unit(s) were done by run {prior}; they are not run again"
    if carried.resumed:
        text += f", and {carried.resumed:,} that were not start after the pieces they finished"
    runrecord.log(conn, run_id, f"Stage {index + 1}: {text}.", kind="stage.resumed", stage=index, units=len(carried.done))


def _log_released(conn, run_id, index, step):
    """PERF.247: a stage that requires an earlier one (`needs.requires_of`) is written to the run's log as released when it opens,
    naming the stages it waited for."""
    steps = [commands.Step.from_dict(item) for item in runrecord.read_steps(conn, run_id)]
    if step.key not in [item.key for item in steps]:
        return
    needed = commands.required_stage_keys(steps, [item.key for item in steps].index(step.key))
    if needed:
        runrecord.log(conn, run_id, f"released: stage {stage_label(conn, run_id, index)} opens, the stage(s) it requires "
                      f"({', '.join(needed)}) are done", level="info", kind="stage.released", stage=index)


DEFERRED = "deferred"
"""str: The key of a deferred parameter (PERF.213): a step's parameter that is a dict with this key is not a value but the name of
a resolver in `RESOLVERS`, and the stage is given its value when it opens (`resolve_params`), not when the run is built."""


def opened_by(key):
    """A deferred parameter (PERF.213): the database's clock when stage `key` of the run opened, as text, so a stage that works on
    "the sectors the run saved" takes the clock of the sectors stage, not of the moment its followers were built."""
    return {DEFERRED: "stage-clock", "stage": key}


def is_deferred(value):
    """Whether a parameter value is a deferred one."""
    return isinstance(value, dict) and DEFERRED in value


def _is_referred_to(recorded, key):
    """Whether any step of the run (`runrecord.read_steps`) has a deferred parameter that needs the clock of stage `key`."""
    return any(is_deferred(value) and value.get("stage") == key and value[DEFERRED] == "stage-clock"
               for item in recorded for value in (item.get("params") or {}).values())


def _database_clock(params):
    """The database's own clock now, as text (`store.database_now`), for the stage whose `params` name the database."""
    from planetgen.db import store
    conn = store.get_connection(_mysql_config(params["database"]))
    try:
        return store.database_now(conn).isoformat(sep=" ")
    finally:
        conn.close()


class Unresolved(LookupError):
    """A deferred parameter whose value is not there (yet)."""


def _stage_index(conn, run_id, marker, doing):
    """The index of the stage a deferred marker names (`marker["stage"]`), or `Unresolved` when the run has none (`doing` says what for)."""
    keys = [runrecord._s(item["key"]) for item in runrecord.declared_stages(conn, run_id)]
    if marker["stage"] not in keys:
        raise Unresolved(f"{marker['stage']!r} is not among the run's stages (needed to {doing})")
    return keys.index(marker["stage"])


def _stage_clock(conn, run_id, marker):
    """The clock stage `marker["stage"]` recorded when it opened (`runrecord.set_opened_clock`)."""
    clock = runrecord.opened_clock(conn, run_id, _stage_index(conn, run_id, marker, "take the clock of"))
    if clock is None:
        raise Unresolved(f"stage {marker['stage']!r} has not opened, so it has no clock")
    return clock


def plan_detail(key, field):
    """A deferred parameter (PERF.214): `field` of the summary stage `key` made of itself when it was cut (`commands.Expansion.plan`,
    what a worker worked out when the stage opened), so a stage after it reads what the stage planned."""
    return {DEFERRED: "plan-detail", "stage": key, "field": field}


def _plan_field(conn, run_id, marker):
    """The `marker["field"]` of the plan summary stage `marker["stage"]` recorded (`planrows.record_cut`)."""
    plan = planrows.read_plan(conn, run_id, _stage_index(conn, run_id, marker, "read the plan of"))
    detail = (plan or {}).get("detail") or {}
    if marker["field"] not in detail:
        raise Unresolved(f"stage {marker['stage']!r} has not planned {marker['field']!r}")
    return detail[marker["field"]]


RESOLVERS = {"stage-clock": _stage_clock, "plan-detail": _plan_field,
             "scatter-settings": "planetgen.generation.run_plan:resolve_scatter_settings"}
"""dict: Each deferred parameter's name to `resolver(conn, run_id, marker)`, which gives its value (or raises `Unresolved`), or to
`"module:function"` naming it, for a resolver in a module that imports this one. A command that needs a value worked out when its
stage opens adds its resolver here. A marker that has `MERGE` set stands for several parameters at once: the resolver gives a dict
and the stage's parameters take it (PERF.212)."""

MERGE = "merge"
"""str: The key of a deferred parameter whose value is a dict of parameters, which join the stage's (the marker's own name is then
only a label)."""


def deferred(name, merge=False, **fields):
    """A deferred parameter (PERF.212): the resolver `name` of `RESOLVERS`, given `fields` (plain JSON) to work from. With `merge`
    it stands for the dict of parameters the resolver gives."""
    return {DEFERRED: name, **({MERGE: True} if merge else {}), **fields}


def cached(conn, run_id, name, compute):
    """
    The value `compute()` gave the first time a stage of the run asked for `name`, kept in the run record (PERF.212). A value read from
    the database when a stage opens would not be the same later: the stage may empty what it read (the scatter's own record), and a
    resolver runs again at the stage's end and when a stopped run is carried on. The first stage to open computes it, before its
    own cut, and the later ones, the conclude hooks and `finish_run` take what was kept.
    """
    field = f"deferred:{name}"
    kept = conn.hget(runrecord.run_key(run_id), field)
    if kept is not None:
        return json.loads(runrecord._s(kept))
    value = compute()
    conn.hsetnx(runrecord.run_key(run_id), field, json.dumps(value))
    return json.loads(runrecord._s(conn.hget(runrecord.run_key(run_id), field)))


def _resolver(name):
    """The function that resolves deferred parameter `name`."""
    found = RESOLVERS[name]
    if isinstance(found, str):
        module, function = found.split(":")
        found = getattr(importlib.import_module(module), function)
        RESOLVERS[name] = found
    return found


def scatter_settings_name(marker):
    """The name a `scatter-settings` marker's value is kept under in the run record (`cached`): its scatter's scope and tag, so the
    scatters of one run (a job holds several, PERF.203) keep theirs apart."""
    return marker["scope"] + marker.get("tag", "")


def resolve_params(conn, run_id, params, strict=True):
    """
    `params` with each deferred parameter (`opened_by`) replaced by its value as the run record has it now. With `strict` false a
    parameter that cannot be resolved yet stays as it is (`generation.finish_run` copies the steps of a run that stopped before
    some stage opened), and so does a `scatter-settings` parameter no stage has worked out yet: reading the database for a stage that
    has not opened would keep a value the stages before it may still change (a clear, a mass pass that stores the limit).

    Raises:
        Unresolved: A deferred parameter has no value and `strict` is true.
        RuntimeError: A resolver refuses (and `strict` is true).
    """
    out = {}
    for name, value in params.items():
        if is_deferred(value):
            if (not strict and value[DEFERRED] == "scatter-settings"
                    and conn.hget(runrecord.run_key(run_id), f"deferred:{scatter_settings_name(value)}") is None):
                out[name] = value
                continue
            try:
                found = _resolver(value[DEFERRED])(conn, run_id, value)
            except (Unresolved, RuntimeError):      # a RuntimeError is a resolver's refusal (the galaxy has no skeleton, say)
                if strict:
                    raise
                found = value
            if value.get(MERGE) and found is not value:
                out.update(found)
                continue
            value = found
        out[name] = value
    return out


FINISHED_BY = "finished_by"
"""str: The step parameter that marks a stage a run carries on from (PERF.182, `generation/finish_run.py`): the id of the earlier
run that finished it. The stage is not cut, prepared, run or concluded again: it opens and ends at once with no unit, and
carries the conclusion the earlier run stored, which the process following the run reads as it would a stage that just ended."""


def _carry_finished_stage(conn, run_id, index, step, now):
    """Opens and ends stage `index` at once as one the run before it finished (`FINISHED_BY`): a plan with no unit that says
    so, and the earlier run's conclusion (`runrecord.stored_conclusion`), if the command has a `conclude`."""
    earlier = step.params[FINISHED_BY]
    planrows.record_cut(conn, run_id, index, step.kind, [], 0.0, {"skip": f"finished by run {earlier}", FINISHED_BY: earlier})
    runrecord.set_stage_size(conn, run_id, index, 0, 0.0)
    runrecord.begin_stage(conn, run_id, index, now=now)
    runrecord.end_stage(conn, run_id, index, now=now)
    if commands.end_command(step.kind, planrows.CONCLUDE) is not None:
        stored = runrecord.stored_conclusion(conn, earlier, step.key)
        runrecord.set_conclusion(conn, run_id, index, stored if stored is not None else {})


def conclude_stage_job(conn, run_id, index, label=None):
    """
    The `conclude` job of stage `index` (OPS.218): the command's conclusion, then its row marked done in the ledger. A failure in the conclusion is the run's failure, said at once with the stage
    named (`label`, read from the run when not given) and raised (when RQ ran the units, the failure left to it read as a unit that failed after it was done, and the run waited for a stage
    nobody queued; RQ is gone, OPS.235).

    Returns:
        float: The seconds the conclusion took, which the stage's row counts.
    """
    try:
        took = conclude_stage(conn, run_id, index)
    except Exception as exc:
        runrecord.finish_run(conn, run_id, "failed", error=f"the end of stage {label if label is not None else stage_label(conn, run_id, index)} "
                                                           f"failed: {type(exc).__name__}: {exc}")
        raise
    planrows.mark_ended(conn, run_id, index, planrows.CONCLUDE)
    return took


def finish_stage_job(conn, run_id, index, concluded_seconds=0.0):
    """The `finish` job of stage `index` (OPS.218): the stage's statistics and row (`finish_stage`), then its ledger row marked done."""
    finish_stage(conn, run_id, index, concluded_seconds)
    planrows.mark_ended(conn, run_id, index, planrows.FINISH)


def conclude_and_finish_stage(conn, run_id, index, label=None):
    """Both end jobs of stage `index` in turn: the end of a stage that has no unit to carry it (`_conclude_empty_stage`)."""
    finish_stage_job(conn, run_id, index, conclude_stage_job(conn, run_id, index, label))


def _conclude_empty_stage(conn, run_id, index, label):
    """A stage whose cut gave no unit (a plan with no shells, say) has no last unit to conclude it, so whichever process cut it
    does: it ended as it began, its `conclude` runs, and its row is stored, as the unit that completes a stage would."""
    runrecord.end_stage(conn, run_id, index)
    conclude_and_finish_stage(conn, run_id, index, label)


def stage_label(conn, run_id, index):
    """The label stage `index` of the run was declared with, `None` past the last."""
    declared = runrecord.declared_stages(conn, run_id)
    return runrecord._s(declared[index]["label"]) if 0 <= index < len(declared) else None


def stop_line(run_id, stage_at, stage_count, exc, message, stopped):
    """OPS.163: the severity, text and fields of the line a generation run that stopped early logs. It says why and at which stage it stopped; a cancel (Ctrl+C,
    a SIGTERM) is a notice and not an error, the rule of `log.DELIBERATE_SIGNALS`."""
    where = "" if stage_at is None else f" at {logrecord.counting_text('Stage', stage_at + 1, stage_count)}"
    cause = "canceled" if stopped else type(exc).__name__
    reason = message if stopped else f"{cause}: {message}"
    fields = {"run_id": run_id, "cause": cause}
    if stage_at is not None:
        fields["stage"] = stage_at + 1
    return ("notice" if stopped else "error",
            f"Run {run_id} stopped{where}: {reason}. 'planetgen finish-run' carries it on from the first stage that did not finish.", fields)


def stage_name(conn, run_id, index):
    """What a message calls stage `index` (PERF.221): the label the page shows for it, not the internal number; the
    number only where the run record cannot say (a run already gone from Redis)."""
    try:
        label = stage_label(conn, run_id, index)
    except Exception as exc:  # noqa: BLE001 -- naming the stage must never hide the failure being reported
        log.swallowed("queue/wrapper", "stage_name", exc)
        label = None
    return label or str(index)


def _stage_step(conn, run_id, index):
    """`(declared, step)` of stage `index`: how the run declared it and the step the run record holds for it."""
    declared = runrecord.declared_stages(conn, run_id)[index]
    step = next(commands.Step.from_dict(item) for item in runrecord.read_steps(conn, run_id)
                if item["key"] == declared["key"])
    return declared, commands.Step(step.key, step.kind, step.label, resolve_params(conn, run_id, step.params))


def _stage_results(conn, run_id, index):
    """Every unit's result of stage `index`, in unit order."""
    return [json.loads(runrecord._s(raw)) for _unit, raw in sorted(
        conn.hgetall(runrecord.results_key(run_id, index)).items(), key=lambda pair: int(pair[0]))]


def conclude_stage(conn, run_id, index):
    """
    What the unit that completes stage `index` does first (PERF.172): the command's `conclude` end command (OPS.260), with the step's
    parameters, the stage's plan, every unit's result and the seconds the stage took. What it returns is stored
    with the stage, which then counts as concluded (`runrecord.set_conclusion`; the process that follows the run reads it, `runrecord.conclusion`). A command with no
    `conclude` records nothing. Unlike `finish_stage` a failure here is not swallowed: it is the stage's own work,
    so it fails the run.

    Returns:
        float: The seconds the hook took (0.0 for a command with none).
    """
    try:
        _declared, step = _stage_step(conn, run_id, index)
    except StopIteration:        # a run that holds no steps (it was started by hand) has no command to conclude
        return 0.0
    hook = commands.end_function(step.kind, planrows.CONCLUDE)
    if hook is None:
        return 0.0
    record = runrecord.text_hash(conn.hgetall(runrecord.stage_key(run_id, index)))
    plan = planrows.read_plan(conn, run_id, index)
    began = time.time()
    conclusion = hook(step.params, plan["detail"], _stage_results(conn, run_id, index),
                      max(float(record["ended"]) - float(record["started"]), 0.0)) or {}
    took = time.time() - began
    runrecord.set_conclusion(conn, run_id, index, conclusion)
    return took


def finish_stage(conn, run_id, index, concluded_seconds=0.0):
    """
    What the unit that completes stage `index` does before the run moves on (PERF.106): the command's `finish`
    records its units' speeds and gives the stage's metrics (its end command, `commands.END_COMMANDS`), and the stage's row
    (`runrecord.Stage.row`) is stored in `generation_stage_runs` with the seconds from the stage's start to its last
    unit's end, and those the command's `conclude` took (`concluded_seconds`). A stage whose expansion said it had
    nothing to do (`detail["skip"]`, the reason) is stored as skipped. Statistics are a nicety: a failure here is
    logged and the run goes on.
    """
    from planetgen.generation import stages
    try:
        declared, step = _stage_step(conn, run_id, index)
        record = runrecord.text_hash(conn.hgetall(runrecord.stage_key(run_id, index)))
        _log_long_unit(conn, run_id, index, step, declared, float(record.get("longest_unit") or 0.0))
        _log_peak_memory(conn, run_id, index, step, declared, float(record.get("peak_mb") or 0.0))
        seconds = max(float(record["ended"]) - float(record["started"]), 0.0) + concluded_seconds
        hook = commands.end_function(step.kind, planrows.FINISH)
        plan = planrows.read_plan(conn, run_id, index)
        results = _stage_results(conn, run_id, index)
        # OPS.123: the speeds and the row's counts are what the units report, written here, not a hook of each command
        stages.record_unit_samples(_mysql_config(step.params["database"]), step.params.get("workers", 1), results)
        metrics = stages.stage_row_metrics(plan["detail"], results)
        if hook is not None:
            metrics = {**metrics, **(hook(step.params, plan["detail"], results, seconds) or {})}
        if declared.get("row"):
            skipped = (plan["detail"] or {}).get("skip")
            if not skipped and float(record.get("carried_cost") or 0.0):
                # OPS.387: a stage that carried units over from an earlier run took the time of the work left, not a whole stage's: its row says so and is no sample of the stage's time
                skipped = f"{int(float(record['carried']))} of its {int(float(record['units']))} units were done by the run it carries on from"
            if skipped:
                stages.write_skipped_row(_mysql_config(step.params["database"]), declared["key"], declared["row"],
                                         skipped)
            else:
                stages.write_queued_row(_mysql_config(step.params["database"]), declared["key"], declared["row"],
                                        seconds, metrics)
    except Exception as exc:  # noqa: BLE001 -- statistics are a nicety, never a reason to fail a run
        from planetgen.util import log
        log.debug(f"Stage statistics: not recorded ({exc}).")


def _log_long_unit(conn, run_id, index, step, declared, longest):
    """
    PERF.155: writes a warning to the run's log when the longest unit of the stage that just ended ran longer than
    `queue.unit_ceiling_seconds`, naming the stage, the unit's seconds and how many units the stage was cut into. A
    command that is one unit by nature (`CommandSpec.one_unit`) is not held to the ceiling.
    """
    ceiling = get_settings().queue.unit_ceiling_seconds
    if commands.spec(step.kind).one_unit or longest <= ceiling:
        return
    runrecord.log(conn, run_id, f"stage {declared['label']}: its longest unit ran {format_duration_seconds(longest)}, over the "
                  f"{format_duration_seconds(ceiling)} unit ceiling; the stage was cut into {declared.get('units', 1):,} units",
                  level="warning", kind="unit.long", stage=index)


def _log_peak_memory(conn, run_id, index, step, declared, peak_mb):
    """
    PERF.226: writes the most memory one worker of the stage that just ended held to the run's log, beside the figure the stage's
    workers are sized by (`workers.stage_worker_mb`: the job profile's claim once this machine has history, OPS.250, else `workers.STAGE_WORKER_MEMORY_MB`), so the next growth shows before it kills a run; a warning when it is
    over the figure (then the cap lets too many workers run). A stage that is one worker by nature says so.
    """
    if not peak_mb:
        return
    figure = workers.stage_worker_mb(step.kind, conn, run_id)
    typed = workers.STAGE_WORKER_MEMORY_MB.get(step.kind)
    text = f"stage {declared['label']}: the largest worker held {format_megabytes(peak_mb)}"
    if figure is None:
        text += " (one worker by nature, so there is nothing to size)"
    elif peak_mb > figure:
        text += (f", over the {format_megabytes(figure)} its workers are sized by (the job profile's figure; the profile follows it from the next run)" if figure != typed
                 else f", over the {format_megabytes(figure)} its workers are sized by (workers.STAGE_WORKER_MEMORY_MB); raise the figure")
    else:
        text += f" of the {format_megabytes(figure)} its workers are sized by"
    runrecord.log(conn, run_id, text, level="warning" if figure is not None and peak_mb > figure else "info", kind="stage.memory",
                  stage=index, peak_mb=round(peak_mb))


def _mysql_config(named):
    """The `MySQLConfig` a step's `database` parameters name (`database_args`); the password is this process's
    settings'."""
    from planetgen.db import store
    return store.MySQLConfig.from_args(named)


def expected_seconds(step, row):
    """
    How long earlier runs took this step's stage with the settings it runs with (`generation.stats.stage_seconds`,
    PERF.56), or `None` when none is recorded, statistics are off (`row` is `None`) or the database cannot be read.
    The stage's ETA starts from it. No time limit of a unit is worked out from it (`units.unit_timeout`, OPS.140).
    """
    if row is None:
        return None
    try:
        from planetgen.db import store
        from planetgen.generation import stats
        conn = store.get_control_connection(store.control_mysql_config(_mysql_config(step.params["database"])))
        try:
            return stats.stage_seconds(conn, step.key, row["settings"])
        finally:
            conn.close()
    except Exception as exc:  # noqa: BLE001 -- a time that cannot be read is a stage with none recorded
        log.swallowed("queue/wrapper", "expected_seconds", exc)
        return None


def advance(conn, run_id, index):
    """
    Queues stage `index` of the run, and each stage after it that has no units to wait for, or finishes the run
    when the last stage is one of them. Called by the job that opens the stage (`units.run_opening_on`, which the end of the stage before queued:
    the barrier), and by the starter for the first. A run that is no longer running (canceling, canceled, failed) queues nothing.
    """
    if runrecord.run_state(conn, run_id) != "running":
        return
    count = len(runrecord.declared_stages(conn, run_id))
    while index < count:
        if _expand(conn, run_id, index):
            return
        for role in planrows.END_ROLES:         # OPS.238: a stage with no unit to wait for ends where it opened: its rows say so, as a stage a unit completed does
            planrows.mark_ended(conn, run_id, index, role)
        index += 1
    runrecord.finish_run(conn, run_id, "done")


def _await_plan(conn, run_id, index, ensure, clock=time.monotonic, sleep=time.sleep, on_debug=None, touch=True):
    """Stage `index`'s plan once its stage has been expanded (by the job that opens it, `units.run_opening_on`; by the starter for the first stage)."""
    return _await(conn, run_id, index, planrows.read_plan, "queued", ensure, clock, sleep, on_debug, touch,
                  what=f"the plan of stage {index + 1}")


def _await_conclusion(conn, run_id, index, ensure, clock=time.monotonic, sleep=time.sleep, on_debug=None, touch=True):
    """What stage `index`'s conclusion found (`conclude_stage`), once the unit that completed the stage has made it."""
    return _await(conn, run_id, index, runrecord.conclusion, "concluded", ensure, clock, sleep, on_debug, touch, what=f"the conclusion of stage {index + 1}")


def _await(conn, run_id, index, read, verb, ensure, clock, sleep, on_debug, touch, what=None):
    """
    Polls `read(conn, run_id, index)` every `units.POLL_SECONDS` until it answers, touching the run's record (`touch`) and
    calling `on_debug` each time; `RunStopped` ("the run <state> before stage <index> was <verb>") once the run is no
    longer live. Every `units.ENSURE_SECONDS` it calls `ensure` (the caller's pump: `supervisor_pump` makes sure a supervisor is alive), also while a stage is being opened: the opening
    is a process the supervisor forked, so a supervisor that is gone leaves it, and the mark it set, behind, and nothing else would ever ask for one (a run waited 6 hours for the plan of a stage
    whose opening died with its supervisor). Every `runstore.WAIT_LINE_SECONDS` it says what it waits on (`what`, and what the ledger's rows say of the wait, `runstore.wait_line`):
    the wait used to be silent for as long as it lasted (OPS.324).
    """
    last_ensure = float("-inf")
    started = last_said = clock()
    while True:
        if touch:
            runrecord.touch(conn, run_id)
        if on_debug is not None:
            on_debug()
        found = read(conn, run_id, index)
        if found is not None:
            return found
        state = runrecord.run_state(conn, run_id)
        if state not in runrecord.LIVE_STATES:
            error = runrecord._s(conn.hget(runrecord.run_key(run_id), "error"))
            raise units.RunStopped(error or f"the run {state} before stage {index} was {verb}")
        if ensure is not None and clock() - last_ensure >= units.ENSURE_SECONDS:
            last_ensure = clock()
            ensure()
        if what and clock() - last_said >= runstore.WAIT_LINE_SECONDS:
            last_said = clock()
            log.normal(runstore.wait_line(conn, run_id, what, last_said - started))
        sleep(units.POLL_SECONDS)


def follow(run_id, on_plan, on_result, on_progress=None, url=None, on_stage_done=None, on_step=None):
    """
    Follows a run this process did not start, from the run record alone (PERF.235): the steps are read from the record, and for each
    stage it waits for the plan, tells the caller (`on_plan(index, plan)`), and follows the units' results (`on_result(index, unit,
    result)`, and `on_progress(index, unit, done, estimate)` for the units still working) to the end, the results already stored first. It starts no run and queues nothing (it asks for a supervisor, as every follower does: `supervisor_pump`, OPS.293) and does not say the run is alive (the process
    that started it does), so it can be started and stopped at any time without changing the run.

    Returns:
        list[commands.Step]: The run's steps.

    Raises:
        redisqueue.Unavailable: No Redis server answers.
        units.RunStopped: A unit failed or the run was canceled before the end.
    """
    url = url or redisqueue.redis_url()
    conn = redisqueue.connect(url)
    try:
        conn.ping()
    except Exception as exc:  # noqa: BLE001 -- any connection failure
        raise redisqueue.Unavailable(f"no Redis server answers at {secrets_mask.mask_text(url)} (config.json's redis.url): {exc}") from exc
    ensure = pump if pump is not None else supervisor_pump(conn, url)
    steps = [commands.Step.from_dict(item) for item in runrecord.read_steps(conn, run_id)]
    for index in range(len(steps)):
        plan = _await_plan(conn, run_id, index, ensure, touch=False)
        on_plan(index, plan)
        if plan["units"]:
            units.follow_stage(conn, run_id, index, plan["units"], lambda unit, result, index=index: on_result(index, unit, result),
                               None if on_progress is None else
                               (lambda unit, done, estimate, index=index: on_progress(index, unit, done, estimate)),
                               ensure, touch=False,
                               on_step=None if on_step is None else (lambda step, index=index: on_step(index, step)))
        conclusion = None
        if commands.end_command(steps[index].kind, planrows.CONCLUDE) is not None:
            conclusion = _await_conclusion(conn, run_id, index, ensure, touch=False)
        if on_stage_done is not None:
            on_stage_done(index, conclusion)
    return steps


def queue_of(kind):
    """The name of the lane of a run of `kind` (PERF.150, PERF.245): `redisqueue.BULK_QUEUE` for a `GENERATION` run, `redisqueue.CHECK_QUEUE`
    for a `CHECK` run and `redisqueue.MAINTENANCE_QUEUE` for a `MAINTENANCE` run (the cache warm-up). No job is queued on them since RQ went
    (OPS.235): the name is what the trace line of `run` says the run is on."""
    if kind == runrecord.GENERATION:
        return redisqueue.BULK_QUEUE
    return redisqueue.CHECK_QUEUE if kind == runrecord.CHECK else redisqueue.MAINTENANCE_QUEUE


def waiting_text(holder, position):
    """What a run waiting for the machine says (PERF.153; PERF.147's bar uses the same words)."""
    return f"Waiting at position {position} for run {holder}"


def report_wait_for(conn, holder, position):
    """`report_wait`, and under it who holds the machine (`runrecord.busy_message`: title, start, process), saying so
    when the holder is a run this very job started, so a wait on a stale blocker can be told from a real queue."""
    report_wait(holder, position)
    if holder is None:
        return
    log.normal(runrecord.busy_message(conn, holder))
    job = os.environ.get(JOB_ENV)
    if job and runrecord._s(conn.hget(runrecord.run_key(holder), "job")) == job:
        log.normal(f"Run {holder} belongs to this same job: it is not another job's run.")


def report_wait(holder, position):
    """
    `runline.start_when_free`'s `on_wait`: shows that this run waits, where its bar is read (the Generate page's
    progress file) and where its job is (the light job's record, which `api_jobs.status` reports as `waiting`), and
    says so in the log. `holder` `None` clears it.
    """
    if holder is not None:
        log.normal(waiting_text(holder, position))
        progress_file.report(0, None, description=waiting_text(holder, position), force=True)
    try:
        from planetgen.queue import lightjobs
        lightjobs.report_waiting(None if holder is None else {"run": holder, "position": position, "text": waiting_text(holder, position)})
    except Exception as exc:  # noqa: BLE001 -- showing the wait is a nicety, never a reason to fail the run
        log.swallowed("queue/wrapper", "report_wait", exc)


pump = None
"""callable | None: What the follower calls every `units.ENSURE_SECONDS` while it waits for a stage (OPS.235: it was `stage_ensure`, which asked for RQ workers; the supervisor's launcher forks each unit now, so nothing is asked in production). The test harness (`tests/inline_queue.py`) sets it to hand out the ready rows in the test's own process."""


def ask_supervisor(conn, url):
    """Makes sure a supervisor is there to start the run that was asked for (OPS.211); the test suite replaces it with one turn of `supervisor.RunStarts`."""
    supervisor.ensure_started(conn, url)


SUPERVISOR_WAIT_SECONDS = 60.0
"""float: How long a follower waits for a supervisor to be alive after it asked for one (OPS.293) before it stops with the reason. A supervisor takes seconds to start; a minute without one means it cannot start."""


def supervisor_pump(conn, url, clock=time.monotonic):
    """
    What a follower calls every `units.ENSURE_SECONDS` while it waits for a stage (OPS.293): asks for a supervisor (`ask_supervisor`, one Redis read when one is alive), and when none is alive
    `SUPERVISOR_WAIT_SECONDS` after the first look, raises `units.RunStopped` naming why none could be started. Before this a follower waited on units that no supervisor would hand out, with no word:
    the supervisor exits when idle, and `check-db` against a finished run stood for 15 minutes.
    """
    since = []

    def pump():
        """Asks for a supervisor; raises `units.RunStopped` once none has been alive for `SUPERVISOR_WAIT_SECONDS` since this first found none."""
        ask_supervisor(conn, url)
        if supervisor.is_alive(conn):
            since.clear()
            return
        if not since:
            since.append(clock())
            return
        waited = clock() - since[0]
        if waited >= SUPERVISOR_WAIT_SECONDS:
            why = supervisor.last_failure() or "another process holds the claim to start one and none came up"
            raise units.RunStopped(f"no supervisor has been alive for {format_duration_seconds(waited)} and none could be started ({why}); start one with `python -m planetgen.cli.supervisor`, then run the command again")
    return pump


def run(title, steps, on_plan, on_result, on_progress=None, workers_count=None, who=None, database=None, argv=None,
        seed=None, listing=None, url=None, kind=runrecord.GENERATION, rows=None, on_stage_done=None, galaxy_seed=None,
        build=None, finishes=None, on_step=None, galaxy_of=None, starter_only=False):
    """
    Runs the queued `steps` as one run: starts the run record (the machine is busy for it), queues the first stage,
    sets the run's `--workers` count (`workers_count`, the most jobs of a stage that run at once) and follows each stage to
    its end. The run ends in Redis as `done`, or `failed` or `canceled` if this process stops on an error or an
    interrupt first.

    The run itself is started by the supervisor (OPS.211): this process leaves the ask in Redis (`runline.start_when_free`, in the line for the machine when another run holds it) and
    follows the run the supervisor started. It then writes the whole run as rows of the job ledger (`planrows.record_plan`, OPS.238) and cuts the first stage (`advance`); each later stage is
    cut by the job the end of the stage before it queues (`units.enqueue_open`).

    Args:
        steps (list[commands.Step]): The steps to queue, in order, parameters complete (`database` in them).
        on_plan (callable): `on_plan(index, plan)` when stage `index` has been queued, before its results arrive:
            `plan` is `{"kind", "units", "cost", "detail"}`, `detail` the command's JSON summary of the stage.
        on_result (callable): `on_result(index, unit, result)`, once for each unit as it finishes.
        on_progress (callable, optional): `on_progress(index, unit, done, estimate)` for the units still working.
        on_step (callable, optional): `on_step(index, step)` at every poll of stage `index` with its second-level count (`{"name", "done", "total"}`, or `None` where no unit is in one: OPS.192).
        listing (list[commands.Step], optional): Every step of the run, inline ones too, as the wrapper's list
            (`steps_for`); stored in the run record. Default: `steps`.
        on_stage_done (callable, optional): `on_stage_done(index, conclusion)` when every unit of stage `index` is done
            and its command's `conclude` has run (`conclusion` is what it returned, `None` for a command with none).
        galaxy_seed (str, optional): The galaxy's seed as hex and `build` the code's version key, recorded with the run
            so a later `Finish run` can tell the galaxy and the code are still the ones it was started on (PERF.182);
            `finishes` is the id of the run this one carries on from.
        starter_only (bool): Whether only this process uses what the run makes (a command that prints a system to its output): the supervisor ends the run if this process is gone, where it carries on any
            other (TEST.930, `runrecord.start_run`).
        galaxy_of (callable, optional): `galaxy_of()` is the stored galaxy's seed as hex, `None` while none is planned. For a run that began on an empty database (its first stage plans the galaxy, so `galaxy_seed` was `None`): after each stage it is asked until it answers, and the answer is recorded with the run (`runrecord.set_galaxy_seed`), so `planetgen finish-run` can carry the run on from a later stage (OPS.284).
        rows (dict, optional): `{stage key: row}`, the `generation_stage_runs` row the unit that completes each stage
            writes (`generation.stages.hand_over_open_stage`, `stages.row_for`); a stage with none stores no row.
        kind (str): `runrecord.GENERATION` for a run that changes the galaxy (it owns the machine and shows the
            visitors' banner) or `runrecord.MAINTENANCE` for one that only keeps the site in order, such as the
            cache warm-up (PERF.127).

    Returns:
        str: The run id.

    Raises:
        redisqueue.Unavailable: No Redis server answers.
        runline.LineFull: The waiting list holds `queue.max_waiting` entries already; the message names them.
        runrecord.Busy: Another run of that kind is running. A `GENERATION` run joins the waiting list (PERF.154) and
            waits for it up to `queue.wait_minutes`, then fails with the run named; a `MAINTENANCE` or `CHECK` run does
            not wait.
        units.RunStopped: A unit failed or the run was canceled.
    """
    url = url or redisqueue.redis_url()
    conn = redisqueue.connect(url)
    try:
        conn.ping()
    except Exception as exc:  # noqa: BLE001 -- any connection failure
        raise redisqueue.Unavailable(f"no Redis server answers at {secrets_mask.mask_text(url)} (config.json's redis.url); "
                                     f"start Redis to run this: {exc}") from exc
    by_key = {step.key: step for step in steps}
    recorded = [by_key.get(step.key, step) for step in (listing or steps)]
    times = stagetimes.lookup(conn, [step.key for step in steps])
    place = {step.key: number for number, step in enumerate(recorded, 1)}      # the stage's place in the command's whole list, the inline stages too: every page and line numbers by it
    stages = [runrecord.Stage(step.key, step.label, number=place.get(step.key, 0), of=len(recorded), workers=workers_count or 1, cap=workers_count,
                              expected_seconds=(expected_seconds(step, (rows or {}).get(step.key))
                                                or times.get(step.key, {}).get("seconds")),
                              worker_rate=times.get(step.key, {}).get("worker_rate"),
                              unit_seconds=profiletime.unit_seconds(conn, step.kind),        # OPS.159
                              item_seconds=profiletime.item_seconds(conn, step.kind),        # OPS.424: the unit's time scales with its size
                              row=(rows or {}).get(step.key)) for step in steps]
    debug = (log.areas_spec() or "all") if log.console_debug() else ""     # a debug run: the workers relay their lines
    start = dict(           # OPS.211: what the supervisor starts the run with; this process follows the run it starts
        title=title, stages=[asdict(stage) for stage in stages], who=who, database=database, argv=argv, seed=seed,
        steps=[step.as_dict() for step in recorded], kind=kind, disregard_missing_data=fetch.disregarding_missing_data(), debug=debug,
        job=os.environ.get(JOB_ENV) or None, galaxy_seed=galaxy_seed, build=build, finishes=finishes, owner=runrecord.this_process(),
        starter_only=starter_only)
    wait_seconds = get_settings().queue.wait_minutes * 60 if kind == runrecord.GENERATION else 0
    run_id = runline.start_when_free(conn, start, wait_seconds, lambda: ask_supervisor(conn, url), kind=kind,
                                     on_wait=lambda holder, position: report_wait_for(conn, holder, position),
                                     title=title, who=who, database=database,
                                     admitted=bool(os.environ.get(JOB_ENV)), nested_guard=kind == runrecord.GENERATION)
    if finishes:
        _end_held(conn, finishes)
    beat = runrecord.Heartbeat(conn, run_id)        # the run is followed from here to the end, whatever this process is busy with
    relay = events = None
    stage_at = None
    try:
        beat.start()
        # ADM.136: everything after the machine is taken is inside the try, so a failure of the set-up ends the run instead of leaving it
        # for a process that no longer follows it (a worker that lives on holds the machine for ever)
        relay = log.RelayReader(conn, runrecord.debug_key(run_id)) if debug else None
        on_debug = relay.drain if relay else None
        log.trace(f"run {run_id} ({title}) started: {len(steps)} stage(s) on the {queue_of(kind)} queue, "
                  f"{workers_count or 'the default number of'} worker(s), kind {kind}, database {database}"
                  + (f", debug areas {debug}" if debug else ""), area="queue")
        events = runrecord.event_handler(conn, run_id)       # what this process logs is the run's live log (PERF.99)
        log.attach(events)
        for key, lacking in planrows.record_plan(conn, run_id, steps).items():       # OPS.238: the whole run as rows before its first stage opens
            log.warning(f"Stage {key} needs {', '.join(lacking)}, which no earlier stage of this run makes and no finished stage of this galaxy's rows says exists; it may find it stored.")
        advance(conn, run_id, 0)
        for index in range(len(steps)):
            stage_at = index
            ensure = pump if pump is not None else supervisor_pump(conn, url)
            plan = _await_plan(conn, run_id, index, ensure, on_debug=on_debug)
            log.trace(f"run {run_id}: stage {index} ({steps[index].label}) queued as {plan['units']} unit(s) of total "
                      f"cost {plan['cost']}", area="queue")
            on_plan(index, plan)
            conclusion = None
            if plan["units"]:
                units.follow_stage(
                    conn, run_id, index, plan["units"], lambda unit, result, index=index: on_result(index, unit, result),
                    None if on_progress is None else
                    (lambda unit, done, estimate, index=index: on_progress(index, unit, done, estimate)),
                    ensure, on_debug=on_debug,
                    on_step=None if on_step is None else (lambda step, index=index: on_step(index, step)))
            if commands.end_command(steps[index].kind, planrows.CONCLUDE) is not None:
                conclusion = _await_conclusion(conn, run_id, index, ensure, on_debug=on_debug)
            if on_stage_done is not None:
                on_stage_done(index, conclusion)
            if galaxy_of is not None and not galaxy_seed:
                galaxy_seed = galaxy_of()
                if galaxy_seed:
                    runrecord.set_galaxy_seed(conn, run_id, galaxy_seed)
        runrecord.finish_run(conn, run_id, "done")      # a stage of no units has no last unit to do it
        log.trace(f"run {run_id} finished: done", area="queue")
        if relay:
            relay.finish()
    except BaseException as exc:
        stopped = isinstance(exc, KeyboardInterrupt) or (       # Ctrl+C, or a SIGTERM (`cli.generate._exit_on_sigterm`)
            isinstance(exc, SystemExit) and isinstance(exc.code, int) and exc.code >= 128)
        full = isinstance(exc, redis.exceptions.OutOfMemoryError)
        message = (f"Redis is full (used memory is over its maxmemory, {exc}); the run stopped. Raise maxmemory "
                   f"in the Redis configuration or flush the page cache, then run again.") if full else \
            (str(exc) or type(exc).__name__)
        try:
            runrecord.finish_run(conn, run_id, "canceled" if stopped else "failed", error=message)
        except redis.exceptions.RedisError:
            pass        # a full Redis refuses this write too; the original error is the one to show
        log.trace(f"run {run_id} finished: {'canceled' if stopped else 'failed'} ({message})", area="queue")
        if galaxy_seed and kind == runrecord.GENERATION:
            severity, line, fields = stop_line(run_id, stage_at, len(steps), exc, message, stopped)
            log.get("queue").log(severity, line, **fields)
        if relay:
            relay.finish()
        if full:
            raise RuntimeError(message) from None
        raise
    finally:
        beat.stop()
        if events is not None:
            log.detach(events)
        from planetgen.queue import runcontrol      # it imports this file
        runcontrol.write_log(conn, run_id)
    return run_id
