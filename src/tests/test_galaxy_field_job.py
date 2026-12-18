# tests/test_galaxy_field_job.py

"""
PERF.225: the galaxy's cluster field is built ahead by a queued job, in small resumable parts, and kept as a file in the
state folder (`galaxy/field_job.py`); the web side only reads it.

Held here: the field made from parts is the field made whole; a part is a file written by a rename and a part that is there is
kept; a run that stopped is carried on; a file that cannot be trusted is not read (and a pickle cannot run anything); the
signature moves with the rows and the code; the store reads the file and a visitor is refused (fast) when a big galaxy has none;
the job is on the queue as the first thing of the warm-up's opening phase and runs end to end on a database.
"""

import dataclasses
import json
import os
import pickle
import types

import pytest

from planetgen.admin import cachebuild
from planetgen.db import store
from planetgen.galaxy import component_field, field_job
from planetgen.queue import commands

from tests.test_component_field import E1, EDGE, _cluster


@pytest.fixture(autouse=True)
def state_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("PLANETGEN_STATE_DIR", str(tmp_path))
    monkeypatch.setattr(field_job, "PART_AGES", 4)
    return tmp_path


def _many(count=11):
    """`count` clusters, each of an age of its own, so that the parts of 4 ages come to three."""
    return tuple(dataclasses.replace(_cluster(2.0e5 + 1.0e3 * i, 5.0 + 0.1 * i, 5, name=f"C{i}", center=(40.0 * i, 0.0, 0.0)),
                                     age_gy=1.0 + 0.37 * i) for i in range(count))


KEY = ("db", 11, 1, 11, 2.2e6, EDGE, E1)


def _compute_part(sig, index, ages):
    """What a unit of the stage does for a part (`pieces_field`, `do_field`, `gather_field`), without a database: works out the means of `ages` and writes the part, unless it is there."""
    if field_job._read_part(sig, index, ages) is not None:
        return {"index": index, "ages": len(ages), "built": 0}
    field_job.write_part(sig, index, ages, [field_job.do_field({}, age, None)["mean"] for age in ages])
    return {"index": index, "ages": len(ages), "built": 1}


def _make_parts(sig, found):
    ages = field_job.distinct_ages(c.age_gy for c in found)
    return ages, [_compute_part(sig, i, field_job.part_ages(ages, i)) for i in range(field_job.part_count(ages))]


def _same_field(a, b):
    points = [(0.0, 0.0, 0.0), (40.0, 3.0, 1.0), (200.0, 0.0, 0.0), (5000.0, 1.0, 1.0)]
    return (len(a) == len(b) and a.names == b.names and a.shares == b.shares
            and all(a.densities(p) == b.densities(p) for p in points)
            and a._central.tolist() == b._central.tolist() and a._density_reach.tolist() == b._density_reach.tolist())


# --- The parts and the file --------------------------------------------------------------------------------------------------------

def test_the_field_made_from_parts_is_the_field_made_whole():
    found = _many()
    sig = field_job.signature(KEY)
    ages, done = _make_parts(sig, found)
    assert [d["built"] for d in done] == [1, 1, 1] and sum(d["ages"] for d in done) == len(ages) == 11
    made = field_job.assemble(sig, found, EDGE, E1)
    assert _same_field(made, component_field.ComponentField(found, EDGE, E1))
    assert _same_field(field_job.read(sig), made)


def test_the_parts_cover_every_age_once_in_order():
    ages = list(range(1, 12))
    parts = [field_job.part_ages(ages, i) for i in range(field_job.part_count(ages))]
    assert [x for part in parts for x in part] == ages and all(0 < len(part) <= field_job.PART_AGES for part in parts)
    assert field_job.part_count([]) == 1


def test_a_part_is_a_file_and_one_that_is_there_is_kept(state_folder):
    found = _many()
    sig = field_job.signature(KEY)
    ages = field_job.distinct_ages(c.age_gy for c in found)
    first = _compute_part(sig, 0, field_job.part_ages(ages, 0))
    path = field_job.part_path(sig, 0)
    stamp = os.stat(path).st_mtime_ns
    again = _compute_part(sig, 0, field_job.part_ages(ages, 0))
    assert first["built"] == 1 and again["built"] == 0 and os.stat(path).st_mtime_ns == stamp
    assert not [name for name in os.listdir(os.path.dirname(path)) if name.endswith(".tmp")]
    assert json.load(open(path))["ages"] == field_job.part_ages(ages, 0)


def test_a_run_that_stopped_is_carried_on_not_started_again():
    found = _many()
    sig = field_job.signature(KEY)
    ages = field_job.distinct_ages(c.age_gy for c in found)
    _compute_part(sig, 0, field_job.part_ages(ages, 0))
    with pytest.raises(field_job.PartsMissing):
        field_job.assemble(sig, found, EDGE, E1)
    assert not field_job.is_published(sig)
    rest = [_compute_part(sig, i, field_job.part_ages(ages, i)) for i in (1, 2)]
    assert [d["built"] for d in rest] == [1, 1]
    assert field_job.assemble(sig, found, EDGE, E1) is not None and field_job.is_published(sig)


def test_a_part_for_other_ages_or_cut_short_is_worked_out_again():
    found = _many()
    sig = field_job.signature(KEY)
    ages = field_job.distinct_ages(c.age_gy for c in found)
    _compute_part(sig, 0, field_job.part_ages(ages, 0))
    path = field_job.part_path(sig, 0)
    with open(path, "w") as handle:
        handle.write('{"ages": [9.9], "means": [1.0]')                   # cut short
    assert _compute_part(sig, 0, field_job.part_ages(ages, 0))["built"] == 1
    other = field_job.part_ages(ages, 0)[:-1] + [123.0]
    assert _compute_part(sig, 0, other)["built"] == 1            # the ages changed under it


def test_publishing_removes_the_parts_and_keeps_the_newest_two_fields(state_folder):
    found = _many()
    sigs = []
    for n in range(3):
        key = ("db", 11 + n, 1, 11, 2.2e6, EDGE, E1)
        sigs.append(field_job.signature(key))
        _make_parts(sigs[-1], found)
        field_job.assemble(sigs[-1], found, EDGE, E1)
        os.utime(field_job.field_path(sigs[-1]), (1000 + n, 1000 + n))
    names = sorted(os.listdir(field_job.folder()))
    assert names == sorted(f"{s}.field" for s in sigs[1:])
    assert not any(name.endswith(".parts") for name in names)


# --- A file that cannot be trusted --------------------------------------------------------------------------------------------------

def test_a_missing_foreign_or_cut_short_file_is_not_a_field():
    found = _many()
    sig = field_job.signature(KEY)
    assert field_job.read(sig) is None and not field_job.is_published(sig)
    _make_parts(sig, found)
    field_job.assemble(sig, found, EDGE, E1)
    path = field_job.field_path(sig)
    blob = open(path, "rb").read()
    other = field_job.signature(("db", 12, 1, 12, 1.0, EDGE, E1))
    os.makedirs(field_job.folder(), exist_ok=True)
    open(field_job.field_path(other), "wb").write(blob)                      # a file named for another field
    assert field_job.read(other) is None
    open(path, "wb").write(blob[:len(blob) // 2])                            # cut short
    assert field_job.read(sig) is None
    open(path, "wb").write(b"not a header\n" + blob)
    assert field_job.read(sig) is None


def test_a_pickle_that_names_anything_else_runs_nothing(state_folder):
    marker = state_folder / "ran"

    class Evil:
        def __reduce__(self):
            return (os.system, (f"touch {marker}",))

    sig = field_job.signature(KEY)
    os.makedirs(field_job.folder(), exist_ok=True)
    with open(field_job.field_path(sig), "wb") as handle:
        handle.write(field_job._header(sig, 1) + pickle.dumps(Evil()))
    assert field_job.read(sig) is None and not marker.exists()


def test_the_signature_moves_with_the_rows_and_the_code(monkeypatch):
    assert field_job.signature(KEY) == field_job.signature(tuple(KEY))
    assert field_job.signature(KEY) != field_job.signature(KEY[:-1] + (E1 + 0.1,))
    assert field_job.signature(KEY) != field_job.signature(("db", 12) + KEY[2:])
    before = field_job.signature(KEY)
    monkeypatch.setattr(field_job, "code_version", lambda: "another release")
    assert field_job.signature(KEY) != before and len(before) == 32


def test_the_code_version_reads_the_source_of_every_module_that_decides_the_numbers():
    field_job.code_version.cache_clear()
    assert len(field_job.code_version()) == 64
    assert all(__import__("importlib").import_module(name).__file__ for name in field_job.SOURCES)


_TRACE = """
import json, os, sys
import planetgen
from planetgen.galaxy import component_field, components
from planetgen.generation import system_mass

package = os.path.dirname(planetgen.__file__)
system_mass._stored_means = lambda: {}        # every mean worked out, as the parts of the stage do on a new release


def component(kind, profile, age, fe_h, mass, half, reach, **extra):
    return components.Component(kind=kind, name=kind, source="generated", center_pc=(100.0 * age, 0.0, 0.0),
                                velocity_kms=(0.0, 0.0, 0.0), epoch_unix=0.0, mass_solar=mass, half_mass_radius_pc=half,
                                profile=profile, age_gy=age, metallicity_fe_h=fe_h, seed=1, tidal_radius_pc=reach, **extra)


ran = set()


def calls(frame, event, arg):
    if event == "call" and frame.f_code.co_filename.startswith(package + os.sep):
        ran.add(os.path.relpath(frame.f_code.co_filename, package))


found = (component("cluster", "king", 11.0, -1.5, 2.0e5, 5.0, 40.0, king_w0=5),
         component("cluster", "plummer", 0.1, 0.0, 2.0e3, 3.0, 30.0),
         component("satellite", "exponential", 6.0, -0.8, 2.0e8, 900.0, 9000.0))
sys.setprofile(calls)
for age in (1.0e-4, 0.001, 0.01, 0.1, 0.5, 1.0, 3.0, 8.0, 12.0, 13.5):
    system_mass.mean_system_mass_at_age_solar(age)
component_field.ComponentField(found, 4.0, 6.3)
sys.setprofile(None)
print(json.dumps(sorted(ran)))
"""
"""str: Run in a fresh process, so nothing is cached: works out the mean system mass over the ages a galaxy's clusters span
and a field of each kind of component (a globular cluster, a young open cluster, a satellite), and prints every file of the
package whose code ran, relative to the package."""


def test_the_signature_hashes_every_module_the_fields_numbers_run_through():
    """GEN.2053: a module that the means or the field run through and the signature does not hash could change the numbers and
    keep the file's name (a change to the white dwarf masses of `physics/remnant_mass.py` did), and the site and every
    generation run went on reading the field of the old code."""
    import subprocess
    import sys
    source_folder = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = subprocess.run([sys.executable, "-c", _TRACE], capture_output=True, text=True, check=True, cwd=source_folder)
    ran = set(json.loads(out.stdout.strip().splitlines()[-1]))
    hashed = {name.removeprefix("planetgen.").replace(".", "/") + ".py" for name in field_job.SOURCES}
    assert ran - hashed == set(), "add these to galaxy.field_job.SOURCES: the signature must follow every module the numbers run"
    assert {"generation/system_mass.py", "physics/remnant_mass.py", "physics/king.py", "galaxy/component_field.py"} <= ran


# --- The store reads the file --------------------------------------------------------------------------------------------------------

class _Answer:
    def __init__(self, row):
        self.row = row

    def fetchone(self):
        return self.row


def _conn(count):
    row = {"db": "d", "n": count, "first_id": 1, "last_id": count, "mass": 1.0e6}

    class Conn:
        def execute(self, sql, params=()):
            return _Answer({"1": 1} if "information_schema" in sql else dict(row))

    return Conn()


@pytest.fixture
def no_memory(monkeypatch):
    monkeypatch.setattr(store, "_FIELD_BY_SIGNATURE", store.collections.OrderedDict())


def _stored(monkeypatch, found):
    reads = []
    monkeypatch.setattr(store, "get_galaxy_components", lambda conn, kind=None: reads.append(1) or list(found))
    return reads


def test_the_store_reads_the_file_and_not_the_rows(no_memory, monkeypatch):
    found = _many(3)
    key = store._component_key(_conn(3), EDGE, E1)
    sig = field_job.signature(key)
    _make_parts(sig, found)
    field_job.assemble(sig, found, EDGE, E1)
    reads = _stored(monkeypatch, found)
    token = cachebuild.visitor.set(True)
    try:
        field = store._component_field(_conn(3), EDGE, E1)
        assert field is not None and not reads and store._component_field(_conn(3), EDGE, E1) is field
    finally:
        cachebuild.visitor.reset(token)


def test_a_visitor_is_refused_at_once_when_a_big_galaxy_has_no_file(no_memory, monkeypatch):
    reads = _stored(monkeypatch, _many(3))
    token = cachebuild.visitor.set(True)
    try:
        with pytest.raises(cachebuild.CacheRebuilding) as refused:
            store._component_field(_conn(field_job.INLINE_COMPONENTS + 1), EDGE, E1)
    finally:
        cachebuild.visitor.reset(token)
    assert refused.value.state["cause"] == "missing" and not reads


def test_a_small_galaxy_is_built_in_the_request_and_a_worker_may_build_a_big_one(no_memory, monkeypatch):
    reads = _stored(monkeypatch, _many(3))
    token = cachebuild.visitor.set(True)
    try:
        assert store._component_field(_conn(3), EDGE, E1) is not None           # about a second: no file needed
    finally:
        cachebuild.visitor.reset(token)
    assert store._component_field(_conn(field_job.INLINE_COMPONENTS + 1), EDGE, E1) is not None   # no visitor: a worker
    assert len(reads) == 2


# --- The job on the queue ----------------------------------------------------------------------------------------------------------

def test_the_job_is_a_warm_command_and_the_first_step_of_the_opening_phase():
    from planetgen.web import warmup
    spec = commands.REGISTRY["warm-cluster-field"]
    assert spec.pieces == ("planetgen.galaxy.field_job", "pieces_field") and spec.unit is None and commands.end_command("warm-cluster-field", "conclude") and spec.unit_seconds
    assert commands.KIND_OF_WARM_FAMILY["cluster-field"] == "warm-cluster-field"
    assert warmup.phase_of("cluster-field") == "opening" and list(warmup.FAMILIES)[0] == "cluster-field"
    args = type("Args", (), {"database": "d", "cap": None, "families": None})()
    steps = commands.build_steps("warm", args)
    assert steps[0].key == "cluster-field" and steps[0].kind == "warm-cluster-field"
    assert "cluster-field" in warmup._WARMERS


def test_the_job_runs_end_to_end_on_a_database_and_a_second_run_finds_the_file(mysql_config, monkeypatch):
    from planetgen.galaxy.density import build_galaxy_shape
    import math
    shape = build_galaxy_shape(disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
                               bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4)
    store.save_galaxy_shape(shape, edge_pc=EDGE, outer_shell_index=1500, expected_system_count_at_density_1=E1,
                            config=mysql_config, galaxy_seed=bytes(range(16)))
    found = _many()
    conn = store.get_connection(mysql_config)
    try:
        store.replace_galaxy_components(conn, list(found))
        conn.commit()
        key = store.component_field_key(conn)
    finally:
        conn.close()
    sig = field_job.signature(key)
    params = {"database": mysql_config.database}

    plan = field_job.expand_field(params)
    assert plan.plan["state"] == "parts" and plan.plan["parts"] == 3 and len(plan.units) == 3
    assert all(cost == field_job.PART_SECONDS for _args, cost in plan.units)
    results = [field_job.run_unit(args) for args, _cost in plan.units]
    assert [r["built"] for r in results] == [1, 1, 1] and all(r["line"].startswith("cluster-field:") for r in results)
    assert not field_job.is_published(sig)
    summary = field_job.conclude_field(params, plan.plan, results, 1.0)
    assert summary == {"components": 11, "parts": 3} and field_job.is_published(sig)

    conn = store.get_connection(mysql_config)
    try:
        stored = tuple(dataclasses.replace(c, id=None) for c in store.get_galaxy_components(conn))
    finally:
        conn.close()
    assert _same_field(field_job.read(sig), component_field.ComponentField(stored, EDGE, E1))

    again = field_job.expand_field(params)
    assert again.plan["state"] == "ready" and len(again.units) == 1
    assert field_job.run_unit(again.units[0][0])["cached"] == 1
    assert field_job.conclude_field(params, again.plan, [], 0.0) == {}

    replaced = list(found[:-1])                                           # the rows change while a run is going
    conn = store.get_connection(mysql_config)
    try:
        store.replace_galaxy_components(conn, replaced)
        conn.commit()
    finally:
        conn.close()
    with pytest.raises(field_job.Changed):
        field_job.run_unit(plan.units[0][0])
    assert field_job.expand_field(params).plan["state"] == "parts"        # a new signature: a new field to make


def test_a_galaxy_without_components_has_nothing_to_make(mysql_config):
    plan = field_job.expand_field({"database": mysql_config.database})
    assert plan.plan == {"state": "empty"} and "no field" in field_job.run_unit(plan.units[0][0])["line"]
    assert field_job.conclude_field({"database": mysql_config.database}, plan.plan, [], 0.0) == {}


def _plan_a_galaxy(mysql_config):
    from planetgen.galaxy.density import build_galaxy_shape
    import math
    shape = build_galaxy_shape(disk_scale_length_pc=2600.0, disk_scale_height_pc=300.0, bulge_scale_radius_pc=1580.0,
                               bulge_amplitude=3.11, arm_count=2, pitch_angle_rad=math.radians(15), arm_amplitude=0.4)
    store.save_galaxy_shape(shape, edge_pc=EDGE, outer_shell_index=1500, expected_system_count_at_density_1=E1,
                            config=mysql_config, galaxy_seed=bytes(range(16)))
    conn = store.get_connection(mysql_config)
    try:
        store.replace_galaxy_components(conn, list(_many()))
        conn.commit()
        return field_job.signature(store.component_field_key(conn))
    finally:
        conn.close()


def test_ensure_file_makes_the_field_once_for_every_worker_and_leaves_a_file_alone(mysql_config):
    sig = _plan_a_galaxy(mysql_config)
    assert not field_job.is_published(sig)
    assert field_job.ensure_file(mysql_config) == (3, 0) and field_job.is_published(sig)       # made here, by the config's host
    assert field_job.ensure_file(mysql_config) is None                                         # already a file: nothing to do
    assert field_job.ensure_file(mysql_config.database) is None                                 # a database name works too


def test_ensure_file_has_nothing_to_make_for_a_galaxy_without_clusters(mysql_config):
    assert field_job.ensure_file(mysql_config) is None


def test_a_stage_whose_workers_read_the_shape_gets_the_field_made_before_it_is_cut(monkeypatch):
    from planetgen.queue import wrapper
    made = []
    monkeypatch.setattr(field_job, "ensure_file", lambda config, progress=None: made.append(config.database))
    named = {"host": "h", "port": 3306, "user": "u", "database": "galaxy_db"}
    wrapper._ensure_cluster_field({"database": named})
    assert made == ["galaxy_db"]
    wrapper._ensure_cluster_field({})                                                           # a command with no database
    assert made == ["galaxy_db"]
    monkeypatch.setattr(field_job, "ensure_file", lambda config, progress=None: (_ for _ in ()).throw(RuntimeError("no room")))
    wrapper._ensure_cluster_field({"database": named})                                          # best effort: the stage goes on


def test_the_opening_says_how_far_the_cluster_field_is_instead_of_standing_silent(monkeypatch):
    """Making the field in the process that cuts a stage took hours on a big galaxy and the log said nothing for all of it: it says the parts done at the first, the last and every 15 seconds between."""
    from planetgen.queue import wrapper

    def making(config, progress=None):
        for done in range(0, 11):
            progress(done, 10, done, 0)
    monkeypatch.setattr(field_job, "ensure_file", making)
    said, clock = [], iter(range(0, 1000, 4))        # each part is 4 seconds after the one before
    wrapper._ensure_cluster_field({"database": {"host": "h", "port": 3306, "user": "u", "database": "galaxy_db"}}, said.append, clock=lambda: next(clock))
    assert said[0] == "making the cluster field: part 0 of 10 done (0 worked out, 0 kept from before)"
    assert said[-1] == "making the cluster field: part 10 of 10 done (10 worked out, 0 kept from before)"
    assert 4 <= len(said) <= 6, said                  # about one line in four parts, never one for each


def test_warm_inline_reports_each_part_it_finishes(mysql_config, monkeypatch):
    units = [({"part": index}, 1.0) for index in range(3)]
    monkeypatch.setattr(field_job, "expand_field", lambda params: types.SimpleNamespace(units=units, plan=None))
    monkeypatch.setattr(field_job, "run_unit", lambda args: {"built": 1, "cached": 0})
    monkeypatch.setattr(field_job, "conclude_field", lambda *args: None)
    seen = []
    assert field_job.warm_inline("db", lambda *step: seen.append(step)) == (3, 0)
    assert seen == [(0, 3, 0, 0), (1, 3, 1, 0), (2, 3, 2, 0), (3, 3, 3, 0)]


def test_only_the_stages_whose_units_read_the_shape_ask_for_the_field():
    warming = {kind for kind, spec in commands.REGISTRY.items() if spec.needs_cluster_field}
    assert {"scatter-mass", "scatter-luminosity", "scatter-band", "scatter-phenomena", "warm-sectors"} <= warming
    assert "plan-skeleton" not in warming
