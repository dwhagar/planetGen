# tests/test_settings.py

"""
The settings model (ADM.42, `planetgen.util.settings`): how the layers
combine, what each file may hold, and the drift tests that keep the model,
the generated files, the log-path module and the code's environment
variables in step.

Run with: pytest tests/test_settings.py
"""

import json
import os
import re
from typing import get_args

import pytest

from planetgen.cli import config as config_cli
from planetgen.util import logpaths, settings

SRC = os.path.join(logpaths.PROJECT_ROOT, "src", "planetgen")


@pytest.fixture
def files(tmp_path, monkeypatch):
    """Points the loader at a temporary config.json."""
    config = tmp_path / "config.json"
    monkeypatch.setattr(logpaths, "CONFIG_PATH", str(config))
    settings.reset_cache()
    yield config
    settings.reset_cache()


def _load(config=None, environ=None):
    return settings.build(config, environ if environ is not None else {})


# --- Layers ---------------------------------------------------------------

def test_defaults_when_there_is_nothing():
    result = _load()
    assert result.site_name == "planetGen" and result.mysql.port == 3306
    assert result.proxy_fix.model_dump() == {"x_for": 0, "x_proto": 0, "x_host": 0}


def test_a_partial_section_keeps_the_rest_of_its_defaults():
    result = _load({"mysql": {"host": "db.example.com", "password": "secret"}})
    assert (result.mysql.host, result.mysql.password) == ("db.example.com", "secret")
    assert result.mysql.user == settings.Settings().mysql.user and result.debug is False


def test_the_layers_stack_in_order_defaults_config_environment():
    config = {"site_name": "From config", "cache": {"max_mb": 10}, "jobs": {"keep": 5}}
    result = _load(config, {"PLANETGEN_CACHE_MAX_MB": "30"})
    assert result.site_name == "From config"
    assert result.cache.max_mb == 30 and result.jobs.keep == 5


def test_one_cache_size_key_defaults_to_a_gigabyte():
    """PERF.139: `cache.max_mb` (1024) replaces `tile_cache.max_mb`."""
    assert _load({}).cache.max_mb == 1024
    assert _load({"cache": {"max_mb": 0}}).cache.max_mb == 0


def test_an_empty_variable_counts_as_unset_except_where_the_model_says_otherwise():
    config = {"jobs": {"dir": "/from/config"}, "mysql": {"password": "kept?"}}
    result = _load(config, {"PLANETGEN_JOBS_DIR": "", "PLANETGEN_MYSQL_PASSWORD": ""})
    assert result.jobs.dir == "/from/config"
    assert result.mysql.password == ""      # a blank password set in the environment is a password


@pytest.mark.parametrize("raw, expected", [("off", False), ("0", False), ("false", False), ("1", True), ("yes", True)])
def test_a_boolean_reads_text_the_way_debug_always_did(raw, expected):
    assert _load({"debug": raw}).debug is expected
    assert _load(None, {"PLANETGEN_DEBUG": raw}).debug is expected


def test_the_allowlist_reads_comma_or_space_separated_text():
    result = _load(None, {"PLANETGEN_LOGIN_ALLOWLIST": "1.2.3.4, 10.0.0.0/8  ::1"})
    assert result.login_allowlist == ["1.2.3.4", "10.0.0.0/8", "::1"]


@pytest.mark.parametrize("bad", [-1, "one", True, 1.5])
def test_a_proxy_count_must_be_a_whole_number_0_or_above(bad):
    with pytest.raises(settings.SettingsError, match="proxy_fix.x_proto"):
        _load({"proxy_fix": {"x_proto": bad}})


def test_errors_name_every_field():
    with pytest.raises(settings.SettingsError) as raised:
        _load({"mysql": {"port": 99999}, "log_rotation": "sometimes", "cache": {"max_mb": "lots"}})
    text = str(raised.value)
    assert "mysql.port" in text and "log_rotation" in text and "cache.max_mb" in text


# --- Finite numbers (ADM.161) -----------------------------------------------

FINITE = "Input should be a finite number"
"""str: Pydantic's message for infinity or NaN where `allow_inf_nan` is off."""


def _float_options():
    """The dotted path of every option the model reads as a float."""
    return [path for path, _info, meta in settings.iter_fields() if float in (meta["annotation"], *get_args(meta["annotation"]))]


def _layer(path, value):
    """A `config.json` dict holding only `value`, at the dotted `path`."""
    tree = {}
    *sections, leaf = path.split(".")
    node = tree
    for name in sections:
        node = node.setdefault(name, {})
    node[leaf] = value
    return tree


@pytest.mark.parametrize("raw", ["inf", "-inf", "Infinity", "1e999", "nan", float("inf"), float("-inf"), float("nan")])
def test_no_float_option_takes_infinity_or_nan(raw):
    """ADM.161: a float option took infinity (its lower bound stops NaN only), and the page cache, the read-only pool's
    statement limit, the tile and card caches and the warm-up then raised OverflowError on it, the page cache when the
    web app started. Every float option refuses it, as text or as a number, naming the option."""
    options = _float_options()
    assert {"mysql.statement_timeout_seconds", "page_cache.max_mb", "cache.max_mb", "queue.wait_minutes"} <= set(options)
    for path in options:
        with pytest.raises(settings.SettingsError, match=re.escape(f"{path}: {FINITE}")):
            _load(_layer(path, raw))


def test_an_environment_variable_cannot_set_infinity_either():
    with pytest.raises(settings.SettingsError, match=re.escape(f"cache.max_mb: {FINITE}")):
        _load(None, {"PLANETGEN_CACHE_MAX_MB": "inf"})


def test_a_large_finite_number_still_fits():
    result = _load({"cache": {"max_mb": 1e12}, "mysql": {"statement_timeout_seconds": 1e9}, "queue": {"wait_minutes": 1e6}})
    assert (result.cache.max_mb, result.mysql.statement_timeout_seconds, result.queue.wait_minutes) == (1e12, 1e9, 1e6)
    assert _load({"mysql": {"statement_timeout_seconds": 0}}).mysql.statement_timeout_seconds == 0      # still "no limit"


def test_a_config_json_holding_infinity_names_each_option_when_it_is_read(files, capsys):
    """ADM.161: what every reader of the settings meets when config.json already holds infinity (the old writer
    wrote `Infinity`, and json reads it and `1e999`): a SettingsError at the first read that names each option, so
    the log says which one to fix, where the web app used to start and then stop on an OverflowError naming none.
    The check of `planetgen config check` (`run_check`) names them the same way."""
    files.write_text('{"page_cache": {"max_mb": Infinity}, "mysql": {"statement_timeout_seconds": 1e999}}')
    settings.reset_cache()
    with pytest.raises(settings.SettingsError) as raised:
        settings.get_settings()
    assert f"page_cache.max_mb: {FINITE}" in str(raised.value)
    assert f"mysql.statement_timeout_seconds: {FINITE}" in str(raised.value)
    assert config_cli.main(["check"]) == 1
    assert f"page_cache.max_mb: {FINITE}" in capsys.readouterr().err


# --- The files ------------------------------------------------------------

def test_the_loader_rereads_when_a_file_changes(files):
    config = files
    assert settings.get_settings().site_name == "planetGen"
    config.write_text(json.dumps({"site_name": "One"}))
    assert settings.get_settings().site_name == "One"
    config.write_text(json.dumps({"site_name": "Two!"}))
    assert settings.get_settings().site_name == "Two!"


def test_a_broken_or_non_object_config_file_fails_loudly(files):
    config = files
    for raw in ("{not json", "[1, 2]", '"text"', "null"):
        config.write_text(raw)
        settings.reset_cache()
        with pytest.raises(settings.SettingsError, match="config.json"):
            settings.get_settings()


def test_strict_mode_names_unknown_keys_in_config_json():
    _load({"ratelimt": {"default": "1 per day"}})                       # loading ignores them
    with pytest.raises(settings.SettingsError, match="ratelimt is not a setting"):
        settings.build({"ratelimt": {}, "mysql": {"hots": "x"}}, {}, strict=True)


def test_a_newer_file_is_refused_and_an_unversioned_one_is_version_1():
    assert _load({}).config_version == 1
    with pytest.raises(settings.SettingsError, match="newer"):
        _load({"config_version": settings.CONFIG_VERSION + 1})


# --- Drift ----------------------------------------------------------------

def test_the_generated_files_match_the_model():
    """`python -m planetgen.cli.config docs` rewrites them."""
    for path, content in config_cli.generated_files().items():
        with open(path, encoding="utf-8") as f:
            assert f.read() == content, f"{os.path.relpath(path, logpaths.PROJECT_ROOT)} is out of date; run " \
                                        "python3 -m planetgen.cli.config docs"


def test_the_example_file_holds_the_defaults():
    with open(config_cli.EXAMPLE_PATH, encoding="utf-8") as f:
        assert json.load(f) == settings.Settings().model_dump(mode="json")


def test_the_log_options_default_to_what_logpaths_reads():
    model = settings.Settings()
    assert (model.log_file, model.log_dir, model.log_rotation) == (
        logpaths.DEFAULTS["log_file"], logpaths.DEFAULTS["log_dir"], logpaths.DEFAULTS["log_rotation"])
    assert set(logpaths.DEFAULTS) <= {path for path, _i, _m in settings.iter_fields()}
    assert tuple(settings.Settings.model_fields["log_rotation"].annotation.__args__) == logpaths.LOG_ROTATION_MODES


def test_every_option_is_documented_and_has_complete_metadata():
    with open(config_cli.DOCS_PATH, encoding="utf-8") as f:
        docs = f.read()
    for path, _info, meta in settings.iter_fields():
        assert meta["description"], path
        assert f"`{path}`" in docs, path
        assert meta["x-min_role"] in ("admin", "owner"), path
        if meta.get("x-env"):
            assert f"`{meta['x-env']}`" in docs, path
    assert all(meta["x-restart"] or True for _p, _i, meta in settings.iter_fields())


def test_every_option_has_plain_words_a_group_and_a_control():
    from planetgen.util import settings_view, settings_writer
    labels = {}
    admin_groups = list(settings_view.GROUPS)[:8]
    for path, _info, meta in settings.iter_fields():
        label, summary = meta["x-label"], meta["x-summary"]
        assert label and summary, path
        assert len(label) <= 40 and not re.search(r"[_>]", label), (path, label)
        assert label != path.replace("_", " ").replace(".", " > "), path
        assert label not in labels, (path, labels.get(label))
        labels[label] = path
        assert summary.endswith(".") and len(summary) <= 120 and "\u2014" not in summary, (path, summary)
        assert len(summary) < len(meta["description"]) + 40, path
        assert meta["x-group"] in settings_view.GROUPS, path
        if settings_writer.allowed(meta, "admin")[0]:
            assert meta["x-group"] in admin_groups, path
        control = meta["x-control"]
        assert control is None or control in settings_view.CONTROL_NAMES, path
        kind = settings_view.kind_of(meta["annotation"])
        if control in ("slider", "duration"):
            assert kind in ("int", "float"), path
        if control in ("rate", "color", "asset", "language"):
            assert kind == "text", path
        if meta["x-advanced"]:
            assert meta["x-editable"], path


def test_secrets_are_never_web_editable_by_admins_and_database_options_never_editable():
    for path, _info, meta in settings.iter_fields():
        if path.startswith("mysql.") and path != "mysql.statement_timeout_seconds":
            assert not meta["x-editable"], path
        if meta["x-secret"] and path.startswith(("mysql.", "secret_key")):
            assert not meta["x-editable"], path
    assert not dict((p, m) for p, _i, m in settings.iter_fields())["control_database"]["x-editable"]


# Variables the program reads that are not `config.json` options: switches
# for one process, tools and tests.
NON_OPTION_VARIABLES = {
    "PLANETGEN_WORKERS": "worker processes of one run",
    "PLANETGEN_DATASET_BACKUP": "the backup copy of the downloaded datasets, a folder or https address (`datasets/fetch.py`)",
    "PLANETGEN_PROGRESS_FILE": "a worker's progress channel",
    "PLANETGEN_MAINTENANCE_ENV": "the file of the database account the engine's upkeep runs under (`queue/schedule.py`)",
    "PLANETGEN_GENERATION_STATS": "off in the test suite",
    "PLANETGEN_OBJECT_TIMING_FULL": "a benchmark run keeps a timing row for every object (PERF.92)",
    "PLANETGEN_MIGRATIONS_DIR": "the migration scripts' folder",
    "PLANETGEN_MYSQL_SQL_MODE": "the test suite's SQL mode",
    "PLANETGEN_TEST_REDIS_URL": "the test suite's Redis",
    "PLANETGEN_STAGE_OFFSET": "set by the job runner: stages before this step's",
    "PLANETGEN_STAGE_TOTAL": "set by the job runner: stages in the whole job",
    "PLANETGEN_JOB_ID": "set by the job runner: the job a step belongs to, so a run it starts records the job (PERF.99)",
    "PLANETGEN_MAINTENANCE_FILE": "where maintenance mode keeps its state (the test suite points it at a temporary file)",
    "PLANETGEN_STATE_DIR": "the folder maintenance mode's state and the backup archives live in, which "
                           "install.sh/update.sh give to the web user (examples/apache/create-cache-dir.sh reads the "
                           "same variable)",
    "PLANETGEN_DATA_DIR": "the cache folder of the static data sets update.sh downloads (GEN.548); update.sh and the "
                          "datasets command read the same variable, and it is a path of the install, not a site setting",
    "PLANETGEN_UPDATE_LOCK_FILE": "where the update's lock lives (OPS.41; the test suite points it at a temporary folder)",
    "PLANETGEN_UPDATE_PID": "set by update.sh for the commands it runs: the update that holds the lock",
    "PLANETGEN_BAND_TABLE_CACHE": "the folder the bright-star band tables are kept in across processes (PERF.218, PERF.188; the test suite "
                                  "sets it; unset, an install keeps them in /var/cache/planetgen/band-tables, which update.sh makes; "
                                  "set but empty, none are kept)",
    "PLANETGEN_LOG_TIMES": "`always` or `never`: whether a command's lines carry the time when its output is not a terminal (OPS.98; unset, the "
                           "rule is that they do when it is not a terminal; the test suite sets `never`)",
    "PLANETGEN_WARM_TIME_LIMIT_SECONDS": "set by update.sh for the warm-up stage (WARM_STAGE_SECONDS): the time limit it ends the stage at, "
                                         "told to the run so it can say the limit ended it (the warm command's stop reason)",
    "PLANETGEN_WARM_STARTED_BY": "set by update.sh for each warm-up stage: what started the run, for the line that opens its record in "
                                 "warmup.log (OPS.96)",
    "PLANETGEN_WARM_OUTCOME_FILE": "a file update.sh names for each warm-up stage; the warm-up writes `empty` into it when the database holds "
                                   "no galaxy, so the update can say the warm-up was skipped and not failed (OPS.114)",
    "PLANETGEN_QUEUE_EXTRA_FUNCTIONS": "a queue worker's own variable that adds `module:name` entries to the functions it may run (queue/allowlist.py); "
                                       "unset in production, the test suite sets it for the plain functions its queue tests run",
    "PLANETGEN_SYSTEMD_UNIT_DIR": "where the admin Update button looks for the planetgen-update path and service units (SEC.43; unset, /etc/systemd/system, which is "
                                  "where install.sh puts them; the test suite points it at a temporary folder)",
    "PLANETGEN_MEMORY_GATE": "`0` turns the memory/load gate off for one process, so every claim is admitted at once (PERF.254, queue/memorygate.py; a switch for a "
                             "benchmark or a debugging run, not a site setting: the gate is the rule on every install)",
    "PLANETGEN_SELF_TUNING": "`0` turns the learned claims off for one process, so every claim is the typed figure (OPS.156, queue/profileclaim.py; a switch for a "
                             "benchmark or a debugging run, not a site setting)",
    "PLANETGEN_JOB_PROFILES": "`0` turns the job profile writers off for one process (OPS.155, queue/jobprofiles.py; a switch for a benchmark or a test, not a site setting)",
    "PLANETGEN_PRESSURE_LEARN": "`0` turns off the learning of the memory controller's edges from recorded runs for one process, so the typed edges stand (OPS.249, queue/pressurelearn.py; a switch for a "
                                "benchmark or a debugging run, not a site setting)",
    "PLANETGEN_CEILING_IS_ERROR": "`1` makes a body held at the ionization ceiling of its air an error (GEN.1580, physics/air_final.py); the test suite sets it so a "
                                 "seeded sweep that makes one fails, a run leaves it unset and logs the body instead",
    "PLANETGEN_BATTERY_DIGEST_CACHE": "the folder the generator battery's digest is kept in (PERF.209, PERF.250; the test suite sets it; "
                                      "unset, an install keeps it in the folder of its kept star tables, /var/cache/planetgen/band-tables, "
                                      "which update.sh makes; set but empty, none is kept)",
    "PLANETGEN_ESA_USER": "optional registered ESA archive account for the Gaia nearby-star download (OPS.183, datasets/gaia_nearby.py); "
                          "a credential read at setup only, never stored in the settings file",
    "PLANETGEN_CONFIG_FILE": "the settings file's path when it is not `config.json` at the repo root (TEST.919, util/logpaths.py; the test suite sets it to an empty file in a "
                             "throwaway folder so no site's settings reach a test or a program a test starts; an install does not set it)",
    "PLANETGEN_MEMORY_LIMIT_MB": "caps the memory the gate sees as the machine's, in MB, for one process (OPS.444, queue/memorygate.py; the engine soak sets it so its private "
                                 "engine and jobs stay inside a share of the machine, not a site setting)",
    "PLANETGEN_SUBMITTER": "names the soak submitter that started a one-off command (OPS.444, queue/soak.py; set by the soak only, not a site setting)",
    "PLANETGEN_DATASET_BACKUP": "a folder (or https address) holding kept copies of the downloaded datasets and the NLTK words corpus, tried when a source is down "
                                "(datasets/fetch.py, scripts/backup_datasets.py); read at setup only, so it is no setting of a running site",
    "PLANETGEN_ESA_PASSWORD": "the password of that ESA account (OPS.183); a credential, masked in every log (SEC.48), never stored in the settings file",
}


def test_the_code_reads_no_variable_the_model_does_not_name():
    """A new `PLANETGEN_*` variable in code must be an option's `x-env` or
    be listed above with its reason."""
    known = set(settings.env_names()) | set(NON_OPTION_VARIABLES)
    stray = {}
    for root, _dirs, names in os.walk(SRC):
        for name in names:
            if not name.endswith(".py"):
                continue
            path = os.path.join(root, name)
            with open(path, encoding="utf-8") as f:
                text = f.read()
            for variable in re.findall(r"""["'](PLANETGEN_[A-Z0-9_]+)["']""", text):
                if variable not in known and not variable.endswith("_"):
                    stray.setdefault(variable, os.path.relpath(path, SRC))
    assert not stray, f"environment variables read in code but not in the settings model: {stray}"


def test_no_module_reads_the_file_directly_or_the_old_loader():
    offenders = []
    for root, _dirs, names in os.walk(SRC):
        for name in names:
            if name.endswith(".py") and name not in ("settings.py", "settings_writer.py", "logpaths.py") \
                    and os.path.join(root, name) != os.path.join(SRC, "cli", "config.py"):
                with open(os.path.join(root, name), encoding="utf-8") as f:
                    text = f.read()
                if re.search(r"appconfig|load_config|DEFAULT_CONFIG|CONFIG_PATH", text):
                    offenders.append(name)
    assert not offenders, offenders


def test_an_asset_setting_may_not_end_in_a_newline():
    """SEC.56: the same `\\Z` as `assets.valid_name`: `$` let the name and a final newline through."""
    from planetgen.util import settings
    assert settings._ASSET_NAME.match("0123456789abcdef.png") and settings._ASSET_NAME.match("")
    assert not settings._ASSET_NAME.match("0123456789abcdef.png\n") and not settings._ASSET_NAME.match("\n")
