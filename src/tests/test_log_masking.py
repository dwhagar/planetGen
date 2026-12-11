"""SEC.48: keys, tokens, passwords and credentialed addresses are masked in every log line (first 4 characters, last 2, X's between)."""

import io
import json
import sys
import logging

import pytest

from planetgen.util import joblog, log, logrecord, secrets_mask

KEY = "ak_live_0123456789abcdefXYZ"
TOKEN = "tok-9f8e7d6c5b4a39281706"
PASSWORD = "Hunter2-correct-horse"
RESET = "7c1d5e90a2b34f68"
SESSION = "sess-aabbccddeeff00112233"
KNOWN = "plainly-known-value-77"
SECRETS = (KEY, TOKEN, PASSWORD, RESET, SESSION, KNOWN)
DB_URL = f"mysql+pymysql://planet:{PASSWORD}@127.0.0.1:3306/planetgen"
REDIS_URL = f"redis://:{TOKEN}@127.0.0.1:6379/0"


def leaks(text):
    return [s for s in SECRETS if s in text]


@pytest.fixture(autouse=True)
def known_value():
    secrets_mask.register(KNOWN)
    yield
    secrets_mask.forget_registered()


def test_mask_value_shape():
    assert secrets_mask.mask_value("abcdefghijkl") == "abcdXXXXXXkl"
    assert secrets_mask.mask_value("abcdefghijklmnop") == "abcdXXXXXXXXXXop"
    assert secrets_mask.mask_value("abcdefghijk") == "XXXXXXXXXXX"        # OPS.320: 11 characters would show 6 and hide 5
    assert secrets_mask.mask_value("abcdefghij") == "XXXXXXXXXX"
    assert secrets_mask.mask_value("abcdefg") == "XXXXXXX"
    assert secrets_mask.mask_value("abcdef") == "XXXXXX"
    assert secrets_mask.mask_value("ab") == "XX"
    assert secrets_mask.mask_value("") == ""


def test_masking_is_idempotent():
    line = f"api_key={KEY} {DB_URL} password: {PASSWORD}"
    once = secrets_mask.mask_text(line)
    assert secrets_mask.mask_text(once) == once


def test_text_by_name_by_address_and_by_value():
    line = (f"api_key={KEY} token: {TOKEN} {{\"password\": \"{PASSWORD}\"}} reset_token={RESET} --mysql-password {PASSWORD} "
            f"Authorization: Bearer {SESSION} db {DB_URL} redis {REDIS_URL} loose {KNOWN}")
    assert leaks(secrets_mask.mask_text(line)) == []
    assert "ak_lXXXXXXXXXXXXXXXXXXXYZ"[:4] in secrets_mask.mask_text(f"api_key={KEY}")


def test_ordinary_words_are_left_alone():
    line = "Placed sectors count=12 session ended; keyboard monkey basalt_fraction=0.3 the password is wrong"
    assert secrets_mask.mask_text(line) == line


def test_fields_by_name():
    shown = secrets_mask.mask_fields({"api_key": KEY, "session_id": SESSION, "count": 3, "note": f"x {DB_URL}"})
    assert leaks(json.dumps(shown)) == []
    assert shown["count"] == 3


def test_record_holds_no_secret():
    record = logrecord.Record.now("error", "web", f"login failed for {DB_URL}", api_key=KEY, token=TOKEN)
    assert leaks(repr(record)) == []
    assert leaks(logrecord.json_line(record)) == [] and leaks(logrecord.file_line(record)) == []
    assert leaks(logrecord.display_line(record)) == []


@pytest.mark.parametrize("form", ["display", "file", "json", "plain", "raw", "debug"])
def test_every_formatter_masks(form):
    handler = logging.Handler()
    handler.setFormatter(log.LineFormatter(form, traceback=True))
    try:
        raise RuntimeError(f"connect failed {REDIS_URL} password={PASSWORD}")
    except RuntimeError:
        import sys
        record = logging.getLogger("planetgen.web").makeRecord("planetgen.web", logging.ERROR, __file__, 1,
                                                               f"api_key=%s {DB_URL}", (KEY,), sys.exc_info())
    record.origin = "web[1]"
    record.fields = {"token": TOKEN, "note": RESET and f"reset_token={RESET}"}
    assert leaks(handler.format(record)) == []


def test_every_logger_path_is_masked(caplog):
    stream = io.StringIO()
    handler = logging.StreamHandler(stream)                      # a plain handler a library might add, no planetgen formatter
    logger = logging.getLogger("some.library")
    logger.addHandler(handler)
    logger.setLevel(logging.DEBUG)
    try:
        try:
            raise ValueError(f"bad {DB_URL} token={TOKEN}")
        except ValueError:
            logger.exception("failed with api_key=%s", KEY)
        log.warning(f"password={PASSWORD}")
        log.get("web").error("login", token=TOKEN, session_id=SESSION)
    finally:
        logger.removeHandler(handler)
    assert leaks(stream.getvalue()) == []
    assert leaks(caplog.text) == []


def test_error_log_job_log_callback_and_relay_are_masked(tmp_path):
    seen = []
    callback = log.callback_handler(lambda message, level: seen.append(message), logging.DEBUG)
    log.attach(callback)
    path = tmp_path / "job.log"
    try:
        with joblog.JobLog("warm", "warm", "Masking test", path=str(path)) as job:
            job.say(f"using api_key={KEY} and {DB_URL}")
            log.error(f"token {TOKEN}", stderr=False)
    finally:
        log.detach(callback)
    assert leaks(path.read_text()) == []
    assert leaks("\n".join(seen)) == []

    relay_lines = []
    handler = log._RelayHandler.__new__(log._RelayHandler)       # the relay's own formatting and masking, without a Redis
    logging.Handler.__init__(handler)
    handler._lines, handler._guard = relay_lines, __import__("threading").Lock()
    handler.flush = lambda: None
    handler.setFormatter(log.LineFormatter("file"))
    handler.emit(logging.LogRecord("planetgen.queue", logging.INFO, "", 0, f"x api_key={KEY}", None, None))
    assert leaks("\n".join(relay_lines)) == []


def test_write_line_masks(capsys):
    log.write_line(f"another process said password={PASSWORD}")
    assert leaks(capsys.readouterr().out) == []


def _shell(command):
    import os
    import subprocess
    root = os.path.join(os.path.dirname(__file__), "..", "..")
    env = dict(os.environ, PYTHONPATH=os.path.join(root, "src"), PYTHON=sys.executable)
    return subprocess.run(["bash", "-c", f"source scripts/logrecord.sh; {command}"], cwd=root, env=env, capture_output=True, text=True,
                          check=False)


def test_shell_log_lines_are_masked():
    """The update and install scripts print through `log_record`: the Redis line of `update.sh` showed the password in full."""
    done = _shell(f"log_info \"Redis: answering at {REDIS_URL}\"; log_warning \"using --mysql-password {PASSWORD}\"; "
                  f"log_info \"api_key={KEY} {DB_URL}\"; log_info 'Stage 4 of 9: nothing secret here'")
    assert leaks(done.stdout + done.stderr) == []
    assert "Stage 4 of 9: nothing secret here" in done.stdout
    assert "tok-XXXXXXXXXXXXXXXX06@127.0.0.1" in done.stdout or "@127.0.0.1:6379/0" in done.stdout


def test_shell_masks_without_python():
    done = _shell(f"PYTHON=/nonexistent log_info \"{REDIS_URL} password={PASSWORD}\"")
    assert leaks(done.stdout) == []


def test_a_redis_address_in_an_error_message_is_masked():
    from planetgen.queue import api_jobs
    assert leaks(secrets_mask.mask_text(f"no Redis server answers at {REDIS_URL} (config.json's redis.url)")) == []
    assert "secrets_mask.mask_text(url)" in open(api_jobs.__file__).read()


@pytest.mark.parametrize("password, masked", [("hunter2@longsecret99", "huntXXXXXXXXXXXXXX99"), ("ab'cdefgh1234", "ab'cXXXXXXX34"),
                                              ("p@ss'wd", "XXXXXXX"), ("abcdefghijkl", "abcdXXXXXXkl"), ("abcdefghijk", "XXXXXXXXXXX")])
def test_an_address_password_holding_an_at_or_a_quote_is_masked_whole(password, masked):
    """SEC.59: an address's password runs to the last `@` before its host (urllib and redis-py split there); the mask ended it at the
    first `@` or quote, so the rest of the password reached the log. It is masked whole in Boss's form: first 4 and last 2 with X's between
    from 12 characters, all X's under 12 (the last two cases are that edge)."""
    from urllib.parse import urlsplit
    url = f"redis://default:{password}@127.0.0.1:6379/0"
    assert urlsplit(url).password == password
    line = secrets_mask.mask_text(f"Redis at {url} could not be used.")
    assert line == f"Redis at redis://default:{masked}@127.0.0.1:6379/0 could not be used."
    assert secrets_mask.mask_text(line) == line
    assert secrets_mask.mask_addresses(f"'redis://:{password}@host', redis://:{password}@host2/1") == \
        f"'redis://:{masked}@host', redis://:{masked}@host2/1"
    assert secrets_mask.mask_text("http://host:8080/path@x and mailto:a@b.org") == "http://host:8080/path@x and mailto:a@b.org"


def _shell_mask(line, python=sys.executable):
    """`log_mask LINE` of scripts/logrecord.sh with PYTHON set to `python`; a path that does not exist leaves the shell to its own rules."""
    import os
    import subprocess
    root = os.path.join(os.path.dirname(__file__), "..", "..")
    env = dict(os.environ, PYTHONPATH=os.path.join(root, "src"), PYTHON=python)
    return subprocess.run(["bash", "-c", 'source scripts/logrecord.sh; log_mask "$1"', "log_mask", line], cwd=root, env=env,
                          capture_output=True, text=True, check=False).stdout


@pytest.mark.parametrize("password, masked", [("hunter2@longsecret99", "huntXXXXXXXXXXXXXX99"), ("ab'cdefgh1234", "ab'cXXXXXXX34"),
                                              ("p@ss'wd", "XXXXXXX"), ("abcdefghijkl", "abcdXXXXXXkl"), ("abcdefghijk", "XXXXXXXXXXX")])
def test_the_shell_mask_without_python_hides_an_address_password_holding_an_at(password, masked):
    """SEC.59, SEC.74: with no Python the shell's own mask ends an address's password where the module does, and writes it in Boss's form
    too (it wrote six X's whatever the length): first 4 and last 2 with X's between from 12 characters, all X's under 12."""
    assert _shell_mask(f"Redis at redis://:{password}@127.0.0.1:6379/0", "/nonexistent") == f"Redis at redis://:{masked}@127.0.0.1:6379/0"


SHELL_LINES = [f"{word.upper()}=abcdefghijklmnop123" for word in secrets_mask.SECRET_WORDS if word != "bearer"] + [
    "MYSQL_PASSWORD=Hunter2Secret99", "TOKEN: abcdefghijklmnop123", "PLANETGEN_MYSQL_PASSWORD hunter2secret99", "API KEY: abcdefghijklmnop123",
    "curl -H 'Bearer abcdefghijklmnop123'", "Authorization: token ghp_abcdefghijklmnop123", "HTTP_AUTHORIZATION=Bearer abcdefghijklmnop123",
    'Authorization: Digest username="a", response="6629fae49393a05397450978507c4ef1"', '"Authorization": "Bearer abcdefghijklmnop123"',
    "using --mysql-password hunter2secret99 now", '{"password": "hunter2 with spaces", "user": "a"}', "passphrase='open sesame'",
    "aws_access_key=abcdefghijklmnop123", "reset_code=7c1d5e90a2b34f68", "url=x?password=hunter2secret99&y=1", "password=abcdefghijkl",
    "password=abcdefghijk", "Redis at redis://:hunter2@longsecret99@127.0.0.1:6379/0 failed",
]
"""list: One line for each of the module's rules, its names in capitals too: the shell sent none of the capitals to it (SEC.74)."""
SHELL_ORDINARY = ["Access denied for user 'planet'@'localhost' (using password: NO)", "token ended", "basic checks passed",
                  "the bearer of bad news", "keyboard=1 monkey: banana", "Skipping the population pass: the math check failed.",
                  "http://host:8080/path@x and mailto:a@b.org", "password=<withheld>", "db.password abcdefghijklmnop123"]
"""list: Lines with a secret's word in them and nothing to mask, which the shell's own rules must leave as the module does."""


@pytest.mark.parametrize("line", SHELL_LINES)
def test_the_shell_mask_sends_every_line_the_module_masks_to_it(line):
    """SEC.74: the shell asked Python only about lines that its own check, written by hand, thought secret, and that check knew fewer
    words and only a first capital: `MYSQL_PASSWORD=...`, `API_KEY=...`, `Bearer ...` were logged whole with Python there. The check
    is now the module's own words (`secrets_mask.shell_patterns`, in the generated block), so the shell writes what the module does."""
    masked = secrets_mask.mask_text(line)
    assert masked != line
    assert _shell_mask(line) == masked


@pytest.mark.parametrize("line", SHELL_LINES + SHELL_ORDINARY)
def test_without_python_the_shell_masks_by_the_modules_rules_in_its_form(line, monkeypatch):
    """SEC.74: with no Python the shell's sed knew two of the rules (an address, `name=value`) and wrote six X's. Its rules are now the
    module's, in Boss's form; the one thing it cannot know is the settings' secret values (left out here)."""
    monkeypatch.setattr(secrets_mask, "known_values", lambda: [])
    assert _shell_mask(line, "/nonexistent") == secrets_mask.mask_text(line)


def test_event_names_and_addresses_are_not_secrets():
    """An activity line such as `AUTH password.failed ip=198.51.100.77 user=admin` names a secret word but holds none."""
    for line in ("AUTH password.failed ip=198.51.100.77 user=admin", "AUTH token.refreshed ip=203.0.113.9 user=boss",
                 "AUTH password.changed ip=2001:db8::1 user=boss"):
        assert secrets_mask.mask_text(line) == line


def test_ordinary_log_text_passes_the_shell_mask_unchanged():
    """SEC.50: `log_mask` took the bare word `pass` (the population pass) for a password name and replaced the word after it, with and without Python."""
    lines = ("Skipping the population pass: the math check failed.", "The first pass: nothing to do", "pass=2 of 3 done", "Compass: north is up")
    for line in lines:
        assert _shell(f"log_mask '{line}'").stdout == line
        assert _shell(f"PYTHON=/nonexistent log_mask '{line}'").stdout == line
    assert leaks(_shell(f"PYTHON=/nonexistent log_mask 'passphrase={PASSWORD} password: {PASSWORD}'").stdout) == []


def test_no_secret_shows_more_than_it_hides():
    """OPS.320: whatever the length, the characters left in a masked value are never more than the X's."""
    for length in range(1, 40):
        masked = secrets_mask.mask_value("a1b2c3d4e5f6g7h8i9j0k1l2m3n4o5p6q7r8s9t0"[:length])
        assert len(masked) == length
        shown = sum(1 for c in masked if c != secrets_mask.FILL)
        assert shown <= length - shown
        assert secrets_mask.mask_value(masked) == masked        # masking is idempotent


def test_mysqls_using_password_yes_or_no_is_not_masked():
    """OPS.342: "(using password: NO)" says whether a password was given, not what it was; it came out as "XX"."""
    line = "Access denied for user 'planet'@'localhost' (using password: NO)"
    assert secrets_mask.mask_text(line) == line
    assert secrets_mask.mask_text(line.replace("NO", "YES")) == line.replace("NO", "YES")
    assert secrets_mask.mask_text("login failed (Using Password: no)") == "login failed (Using Password: no)"
    assert secrets_mask.mask_text("password: NO") == "XX".join(["password: ", ""])       # outside that phrase a short value is still hidden


@pytest.mark.parametrize("line, masked", [
    ("Authorization: token ghp_abcdefghijklmnop123", "Authorization: token ghp_XXXXXXXXXXXXXXXXX23"),
    ('Authorization: Digest username="a", response="6629fae49393a05397450978507c4ef1"', "Authorization: Digest user" + "X" * 51 + '1"'),
    ("curl -H 'Authorization: Basic dXNlcjpwYXNz'", "curl -H 'Authorization: Basic dXNlXXXXXXNz'"),
    ('"Authorization": "Bearer abcdefghijklmnop123"', '"Authorization": "Bearer abcdXXXXXXXXXXXXX23"'),
])
def test_an_authorization_headers_credential_is_masked_whatever_its_scheme(line, masked):
    """SEC.75: the scheme word was taken for the header's value and masked (`Authorization: XXXXX ghp_...`), so the credential after any
    scheme but Bearer and Basic was logged whole. The credential after the scheme word is masked, and the scheme is kept."""
    assert secrets_mask.mask_text(line) == masked
    assert secrets_mask.mask_text(masked) == masked


def test_basic_and_bearer_in_a_sentence_are_words():
    """SEC.75: any word after `basic` or `bearer` was masked ("basic XXXXXX passed"). Outside a header, the word after them is masked only
    when it looks like a credential, as after any other name and a space."""
    for line in ("basic checks passed", "the bearer of bad news", 'WWW-Authenticate: Bearer realm="api"'):
        assert secrets_mask.mask_text(line) == line
    assert secrets_mask.mask_text("Bearer abcdefghijklmnop123") == "Bearer abcdXXXXXXXXXXXXX23"
