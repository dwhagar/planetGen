"""
Masks keys and credentials in every log line (SEC.48): the first 4 characters, the last 2 and X's between (`abcdXXXXXXyz`); a value too short
for that to hide more than it shows (under `MIN_PARTIAL`, 12 characters: OPS.320) is all X's. One helper for the whole log layer: `logrecord.Record` (every field and message), the standard-logging
formatters and handlers (`log`), the job logs (`joblog`) and the `error.log` and Queue stream paths all call it, so no line reaches a screen,
a file or a stream with a secret in it.

A secret is found three ways:
- by the name beside it: `api_key=...`, `"password": "..."`, `--mysql-password ...`, and a log field with such a name; in an `Authorization`
  header, the credential after its scheme word, whatever the scheme (`Bearer ...`, `token ...`, `Digest ...`: SEC.75);
- by its place in an address: `scheme://user:password@host` (the database and Redis URLs; the password runs to the last `@` before the host,
  so it may hold an `@` or a quote: SEC.59);
- by its value: every secret option of `config.json` / the environment (`x-secret`), every environment variable whose name says secret, and any
  value given to `register`, wherever it turns up.

Masking is idempotent: a masked value masks to itself.
"""

import os
import re
import threading

KEEP_FIRST = 4
KEEP_LAST = 2
FILL = "X"
MIN_PARTIAL = 2 * (KEEP_FIRST + KEEP_LAST)
"""int: The shortest value that shows its first and last characters (OPS.320): from here the X's between are as many as the characters shown (`abcdXXXXXXyz` is 12 characters, 6 shown and 6 hidden), so no secret shows more than it hides.
A shorter one is all X's (a 7 character secret showed 6 of its 7 characters)."""
KEY_LENGTH = 12
"""int: The shortest word that looks like a key after a name and a space, or after `Bearer` or `Basic` (`_looks_secret`): shorter, "token ended"
is a sentence."""
MIN_KNOWN = 4
"""int: A known value shorter than this is not searched for (it would mask ordinary words); it is still masked by name."""

SECRET_WORDS = ("password", "passwd", "passphrase", "secret", "token", "api_key", "apikey", "api-key", "credential", "authorization",
                "private_key", "access_key", "session_id", "sessionid", "cookie", "csrf", "bearer")
"""tuple: A name containing one of these (any case, `-` or `_`) holds a secret."""

_WORD = "|".join(re.escape(word).replace("_", "[_-]?") for word in SECRET_WORDS if word != "bearer")
_NAME = rf"[\w.-]*(?:{_WORD}|(?<![a-z])key(?![a-z])|reset[_-]?(?:code|key|link))[\w.-]*"
_SENSITIVE_NAME = re.compile(rf"^{_NAME}$", re.IGNORECASE)
_VALUE = r"""(?:"[^"\r\n]*"|'[^'\r\n]*'|[^\s,;&"'<>)\]}]+)"""
_ASSIGNED = re.compile(rf"""(?P<name>(?<![\w.-])(?:--)?{_NAME})(?P<sep>["']?\s*(?:=|:)\s*|(?<=[a-z0-9])\s+(?=[^\s-]))(?P<value>{_VALUE})""", re.IGNORECASE)
# An `Authorization` header (`Proxy-Authorization`, or a name that ends in it, such as HTTP_AUTHORIZATION) holds a scheme word and then the
# credential, which is the secret whatever the scheme: the token of `Bearer`, `Basic` or GitHub's `token`, or `Digest`'s list of parameters
# (all of what a quote opened after the name holds). `_ASSIGNED` took the scheme word for the header's value and masked it, so the credential
# of any scheme but Bearer and Basic was logged (SEC.75).
_PARAM = r"""[\w-]+=(?:"[^"\r\n]*"|[^\s"',;]*)"""
_AUTH_HEADER = re.compile(rf"""(?P<head>(?<![\w.-])(?:[\w.-]*[_-])?(?:proxy-)?authorization["']?\s*(?:=|:)\s*(?P<quote>["'])?(?:[a-z][\w.+-]*\s+)?)"""
                          rf"""(?P<value>(?(quote)[^"'\r\n]+|(?:{_PARAM}(?:\s*,\s*{_PARAM})*|[^\s"',;]+)))""", re.IGNORECASE)
# Outside a header, `Bearer` or `Basic` marks a credential only before a word that looks like one (`_looks_secret`, the test `_assigned` makes
# after a space): it masked whatever word came next, so "basic checks passed" was logged as "basic XXXXXX passed" (SEC.75).
_BEARER = re.compile(r"(?P<head>\b(?:Bearer|Basic)\s+)(?P<value>[A-Za-z0-9._~+/=-]+)", re.IGNORECASE)
# An address's password ends at the last `@` before its host, where urllib and redis-py split the user from the host: it ended at the first
# `@` or quote, so the rest of a password holding one was logged (SEC.59).
_URL_CREDENTIALS = re.compile(r"(?P<head>\b[a-z][a-z0-9+.-]*://[^\s/:@\"']*:)(?P<value>[^\s/]+)(?=@[^\s/@]*(?:[/\s]|$))", re.IGNORECASE)
_URL_USERONLY = re.compile(r"(?P<head>\b(?:redis|rediss|unix)://:)(?P<value>[^\s/]+)(?=@[^\s/@]*(?:[/\s]|$))", re.IGNORECASE)

_lock = threading.Lock()
_registered = set()
_settings_seen = {"id": None, "values": frozenset()}
_ENV_NAME = re.compile(r"(?:PASSWORD|PASSWD|SECRET|TOKEN|API_?KEY|PRIVATE_KEY|ACCESS_KEY)", re.IGNORECASE)


def mask_value(value):
    """`value` masked: its first 4 characters, its last 2 and X's between; all X's when it has fewer than `MIN_PARTIAL` characters (it would show more than it hides). A value of `""` stays empty."""
    text = str(value)
    if len(text) < MIN_PARTIAL:
        return FILL * len(text)
    return text[:KEEP_FIRST] + FILL * (len(text) - KEEP_FIRST - KEEP_LAST) + text[-KEEP_LAST:]


def is_secret_name(name):
    """Whether a field, option or variable called `name` holds a secret."""
    return bool(_SENSITIVE_NAME.match(str(name)))


def register(value):
    """Makes `value` a known secret: it is masked wherever it appears in a line, whatever stands beside it."""
    text = str(value) if value is not None else ""
    if len(text) >= MIN_KNOWN:
        with _lock:
            _registered.add(text)


def forget_registered():
    """Forgets the values given to `register` (tests)."""
    with _lock:
        _registered.clear()
        _settings_seen.update(id=None, values=frozenset())


def _settings_secrets():
    """The values of the secret options of the settings now in force (`x-secret`), found again when the settings object changes."""
    try:
        from planetgen.util import settings
        current = settings.get_settings()
    except Exception:  # noqa: BLE001 -- a log line never fails because the settings do
        return frozenset()
    if _settings_seen["id"] == id(current):
        return _settings_seen["values"]
    found = set()
    try:
        for path, _info, meta in settings.iter_fields():
            if meta.get("x-secret"):
                node = current
                for part in path.split("."):
                    node = getattr(node, part)
                if isinstance(node, str) and len(node) >= MIN_KNOWN:
                    found.add(node)
    except Exception:  # noqa: BLE001 -- as above
        pass
    values = frozenset(found)
    _settings_seen.update(id=id(current), values=values)
    return values


def known_values():
    """Every secret value to search for, longest first (so one that holds another is masked whole)."""
    values = set(_registered) | _settings_secrets()
    for name, value in os.environ.items():
        if len(value) >= MIN_KNOWN and _ENV_NAME.search(name):
            values.add(value)
    return sorted(values, key=len, reverse=True)


def _looks_secret(text):
    """Whether a word that only a space follows a secret name with looks like a key: 12 characters or more with a letter and a digit."""
    return len(text) >= KEY_LENGTH and "=" not in text and any(c.isdigit() for c in text) and any(c.isalpha() for c in text)


def _auth_header(match):
    value = match.group("value")
    if value.lower() in ("bearer", "basic", "<withheld>", "(set)"):
        return match.group(0)            # a scheme with no credential after it, or a header already withheld
    return match.group("head") + mask_value(value)


def _bearer(match):
    value = match.group("value")
    return match.group("head") + mask_value(value) if _looks_secret(value) else match.group(0)


def _assigned(match):
    value = match.group("value")
    quote = value[0] if value[:1] in "\"'" and value[-1:] == value[:1] and len(value) >= 2 else ""
    inner = value[1:-1] if quote else value
    if not inner:
        return match.group(0)
    if inner in ("<withheld>", "(set)"):
        return match.group(0)
    if inner.upper() in ("YES", "NO") and match.string[:match.start()].lower().endswith("using "):
        return match.group(0)            # MySQL's "Access denied for user 'a'@'b' (using password: NO)" says whether one was given, not what it was (OPS.342)
    if match.group("sep").isspace() and not match.group("name").startswith("--") and (not _looks_secret(inner) or "." in match.group("name")):
        return match.group(0)            # "token ended" is a sentence; "token 9f8e7d6c5b4a" is a secret
    if inner.lower() in ("bearer", "basic"):
        return match.group(0)
    if not match.group("sep").isspace() and match.group("name").lower().endswith("authorization"):
        return match.group(0)            # an Authorization header is `_AUTH_HEADER`'s: its first word is the scheme, not the secret (SEC.75)
    return f"{match.group('name')}{match.group('sep')}{quote}{mask_value(inner)}{quote}"


def mask_addresses(text):
    """`text` with the password of every credentialed address in it masked (`scheme://user:password@host`) and nothing else: what a place
    that shows a setting holding an address uses (the Settings page, `config get`, a settings change: SEC.60), where the other rules of
    `mask_text` have no place. Anything but a string comes back as it is."""
    if not text or not isinstance(text, str):
        return text
    text = _URL_CREDENTIALS.sub(lambda m: m.group("head") + mask_value(m.group("value")), text)
    return _URL_USERONLY.sub(lambda m: m.group("head") + mask_value(m.group("value")), text)


def mask_text(text):
    """`text` with every secret in it masked (see the module note); text without one comes back unchanged."""
    if not text or not isinstance(text, str):
        return text
    text = mask_addresses(text)
    text = _AUTH_HEADER.sub(_auth_header, text)
    text = _BEARER.sub(_bearer, text)
    text = _ASSIGNED.sub(_assigned, text)
    for secret in known_values():
        if secret in text:
            text = text.replace(secret, mask_value(secret))
    return text


def mask_fields(fields):
    """A copy of the log fields `fields` with a secret-named field's value masked and every other string value scanned by `mask_text`."""
    if not fields:
        return fields
    shown = {}
    for name, value in fields.items():
        if isinstance(value, str):
            shown[name] = mask_value(value) if is_secret_name(name) and value not in ("<withheld>", "(set)") else mask_text(value)
        elif is_secret_name(name) and not isinstance(value, bool) and isinstance(value, (int, float)):
            shown[name] = mask_value(value)
        else:
            shown[name] = value
    return shown


def shell_patterns():
    """
    What `scripts/logrecord.sh`'s mask is generated with (SEC.74), as (variable, value) pairs that `logrecord.shell_vocabulary` writes into
    its block: the shell cannot import this module before the virtual environment exists, and the check it had, written there by hand, knew
    fewer words than `SECRET_WORDS` and only a first capital, so `MYSQL_PASSWORD=...` was logged whole with Python there. The two patterns
    are POSIX extended, matched in any case: `LOG_SECRET_NAME` says whether a name is a secret's (`_NAME`: one of the words but Bearer, a
    `key` word, a reset code, key or link), and `LOG_SECRET_HINT` whether a line may hold a secret by name at all (one of those, or Bearer
    or Basic), which sends it to `mask_text`. The rest is `mask_value`'s form and `_looks_secret`'s length.
    """
    words = "|".join(dict.fromkeys(word.replace("_", "[_-]?") for word in SECRET_WORDS if word != "bearer"))
    name = f"{words}|(^|[^a-z])key([^a-z]|$)|reset[_-]?(code|key|link)"
    return (("LOG_MASK_KEEP_FIRST", str(KEEP_FIRST)), ("LOG_MASK_KEEP_LAST", str(KEEP_LAST)), ("LOG_MASK_MIN_PARTIAL", str(MIN_PARTIAL)),
            ("LOG_MASK_FILL", FILL), ("LOG_MASK_KEY_LENGTH", str(KEY_LENGTH)), ("LOG_SECRET_NAME", name),
            ("LOG_SECRET_HINT", f"{name}|bearer|basic"))


__all__ = ["FILL", "KEEP_FIRST", "KEEP_LAST", "KEY_LENGTH", "MIN_PARTIAL", "forget_registered", "is_secret_name", "known_values", "mask_addresses",
           "mask_fields", "mask_text", "mask_value", "register", "shell_patterns"]
