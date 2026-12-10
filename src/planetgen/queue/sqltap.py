# planetgen/queue/sqltap.py

"""
The SQL tap of the independence harness (OPS.241): what tables a command touches, read from the statements it sends.

`tables_of(sql)` names the tables a statement reads and the tables it writes (a table in the `FROM` or `JOIN` of a `SELECT`, or of the subquery of a write, is a read; the target of an
`INSERT`, `REPLACE`, `UPDATE`, `DELETE`, `TRUNCATE`, `LOAD DATA`, `ALTER`, `DROP`, `CREATE`, `RENAME`, `OPTIMIZE` or `ANALYZE` is a write; a `LOCK TABLES` names a lock of each table;
`GET_LOCK('name')` is a lock of the named lock, whether the name is a quoted literal or a parameter: `tables_of(sql, params)`). A multi-table `DELETE t FROM table t JOIN ...` writes the tables its aliases stand for (TEST.931), and a list of tables (`FROM a x, b y`, `DROP TABLE a, b`, `RENAME TABLE a TO b, c TO d`) is read whole. Schema reads (`information_schema`, `SHOW`, `DESCRIBE`, `SET`) touch no table. `Tap` is the context manager that records, for the command that
is running (`Tap.running`), what its statements touch by wrapping the driver's cursors (`pymysql`), so every connection of the process is read, whoever opened it.

The declarations the tap is held to are in `queue/touches.py`.
"""

import contextlib
import re
import threading

_COMMENT = re.compile(r"/\*.*?\*/|--[^\n]*|#[^\n]*", re.S)
"""re.Pattern: A comment of a statement: `/* ... */` over any number of lines, or `--` or `#` to the end of its line."""

_STRING = re.compile(r"'(?:[^'\\]|\\.|'')*'|\"(?:[^\"\\]|\\.)*\"")
"""re.Pattern: A string literal, in single quotes (a doubled quote and a backslash escape stay inside it) or in double quotes."""

_NAME = r"`?([A-Za-z_][\w$]*)`?(?:\.`?([A-Za-z_][\w$]*)`?)?"
"""str: The pattern of a name, with or without backticks, alone or as `schema.table`: group 1 is the first name and group 2 the second (`None` for a name alone). `_table` reads a match of it."""

_WRITE_TARGET = re.compile(
    r"\b(?:INSERT\s+(?:IGNORE\s+)?INTO|REPLACE\s+INTO|INSERT\s+IGNORE|REPLACE|UPDATE\s+(?:IGNORE\s+)?|DELETE\s+(?:QUICK\s+)?(?:IGNORE\s+)?FROM|TRUNCATE\s+(?:TABLE\s+)?"
    r"|LOAD\s+DATA\s+(?:LOCAL\s+)?INFILE\s+\S+\s+(?:IGNORE\s+|REPLACE\s+)?INTO\s+TABLE|ALTER\s+(?:IGNORE\s+)?TABLE|DROP\s+TABLE\s+(?:IF\s+EXISTS\s+)?"
    r"|CREATE\s+(?:TEMPORARY\s+)?TABLE\s+(?:IF\s+NOT\s+EXISTS\s+)?|RENAME\s+TABLE|OPTIMIZE\s+(?:NO_WRITE_TO_BINLOG\s+)?TABLE|ANALYZE\s+(?:NO_WRITE_TO_BINLOG\s+)?TABLE"
    r"|CREATE\s+(?:UNIQUE\s+)?INDEX\s+\S+\s+ON|DROP\s+INDEX\s+\S+\s+ON)\s*" + _NAME, re.I)
"""re.Pattern: The words that open a write (the statements the module docstring lists; `CREATE INDEX` and `DROP INDEX` write the table after their `ON`) with the name of the table written after them
(`_NAME`'s groups)."""

_SOURCE_WORD = re.compile(r"\b(FROM|STRAIGHT_JOIN|JOIN|USING)\b", re.I)
"""re.Pattern: A word after which a table is read: `FROM`, `JOIN`, `STRAIGHT_JOIN` and the `USING` of `DELETE FROM a USING a JOIN b`. `_sources` reads the list that follows it."""

_ALIAS = re.compile(r"\s*(?:AS\s+)?`?([A-Za-z_]\w*)`?", re.I)
"""re.Pattern: The alias after a table's name; group 1 is the word, which is none when it is one of `_NOT_ALIASES`."""

_NOT_ALIASES = {"where", "join", "inner", "left", "right", "cross", "natural", "straight_join", "on", "using", "group", "order", "limit", "having", "union", "set", "for", "lock", "window",
                "partition", "values", "select", "as", "outer", "force", "use", "ignore", "to", "into"}
"""set: The words (lower case) that may follow a table's name and are no alias of it."""

_MULTI_DELETE = re.compile(r"^\s*DELETE\s+(?:(?:LOW_PRIORITY|QUICK|IGNORE)\s+)*(?!FROM\b)(.+?)\s+FROM\b", re.I | re.S)
"""re.Pattern: The head of a multi-table `DELETE a, b FROM ...`; group 1 is the list of the tables or aliases that rows are deleted from."""

_TABLE_LIST = re.compile(r"^\s*(?:RENAME|ANALYZE|OPTIMIZE|DROP)\s+(?:TEMPORARY\s+)?(?:NO_WRITE_TO_BINLOG\s+)?TABLES?\s+(?:IF\s+EXISTS\s+)?(.*)$", re.I | re.S)
"""re.Pattern: `RENAME TABLE`, `ANALYZE TABLE`, `OPTIMIZE TABLE` and `DROP TABLE`; group 1 is the list of tables after it (`a TO b, c TO d` for a `RENAME`)."""

_PLACEHOLDER = re.compile(r"%\(\w+\)s|%s|\?")
"""re.Pattern: A parameter of a statement: `%s`, `%(name)s` or `?`."""

_GET_LOCK_PARAM = re.compile(r"\bGET_LOCK\s*\(\s*(%\(\w+\)s|%s|\?)", re.I)
"""re.Pattern: `GET_LOCK(` with its name given as a parameter; group 1 is the parameter."""


def _sources(text):
    """
    `[(table, alias)]` of every table the `FROM`, `JOIN`, `STRAIGHT_JOIN` and `USING` of `text` name. After a `FROM` or `USING` the whole comma list is read (`FROM a x, b y`); a `JOIN` names one table. A subquery in their place
    names none (its own `FROM` is found by the scan), and `alias` is `None` for a table with none.
    """
    found = []
    for word in _SOURCE_WORD.finditer(text):
        position, comma = word.end(), word.group(1).upper() in ("FROM", "USING")
        while True:
            name = re.compile(r"\s*" + _NAME).match(text, position)
            if name is None:
                break
            table, position = _table(name), name.end()
            alias = _ALIAS.match(text, position)
            if alias is not None and alias.group(1).lower() not in _NOT_ALIASES:
                position, alias = alias.end(), alias.group(1)
            else:
                alias = None
            if table:
                found.append((table, alias))
            after = re.compile(r"\s*,").match(text, position)
            if not comma or after is None:
                break
            position = after.end()
    return found


def _placeholder_locks(text, params):
    """The names of the locks `GET_LOCK(%s, ...)` takes from `params` (a tuple or list for `%s`, a dict for `%(name)s`)."""
    names = set()
    for match in _GET_LOCK_PARAM.finditer(text):
        token = match.group(1)
        try:
            if token.startswith("%("):
                value = params[token[2:-2]]
            else:
                value = params[len(_PLACEHOLDER.findall(text[:match.start(1)]))]
        except (KeyError, IndexError, TypeError):
            continue
        if isinstance(value, (str, bytes)):
            names.add(value.decode("utf-8", "replace") if isinstance(value, bytes) else value)
    return names


_LOCK_TABLES = re.compile(r"\bLOCK\s+TABLES\b(.*)", re.I | re.S)
"""re.Pattern: `LOCK TABLES`; group 1 is everything after it, the list of the tables locked."""

_GET_LOCK = re.compile(r"\bGET_LOCK\s*\(\s*'([^']*)'", re.I)
"""re.Pattern: `GET_LOCK('name'`; group 1 is the name of the lock."""

_SCHEMA = {"information_schema", "performance_schema", "mysql", "sys"}
"""set: The schemas of the server itself (lower case): a `schema.table` in one of them is no table of a command."""

_NOT_TABLES = {"dual", "select", "values", "lateral", "unnest"}
"""set: The words (lower case) that may stand where a table's name would and are none."""

_TEMPORARY = re.compile(r"\bCREATE\s+TEMPORARY\s+TABLE\s+(?:IF\s+NOT\s+EXISTS\s+)?`?([A-Za-z_][\w$]*)`?", re.I)
"""re.Pattern: `CREATE TEMPORARY TABLE`; group 1 is the name of the table made."""


_ON_DUPLICATE = re.compile(r"\bON\s+DUPLICATE\s+KEY\s+UPDATE\b.*", re.I | re.S)
"""re.Pattern: `ON DUPLICATE KEY UPDATE` and everything after it, which `_clean` takes out of a statement (it names columns, and its `UPDATE` would read as a write to one)."""


def _clean(sql):
    """The statement with its comments removed and every string literal reduced to `''` (a table name in a string is not a table), except the name `GET_LOCK` is given."""
    locks = _GET_LOCK.findall(_COMMENT.sub(" ", sql))
    text = _ON_DUPLICATE.sub(" ", _STRING.sub("''", _COMMENT.sub(" ", sql)))      # `ON DUPLICATE KEY UPDATE col = ...` names columns, not a table
    return text, locks


def _table(match):
    """The table a match of `_NAME` names, or `None` where it names none: of `schema.table` the table, unless the schema is one of `_SCHEMA`; of a name alone that name, unless it is one of `_NOT_TABLES`."""
    schema, name = match.group(1), match.group(2)
    if name is not None:
        return None if schema.lower() in _SCHEMA else name
    return None if schema.lower() in _NOT_TABLES else schema


def tables_of(sql, params=None):
    """
    `(reads, writes, locks)` of one statement: three sorted tuples of names. `params` are the parameters the statement is sent with: a `GET_LOCK(%s, ...)` is a lock of the name it is given. A table that is both read and written by the statement is in both. A name that a `WITH` clause gives to a subquery is not
    a table and is left out.
    """
    text, locks = _clean(sql)
    ctes = {name.lower() for name in re.findall(r"\bWITH\s+(?:RECURSIVE\s+)?`?(\w+)`?\s+AS\s*\(|\)\s*,\s*`?(\w+)`?\s+AS\s*\(", text, re.I) for name in name if name}
    reads, writes, lockset = set(), set(), set(f"lock:{name}" for name in locks)
    if params:
        lockset.update(f"lock:{name}" for name in _placeholder_locks(text, params))
    head = text.lstrip().split(None, 1)[0].upper() if text.strip() else ""
    if head in ("SET", "SHOW", "DESCRIBE", "DESC", "EXPLAIN", "USE", "BEGIN", "COMMIT", "ROLLBACK", "START", "SAVEPOINT", "RELEASE", "KILL", "FLUSH"):
        return (), (), tuple(sorted(lockset))
    lock = _LOCK_TABLES.search(text)
    if lock:
        for item in lock.group(1).split(","):
            found = re.match(r"\s*" + _NAME, item)
            name = _table(found) if found else None
            if name:
                lockset.add(f"lock:{name}")
                (writes if re.search(r"\bWRITE\b", item, re.I) else reads).add(name)
        return tuple(sorted(reads)), tuple(sorted(writes)), tuple(sorted(lockset))
    sources = _sources(text)
    for match in _WRITE_TARGET.finditer(text):
        name = _table(match)
        if name:
            writes.add(name)
    listed = _TABLE_LIST.match(text)
    if listed:        # `DROP TABLE a, b`, `ANALYZE TABLE a, b`, `RENAME TABLE a TO b, c TO d`: every table of the list
        for part in listed.group(1).split(","):
            for piece in re.split(r"\s+TO\s+", part, flags=re.I):
                found = re.compile(r"\s*" + _NAME).match(piece)
                name = _table(found) if found else None
                if name:
                    writes.add(name)
    multi = _MULTI_DELETE.match(text)
    if multi:         # `DELETE c FROM t c JOIN ...`: the rows of each name listed go, and a name is a table or the alias of one in the `FROM`
        stands_for = {alias.lower(): table for table, alias in sources if alias}
        for item in multi.group(1).split(","):
            found = re.compile(r"\s*" + _NAME).match(item)
            name = found.group(2) or found.group(1) if found else None
            if name:
                writes.add(stands_for.get(name.lower(), name))
    for table, _alias in sources:
        if table.lower() not in ctes:
            reads.add(table)
    # `INSERT ... SELECT` and `UPDATE ... JOIN` name a table once as a target and, in a join, as a source; a table in `FROM` of a `DELETE` is a target already counted
    if head == "DELETE":
        reads.difference_update(writes)
    return tuple(sorted(reads)), tuple(sorted(writes)), tuple(sorted(lockset))


class Tap:
    """
    Records, per command, the tables the statements of this process touch while that command runs. `with Tap() as tap:` wraps `pymysql`'s cursors; `tap.running(kind)` is the context a command's
    unit (or cut, or end hook) runs in; `tap.touched[kind]` is `{"reads": set, "writes": set, "locks": set}`; a table the process creates `TEMPORARY` is left out (`tap.temporary`). A statement sent while no command is running is kept under `None`.
    """

    def __init__(self):
        """
        Nothing recorded yet. `touched` maps a command (or `None`) to what its statements touched and `temporary` holds the names of the temporary tables made; `_local` keeps each thread's stack of
        the commands that are running and `_originals` the cursor methods that were wrapped, to put back. `statements` is an empty list that nothing here adds to.
        """
        self.touched = {}
        self.statements = []
        self.temporary = set()
        self._local = threading.local()
        self._originals = []

    def _stack(self):
        """This thread's stack of the commands that are running (the last is the one a statement is recorded for), made at its first use."""
        stack = getattr(self._local, "stack", None)
        if stack is None:
            stack = self._local.stack = []
        return stack

    @contextlib.contextmanager
    def running(self, kind):
        """The statements sent in this block (by this thread) are `kind`'s."""
        stack = self._stack()
        stack.append(kind)
        try:
            yield
        finally:
            stack.pop()

    def record(self, sql, params=None):
        """Adds one statement, sent with `params`, to the command that is running."""
        stack = self._stack()
        kind = stack[-1] if stack else None
        sql = sql if isinstance(sql, str) else sql.decode("utf-8", "replace")
        self.temporary.update(_TEMPORARY.findall(sql))      # a temporary table is one connection's own: no other command can touch it
        reads, writes, locks = tables_of(sql, params)
        reads, writes = [name for name in reads if name not in self.temporary], [name for name in writes if name not in self.temporary]
        slot = self.touched.setdefault(kind, {"reads": set(), "writes": set(), "locks": set()})
        slot["reads"].update(reads)
        slot["writes"].update(writes)
        slot["locks"].update(locks)

    def __enter__(self):
        """Wraps `execute` and `executemany` of `pymysql`'s `Cursor` class, so every statement any cursor of the process sends as text or bytes is recorded (`record`) before it runs. Returns the tap."""
        import pymysql.cursors
        tap = self
        for cls in (pymysql.cursors.Cursor,):
            for method in ("execute", "executemany"):
                original = getattr(cls, method)

                def wrapped(self_, query, *args, _original=original, **kwargs):
                    if isinstance(query, (str, bytes)):
                        tap.record(query, (args[0] if args else kwargs.get("args")) if method == "execute" else None)
                    return _original(self_, query, *args, **kwargs)

                wrapped.__name__ = method
                self._originals.append((cls, method, original))
                setattr(cls, method, wrapped)
        return self

    def __exit__(self, *_exc):
        """Puts the wrapped cursor methods back. An exception of the block is passed on."""
        for cls, method, original in reversed(self._originals):
            setattr(cls, method, original)
        self._originals.clear()
        return False
