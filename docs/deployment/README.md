# Deploying planetGen

planetGen's web interface is one Flask app: every page and the JSON API
(`/api`). It runs from a git checkout, reads `config.json` at the repo
root, and talks to one MySQL server and one Redis server
(`redis.url` in [`config.json`](../reference/config.md); the Generate page's jobs,
the work queue, the rate limits and the login lockouts run on it). This page compares the
supported ways to host it and covers what they share. Each guide has the
full steps for its platform.

## Choose a platform

| Platform | Guide | Web server | App server | Install scripts | Admin Generate page | HTTPS | Good for |
|---|---|---|---|---|---|---|---|
| Linux (Debian, Ubuntu) | [Apache](apache.md) | Apache2 | mod_wsgi (daemon mode) | `install.sh`, `update.sh` do everything but the vhost | Works | certbot `--apache` | The reference setup; least manual work |
| Linux | [nginx](nginx.md) | nginx | gunicorn under systemd | `install.sh`, `update.sh`, plus a systemd unit and a site file | Works | certbot `--nginx` | Servers that already run nginx |
| Linux | [Caddy](caddy.md) | Caddy | gunicorn under systemd | As for nginx | Works | Automatic | The shortest web server config |
| macOS | [macOS](macos.md) | Homebrew nginx | gunicorn under launchd | `install.sh` | Works | certbot or your own certificate | A Mac you already have. macOS Server is discontinued |
| A rented server | [VPS and PaaS](paas.md) | Any Linux option | Any Linux option | As on Linux | Works | As on Linux | Hosting you don't run at home |

Whatever the platform, on Linux add [fail2ban](fail2ban.md) to ban
addresses that keep guessing admin passwords.

## What every setup has in common

- **The downloaded data sets.** Setup downloads the published data the generator reads into `/var/cache/planetgen/datasets` (or `PLANETGEN_DATA_DIR`), and a bulk run refuses to start without them. Every set, its URLs and how to install it by hand are in the [External files](../../README.md#external-files) section of the README.

- **One process, five threads.** Apache's `WSGIDaemonProcess
  processes=1 threads=5`, gunicorn `--workers 1 --threads 5`. The rate limits and login lockouts count on
  Redis (`ratelimit.storage_uri` empty = the server in `redis.url`), so
  more processes share them; `memory://` is only right with one process
  ([`api.md`](../reference/api.md#rate-limiting)).
- **Threads, because of the live job log.** The admin Generate page streams
  a running job's output over Server-Sent Events (`/admin/generate/jobs/<id>/stream`,
  ADM.22). Each open stream holds one of the five threads, so the app
  server must be threaded (the settings above are; a single-threaded
  worker would be held by one viewer). A response ends after about 40
  seconds, under mod_wsgi's `request-timeout=60`, and the browser
  reconnects by itself, resuming where it stopped. A proxy in front must
  not buffer the stream (the response sends `X-Accel-Buffering: no` for
  nginx).
- **The same entry point.** Every app server loads `src/html/wsgi.py`
  and its `application` object. gunicorn, from planetGen's own virtual environment
  (`/usr/local/planetgen/venv`, [apache.md](apache.md#planetgens-own-python)):
  `/usr/local/planetgen/venv/bin/gunicorn --pythonpath
  <checkout>/src/html wsgi:application`.
- **Static files from the web server.** `/static/` maps to
  `src/html/static/`, with `X-Content-Type-Options: nosniff`. A URL with
  `?v=` (every page adds the release version) is cached for a year
  (`public, max-age=31536000, immutable`); one without is `no-cache`.
  Nothing else in the checkout is served from disk. Every other URL goes
  to the app, including the old `/<name>.py` page URLs, which the app
  redirects.
- **Security headers from the app.** The app sets
  `Content-Security-Policy`, `X-Frame-Options`, `X-Content-Type-Options`,
  `Referrer-Policy`, and `Strict-Transport-Security` on HTTPS requests.
  Don't repeat them in the web server.
- **HTTPS.** The admin session cookie is `Secure`, so `/login` and the
  admin pages only work over HTTPS.
- **A 60-second limit** on a request, compression for text responses,
  and a 1 MB request body limit (the API only takes small JSON bodies).
- **Runtime directories** owned by the account the app runs as, mode
  750: the Galaxy Map tile cache (`tile_cache.dir`, default
  `/var/cache/planetgen/tiles`) and the Generate jobs (`jobs.dir`,
  default `/var/lib/planetGen/jobs`). On Linux, `install.sh` and
  `update.sh` create both (`examples/apache/create-cache-dir.sh`), and
  move jobs left in the old default, `/var/lib/planetgen/jobs`, into the
  new one (a running job stays until it finishes).
- **Root does not trust the folders `config.json` names (SEC.44).** The Settings
  page can rewrite `config.json`, so `create-cache-dir.sh`, `set-permissions.sh`,
  `setup-debug-log.sh` and the `update.log` start ask `examples/apache/rootpaths.py`
  before they make, re-own or write into the tile cache, the jobs folder, the
  debug log or the log folder. A path passes when it is plain (letters, digits and
  `_ . / + @ : -`), sits under `/var/lib`, `/var/cache`, `/var/log`, `/srv`, `/opt`, a home
  folder (`/home`, `/Users`: a user may install there on a shared machine, so
  the folders on the way may be the user's, never the web user's, and none may
  start with a dot), the checkout or a folder listed in root's
  `PLANETGEN_ROOT_PATH_PARENTS`, is not a system service's folder, has no
  symbolic link on the way, has no folder above it that the web user can
  change (root-owned elsewhere), and, if it exists, is already the web user's, left by an
  earlier run or empty. A refused folder is skipped with a warning; the install or
  update goes on. A folder given in root's own environment
  (`PLANETGEN_TILE_CACHE_DIR`, `PLANETGEN_JOBS_DIR`, `PLANETGEN_LOG_FILE`,
  `PLANETGEN_LOG_DIR`) is the operator's and is not checked.
- **The code belongs to root; the web user owns only its own folders
  (SEC.37).** `install.sh` and `update.sh` run git, Python and the scripts in
  the checkout (`/var/lib/planetGen`) as root, so nothing there that the web
  user can write may ever run as root. Everything in the checkout is root's
  with the web user's group (`www-data` on Debian and Ubuntu), read-only to
  the web user: directories 750, files 640, scripts and `*.py` files 750.
  Only the `state/` directory (770: the maintenance flag, the secret key,
  the backups and `config.json`), the Generate jobs directory and the tile
  cache and log folders belong to the web user (`www-data:www-data`).
  `config.json` lives in `state/` so the Settings page can replace it, and
  `/var/lib/planetGen/config.json` is a root-owned link to it; the first
  `update.sh` after this change moves an old plain `config.json` there. The
  bytecode is compiled as root. A fresh `install.sh` and an `update.sh` end
  with the same ownership because both run `set-permissions.sh`. The virtual environment (`/usr/local/planetgen/venv`) and the
  NLTK corpus stay root's, since `install.sh` and `update.sh` run their
  Python as root. The web server is kept out of the checkout by the
  directory rules in the example Apache site: nothing is served from disk
  but `static/`, and nothing runs but the WSGI app. The debug log, when
  `debug` is on, belongs to the app's account, mode 0660. On Linux
  `install.sh` and `update.sh` set all of this (`set-permissions.sh`,
  `setup-debug-log.sh`); the macOS guide gives the manual equivalent.
- **Redis settings.** Redis holds the work queue, rate limits and
  login lockouts, and out of the box keeps nothing on disk between
  saves, so a crash loses all of it. [`examples/redis/planetgen.conf`](../../examples/redis/planetgen.conf)
  turns on the append-only file (`appendonly yes`, `appendfsync
  everysec`), `maxmemory-policy noeviction`, a `maxmemory 4gb` guard and
  a loopback-only `bind`. Add those lines to your Redis config (on Debian
  and Ubuntu `/etc/redis/redis.conf`, or end it with `include
  /path/to/planetgen.conf`) and restart Redis. `install.sh` and
  `update.sh` check the running server and, for each setting that is off,
  print the exact line to add; they never edit your Redis config. One
  Redis serves everything. Give it a user with a password and switch
  the passwordless `default` user off ([`examples/redis/planetgen-acl.conf`](../../examples/redis/planetgen-acl.conf)
  has the lines): loopback keeps the network out, not the other users of the
  machine, and a queued job names a function a worker runs. The steps, in
  order, for a new and for an existing install, are in
  [INSTALL.md](../../INSTALL.md) ("Give Redis a user and a password");
  `redis.url` then carries the password
  (`redis://planetgen:PASSWORD@127.0.0.1:6379/0`). `install.sh` and
  `update.sh` warn, with those lines, while the passwordless user is on; the
  warning goes away when the connection logs in as a user of its own.
- **The NLTK `words` corpus** somewhere the app's account can read:
  `/usr/local/share/nltk_data` on Linux and macOS, or a folder named by
  `NLTK_DATA`.
- **An optional population pass.** After the database step, the install
  and update scripts ask whether to run `planetgen population`
  (species, civilizations, territories): y/N, default N after 30
  seconds, and skipped when there is no terminal or console to ask on.
  `POPULATION=1` runs it without asking. It
  can be run by hand any time.

## The job engine service

Generation, the cache warm-up and the site's slow jobs run in the **job engine**, a service of its own, not inside the web server (OPS.434).
Restarting Apache, gunicorn, nginx or Caddy does not touch a running job. The web app and the command line never start the engine: when it
is not running they say "the engine is not running" and leave their request, which the engine serves when it is back.

| Platform | The engine | Start, stop, look |
|---|---|---|
| Linux with systemd (Apache, nginx or Caddy) | [`planetgen-engine.service`](../../examples/systemd/planetgen-engine.service); `install.sh` and `update.sh` install it with the maintenance units and start it the first time | `sudo systemctl status planetgen-engine`, `journalctl -u planetgen-engine`, `sudo systemctl restart planetgen-engine` |
| macOS | [`org.planetgen.engine.plist`](../../examples/macos/org.planetgen.engine.plist), copied to `/Library/LaunchDaemons/` like the gunicorn one ([macOS guide](macos.md)) | `sudo launchctl kickstart -k system/org.planetgen.engine`, log `/usr/local/planetgen/log/engine.log` |
| Windows (WSL2 or a native service) | run `python -m planetgen.cli.engine run` under a service wrapper such as NSSM (restart on exit), as the web server's user ([Windows guide](WINDOWS.md)) | the wrapper's own tools |
| A developer machine | `python -m planetgen.cli.engine run` in a terminal | Ctrl+C stops it |

The unit restarts the engine five seconds after any exit and has no start limit; it starts after MySQL and Redis but never requires them, so
a restart of either leaves the engine running and waiting with a back-off (1s doubling to 1m) until the server answers. A systemd watchdog
(`WatchdogSec=60`) restarts an engine whose loop hangs. During an update the engine waits and starts again when the update ends; `update.sh`
runs its own engine for the cache warm-up. Turn on Redis's append-only file ([`examples/redis/planetgen.conf`](../../examples/redis/planetgen.conf))
so a Redis restart loses at most a second of requests. The reasoning is in
[`docs/design/operations/engine-fault-tolerance.md`](../design/operations/engine-fault-tolerance.md).

An update starts the engine again only when the pull changed what it runs (everything except pages, notes and tests, listed in `scripts/data/engine_unaffected_paths.txt`). It stops the unit after the update has drained the runs (up to 15 minutes, the unit's stop limit), starts it again before the update ends, and the runs the update drained go on in the new engine with the finished units kept. The update's last line says whether the engine was restarted or left running.

## Behind a reverse proxy: `proxy_fix`

With Apache and mod_wsgi, Apache owns the client's connection, so the app
sees the client's real address and whether the request came over HTTPS.
With nginx, Caddy or Apache's `mod_proxy` in front of gunicorn,
the app only sees the proxy. Then:

- every visitor has the proxy's address, so they all share one
  rate-limit budget, and a few visitors can get everyone a 429;
- every request looks like plain HTTP, so the app never sends
  `Strict-Transport-Security`;
- the debug log records the proxy's address for every request.

`config.json`'s `proxy_fix` fixes this. Each field is the number of
proxies to trust for one header:

```json
"proxy_fix": {"x_for": 1, "x_proto": 1, "x_host": 0}
```

`x_for` takes the client address from `X-Forwarded-For`, `x_proto` the
scheme from `X-Forwarded-Proto`, `x_host` the host from
`X-Forwarded-Host`. All three are 0 by default, which changes nothing.
The environment variables `PLANETGEN_PROXY_FIX_X_FOR`, `_X_PROTO` and
`_X_HOST` override the file. See [`config.md`](../reference/config.md).

Rules:

- Use 1 for one proxy on the same machine, which is every guide here.
  Leave `x_host` at 0: every example passes the original `Host` header
  through.
- Only turn it on when the app server can be reached **only** through
  that proxy: a Unix socket, or `127.0.0.1`. Anyone who can reach the app
  server directly can set these headers and choose their own address.
- The proxy must set or append the headers. nginx, Caddy and Apache's
  `mod_proxy` do, as configured in the examples.
- Leave it at 0 under Apache + mod_wsgi.

Check it: request a page over HTTPS and look for
`Strict-Transport-Security` in the response. With `debug` on, the debug
log's `API request: ... from <address>` lines should show the client's
address, not `127.0.0.1`.

## MySQL accounts

planetGen needs MySQL 8.0.19 or later (MariaDB is not supported). One
account is used everywhere: the generation CLIs, `planetgen.cli.migrate` (run by
`install.sh` and `update.sh`), and the web app's reads and writes. There
is no separate read-only or write account to configure:
`WRITE_MYSQL_CONFIG` and `CONTROL_MYSQL_CONFIG` reuse `MYSQL_CONFIG`
(`src/planetgen/api/config.py`). Set it once in `config.json`'s `mysql`
section (or `PLANETGEN_MYSQL_*`; see [`config.md`](../reference/config.md)).

That account creates and changes the schema, so it needs full rights on
the game database (`mysql.database`, default `planetgen`), on the
**control schema** (`control_database`, default `planetgen_control`,
which `planetgen.cli.migrate` creates: admin logins, sessions, API keys, audit
log; see [`database-schema.md`](../reference/database-schema.md#the-control-schema)),
and on any other game databases that share the prefix. For example:

```sql
CREATE DATABASE planetgen CHARACTER SET utf8mb4 COLLATE utf8mb4_unicode_ci;
CREATE USER 'planetgen'@'localhost' IDENTIFIED BY 'a long random password';
GRANT ALL PRIVILEGES ON `planetgen%`.* TO 'planetgen'@'localhost';
```

Use `'planetgen'@'%'` (or the web host's address) when MySQL runs on
another machine. If you want the web app on a less privileged account
than the one `install.sh` runs as, give the web app's process its own
`PLANETGEN_MYSQL_USER`/`_PASSWORD`. That account still needs `SELECT`,
`INSERT`, `UPDATE` and `DELETE` on the game and control schemas, because
the admin pages and the API's write endpoints write through it.

## The first admin login

The first `planetgen.cli.migrate` run against an empty control schema creates the
admin `admin` with a random password and prints it once, in a boxed
block (on Linux, in `install.sh`'s step 2/8). Only its hash is stored.
Log in at `https://<your site>/login`; you are sent to `/account` to
choose your own username and password, and the other admin pages stay
locked until you do. If the password is lost, see
[`api.md`](../reference/api.md#resetting-the-admin-login).

## Updating a running site

`sudo ./update.sh` takes the **update guard** (`planetgen.cli.update_guard`, `planetgen/admin/updateguard.py`)
before it changes anything, so the only thing that runs is the update:

1. **It lists the running and queued work** (a Generate job, a `planetgen` run from the command line, jobs on the
   shared queues, an orbital update, a Galaxy Map warm-up from an earlier update) and **stops, having changed and
   canceled nothing, unless you agree to cancel it** (DB.29). On a terminal it asks (y/N) and waits 30 seconds:
   silence is a no. A run started by systemd or cron, or with no terminal, asks nothing and takes that as no: it
   refuses with exit status 1 and names the work; add `--yes` to cancel it: `sudo ./update.sh --yes`. Each piece is stopped through its own
   cancel path and the update waits (up to 10 minutes) until none is left; one that does not stop is reported and the update stops before any change.
2. **It closes the site**: maintenance mode on with the cause "update" and a lock, `update.lock`, in the state
   folder (`/var/lib/planetGen/state`). Visitors get the "being updated" page; admins can still sign in.
3. **Nothing new starts** until the update ends: the Generate page and the API refuse to queue work ("the site is
   being updated"), the queue's workers exit with status 75, and the orbital update exits with 75 without moving
   anything (its timer simply tries again at its next firing).
4. **A good update opens the site again** at its end (a closing an admin made earlier stays; the conversion to the
   spherical sector grid keeps the site closed until the new Galaxy Map is built). **A failed update leaves the
   site closed**, says which step failed and how to open it, because the database may be half migrated:
   `python3 -m planetgen.cli.maintenance off`. The lock is released, so `./update.sh` can be run again.

A job whose worker was killed (the out-of-memory killer, a restart) used to stay "running" in Redis for ever and hold
the update; the guard and every worker now clear such a job when they start. When a job is stuck some other way,
`sudo ./update.sh --reset-jobs` (or `python3 -m planetgen.cli.reset_jobs` on its own, `--dry-run` to only look) stops
what the guard lists, asks the supervisor to stop every job it forked, and empties the jobs table and the work lease of the
control database and the run records in Redis (and any keys an older release's RQ left; the caches stay). It cancels
without asking, so use it when nothing needs to finish.

`python3 -m planetgen.cli.migrate` run by hand does the same when it has something to migrate (`--yes`
works there too). `update.sh` never edits your Redis configuration or your Apache site.

## After deploying

Run the [server checklist](server-checklist.md). It has the commands
for each platform.
