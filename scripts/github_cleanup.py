#!/usr/bin/env python3
"""
Finds and deletes dead branches on GitHub, with no username or password.

    python scripts/github_cleanup.py                 list what is dead and why, change nothing (the default)
    python scripts/github_cleanup.py --delete        delete the dead branches
    python scripts/github_cleanup.py --restore [NAME ...]   put deleted branches back from the restore list (all, or the names given)
    python scripts/github_cleanup.py --config PATH   use another settings file (default: github.json in the repo root)

The settings file may also hold "token" (a GitHub token); the environment is safer, and the file is git-ignored either way.

Settings live in `github.json` (git-ignored; copy `github.example.json` to start). Missing keys fall back to `DEFAULTS`, the example's values except
that `protected_branches` also holds "master". With `"dry_run": false` in the settings, a run without `--dry-run` deletes.

Login: the `gh` CLI if it is installed and logged in (`gh auth login` once), else a token from the environment variable named by
`token_env` (default GH_TOKEN, then GITHUB_TOKEN). With neither it exits with a one-line message and touches nothing.

A branch is dead only when it is not protected, is not the default branch, is not in `keep_branches`, has no open pull request,
its tip commit is older than `keep_recent_days` (a brand-new session branch still sits on main's tip and would look merged), and
all of its work is on the default branch: either its tip is already inside it (a normal merge or fast-forward), or a merged pull
request with this branch name used this tip, or a commit that this tip contains, as its head (squash and rebase merges leave the
tip outside main). A branch with unmerged commits is never deleted; one whose pull request was closed without merging is kept
and says so. What would be deleted is always printed first. Each branch is deleted only if it is still at the SHA the scan saw.
Every dead branch's name, SHA, reason and date go to `restore_log` BEFORE its delete, so nothing is lost if a run stops half way.
Its commits stay on GitHub (they are in main, or in the merged pull request's `refs/pull/N/head`), so `--restore` re-creates the
branch from that SHA with no checkout; `git push origin <sha>:refs/heads/<name>` does the same by hand.
The scan is slow one call at a time, so it runs `workers` calls at once.
Any token is masked in every output line: first 4 and last 2 characters, X's between (OPS.333).
"""
import argparse
import datetime
import json
import os
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
"""str: The checkout, where the settings file and the restore list are."""
DEFAULTS = {
    "owner": "dwhagar", "repo": "planetGen", "auth": "gh", "token_env": "GH_TOKEN",
    "protected_branches": ["main", "master"], "protected_prefixes": [],
    "keep_branches": ["claude/project-thread-ekbfd8"],
    "keep_recent_days": 3, "workers": 8,
    "dry_run": True,
    "restore_log": "github-cleanup-restore.tsv",
}
"""dict: The settings a key missing from the settings file takes."""


SECRETS = []
"""list: The tokens read so far (from the settings or the environment), which `mask` hides in every line printed."""


def mask(text):
    """Hides any known token: first 4 and last 2 characters kept, X's between."""
    for t in SECRETS:
        if t and len(t) > 6:
            text = text.replace(t, t[:4] + "X" * (len(t) - 6) + t[-2:])
    return text


def die(msg):
    """Stops with `msg` (tokens masked) as the one line of the exit."""
    sys.exit(mask(f"github_cleanup: {msg}"))


def load_config(path):
    """The settings: `DEFAULTS` overlaid with the file at `path` when it exists (its keys starting with `_` left out).
    A token or key it holds is added to `SECRETS`."""
    cfg = dict(DEFAULTS)
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            cfg.update({k: v for k, v in json.load(f).items() if not k.startswith("_")})
    SECRETS.extend(str(cfg[k]) for k in ("token", "key") if cfg.get(k))
    return cfg


class Api:
    """GitHub REST through gh when asked for and usable, else through a token."""

    def __init__(self, cfg):
        """Takes the token (the settings', then the environment's) and uses gh unless the settings ask for the token
        (`"auth": "token"`) or gh is missing or not logged in; stops when it has neither."""
        self.base = f"repos/{cfg['owner']}/{cfg['repo']}"
        self.token = (cfg.get("token") or os.environ.get(cfg["token_env"]) or os.environ.get("GITHUB_TOKEN")
                      or os.environ.get("GH_TOKEN"))
        SECRETS.append(self.token)
        gh_ok = shutil.which("gh") is not None and subprocess.run(
            ["gh", "auth", "status"], capture_output=True).returncode == 0
        if cfg["auth"] == "token":
            self.use_gh = False
        else:
            self.use_gh = gh_ok
        if not self.use_gh and not self.token:
            die("no GitHub login found: run 'gh auth login' or set GH_TOKEN (or GITHUB_TOKEN) to a token with repo access.")

    def call(self, method, path, ok404=False):
        """One REST call (`path` under api.github.com) and its JSON answer (`{}` for an empty one); `None` for a 404 when
        `ok404`. Any other failure raises `RuntimeError` with its message masked."""
        if self.use_gh:
            r = subprocess.run(["gh", "api", "-X", method, path], capture_output=True, text=True)
            if r.returncode != 0:
                if ok404 and "404" in r.stderr + r.stdout:
                    return None
                raise RuntimeError(mask((r.stderr or r.stdout).strip()))
            return json.loads(r.stdout) if r.stdout.strip() else {}
        req = urllib.request.Request(f"https://api.github.com/{path}", method=method, headers={
            "Authorization": f"Bearer {self.token}", "Accept": "application/vnd.github+json"})
        try:
            with urllib.request.urlopen(req) as resp:
                body = resp.read()
                return json.loads(body) if body else {}
        except urllib.error.HTTPError as e:
            if ok404 and e.code == 404:
                return None
            raise RuntimeError(mask(f"HTTP {e.code} {e.read().decode()[:200]}"))

    def post_ref(self, name, sha):
        """Creates the branch `name` at `sha`."""
        if self.use_gh:
            r = subprocess.run(["gh", "api", "-X", "POST", f"{self.base}/git/refs", "-f", f"ref=refs/heads/{name}",
                                "-f", f"sha={sha}"], capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError(mask((r.stderr or r.stdout).strip()))
            return
        req = urllib.request.Request(f"https://api.github.com/{self.base}/git/refs", method="POST", headers={
            "Authorization": f"Bearer {self.token}", "Accept": "application/vnd.github+json"},
            data=json.dumps({"ref": f"refs/heads/{name}", "sha": sha}).encode())
        try:
            urllib.request.urlopen(req).read()
        except urllib.error.HTTPError as e:
            raise RuntimeError(mask(f"HTTP {e.code} {e.read().decode()[:200]}"))

    def pages(self, path):
        """Every item of a listing, 100 a page, until a page comes back short."""
        sep = "&" if "?" in path else "?"
        n = 1
        while True:
            chunk = self.call("GET", f"{path}{sep}per_page=100&page={n}")
            yield from chunk
            if len(chunk) < 100:
                return
            n += 1


def scan(api, cfg):
    """`(dead, kept)`: `[(name, sha, why)]` of the branches whose work is all on the default branch, and `[(name, why)]`
    of the others (protected, kept by name, the head of an open pull request, too new, closed without merging, or with
    unmerged work)."""
    info = api.call("GET", api.base)
    default = info["default_branch"]
    branches = {b["name"]: b["commit"]["sha"] for b in api.pages(f"{api.base}/branches")}
    prs = list(api.pages(f"{api.base}/pulls?state=all"))
    open_heads = {p["head"]["ref"] for p in prs if p["state"] == "open"}
    merged_shas = {p["head"]["sha"] for p in prs if p.get("merged_at")}
    merged_by_ref, closed_by_ref = {}, {}
    for p in prs:
        if p["state"] == "open" or p["head"]["repo"] is None:
            continue
        (merged_by_ref if p.get("merged_at") else closed_by_ref).setdefault(p["head"]["ref"], []).append(p)
    protected = set(cfg["protected_branches"]) | set(cfg["keep_branches"]) | {default}
    cutoff = datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(days=cfg["keep_recent_days"])

    def judge(item):
        name, sha = item
        if name in protected or any(name.startswith(p) for p in cfg["protected_prefixes"]):
            return ("kept", name, "protected or kept by name")
        if name in open_heads:
            return ("kept", name, "open pull request")
        # Nothing ahead of the default branch: the tip is inside it. Else a merged pull request that used this tip.
        cmp = api.call("GET", f"{api.base}/compare/{default}...{sha}")
        if cmp["ahead_by"] == 0:
            why = "merged into " + default
        elif sha in merged_shas:
            why = "squash or rebase merged"
        elif any(api.call("GET", f"{api.base}/compare/{p['head']['sha']}...{sha}")["ahead_by"] == 0
                 for p in merged_by_ref.get(name, [])):
            why = "inside a merged pull request of this name"
        else:
            closed = closed_by_ref.get(name)
            return ("kept", name, "has unmerged work" + (f", pull request #{closed[0]['number']} closed without merging"
                                                         if closed else ""))
        date = api.call("GET", f"{api.base}/commits/{sha}")["commit"]["committer"]["date"]
        if datetime.datetime.fromisoformat(date.replace("Z", "+00:00")) > cutoff:
            return ("kept", name, f"tip is newer than {cfg['keep_recent_days']} days (a live session branch?)")
        return ("dead", name, sha, why)

    with ThreadPoolExecutor(max_workers=max(1, int(cfg["workers"]))) as pool:
        results = list(pool.map(judge, sorted(branches.items())))
    dead = [(r[1], r[2], r[3]) for r in results if r[0] == "dead"]
    kept = [(r[1], r[2]) for r in results if r[0] == "kept"]
    return dead, kept


def restore(api, cfg, names):
    """Re-creates the branches in the restore list (all of them, or just `names`) at their logged SHA, newest log line
    winning, and skips any that exist now; gives 1 when one failed."""
    log = os.path.join(ROOT, cfg["restore_log"])
    if not os.path.exists(log):
        die(f"no restore list at {log}")
    want, failed = {}, 0
    with open(log, encoding="utf-8") as lf:
        for line in lf:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and (not names or parts[0] in names):
                want[parts[0]] = parts[1]
    for name, sha in want.items():
        if api.call("GET", f"{api.base}/git/ref/heads/{name}", ok404=True) is not None:
            print(f"exists  {name}"); continue
        try:
            api.post_ref(name, sha)
            print(f"restored {name} at {sha[:10]}")
        except RuntimeError as e:
            failed += 1; print(mask(f"FAILED  {name}: {e}"))
    return 1 if failed else 0


def main():
    """Scans, prints what it keeps and what is dead, and unless it is a dry run deletes each dead branch that is still at
    the SHA the scan saw, adding its name and SHA to the restore list once it is deleted; gives 1 when a delete failed."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--delete", action="store_true", help="really delete (overrides dry_run in the settings)")
    ap.add_argument("--dry-run", action="store_true", help="change nothing (overrides --delete)")
    ap.add_argument("--restore", nargs="*", metavar="NAME", help="re-create deleted branches from the restore list (all, or the names given)")
    ap.add_argument("--config", default=os.path.join(ROOT, "github.json"))
    a = ap.parse_args()
    cfg = load_config(a.config)
    # A dry run unless `--delete` is given or the settings turn dry runs off; `--dry-run` wins over both.
    dry = a.dry_run or not (a.delete or not cfg["dry_run"])
    api = Api(cfg)
    if a.restore is not None:
        return restore(api, cfg, set(a.restore))
    dead, kept = scan(api, cfg)
    for name, why in kept:
        print(f"keep    {name}  ({why})")
    for name, sha, why in dead:
        print(f"{'would delete' if dry else 'delete'}  {name}  ({why})")
    if dry:
        print(f"DRY RUN, nothing changed: {len(dead)} dead, {len(kept)} kept. Use --delete to remove the dead ones.")
        return 0
    done = failed = 0
    log = os.path.join(ROOT, cfg["restore_log"])
    with open(log, "a", encoding="utf-8") as lf:
        for name, sha, why in dead:
            cur = api.call("GET", f"{api.base}/git/ref/heads/{name}", ok404=True)
            if cur is None:
                print(f"gone    {name}"); continue
            if cur["object"]["sha"] != sha:
                print(f"SKIPPED {name} (moved since the scan)"); continue
            # The restore line is written before the delete, so a run that stops half way has lost nothing.
            lf.write(f"{name}\t{sha}\t{why}\t{datetime.date.today()}\n"); lf.flush()
            try:
                api.call("DELETE", f"{api.base}/git/refs/heads/{name}")
                done += 1
                print(f"deleted {name}")
            except RuntimeError as e:
                failed += 1; print(mask(f"FAILED  {name}: {e}"))
    print(f"done: {done} deleted, {failed} failed. Restore list: {log}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
