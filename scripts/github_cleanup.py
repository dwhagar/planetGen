#!/usr/bin/env python3
"""
Finds and deletes dead branches on GitHub, with no username or password.

    python scripts/github_cleanup.py                 list what is dead and why, change nothing (the default)
    python scripts/github_cleanup.py --delete        delete the dead branches
    python scripts/github_cleanup.py --config PATH   use another settings file (default: github.json in the repo root)

The settings file may also hold "token" (a GitHub token); the environment is safer, and the file is git-ignored either way.

Settings live in `github.json` (git-ignored; copy `github.example.json` to start). Missing keys fall back to `DEFAULTS`, the example's values except
that `protected_branches` also holds "master". With `"dry_run": false` in the settings, a run without `--dry-run` deletes.

Login: the `gh` CLI if it is installed and logged in (`gh auth login` once), else a token from the environment variable named by
`token_env` (default GH_TOKEN, then GITHUB_TOKEN). With neither it exits with a one-line message and touches nothing.

A branch is dead only when it is not protected, is not the default branch, has no open pull request, and all of its work is on the
default branch: either its tip is already inside it (a normal merge or fast-forward), or a merged pull request used exactly this
tip as its head (squash and rebase merges leave the tip outside main). A branch with unmerged commits is never deleted.
What would be deleted is always printed first. Each branch is deleted only if it is still at the SHA the scan saw. Every deleted
branch's name and SHA go to `restore_log`, so `git push origin <sha>:refs/heads/<name>` brings it back.
Any token is masked in every output line: first 4 and last 2 characters, X's between (OPS.333).
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import urllib.error
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
"""str: The checkout, where the settings file and the restore list are."""
DEFAULTS = {
    "owner": "dwhagar", "repo": "planetGen", "auth": "gh", "token_env": "GH_TOKEN",
    "protected_branches": ["main", "master"], "protected_prefixes": [],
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
    of the others (protected, the head of an open pull request, or with unmerged work)."""
    info = api.call("GET", api.base)
    default = info["default_branch"]
    branches = {b["name"]: b["commit"]["sha"] for b in api.pages(f"{api.base}/branches")}
    prs = list(api.pages(f"{api.base}/pulls?state=all"))
    open_heads = {p["head"]["ref"] for p in prs if p["state"] == "open"}
    merged_shas = {p["head"]["sha"] for p in prs if p.get("merged_at")}
    protected = set(cfg["protected_branches"]) | {default}
    dead, kept = [], []
    for name, sha in sorted(branches.items()):
        if name in protected or any(name.startswith(p) for p in cfg["protected_prefixes"]):
            kept.append((name, "protected")); continue
        if name in open_heads:
            kept.append((name, "open pull request")); continue
        # Nothing ahead of the default branch: the tip is inside it. Else a merged pull request whose head was exactly this tip.
        cmp = api.call("GET", f"{api.base}/compare/{default}...{sha}")
        if cmp["ahead_by"] == 0:
            dead.append((name, sha, "merged into " + default)); continue
        if sha in merged_shas:
            dead.append((name, sha, "squash or rebase merged")); continue
        kept.append((name, "has unmerged work"))
    return dead, kept


def main():
    """Scans, prints what it keeps and what is dead, and unless it is a dry run deletes each dead branch that is still at
    the SHA the scan saw, adding its name and SHA to the restore list once it is deleted; gives 1 when a delete failed."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--delete", action="store_true", help="really delete (overrides dry_run in the settings)")
    ap.add_argument("--dry-run", action="store_true", help="change nothing (overrides --delete)")
    ap.add_argument("--config", default=os.path.join(ROOT, "github.json"))
    a = ap.parse_args()
    cfg = load_config(a.config)
    # A dry run unless `--delete` is given or the settings turn dry runs off; `--dry-run` wins over both.
    dry = a.dry_run or not (a.delete or not cfg["dry_run"])
    api = Api(cfg)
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
            try:
                api.call("DELETE", f"{api.base}/git/refs/heads/{name}")
                lf.write(f"{name}\t{sha}\n"); lf.flush()
                done += 1
            except RuntimeError as e:
                failed += 1; print(mask(f"FAILED  {name}: {e}"))
    print(f"done: {done} deleted, {failed} failed. Restore list: {log}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
