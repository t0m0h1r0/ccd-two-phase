"""#902: before a reading script opens a sealed value, ask the permit list in main's docs/now.md.

A permit is one whole line "許す：<table version> <group>" in the section "## 未開封の値" (only spaces around it and a
leading "- " are ignored). No such line, or main cannot be fetched or read: stop. Only origin/main is read, never the
working tree. Call it at the head of the reading script, before any value is read:

    from tools.ops.open_gate import require_open
    require_open("<table version>", "<group>")      # not permitted: SystemExit (status 1) with one line

    python3 tools/ops/open_gate.py <table version> <group>      # 0: permitted; 1: the reason in one line
"""
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MAIN = "refs/remotes/origin/main"
SECTION = "## 未開封の値"


class NotOpen(SystemExit):
    """Not permitted. A SystemExit, so that ``except Exception`` in a caller does not swallow it."""


def _git(repo, *args):
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0")
    try:
        r = subprocess.run(["git", "-C", repo, *args], env=env, capture_output=True, check=True, timeout=120)
        return r.stdout.decode("utf-8")
    except (OSError, subprocess.SubprocessError, UnicodeDecodeError) as e:
        raise NotOpen("開かない：main の now.md が読めない（git %s が失敗、%s）" % (args[0], type(e).__name__))


def require_open(table_version, group, repo=REPO):
    """Return the commit of origin/main that permits (table_version, group); raise NotOpen otherwise."""
    if table_version.split() != [table_version] or not group or group.strip() != group:
        raise NotOpen("開かない：表の版は空白の無い 1 語、組は前後に空白の無い字で渡す")
    # the explicit refspec makes origin/main the fetched commit even in a clone that does not track main
    _git(repo, "fetch", "-q", "origin", "+refs/heads/main:" + MAIN)
    sha = _git(repo, "rev-parse", "--verify", MAIN).strip()
    want, inside = "許す：%s %s" % (table_version, group), False
    for line in _git(repo, "show", sha + ":docs/now.md").splitlines():
        if line.startswith(("# ", "## ")):
            inside = line.rstrip() == SECTION
        elif inside and line.strip().removeprefix("- ").strip() == want:
            return sha
    raise NotOpen("開かない：main（%s）の now.md の「未開封の値」の節に、行「%s」が無い" % (sha[:8], want))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise NotOpen("使い方：python3 tools/ops/open_gate.py <表の版> <組>")
    print("開いてよい：main %s の許しの行が在る" % require_open(*sys.argv[1:])[:8])
