"""F その 36: tools/ops/post_checked.sh posts only when the leak check exits 0 (fake leakcheck and fake gh).
#905: the destination is an argument only (<owner>/<repo>#<number>); no default, no number-only form, no POST_REPO."""

import os
import subprocess

import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SH = os.path.join(ROOT, "tools", "ops", "post_checked.sh")
NEW, OLD, HARNESS = "t0m0h1r0/ccd-two-phase", "t0m0h1r0/basilisk-cupy", "t0m0h1r0/ai-research-harness"
FIVE = NEW + "#5"
ARGS = [["comment", FIVE, "BODY"], ["edit-body", FIVE, "BODY"], ["pr", NEW, "br", "題", "BODY"]]

# the fake gh logs its arguments; asked for .html_url it prints a URL made from the requested path
FAKE_GH = r'''#!/usr/bin/env bash
echo "$*" >> "%s"
for a in "$@"; do case "$a" in repos/*) p=${a#repos/} ;; esac; done
case "$*" in *"--jq .html_url"*) echo "https://github.com/$p" ;; *) echo 123 ;; esac
'''


def call(tmp_path, args, leak_exit=0, tools=True, body="本文", only=None, post_repo=None):
    b = tmp_path / "bin"
    b.mkdir(parents=True, exist_ok=True)
    (b / "gh").write_text(FAKE_GH % (tmp_path / "gh.log"))
    (b / "gh").chmod(0o755)
    lc = tmp_path / "leakcheck.py"
    lc.write_text("import sys\nif 'LEAK' in open(sys.argv[-1], encoding='utf-8').read():\n    sys.exit(1)\n"
                  "sys.exit(%d)\n" % leak_exit)                    # fails on the word LEAK in the checked text
    loc = tmp_path / "local.toml"
    loc.write_text("")
    f = tmp_path / "body.md"
    f.write_text(body)
    cfg = tmp_path / "ghcfg"                                # the real gh fails here: no config, an invalid token
    cfg.mkdir(exist_ok=True)
    env = dict(os.environ, PATH="%s:%s" % (os.path.abspath(str(b)), os.environ["PATH"]), GH_CONFIG_DIR=str(cfg),
               GH_TOKEN="invalid-token-for-tests")
    env.pop("GITHUB_TOKEN", None)
    env.pop("POST_REPO", None)
    if post_repo is not None:
        env["POST_REPO"] = post_repo
    env.pop("LEAKCHECK", None)
    env.pop("LEAKCHECK_LOCAL", None)
    if tools:
        env.update(LEAKCHECK=str(lc), LEAKCHECK_LOCAL=str(loc))
    if only == "LEAKCHECK":                              # one of the two set (E on #512)
        env.update(LEAKCHECK=str(lc))
    if only == "LEAKCHECK_LOCAL":
        env.update(LEAKCHECK_LOCAL=str(loc))
    r = subprocess.run(["bash", SH] + [a.replace("BODY", str(f)) for a in args], env=env, capture_output=True, text=True)
    log = tmp_path / "gh.log"
    r.log = log.read_text() if log.exists() else ""
    return r


def run(tmp_path, args, **kw):
    r = call(tmp_path, args, **kw)
    return r.returncode, r.log


def refused(r):
    """A usage error: exit 64, nothing reaches gh, one line of reason."""
    assert r.returncode == 64 and r.log == "" and r.stdout == "", (r.returncode, r.log, r.stdout)
    assert r.stderr.startswith("post_checked: ") and r.stderr.count("\n") == 1, r.stderr
    return r.stderr


@pytest.mark.parametrize("args", ARGS)
def test_posts_only_when_the_check_passes(tmp_path, args):
    rc, log = run(tmp_path / "ok", args)
    assert rc == 0 and log.count("\n") == 1
    rc, log = run(tmp_path / "leak", args, leak_exit=1)
    assert rc == 2 and log == ""
    rc, log = run(tmp_path / "notool", args, tools=False)
    assert rc == 2 and log == ""
    rc, log = run(tmp_path / "empty", args, body="")
    assert rc == 2 and log == ""


def test_the_requests(tmp_path):
    assert "repos/%s/issues/5/comments" % NEW in run(tmp_path / "c", ARGS[0])[1]
    assert "-X PATCH repos/%s/issues/5 " % NEW in run(tmp_path / "e", ARGS[1])[1]
    log = run(tmp_path / "p", ARGS[2])[1]
    assert "repos/%s/pulls" % NEW in log and "head=br" in log and "base=main" in log


@pytest.mark.parametrize("args,path", list(zip(ARGS, ["issues/5/comments", "issues/5", "pulls"])))
def test_one_line_with_the_url_is_printed(tmp_path, args, path):
    r = call(tmp_path, args)
    assert r.returncode == 0 and r.stdout == "https://github.com/%s/%s\n" % (NEW, path), r.stdout


@pytest.mark.parametrize("only", ["LEAKCHECK", "LEAKCHECK_LOCAL"])
def test_one_tool_variable_missing_stops(tmp_path, only):
    rc, log = run(tmp_path, ARGS[0], tools=False, only=only)
    assert rc == 2 and log == ""


def test_the_pr_title_is_checked(tmp_path):
    """E on #512 (important 1): a leak in the title stops the PR; the same title in a clean run passes."""
    rc, log = run(tmp_path / "t", ["pr", NEW, "br", "題 LEAK", "BODY"])
    assert rc == 2 and log == ""
    rc, log = run(tmp_path / "b", ARGS[0], body="本文 LEAK")
    assert rc == 2 and log == ""
    rc, log = run(tmp_path / "ok", ARGS[2])
    assert rc == 0 and "title=題" in log


def test_the_pr_branch_name_is_checked(tmp_path):
    """E on #512 7352187143 (minor 1): the head branch is published too."""
    rc, log = run(tmp_path, ["pr", NEW, "br-LEAK", "題", "BODY"])
    assert rc == 2 and log == ""


def test_the_fake_gh_is_the_one_called(tmp_path):
    """A canary: the request reaches the fake gh (its log), never the real one."""
    rc, log = run(tmp_path, ARGS[0])
    assert rc == 0 and log.startswith("api repos/%s/issues/5/comments" % NEW)


@pytest.mark.parametrize("dest", [NEW, OLD, HARNESS])
@pytest.mark.parametrize("post_repo", [None, HARNESS, NEW, "someone/other"])
def test_the_argument_alone_selects_the_repository(tmp_path, dest, post_repo):
    """#905: the request goes to the repository named in the argument, whatever POST_REPO says."""
    for tag, args, want in [("c", ["comment", dest + "#128", "BODY"], "api repos/%s/issues/128/comments " % dest),
                            ("e", ["edit-body", dest + "#128", "BODY"], "api -X PATCH repos/%s/issues/128 " % dest),
                            ("p", ["pr", dest, "br", "題", "BODY"], "api repos/%s/pulls " % dest)]:
        rc, log = run(tmp_path / tag, args, post_repo=post_repo)
        assert rc == 0 and log.startswith(want), (tag, rc, log)


@pytest.mark.parametrize("mode", ["comment", "edit-body"])
@pytest.mark.parametrize("post_repo", [None, NEW, HARNESS])
def test_a_number_alone_is_refused(tmp_path, mode, post_repo):
    """#905: the old form (a number only) stops, with or without POST_REPO."""
    err = refused(call(tmp_path, [mode, "5", "BODY"], post_repo=post_repo))
    assert "<owner>/<repo>#<番号>" in err


def test_the_old_pr_form_is_refused(tmp_path):
    """#905: pr without a destination stops, also with POST_REPO set."""
    refused(call(tmp_path, ["pr", "br", "題", "BODY"], post_repo=NEW))


@pytest.mark.parametrize("bad", ["someone/basilisk-cupy", "t0m0h1r0/other", "t0m0h1r0/basilisk-cupy/../x",
                                 "t0m0h1r0/basilisk-cupy ", "", "someone/ccd-two-phase", "t0m0h1r0/ccd-two-phase/../x",
                                 "t0m0h1r0/ccd-two-phase ", "ccd-two-phase", "T0M0H1R0/ccd-two-phase"])
def test_other_repos_are_refused(tmp_path, bad):
    for tag, args in [("c", ["comment", bad + "#5", "BODY"]), ("e", ["edit-body", bad + "#5", "BODY"]),
                      ("p", ["pr", bad, "br", "題", "BODY"])]:
        refused(call(tmp_path / tag, args, post_repo=NEW))


@pytest.mark.parametrize("target", [NEW, NEW + "#", NEW + "#0", NEW + "#05", NEW + "#5a", NEW + "#-5", NEW + "#5/../6",
                                    NEW + "#5#6", NEW + "#5 ", "#5"])
def test_a_bad_target_is_refused(tmp_path, target):
    refused(call(tmp_path, ["comment", target, "BODY"]))


@pytest.mark.parametrize("args", [[], ["comment"], ["comment", FIVE], ["comment", FIVE, "BODY", "extra"],
                                  ["edit-body", FIVE, "BODY", "extra"], ["pr", NEW, "br", "題", "BODY", "extra"],
                                  ["post", FIVE, "BODY"]])
def test_a_wrong_form_is_refused(tmp_path, args):
    refused(call(tmp_path, args))


def test_the_old_name_still_runs_the_leak_check(tmp_path):
    """C #635 (minor): with either research name the leak check still stops the post (nothing reaches gh)."""
    for tag, dest in [("o", OLD), ("n", NEW)]:
        rc, log = run(tmp_path / tag, ["comment", dest + "#5", "BODY"], body="本文 LEAK")
        assert rc == 2 and log == ""
