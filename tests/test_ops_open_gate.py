"""#902: tools/ops/open_gate.py opens only on a permit line in main's docs/now.md (temporary local git remote)."""
import importlib.util
import os
import shutil
import subprocess
import sys

import pytest

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "ops", "open_gate.py")
_spec = importlib.util.spec_from_file_location("open_gate", SRC)
OG = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(OG)

VER, GROUP = "4a80f4fc", "粘性の跳び（256 点）"
PERMIT = "許す：%s %s" % (VER, GROUP)


def now(*inside, before=(), after=()):
    return "\n".join(["# いま", "", *before, "## 未開封の値", "表の説明。", *inside, "## 計算の枠", *after, ""])


def git(cwd, *args):
    subprocess.run(["git", "-C", str(cwd), *args], check=True, capture_output=True)


@pytest.fixture
def clones(tmp_path, monkeypatch):
    """publish(text) puts text into the remote main's docs/now.md; reader is a clone made before that."""
    for k in [k for k in os.environ if k.startswith("GIT_")]:
        monkeypatch.delenv(k)
    for k, v in {"GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1", "GIT_AUTHOR_NAME": "t",
                 "GIT_AUTHOR_EMAIL": "t", "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t"}.items():
        monkeypatch.setenv(k, v)
    remote, writer, reader = tmp_path / "remote.git", tmp_path / "writer", tmp_path / "reader"
    git(tmp_path, "init", "-q", "--bare", "-b", "main", str(remote))
    git(tmp_path, "clone", "-q", str(remote), str(writer))

    def publish(text, path="docs/now.md"):
        (writer / "docs").mkdir(exist_ok=True)
        (writer / path).write_text(text, encoding="utf-8")
        git(writer, "add", "-A")
        git(writer, "commit", "-q", "--allow-empty", "-m", "now")
        git(writer, "push", "-q", "origin", "HEAD:main")

    publish(now())
    git(tmp_path, "clone", "-q", str(remote), str(reader))
    return publish, reader, remote


def stops(reader, version=VER, group=GROUP):
    with pytest.raises(OG.NotOpen) as e:
        OG.require_open(version, group, repo=str(reader))
    assert str(e.value).startswith("開かない：") and "\n" not in str(e.value)
    return str(e.value)


@pytest.mark.parametrize("line", [PERMIT, "- " + PERMIT, "  " + PERMIT + "  "])
def test_permit_line_opens_after_fetch(clones, line):
    publish, reader, _ = clones
    publish(now(line))  # after the reader was cloned: only the fetch can see it
    assert len(OG.require_open(VER, GROUP, repo=str(reader))) == 40


def test_no_line_other_version_other_group(clones):
    publish, reader, _ = clones
    assert "が無い" in stops(reader)
    publish(now(PERMIT))
    for version, group in [("4a80f4f", GROUP), ("4a80f4fcd", GROUP), (VER, "粘性の跳び"), (VER, "エネルギー"),
                           (VER + " 粘性の跳び（256", "点）")]:
        stops(reader, version, group)


@pytest.mark.parametrize("line", [PERMIT + "（予定）", PERMIT + " まだ", "開くまで " + PERMIT, "| " + PERMIT + " |",
                                  "`" + PERMIT + "`", "<!-- " + PERMIT + " -->", "- - " + PERMIT])
def test_line_with_other_characters_does_not_count(clones, line):
    publish, reader, _ = clones
    publish(now(line))
    stops(reader)


def test_line_outside_the_section(clones):
    publish, reader, _ = clones
    publish(now(before=[PERMIT, "## 目的", PERMIT], after=[PERMIT]))
    stops(reader)


def test_main_cannot_be_fetched(clones):
    publish, reader, remote = clones
    publish(now(PERMIT))
    OG.require_open(VER, GROUP, repo=str(reader))  # the reader's origin/main now holds the permit
    shutil.rmtree(remote)
    assert "git fetch" in stops(reader)


def test_main_has_no_now_md(clones):
    publish, reader, _ = clones
    publish(now(PERMIT), path="docs/other.md")
    git(reader.parent / "writer", "rm", "-q", "docs/now.md")
    publish("x", path="docs/other.md")
    assert "git show" in stops(reader)


def test_command_reads_main_not_the_working_tree(clones):
    publish, reader, _ = clones
    (reader / "tools" / "ops").mkdir(parents=True)
    shutil.copy(SRC, reader / "tools" / "ops")
    (reader / "docs" / "now.md").write_text(now(PERMIT), encoding="utf-8")  # only in the working tree

    def run(*args):
        return subprocess.run([sys.executable, str(reader / "tools" / "ops" / "open_gate.py"), *args],
                              capture_output=True, text=True, encoding="utf-8")

    r = run(VER, GROUP)
    assert r.returncode == 1 and r.stderr.startswith("開かない：") and r.stderr.count("\n") == 1 and not r.stdout
    assert run(VER).returncode == 1
    publish(now(PERMIT))
    r = run(VER, GROUP)
    assert r.returncode == 0 and r.stdout.startswith("開いてよい：")
