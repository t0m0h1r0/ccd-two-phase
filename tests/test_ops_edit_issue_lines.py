"""tools/ops/edit_issue_lines.py（Issue の本文の名指した行だけを替える包み）の試験。gh と漏えいの検査は偽の run で受ける。
念のため、PATH には必ず失敗する gh だけを置き、認証の設定と値は空・無効にする（本物に届かない）。"""
import importlib.util
import io
import json
import os
import shutil
import subprocess
import tempfile

import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
spec = importlib.util.spec_from_file_location("edit_issue_lines", os.path.join(ROOT, "tools", "ops", "edit_issue_lines.py"))
EI = importlib.util.module_from_spec(spec)
spec.loader.exec_module(EI)

BODY = "# 表\n| 行 | 状態 |\n| G1 | 未 |\n| G2 | 済 |\n"
DEST = "t0m0h1r0/ccd-two-phase#145"


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    """本物の gh と認証が必ず失敗する環境と、偽の漏えいの検査の道具（中身は呼ばれない。呼び出しは FakeGH が受ける）。"""
    stub = tmp_path / "bin"
    stub.mkdir()
    (stub / "gh").write_text("#!/bin/sh\nexit 97\n")
    (stub / "gh").chmod(0o755)
    monkeypatch.setenv("PATH", str(stub))
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("GH_CONFIG_DIR", str(tmp_path / "no-gh-config"))
    monkeypatch.setenv("GH_HOST", "invalid.invalid")
    monkeypatch.setenv("GH_TOKEN", "invalid")
    monkeypatch.setenv("GITHUB_TOKEN", "invalid")
    for var, fname in (("LEAKCHECK", "fake_leakcheck.py"), ("LEAKCHECK_LOCAL", "fake_local.toml")):
        (tmp_path / fname).write_text("")
        monkeypatch.setenv(var, str(tmp_path / fname))
    assert shutil.which("gh") == str(stub / "gh")
    assert subprocess.run(["gh", "api", "user"], capture_output=True).returncode == 97


class FakeGH:
    def __init__(self, body=BODY, updates=("2026-12-06T00:00:00Z",), fail_patch=False, lose_write=False,
                 leak_code=0):
        self.body, self.updates, self.calls = body, list(updates), []
        self.fail_patch, self.lose_write = fail_patch, lose_write
        self.leak_code, self.checked = leak_code, []

    def __call__(self, argv, capture_output=True, text=True):
        self.calls.append(argv)
        if argv[0] == "python3":                                   # 偽の漏えいの検査
            with open(argv[-1], encoding="utf-8") as f:
                self.checked.append(f.read())
            return subprocess.CompletedProcess(argv, self.leak_code, "", "")
        assert argv[:2] == ["gh", "api"], argv
        a = argv[2:]
        if a[0] == "-X":
            if self.fail_patch:
                return subprocess.CompletedProcess(argv, 1, "", "gh: Server Error (HTTP 502)")
            with open(a[a.index("--input") + 1], encoding="utf-8") as f:
                new = json.load(f)["body"]
            if not self.lose_write:
                self.body = new
            return subprocess.CompletedProcess(argv, 0, "{}", "")
        t = self.updates.pop(0) if len(self.updates) > 1 else self.updates[0]
        return subprocess.CompletedProcess(argv, 0, json.dumps({"body": self.body, "updated_at": t}), "")


_DIRS = []                                         # files() の一時の場所。module の終わりに消す


def teardown_module():
    for d in _DIRS:
        shutil.rmtree(d, ignore_errors=True)


def files(old, new):
    d = tempfile.mkdtemp()
    _DIRS.append(d)
    po, pn = os.path.join(d, "old"), os.path.join(d, "new")
    with open(po, "w", encoding="utf-8") as f:
        f.write(old)
    with open(pn, "w", encoding="utf-8") as f:
        f.write(new)
    return po, pn


def run(argv, fake):
    out = io.StringIO()
    code = EI.main(argv, run=fake, out=out)
    return code, out.getvalue()


def patches(fake):
    return [c for c in fake.calls if "-X" in c]


def test_replaces_only_the_named_line():
    fake = FakeGH()
    po, pn = files("| G1 | 未 |\n", "| G1 | 済（B） |\n")
    code, out = run([DEST, "--old", po, "--new", pn], fake)
    assert code == 0 and "EDIT DONE" in out
    assert fake.body == "# 表\n| 行 | 状態 |\n| G1 | 済（B） |\n| G2 | 済 |\n"
    assert len(patches(fake)) == 1
    # E 7452168385 軽微：書く 1 回は PATCH で、その Issue の本文の端点（偽の gh は動詞を問わないので呼び出しの記録で見る）
    argv = patches(fake)[0]
    assert argv[:5] == ["gh", "api", "-X", "PATCH", "repos/t0m0h1r0/ccd-two-phase/issues/145"] and "--input" in argv


def test_multi_line_block_and_deletion():
    fake = FakeGH()
    po, pn = files("| G1 | 未 |\n| G2 | 済 |\n", "")
    code, _ = run([DEST, "--old", po, "--new", pn], fake)
    assert code == 0 and fake.body == "# 表\n| 行 | 状態 |\n"


def test_stops_when_old_line_is_absent_or_repeated_or_partial():
    for old in ("| G3 | 未 |\n", "| G1 |\n", "G1 | 未"):
        fake = FakeGH()
        po, pn = files(old, "x\n")
        code, out = run([DEST, "--old", po, "--new", pn], fake)
        assert code == 1 and "0 か所" in out and patches(fake) == [], old
    fake = FakeGH(body=BODY + "| G1 | 未 |\n")
    po, pn = files("| G1 | 未 |\n", "x\n")
    code, out = run([DEST, "--old", po, "--new", pn], fake)
    assert code == 1 and "2 か所" in out and patches(fake) == []


def test_stops_when_issue_changed_before_writing():
    """F の件の型：取った後に別の担当が書いた（updated_at が変わった）なら書かない。"""
    fake = FakeGH(updates=("2026-12-06T00:00:00Z", "2026-12-06T00:05:00Z"))
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    code, out = run([DEST, "--old", po, "--new", pn], fake)
    assert code == 1 and "更新された" in out and patches(fake) == []


def test_stops_when_updated_at_is_missing():
    """E 7452168385 軽微：updated_at が読めないと取り直しの比較が None 同士で通ってしまう。書かずに止まる。"""
    for t in (None, ""):
        fake = FakeGH(updates=(t,))
        po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
        code, out = run([DEST, "--old", po, "--new", pn], fake)
        assert code == 1 and "updated_at" in out and patches(fake) == [] and fake.body == BODY, t


def test_dry_run_does_not_write():
    fake = FakeGH()
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    code, out = run([DEST, "--old", po, "--new", pn, "--dry-run"], fake)
    assert code == 0 and "DRY-RUN" in out and patches(fake) == [] and fake.body == BODY


def test_write_failure_and_lost_write_are_reported():
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    code, out = run([DEST, "--old", po, "--new", pn], FakeGH(fail_patch=True))
    assert code == 1 and "失敗" in out
    code, out = run([DEST, "--old", po, "--new", pn], FakeGH(lose_write=True))
    assert code == 1 and "要確認" in out


def test_bad_usage():
    po, pn = files("a\n", "b\n")
    for argv in (["x", "--old", po, "--new", pn], [DEST, "--new", pn, "--old", po], [DEST, "--old", po],
                 [DEST, "--old", po, "--new", pn, "--force"]):
        code, out = run(argv, FakeGH())
        assert code == 1 and "使い方" in out, argv
    po2, pn2 = files("\n", "b\n")
    code, out = run([DEST, "--old", po2, "--new", pn2], FakeGH())
    assert code == 1 and "--old が空" in out


def test_number_only_and_bad_destinations_are_refused_before_gh(monkeypatch):
    """#905：番号だけの形と許さないリポジトリは、gh を呼ぶ前に止まる。環境の変数の行き先は読まない。"""
    monkeypatch.setenv("RESEARCH_REPO", "t0m0h1r0/ccd-two-phase")
    monkeypatch.setenv("POST_REPO", "t0m0h1r0/ccd-two-phase")
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    for dest in ("145", "#145", "t0m0h1r0/other#145", "someone/ccd-two-phase#145", "t0m0h1r0/ccd-two-phase #145",
                 "t0m0h1r0/ccd-two-phase/../x#145", "T0M0H1R0/ccd-two-phase#145", "t0m0h1r0/ccd-two-phase",
                 "t0m0h1r0/ccd-two-phase#", "t0m0h1r0/ccd-two-phase#0145", "t0m0h1r0/ccd-two-phase#1a",
                 "t0m0h1r0/ccd-two-phase#1#2"):
        fake = FakeGH()
        code, out = run([dest, "--old", po, "--new", pn], fake)
        assert code == 1 and "EDIT STOP" in out and fake.calls == [], dest


@pytest.mark.parametrize("repo", ["t0m0h1r0/basilisk-cupy", "t0m0h1r0/ccd-two-phase", "t0m0h1r0/ai-research-harness"])
def test_writes_to_the_named_repository_after_the_leak_check(repo):
    fake = FakeGH()
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    code, out = run([repo + "#7", "--old", po, "--new", pn], fake)
    assert code == 0 and "%s#7" % repo in out
    assert all(c[c.index("api") + 1:][0 if "-X" not in c else 2] == "repos/%s/issues/7" % repo
               for c in fake.calls if c[0] == "gh")
    # 検査は 1 回、post_checked.sh と同じ呼び方で、替えた後の本文の全体を、書く前に見る
    assert fake.checked == [fake.body] and fake.body != BODY
    check = [c for c in fake.calls if c[0] == "python3"][0]
    assert check[:6] == ["python3", "-I", os.environ["LEAKCHECK"], "--local", os.environ["LEAKCHECK_LOCAL"], "text"]
    assert fake.calls.index(check) < fake.calls.index(patches(fake)[0])


@pytest.mark.parametrize("leak_code", [1, 2, -9])
def test_does_not_write_when_the_leak_check_fails(leak_code):
    fake = FakeGH(leak_code=leak_code)
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    code, out = run([DEST, "--old", po, "--new", pn], fake)
    assert code == 1 and "検査が通らない" in out and len(fake.checked) == 1
    assert patches(fake) == [] and fake.body == BODY


@pytest.mark.parametrize("var", ["LEAKCHECK", "LEAKCHECK_LOCAL"])
@pytest.mark.parametrize("value", [None, "", "no-such-file"])
def test_does_not_write_without_the_leak_check_tool(monkeypatch, tmp_path, var, value):
    if value is None:
        monkeypatch.delenv(var)
    else:
        monkeypatch.setenv(var, str(tmp_path / value) if value else "")
    fake = FakeGH()
    po, pn = files("| G1 | 未 |\n", "| G1 | 済 |\n")
    code, out = run([DEST, "--old", po, "--new", pn], fake)
    assert code == 1 and "検査の道具" in out and fake.checked == []
    assert patches(fake) == [] and fake.body == BODY
