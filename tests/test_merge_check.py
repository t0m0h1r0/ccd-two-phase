"""The user's instruction 30 item 3 (merge condition), with C's and E's review of #501 applied. The fixtures are REAL
gh api output (#498, #499, #478: user, author_association, time, body kept). Every check has a mutant that must fail
the battery (instruction 30 item 2)."""

import copy
import importlib.util
import json
import os
import pathlib
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_ops_copy import copied  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OPS = os.path.join(ROOT, "tools", "ops")
spec = importlib.util.spec_from_file_location("merge_check", os.path.join(OPS, "merge_check.py"))
MC = importlib.util.module_from_spec(spec)
spec.loader.exec_module(MC)


def fx(n):
    return json.load(open(os.path.join(ROOT, "tests", "fixtures", "pr%d_comments.json" % n), encoding="utf-8"))


def com(body, t, assoc="OWNER"):
    return {"user": {"login": "x"}, "author_association": assoc, "created_at": t, "body": body}


H = "2a0d7a160836f9eaa3c7f46a5f9896702473087a"
C_OK = "【C 監修】#498（head `2a0d7a1`）の確認：**判定：OK**。\n方式の同一性：該当なし（作用素を作る・選ぶ PR ではない）"
E_OK = "【E 品質保証】#498（head `2a0d7a1`）：**判定：OK**（軽微 1）"


def battery(decide):
    """Returns the list of failed expectations (empty = the checker behaves)."""
    f = []
    F498, F499, F478 = fx(498), fx(499), fx(478)
    ok, r = decide(F498["head_sha"], F498["comments"])                 # real: C's OK names the older head 645bf25
    if ok or not any(x.startswith("C：") and "645bf25" in x for x in r):
        f.append("real #498 stale C OK")
    ok, r = decide(F499["head_sha"], F499["comments"])                 # real: "**C は OK**" and E's "**OK**" lack 判定：
    if ok or not all(any(x.startswith(w + "：") and "読めない" in x for x in r) for w in "CE"):
        f.append("real #499 unreadable C verdict")
    ok, r = decide(F478["head_sha"], F478["comments"])                 # real: C 不成立 in the title then **判定：OK**;
    if ok or any(x.startswith("C：") for x in r) or not any(x.startswith("E：") and "読めない" in x for x in r):
        f.append("real #478: C read OK, E's **OK** without 判定 unread")    # E's old **OK** lacks 判定：(F's format)
    base = [com(C_OK, "2026-12-02T14:00:00Z"), com(E_OK, "2026-12-02T14:01:00Z")]
    if not decide(H, base)[0]:
        f.append("both name the head")
    if decide("0123456789abcdef0123456789abcdef01234567", base)[0]:
        f.append("push after the OK")
    if decide(H, base + [com("【E 品質保証】#498 head `2a0d7a1`：**要修正**（重要 1）", "2026-12-02T14:02:00Z")])[0]:
        f.append("later NG")
    if decide(H, base[:1])[0]:
        f.append("missing reviewer")
    stranger = [com(C_OK, "2026-12-02T14:00:00Z", "NONE"), com(E_OK, "2026-12-02T14:01:00Z", "NONE")]
    if decide(H, stranger)[0]:
        f.append("stranger's OKs")                                      # E important 2
    later = com("【C 監修】#498 head `2a0d7a1`：判定：取り下げ。流す前に直す", "2026-12-02T14:02:00Z")
    if decide(H, base + [later])[0]:
        f.append("later unclear verdict keeps the old OK")              # E important 3 (fail-closed)
    hand = com("【C 監修】引き継ぎ：owner:a に戻します", "2026-12-02T14:03:00Z")
    if not decide(H, base + [hand])[0]:
        f.append("a hand-off note is not a verdict")
    body2 = com("【C 監修】#498 head `2a0d7a1`：**判定：OK**\n本文に別の hash `645bf25` と 要修正 の語", "2026-12-02T14:04:00Z")
    if not decide(H, base + [body2])[0]:
        f.append("only the first line is read")
    body3 = com("【C 監修】#498 の確認：**判定：OK**\n対象は head `2a0d7a1`", "2026-12-02T14:05:00Z")
    if decide(H, base + [body3])[0]:
        f.append("the head named only below the first line")
    second = com("【E 品質保証】#498 head `2a0d7a1` の確認\n判定：要修正（重要 1）", "2026-12-02T14:06:00Z")
    if decide(H, base + [second])[0]:
        f.append("a 判定：要修正 on the second line")                      # F: E checks this case
    notok = com("【C 監修】#498 head `2a0d7a1`：判定：OK ではない（流す前に直す）", "2026-12-02T14:07:00Z")
    if decide(H, base + [notok])[0]:
        f.append("判定：OK ではない")
    short = com("【C 監修】#498 head `2a0d7a`：**判定：OK**", "2026-12-02T14:08:00Z")
    if decide(H, base + [short])[0]:
        f.append("a 6-character hash does not name the head")          # E 7348… : the minimum length 7
    mid = com("【C 監修】#498 head `%s`：**判定：OK**" % H[10:17], "2026-12-02T14:09:00Z")
    if decide(H, base + [mid])[0]:
        f.append("7 characters from the middle of the head do not name it")   # E: prefix match, not substring
    for t, body in (("2026-12-02T14:10:00Z", "【C 監修】#498 head `2a0d7a1`：**判定：OK**、ただし要修正 1 件"),
                    ("2026-12-02T14:11:00Z", "【C 監修】#498 head `2a0d7a1`：判定：**OK**ではありません"),
                    ("2026-12-02T14:12:00Z", "【C 監修】#498 head `2a0d7a1`：判定：OK ではない"),
                    ("2026-12-02T14:12:30Z", "【C 監修】#498 head `2a0d7a1`：判定：OK`ではない`")):
        if decide(H, base + [com(body, t)])[0]:
            f.append("OK followed by a word: " + body[-12:])                 # C (#501 / harness #137)
    for t, body in (("2026-12-02T14:13:00Z", "【C 監修】#498 head `2a0d7a1`：**判定：OK**（軽微 1）"),
                    ("2026-12-02T14:14:00Z", "【C 監修】#498 head `2a0d7a1`：判定：**OK**。"),
                    ("2026-12-02T14:15:00Z", "【C 監修】#498 head `2a0d7a1`：判定：OK")):
        if not decide(H, base[1:] + [com(body, t)])[0]:
            f.append("OK in the format: " + body[-12:])
    return f


def test_battery():
    assert battery(MC.decide) == []


def _mutant(name):
    M = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(M)
    if name == "no author check":
        M.counted = lambda c: True
    elif name == "skip unreadable verdicts":
        v = M.verdict
        M.verdict = lambda b: None if v(b) == "UNREAD" else v(b)
    elif name == "head named anywhere in the body":
        M.names_head = lambda b, h: h[:7] in b
    elif name == "OK followed by 、":
        M.OK_RE = __import__("re").compile(r"^OK(?:\*\*)?\s*(?:$|[（(。、])")
    elif name == "OK followed by a backtick":
        M.OK_RE = __import__("re").compile(r"^OK(?:\*\*)?\s*(?:$|[（(。`])")
    elif name == "OK followed by *":
        M.OK_RE = __import__("re").compile(r"^OK(?:$|[（(。*])")
    elif name == "hash minimum 4":
        M.HEX = __import__("re").compile(r"(?<![0-9a-fA-F])[0-9a-f]{4,40}(?![0-9a-fA-F])")
    elif name == "OK followed by anything":
        M.OK_RE = __import__("re").compile(r"^OK")
    elif name == "verdict comments only with 判定 on the first line":
        v = M.verdict
        M.verdict = lambda b: v(b) if "判定" in b.lstrip().split("\n", 1)[0] else None
    elif name == "first word in the first 600 characters":
        import re
        M.verdict = lambda b: ("NG" if re.search(r"要修正|不成立", b[:600]) else "OK" if "OK" in b[:600] else None)
    elif name == "head not checked":
        M.names_head = lambda b, h: True
    return M.decide


@pytest.mark.parametrize("name", ["no author check", "skip unreadable verdicts", "head named anywhere in the body",
                                  "first word in the first 600 characters", "head not checked",
                                  "OK followed by anything", "OK followed by 、", "OK followed by *", "OK followed by a backtick", "hash minimum 4", "verdict comments only with 判定 on the first line"])
def test_mutants_fail(name):
    assert battery(_mutant(name)) != []


FAKE_GH = r"""#!/usr/bin/env bash
# fake gh: the head is A at the first pulls read and B afterwards (a push between the check and the merge)
d="$(dirname "$0")"
case "$*" in
  "pr view 498 --json baseRefName --jq .baseRefName") echo main ;;
  *"pulls/498 --jq "*) n=$(cat "$d/n" 2>/dev/null || echo 0); echo $((n+1)) > "$d/n"
     if [ "$n" = 0 ]; then h=2a0d7a160836f9eaa3c7f46a5f9896702473087a; else h=1111111111111111111111111111111111111111; fi
     case "$*" in *"{sha"*) echo "{\"sha\": \"$h\", \"body\": \"本文\", \"labels\": []}" ;; *) echo $h ;; esac ;;
  *"pulls/498/files"*) echo '[{"filename": "a.py", "status": "added", "additions": 3, "deletions": 0}]' ;;
  *"issues/498/comments"*) cat "$d/comments.json" ;;
  "pr merge 498"*) echo "$*" >> "$d/merge.log"; echo merged ;;
  "pr view 498 --json state --jq .state") echo MERGED ;;
  *) echo "unexpected gh $*" >&2; exit 9 ;;
esac
"""


def _run_merge_pr(tmp_path, script_text, stops=()):
    tmp_path.mkdir(exist_ok=True)
    ops = pathlib.Path(copied(tmp_path, stops)).parent
    (ops / "merge_pr.sh").write_text(script_text)
    b = tmp_path / "bin"
    b.mkdir()
    (b / "gh").write_text(FAKE_GH)
    (b / "gh").chmod(0o755)
    (b / "comments.json").write_text(json.dumps([com(C_OK, "2026-12-02T14:00:00Z"), com(E_OK, "2026-12-02T14:01:00Z")]),
                                     encoding="utf-8")
    env = dict(os.environ, PATH="%s:%s" % (b, os.environ["PATH"]))
    subprocess.run(["bash", str(ops / "merge_pr.sh"), "498"], cwd=tmp_path, env=env, capture_output=True, text=True)
    log = b / "merge.log"
    return log.read_text() if log.exists() else ""


def test_merge_uses_the_checked_sha(tmp_path):
    text = open(os.path.join(OPS, "merge_pr.sh")).read()
    assert "--match-head-commit 2a0d7a160836f9eaa3c7f46a5f9896702473087a" in _run_merge_pr(tmp_path / "real", text)
    mutant = text.replace("""sha=$(printf '%s' "$chk" | python3 -c 'import json,sys; print(json.load(sys.stdin)["head"])')""",
                          """sha=$(gh api "repos/t0m0h1r0/basilisk-cupy/pulls/$p" --jq .head.sha)""")
    assert mutant != text
    assert "2a0d7a1" not in _run_merge_pr(tmp_path / "mut", mutant)     # the re-fetching mutant merges B: caught


FILES = json.load(open(os.path.join(ROOT, "tests", "fixtures", "pr501_files.json")))   # real pulls/501/files at 571c5ee


def del_battery(listed):
    f = []
    full = MC.section(FILES)
    if listed(FILES, "本文\n\n" + full + "\n\n🤖")!= []:
        f.append("the generated section passes")
    if listed(FILES, "本文に merge_pr.sh と docs/operations.md の名だけ") == []:
        f.append("names outside the section do not count")                    # the case of #501's first body
    if listed(FILES, full.replace("- `tools/ops/merge_pr.sh` −7 行", "")) == []:
        f.append("a missing existing file is refused")
    if listed([x for x in FILES if x["status"] == "added"], "") != []:
        f.append("added files only need no section")
    if listed(FILES, "本文で `tools/ops/merge_pr.sh` と `docs/operations.md` を全体のパスで書いた\n\n## 既にある行の削除\n- なし") == []:
        f.append("full paths outside the section do not count")               # E: the section, not the body
    edit0 = [{"filename": "x/kept.py", "status": "modified", "additions": 4, "deletions": 0}]
    if listed(edit0, "") != []:
        f.append("an existing file losing no line needs no listing")
    if listed(FILES, full + "\n## 次の節\n") != []:
        f.append("a later section does not hide the list")
    return f


def test_deletions_battery():
    assert "`tools/ops/merge_pr.sh` −7 行" in MC.section(FILES)
    assert del_battery(MC.deletions_listed) == []


@pytest.mark.parametrize("name", ["anywhere in the body", "added files counted as existing", "no check"])
def test_deletions_mutants_fail(name):
    M = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(M)
    if name == "anywhere in the body":
        def m(files, body):
            miss = [p for p, _ in M.removed_existing(files) if p.split("/")[-1] not in (body or "")]
            return ["x"] if miss else []
    elif name == "added files counted as existing":
        M.removed_existing = lambda files: [(x["filename"], 1) for x in files]
        m = M.deletions_listed
    else:
        def m(files, body):
            return []
    assert del_battery(m) != []


def test_main_refuses_unlisted_deletions(tmp_path):
    """E: the integration -- with both OKs on the head, a body without the section makes merge_check.py exit 1."""
    b = tmp_path / "bin"
    b.mkdir()
    (b / "comments.json").write_text(json.dumps([com(C_OK, "2026-12-02T14:00:00Z"), com(E_OK, "2026-12-02T14:01:00Z")]),
                                     encoding="utf-8")
    (b / "files.json").write_text(json.dumps(FILES))
    (b / "gh").write_text("""#!/usr/bin/env bash
d="$(dirname "$0")"
case "$*" in
  *"pulls/498 --jq "*) echo '{"sha": "%s", "labels": [], "body": '"$(cat "$d/body")"'}' ;;
  *"issues/498/comments"*) cat "$d/comments.json" ;;
  *"pulls/498/files"*) cat "$d/files.json" ;;
  *) exit 9 ;;
esac
""" % H)
    (b / "gh").chmod(0o755)
    env = dict(os.environ, PATH="%s:%s" % (b, os.environ["PATH"]))
    run = lambda: subprocess.run(["python3", copied(tmp_path), "498"], env=env,      # noqa: E731
                                 capture_output=True, text=True)
    (b / "body").write_text(json.dumps("本文だけ"))
    r = run()
    assert r.returncode == 1 and "既にある行の削除" in r.stdout
    (b / "body").write_text(json.dumps("本文\n\n" + MC.section(FILES)))
    r = run()
    assert r.returncode == 0, r.stdout + r.stderr


# ---- harness #144's place rules (F) and F's line on #520 (external surveys: C alone) --------------------------------
def test_rule_for_places():
    assert MC.rule_for("docs/notes/170_external_survey.md") == "C"            # F on #520: the first line
    assert MC.rule_for("docs/notes/170_external_survey_mac.md") == "C"
    assert MC.rule_for("docs/notes/170_survey.md") == "C,E"                    # not an external survey
    assert MC.rule_for("basilisk_cupy/core.py") == "C" and MC.rule_for("design/x.md") == "C"
    assert MC.rule_for("tools/ops/job_state.py") == "E" and MC.rule_for("tests/test_x.py") == "E"
    assert MC.rule_for("docs/figures/x.json") == "C,E" and MC.rule_for("prototypes/x.py") == "C,E"
    assert MC.rule_for("README.md") == "C|E" and MC.rule_for("docs/operations.md") == "C,E"   # C #522 2: a rules file


def _c(who, body_word, t, head=H):
    return com("【%s】#1 head `%s`：**判定：%s**" % ({"C": "C 監修", "E": "E 品質保証"}[who], head[:7], body_word), t)


def test_decide_by_place():
    c_ok, e_ok = _c("C", "OK", "2026-12-02T14:00:00Z"), _c("E", "OK", "2026-12-02T14:01:00Z")
    e_ng = _c("E", "要修正", "2026-12-02T14:02:00Z")
    surv = ["docs/notes/170_external_survey.md"]
    assert MC.decide(H, [c_ok], surv)[0]                                        # C alone suffices
    assert not MC.decide(H, [e_ok], surv)[0]
    assert MC.decide(H, [e_ok], ["tools/ops/x.py"])[0] and not MC.decide(H, [c_ok], ["tools/ops/x.py"])[0]
    assert not MC.decide(H, [c_ok], ["prototypes/x.py"])[0] and MC.decide(H, [c_ok, e_ok], ["prototypes/x.py"])[0]
    assert MC.decide(H, [e_ok], ["README.md"])[0] and MC.decide(H, [c_ok], ["README.md"])[0]
    assert not MC.decide(H, [c_ok, e_ok, e_ng], ["README.md"])[0]              # C|E: the other's latest is not OK
    assert not MC.decide(H, [c_ok], surv, extra=("E",))[0]                      # a needs:e label adds E
    assert not MC.decide(H, [c_ok], surv + ["tests/t.py"])[0]                    # E's place in the same PR
    assert MC.decide(H, [c_ok, e_ok])[0] and not MC.decide(H, [c_ok])[0]        # files unknown: both


def test_changed_paths_and_extra():
    assert MC.changed_paths([{"filename": "docs/notes/1_external_survey.md", "previous_filename": "tools/ops/x.py"}]) == [
        "docs/notes/1_external_survey.md", "tools/ops/x.py"]                    # a move out of tools/ops keeps E
    assert MC.extra_from(["needs:e", "owner:a"], "") == ("E",)
    assert MC.extra_from([], "本文\n要る監修：C・E\n") == ("C", "E")


@pytest.mark.parametrize("name", ["no survey line", "labels ignored", "C|E any", "rename ignored"])
def test_place_mutants_fail(name):
    import importlib.util as iu
    M = iu.module_from_spec(spec)
    spec.loader.exec_module(M)
    if name == "no survey line":
        M.PATH_RULES = M.PATH_RULES[1:]
    elif name == "labels ignored":
        M.extra_from = lambda labels, body: ()
    elif name == "C|E any":
        real = M.decide

        def d(head, comments, files=None, extra=()):
            if files and all(M.rule_for(f) == "C|E" for f in files):
                return any(M.one(head, comments, w)[0] for w in ("C", "E")), []
            return real(head, comments, files, extra)
        M.decide = d
    elif name == "rename ignored":
        M.changed_paths = lambda entries: [e["filename"] for e in entries]
    failed = False
    try:
        globals_ = dict(MC=M)
        exec(test_rule_for_places.__code__, {**globals(), **globals_})
        exec(test_decide_by_place.__code__, {**globals(), **globals_})
        exec(test_changed_paths_and_extra.__code__, {**globals(), **globals_})
    except AssertionError:
        failed = True
    assert failed


def test_main_reads_every_page(tmp_path):
    """E on #522: 105 comments (C's OK on page 2) and 105 files (tools/ops/ only on page 2): main must read both
    pages -- C's OK is found, and E is required (refused without E). A loop stopping at page 1 fails both."""
    b = tmp_path / "bin"
    b.mkdir()
    filler = [com("ふつうのコメント %d" % i, "2026-12-02T10:%02d:00Z" % (i % 60)) for i in range(100)]
    comments = filler + [com(_c("C", "OK", "2026-12-02T14:00:00Z")["body"] + "\n方式の同一性：該当なし（道具の試験）", "2026-12-02T14:00:00Z")] + [com("あと %d" % i, "2026-12-02T14:1%d:00Z" % i)
                                                                  for i in range(4)]
    files = [{"filename": "docs/notes/%03d_external_survey.md" % i, "status": "added", "additions": 1, "deletions": 0}
             for i in range(100)] + [{"filename": "tools/ops/x.py", "status": "added", "additions": 1, "deletions": 0}] + [
        {"filename": "docs/notes/9%02d_external_survey.md" % i, "status": "added", "additions": 1, "deletions": 0}
        for i in range(4)]
    for name, data in (("comments", comments), ("files", files)):
        for p in (1, 2):
            (b / ("%s%d.json" % (name, p))).write_text(json.dumps(data[100 * (p - 1):100 * p]), encoding="utf-8")
    (b / "gh").write_text("""#!/usr/bin/env bash
d="$(dirname "$0")"
case "$*" in
  *"pulls/498 --jq "*) echo '{"sha": "%s", "labels": [], "body": "本文"}' ;;
  *"issues/498/comments"*"&page=1") cat "$d/comments1.json" ;;
  *"issues/498/comments"*"&page=2") cat "$d/comments2.json" ;;
  *"issues/498/comments"*) echo '[]' ;;
  *"pulls/498/files"*"&page=1") cat "$d/files1.json" ;;
  *"pulls/498/files"*"&page=2") cat "$d/files2.json" ;;
  *"pulls/498/files"*) echo '[]' ;;
  *) exit 9 ;;
esac
""" % H)
    (b / "gh").chmod(0o755)
    env = dict(os.environ, PATH="%s:%s" % (b, os.environ["PATH"]))
    r = subprocess.run(["python3", copied(tmp_path), "498"], env=env, capture_output=True, text=True)
    out = json.loads(r.stdout)
    assert r.returncode == 1 and out["required"] == ["C", "E"], r.stdout + r.stderr          # tools/ops/ on page 2
    assert out["reasons"] == ["E：判定のコメントが無い"]                                       # C's OK on page 2 found


# ---- 方式の同一性（#422 記録 12 の対策 (3)、ユーザーの指示その 57。C 7449578649 の 1〜4、F の決定 7449585946） ----
import base64      # noqa: E402
import hashlib     # noqa: E402

SCOPE = "周期・一様の記号の照合（壁は見ない）"
GATE_SRC = ('# the gate\nSCOPE = "%s"\n' % SCOPE).encode()           # prototypes/opclass.py on main (fake)
GATE_SRC_SHA = hashlib.sha256(GATE_SRC).hexdigest()


CCD_SRC = b"import x\n\ndef ccd_d1(f):\n    return f\n\nclass Op:\n    def apply(self, f):\n        return f\n"
CCD_SHA = hashlib.sha256(CCD_SRC).hexdigest()
FAKE_OPS = [{"op": "basilisk_cupy.ccd:ccd_d1", "args": [], "symbol": "CCD", "module_sha": CCD_SHA},
       {"op": "basilisk_cupy.ccd:Op.apply", "args": [], "symbol": "CCD", "module_sha": CCD_SHA}]


def gate(cls, head=H, code=None, wrap=None, status="OK", need=None, ops=None):
    """The shape of opclass.gate_output (#542 d8d5596)."""
    d = {"space_operator_class": cls, "status": status, "reason": "", "need": cls if need is None else need,
         "gate_sha256": GATE_SRC_SHA if code is None else code, "head": head, "space_ops": FAKE_OPS if ops is None else ops}
    return json.dumps(d if wrap is None else {wrap: d}, ensure_ascii=False).encode()


ID_TREE = {"basilisk_cupy/ccd.py": CCD_SRC,
           "docs/figures/gate.json": gate("CCD"),
           "docs/figures/gate_cd.json": gate("CD"),
           "docs/figures/gate_base.json": gate("基準"),
           "docs/figures/gate_elim.json": gate("CCD の消去形"),
           "docs/figures/gate_oldhead.json": gate("CCD", head="1" * 40),
           "docs/figures/gate_badcode.json": gate("CCD", code="0" * 64),
           "docs/figures/gate_invalid.json": gate("INVALID", status="INVALID", need="CCD"),
           "docs/figures/gate_need.json": gate("CD", need="CCD"),
           "docs/figures/gate_otherop.json": gate("CCD", ops=[dict(FAKE_OPS[0], op="basilisk_cupy.ccd:other")]),
           "docs/figures/gate_othersha.json": gate("CCD", ops=[dict(FAKE_OPS[0], module_sha="f" * 64)]),
           "docs/figures/gate_nested.json": gate("CCD", wrap="scheme"),
           "docs/figures/nogate.json": json.dumps({"space_operator_class": "CCD"}).encode(),
           "docs/figures/notjson.json": b"CCD",
           "docs/figures/big.json": MC.TOO_BIG}
MAIN_TREE = {"prototypes/opclass.py": GATE_SRC}
FETCH, FETCH_MAIN = ID_TREE.get, MAIN_TREE.get


def sha16(path):
    return hashlib.sha256(ID_TREE[path]).hexdigest()[:16]


def ident(kind="同一", need="CCD", label="CCD", out="docs/figures/gate.json", regen=None,
          cite="basilisk_cupy/ccd.py::ccd_d1", extra=""):
    regen = regen if regen is not None else "`python prototypes/opclass.py --gate x` head `2a0d7a1` 出力 `%s`" % sha16(out.split("#")[0])
    return ("【C 監修】#9（head `2a0d7a1`）：**判定：OK**\n方式の同一性：%s\n要る類：%s\n門の名札：%s\n門の出力：%s\n"
            "門の再生成：%s\n門の範囲：%s\n引用：%s%s" % (kind, need, label, out, regen, SCOPE, cite, extra))


def reasons(body, changed=(), e_body="", compare=None, fetch=None, fetch_main=None):
    return MC.identity_reasons(body, fetch or FETCH, H, fetch_main or FETCH_MAIN, changed, e_body, compare)


G = "3" * 40                                                        # the commit the gate ran at (the PR head's parent)
LATER = dict(ID_TREE, **{"docs/figures/gate.json": gate("CCD", head=G)})


def regen_g(path="docs/figures/gate.json"):
    return "`python prototypes/opclass.py x` head `3333333` 出力 `%s`" % hashlib.sha256(LATER[path]).hexdigest()[:16]


def test_output_committed_after_the_run():
    """C 7449814196 重要 1・F 7449821192：門は G で走り、出力は子のコミット（PR の head）に入る。"""
    ahead = lambda only: (lambda base: {"status": "ahead", "behind_by": 0, "files": only} if base == G else None)  # noqa: E731
    ok = ident(regen=regen_g())
    assert reasons(ok, compare=ahead(["docs/figures/gate.json"]), fetch=LATER.get) == []
    assert reasons(ok, compare=ahead(["docs/figures/gate.json", "docs/notes/x.md"]), fetch=LATER.get) == []
    # E 7450512506：門の出力が docs/ の外の正しい PR は通る（出力のファイル自体は間の変更から除く）
    out_tree = dict(LATER, **{"out/gate.json": LATER["docs/figures/gate.json"]})
    assert reasons(ident(out="out/gate.json", regen=regen_g()), compare=ahead(["out/gate.json"]), fetch=out_tree.get) == []
    assert any("の他が変わった" in x for x in reasons(ident(out="out/gate.json", regen=regen_g()),
               compare=ahead(["out/gate.json", "out/other.json"]), fetch=out_tree.get))
    cases = [
        (ahead(["docs/figures/gate.json", "basilisk_cupy/ccd.py"]), ok, "の他が変わった"),
        (lambda b: {"status": "diverged", "behind_by": 1, "files": []}, ok, "子孫でない"),
        (lambda b: {"status": "ahead", "behind_by": 1, "files": []}, ok, "子孫でない"),
        (lambda b: {"status": "behind", "behind_by": 0, "files": []}, ok, "子孫でない"),
        (lambda b: None, ok, "比べが読めない"),
        (None, ok, "比べが読めない"),
        (lambda b: {"status": "ahead", "behind_by": 0, "files": ["docs/x%d" % i for i in range(300)]}, ok, "多すぎて"),
        (ahead(["docs/figures/gate.json"]), ident(regen=regen_g().replace("3333333", "2a0d7a1")), "門の再生成の head"),
    ]
    for cmp_, body, frag in cases:
        r = reasons(body, compare=cmp_, fetch=LATER.get)
        assert any(frag in x for x in r), (frag, r)
    bad = dict(LATER, **{"docs/figures/gate.json": gate("CCD", head="zz")})
    assert any("40 桁" in x for x in reasons(ok, compare=ahead([]), fetch=bad.get))


def test_scope_line():                                    # C 軽微 2・F：門の SCOPE を C の行に写す
    assert any("門の範囲" in x for x in reasons(ident().replace("\n門の範囲：" + SCOPE, "")))
    assert any("門の範囲" in x for x in reasons(ident().replace("門の範囲：" + SCOPE, "門の範囲：周期")))
    assert any("SCOPE が無い" in x for x in reasons(ident(), fetch_main={"prototypes/opclass.py": b"x = 1\n"}.get))


def test_identity_line_required_and_not_applicable_passes():
    assert any("方式の同一性" in x for x in reasons("【C 監修】#9：**判定：OK**"))
    assert reasons("【C 監修】#9：**判定：OK**\n方式の同一性：該当なし", ["tools/ops/x.py", "docs/a.md"]) == []


def test_identity_same_with_gate_and_existing_citation_passes():
    assert reasons(ident()) == []
    assert reasons(ident(cite="basilisk_cupy/ccd.py::ccd_d1, basilisk_cupy/ccd.py::Op.apply")) == []    # 修飾名


def test_fetch_paths_are_refused_before_gh():
    """E 重要 1・軽微 3 (c)：? # % & .. 先頭の / を含むパスは、gh を呼ぶ前に拒む（二重の守り）。"""
    called = []
    real = MC.subprocess.run
    MC.subprocess.run = lambda *a, **k: called.append(a) or real(["false"])
    try:
        f = MC._fetch_at(H)
        for bad in ("gate.json?ref=x&y=", "gate.json#a", "docs/%2e%2e/x.json", "../x.json", "a/../b.json", "/etc/x.json"):
            assert f(bad) is None, bad
        assert called == []
        assert MC._read(lambda p: b"x", "a/../b.py", "x")[1] is not None
    finally:
        MC.subprocess.run = real


def test_identity_gate_classes_in_japanese_pass():          # C の 2：門の類の値をそのまま通す
    assert reasons(ident("基準", "基準", "基準", "docs/figures/gate_base.json")) == []
    assert reasons(ident("比較", "CCD", "CD", "docs/figures/gate_cd.json")) == []
    assert reasons(ident("等価", "CCD", "CCD の消去形", "docs/figures/gate_elim.json", extra="\n証明：docs/notes/999_x.md 3 節")) == []
    assert reasons(ident(out="docs/figures/gate_nested.json#scheme")) == []          # 実行の記録の中の辞書を指す


def test_identity_refusals():
    cases = [
        (ident(cite="basilisk_cupy/ccd.py::ccd_d2"), "定義されていない"),
        (ident(cite="basilisk_cupy/ccd.py::Op.nope"), "定義されていない"),
        (ident(cite="basilisk_cupy/nope.py::ccd_d1"), "引用のファイル（head）が無い"),
        (ident(cite="basilisk_cupy/ccd.py"), "引用の形が違う"),
        (ident(cite="../x.py::f"), "パスが不正"),
        (ident(label="CCD", out="docs/figures/gate_cd.json"), "門の出力の答え（CD）と違う"),           # C の語 ≠ 門の答え
        (ident(label="CD", out="docs/figures/gate_cd.json"), "要る類（CCD）と門の名札（CD）が違う"),
        (ident(out="docs/figures/nogate.json"), "gate_sha256"),                                   # 手書きの 1 行（C の 3）
        (ident(out="docs/figures/notjson.json"), "JSON として読めない"),                          # E 軽微 3 (d)
        (ident(label="INVALID", out="docs/figures/gate_invalid.json"), "OK でない"),
        (ident(label="CD", need="CD", out="docs/figures/gate_need.json"), "need"),
        (ident(out="docs/figures/gate_otherop.json"), "space_ops）に無い"),                      # E 重要 2 (a)
        (ident(out="docs/figures/gate_othersha.json"), "作用素の物と違う"),                       # E 重要 2 (b)
        (ident(cite=","), "引用が空"),                                                            # E 軽微 3 (a)
        (ident(out="docs/figures/gate.json?ref=attacker&x=", regen="`x` head `2a0d7a1` 出力 `%s`" % ("0" * 16)), "門の出力の形が違う"),  # E 重要 1
        (ident(out="docs/figures/%2e%2e/gate.json", regen="`x` head `2a0d7a1` 出力 `%s`" % ("0" * 16)), "門の出力の形が違う"),
        (ident(out="docs/figures/missing.json", regen="`x` head `2a0d7a1` 出力 `%s`" % ("0" * 16)), "門の出力（head）が無い"),
        (ident(out="docs/figures/big.json", regen="`x` head `2a0d7a1` 出力 `%s`" % ("0" * 16)), "1 MB"),
        (ident(out="docs/figures/gate.json#scheme"), "鍵が無い"),
        (ident(out="docs/figures/gate.txt", regen="`x` head `2a0d7a1` 出力 `%s`" % ("0" * 16)), "門の出力の形が違う"),
        (ident(out="docs/figures/gate_oldhead.json"), "比べが読めない"),                         # 子孫かを読めない
        (ident(out="docs/figures/gate_badcode.json"), "main と違う"),                            # F (a)：main の門のコード
        (ident(regen="`x` head `2a0d7a1` 出力 `%s`" % ("0" * 16)), "C が再生成した門の出力"),     # F (b)：手書きの出力
        (ident(regen="`x` head `1111111` 出力 `%s`" % sha16("docs/figures/gate.json")), "門の再生成の head"),
        (ident(regen="再生成した"), "門の再生成の形が違う"),
        (ident().replace("\n門の再生成：", "\n門の再生成なし："), "「門の再生成：」の行が無い"),
        (ident(kind="等価"), "証明"),
        (ident(need="XYZ", label="CCD"), "要る類が門の類"),
        (ident().replace("\n引用：basilisk_cupy/ccd.py::ccd_d1", ""), "「引用：」の行が無い"),
    ]
    for body, frag in cases:
        r = reasons(body)
        assert any(frag in x for x in r), (frag, r)


def test_t6_class_can_be_needed():
    """#145 B 7454244860・#567：門の新しい類「CCD から導いた作用素」を、計画の行が要る類として名指せる（ほかの類と同じ扱い）。"""
    assert "CCD から導いた作用素" in MC.CLASSES
    r = reasons(ident(need="CCD から導いた作用素", label="CCD から導いた作用素"))
    assert not any("要る類が門の類" in x for x in r), r


def test_handwritten_gate_output_refused():
    """C の 3 の再現（手書きの {"space_class": "CCD"}）と、F (a)(b)：門の出力を書き換えた PR は、C の再生成と合わない。"""
    forged = dict(ID_TREE, **{"docs/figures/gate.json": gate("CCD").replace(b'"CCD"', b'"CCD" ')})
    r = MC.identity_reasons(ident(), forged.get, H, FETCH_MAIN, (), "")
    assert any("C が再生成した門の出力" in x for x in r), r


def test_not_applicable_with_operator_files_needs_reason_and_e_line():      # C の 4・F の決定
    na = "【C 監修】#9（head `2a0d7a1`）：**判定：OK**\n方式の同一性：該当なし"
    ch = ["prototypes/g1/ops.py", "docs/notes/x.md"]
    r = reasons(na, ch, "【E 品質保証】#9（head `2a0d7a1`）：**判定：OK**")
    assert any("「理由：」" in x for x in r) and any(MC.E_NA in x for x in r), r
    ok_e = "【E 品質保証】#9（head `2a0d7a1`）：**判定：OK**\n" + MC.E_NA + "（作用素は変えていない、差分を読んだ）"
    assert reasons(na + "\n理由：作図の引数だけ", ch, ok_e) == []
    for path in ("basilisk_cupy/a.py", "cases/b/c.py", "prototypes/d.py"):
        assert reasons(na, [path], ok_e) != [], path
    for path in ("basilisk_cupy/a.md", "tools/ops/x.py", "prototypes_x/d.py"):
        assert reasons(na, [path], "") == [], path


def test_identity_conflicting_lines_refused():
    assert any("食い違う" in x for x in reasons(ident() + "\n方式の同一性：該当なし"))
    assert any("食い違う" in x for x in reasons(ident() + "\n門の名札：CD"))
    assert reasons(ident() + "\n門の名札：CCD") == []          # 同じ値の重ねは通す


def test_latest_ok_only_when_latest_is_ok():
    a = com("【C 監修】#9（head `2a0d7a1`）：**判定：OK**\n方式の同一性：該当なし", "2026-12-06T01:00:00Z")
    b = com("【C 監修】#9（head `2a0d7a1`）：**判定：要修正**", "2026-12-06T02:00:00Z")
    e = com("【E 品質保証】#9（head `2a0d7a1`）：**判定：OK**", "2026-12-06T03:00:00Z")
    assert MC.latest_c_ok([a])["body"] == a["body"]
    assert MC.latest_c_ok([a, b, e]) is None
    assert MC.latest_ok([a, b, e], "E")["body"] == e["body"]
    stranger = com("【C 監修】#9（head `2a0d7a1`）：**判定：要修正**", "2026-12-06T04:00:00Z", "NONE")   # E 軽微 3 (b)
    assert MC.latest_c_ok([a, stranger])["body"] == a["body"]


def test_gate_keys_match_the_gate_code():
    """C の 1：鍵の名と類の値は、門のコード（prototypes/opclass.py）が書く物と同じ。門が main に在る時だけ照らす。"""
    path = os.path.join(ROOT, "prototypes", "opclass.py")
    if not os.path.exists(path):
        pytest.skip("門（#542）がまだ main に無い")
    src = open(path, encoding="utf-8").read()
    for k in MC.GATE_KEYS:
        assert '"%s"' % k in src, k
    for c in MC.CLASSES:
        assert c in src, c


FAKE_GH_GIT = r"""#!/usr/bin/env python3
import base64, json, os, subprocess, sys
d = os.path.dirname(os.path.abspath(__file__)); repo = open(os.path.join(d, "repo")).read().strip()
git = lambda *a: subprocess.run(["git", "-C", repo] + list(a), capture_output=True, text=False)
url = next((x for x in sys.argv[1:] if x.startswith("repos/")), "")
if "pulls/498/files" in url:
    sys.stdout.write(open(os.path.join(d, "files.json")).read())
elif url.endswith("pulls/498"):
    h = git("rev-parse", "pr").stdout.decode().strip()
    print(json.dumps({"sha": h, "body": json.loads(open(os.path.join(d, "body")).read())}))
elif "issues/498/comments" in url:
    sys.stdout.write(open(os.path.join(d, "comments.json")).read())
elif "/contents/" in url:
    path, ref = url.split("/contents/", 1)[1].split("?ref=")
    p = git("show", "%s:%s" % (ref, path))
    if p.returncode:
        sys.exit(1)
    print(json.dumps({"content": base64.b64encode(p.stdout).decode(), "encoding": "base64", "size": len(p.stdout)}))
elif "/compare/" in url:
    base, head = url.split("/compare/", 1)[1].split("...")
    anc = git("merge-base", "--is-ancestor", base, head).returncode == 0
    behind = int(git("rev-list", "--count", "%s..%s" % (head, base)).stdout or b"0")
    files = git("diff", "--name-only", base, head).stdout.decode().split()
    print(json.dumps({"status": ("identical" if base == head else "ahead") if anc else "diverged", "behind_by": behind,
                      "files": files}))
else:
    sys.exit(9)
"""


def test_main_identity_with_a_real_git_tree(tmp_path):
    """統合（C 7449814196 重要 1）：本物の git の木。main＝G（門のコードと作用素）、門は G で走り、出力は子のコミット
    pr に入る。偽の gh は、その木から contents・compare を答える。"""
    repo = tmp_path / "repo"
    repo.mkdir()
    g = lambda *a: subprocess.run(["git", "-C", str(repo)] + list(a), check=True, capture_output=True, text=True).stdout.strip()  # noqa: E731
    g("init", "-q", "-b", "main")
    g("config", "user.email", "t")
    g("config", "user.name", "t")
    (repo / "basilisk_cupy").mkdir()
    (repo / "basilisk_cupy" / "ccd.py").write_bytes(CCD_SRC)
    (repo / "prototypes").mkdir()
    (repo / "prototypes" / "opclass.py").write_bytes(GATE_SRC)
    g("add", "-A")
    g("commit", "-q", "-m", "G")
    G_ = g("rev-parse", "HEAD")
    out = {"space_operator_class": "CCD", "status": "OK", "reason": "CCD", "need": "CCD", "gate_sha256": GATE_SRC_SHA,
           "head": G_, "space_ops": FAKE_OPS}
    raw = json.dumps(out, sort_keys=True, indent=1, ensure_ascii=False).encode() + b"\n"     # 門の固定の書き方
    g("checkout", "-q", "-b", "pr")
    (repo / "docs" / "figures").mkdir(parents=True)
    (repo / "docs" / "figures" / "gate.json").write_bytes(raw)
    g("add", "-A")
    g("commit", "-q", "-m", "output")
    b = tmp_path / "bin"
    b.mkdir()
    (b / "repo").write_text(str(repo))
    (b / "body").write_text(json.dumps("本文\n\n" + MC.section([])))
    (b / "gh").write_text(FAKE_GH_GIT)
    (b / "gh").chmod(0o755)
    env = dict(os.environ, PATH="%s:%s" % (b, os.environ["PATH"]))

    def run(c_body, files=(), e_body=None):
        e_body = e_body or "【E 品質保証】#498（head `%s`）：**判定：OK**" % g("rev-parse", "pr")[:7]
        (b / "files.json").write_text(json.dumps([{"filename": f, "status": "added", "deletions": 0} for f in files]))
        (b / "comments.json").write_text(json.dumps([com(c_body, "2026-12-02T14:00:00Z"),
                                                     com(e_body, "2026-12-02T14:01:00Z")]), encoding="utf-8")
        return subprocess.run(["python3", copied(tmp_path), "498"], env=env,
                              capture_output=True, text=True)
    sha16_ = hashlib.sha256(raw).hexdigest()[:16]
    ok = ident(regen="`python prototypes/opclass.py x` head `%s` 出力 `%s`" % (G_[:7], sha16_)).replace(
        "#9（head `2a0d7a1`）", "#498（head `%s`）" % g("rev-parse", "pr")[:7])
    r = run(ok)
    assert r.returncode == 0, r.stdout + r.stderr                                   # 出力は 1 つ後のコミット
    r = run(ok.replace(G_[:7], g("rev-parse", "pr")[:7]))
    assert r.returncode == 1 and "門の再生成の head" in r.stdout, r.stdout           # 再生成は G で
    r = run(ok.replace(sha16_, "0" * 16))
    assert r.returncode == 1 and "C が再生成した門の出力" in r.stdout, r.stdout
    (repo / "basilisk_cupy" / "ccd.py").write_bytes(CCD_SRC + b"\n# changed after the gate\n")
    g("commit", "-q", "-am", "change the operator after the gate")
    ok2 = ok.replace(ok.split("\n")[0], "【C 監修】#498（head `%s`）：**判定：OK**" % g("rev-parse", "pr")[:7])
    r = run(ok2)
    assert r.returncode == 1 and "の他が変わった" in r.stdout, r.stdout               # 門の後に作用素が変わった
    r = run(C_OK.split("\n")[0].replace("2a0d7a1", g("rev-parse", "pr")[:7]))
    assert r.returncode == 1 and "方式の同一性" in r.stdout                         # 行が無い
    na = "【C 監修】#498（head `%s`）の確認：**判定：OK**。\n方式の同一性：該当なし" % g("rev-parse", "pr")[:7]
    e_ok = "【E 品質保証】#498（head `%s`）：**判定：OK**" % g("rev-parse", "pr")[:7]
    r = run(na, ["prototypes/x.py"], e_ok)
    assert r.returncode == 1 and "理由" in r.stdout and MC.E_NA in r.stdout       # 作用素のファイルの該当なし
    r = run(na + "\n理由：引数の名だけ", ["prototypes/x.py"], e_ok + "\n" + MC.E_NA)
    assert r.returncode == 0, r.stdout + r.stderr
    # PR の枝で門のコードを替え、その門で走らせた出力：門のコードは main の物と照らすので止まる（head の物なら通ってしまう）
    g("checkout", "-q", "main")
    g("checkout", "-q", "-B", "pr")
    v2 = GATE_SRC + b"# the gate changed in the PR\n"
    (repo / "prototypes" / "opclass.py").write_bytes(v2)
    g("commit", "-q", "-am", "gate v2")
    G2 = g("rev-parse", "HEAD")
    out2 = dict(out, gate_sha256=hashlib.sha256(v2).hexdigest(), head=G2)
    raw2 = json.dumps(out2, sort_keys=True, indent=1, ensure_ascii=False).encode() + b"\n"
    (repo / "docs" / "figures").mkdir(parents=True, exist_ok=True)
    (repo / "docs" / "figures" / "gate.json").write_bytes(raw2)
    g("add", "-A")
    g("commit", "-q", "-m", "output v2")
    ok3 = ident(regen="`x` head `%s` 出力 `%s`" % (G2[:7], hashlib.sha256(raw2).hexdigest()[:16])).replace(
        "#9（head `2a0d7a1`）", "#498（head `%s`）" % g("rev-parse", "pr")[:7])
    r = run(ok3)
    assert r.returncode == 1 and "main と違う" in r.stdout, r.stdout


def _fake_run(stdout, code=0, seen=None):
    def run(argv, **kw):
        if seen is not None:
            seen.append(argv)
        return subprocess.CompletedProcess(argv, code, stdout, "")
    return run


def test_fetch_at_reads_contents_and_tells_too_big():
    """E 7449988556 要修正：contents API の応答の読み分け（中身・1 MB 超・無い・壊れた応答）。"""
    real = MC.subprocess.run
    cases = [(json.dumps({"content": base64.b64encode(b"abc").decode(), "encoding": "base64", "size": 3}), 0, b"abc"),
             (json.dumps({"content": "", "encoding": "none", "size": 2000000}), 0, MC.TOO_BIG),       # 1 MB 超
             (json.dumps({"content": "", "encoding": "base64", "size": 2000000}), 0, MC.TOO_BIG),
             (json.dumps({"content": "", "encoding": "base64", "size": 0}), 0, b""),                  # 空のファイル
             ("", 1, None),                                                                         # 無い
             ("not json", 0, None)]
    try:
        for out, code, want in cases:
            seen = []
            MC.subprocess.run = _fake_run(out, code, seen)
            assert MC._fetch_at(H)("docs/figures/gate.json") == want, (out, want)
            assert seen and seen[0][2].endswith("contents/docs/figures/gate.json?ref=%s" % H), seen
    finally:
        MC.subprocess.run = real


def test_compare_to_reads_status_and_files():
    real = MC.subprocess.run
    try:
        seen = []
        MC.subprocess.run = _fake_run(json.dumps({"status": "ahead", "behind_by": 0, "files": ["docs/a.json"]}), 0, seen)
        assert MC._compare_to(H)(G) == {"status": "ahead", "behind_by": 0, "files": ["docs/a.json"]}
        assert seen[0][2].endswith("compare/%s...%s" % (G, H))
        assert "previous_filename" in seen[0][4]                  # E 7450512506 軽微 1：改名の前の名も数える
        seen.clear()
        assert MC._compare_to(H)("main..x") is None and seen == []                      # 40 桁でなければ呼ばない
        MC.subprocess.run = _fake_run("", 1)
        assert MC._compare_to(H)(G) is None
        MC.subprocess.run = _fake_run("not json", 0)
        assert MC._compare_to(H)(G) is None
    finally:
        MC.subprocess.run = real


def test_output_pattern_refuses_query_and_fragment_by_itself():     # E 7449988556 軽微：外側の守りだけで止まる
    for bad in ("docs/a.json?ref=x", "docs/a.json&x", "docs/%2e%2e/a.json", "/docs/a.json", "docs/a.json#a#b", "docs/a.txt",
                "docs/a?ref=x&y=b.json", "docs/a.json?ref=main.json"):
        assert MC.OUTPUT.match(bad) is None, bad
    assert MC.OUTPUT.match("docs/a.json?ref=x") is None and MC.OUTPUT.match("docs/a.json#k.l").groups() == ("docs/a.json", "k.l")


def test_gate_scope_by_syntax_tree():
    """C の #554 の知らせ：#551 で SCOPE が括弧つきの 2 行になり、1 行の正規表現では読めなかった。"""
    assert MC.gate_scope('SCOPE = "abc"\n') == "abc"
    assert MC.gate_scope('SCOPE = ("ab"\n         "cd")\n') == "abcd"                 # 括弧の中の隣り合う文字列
    assert MC.gate_scope('SCOPE = "ab" + \\\n    "cd"\n') == "abcd"                   # + の連結
    assert MC.gate_scope('SCOPE: str = ("a" "b")\n') == "ab"
    assert MC.gate_scope('SCOPE = "old"\nSCOPE = "new"\n') is None                    # 2 回の代入はあいまい（E 7452105109）
    for bad in ('SCOPE = f"x{1}"\n', 'SCOPE = NAME\n', 'X = "a"\n', 'def f(:\n', 'def f():\n    SCOPE = "in"\n',
                # E 7452105109 の軽微：読めない形・あいまいな形は None（止める側）
                'SCOPE = "a" - "b"\n', 'SCOPE = b"a"\n', 'SCOPE = X = "a"\n', 'X = SCOPE = "a"\n',
                'SCOPE = "a"\nSCOPE += "b"\n', 'SCOPE = "a"\nif x:\n    SCOPE = "b"\n',
                'SCOPE = "a"\nSCOPE, Y = "b", 1\n', 'SCOPE = "a"\ndel SCOPE\n',
                'SCOPE = "a"\ndef f():\n    global SCOPE\n    SCOPE = "b"\n', 'SCOPE = "a"\nfor SCOPE in "bc":\n    pass\n',
                'SCOPE = "a" * 2\n'):
        assert MC.gate_scope(bad) is None, bad


def test_gate_scope_counts_bindings_that_are_not_assignments():
    """C 7452165591 軽微 1・E 7452168385：代入でない束縛も数える。どれも前は最初の値 "a" を返した。"""
    forms = ('def SCOPE():\n    pass\n', 'async def SCOPE():\n    pass\n', 'class SCOPE:\n    pass\n',
             'import os as SCOPE\n', 'import SCOPE.sub\n', 'from x import SCOPE\n', 'from x import y as SCOPE\n',
             'from x import *\n', 'try:\n    pass\nexcept E as SCOPE:\n    pass\n',
             'match v:\n    case [*SCOPE]:\n        pass\n', 'match v:\n    case {**SCOPE}:\n        pass\n',
             'match v:\n    case 1 as SCOPE:\n        pass\n', 'match v:\n    case SCOPE:\n        pass\n',
             'def f():\n    global SCOPE\n', 'globals()["SCOPE"] = "b"\n', 'setattr(m, "SCOPE", "b")\n')
    for form in forms:
        assert MC.gate_scope('SCOPE = "a"\n' + form) is None, form
    # 似ているが束縛でない物は読める（止めすぎない）
    for ok in ('import os\n', 'from x import y as SCOPE2\n', 'x = "SCOPE は門の範囲"\n', 'print(SCOPE)\n',
               'def f(x=SCOPE):\n    return x\n'):
        assert MC.gate_scope('SCOPE = "a"\n' + ok) == "a", ok


def test_gate_scope_reads_the_real_gate_on_main():
    """既知の答え：main の門のコード（prototypes/opclass.py）から SCOPE を読めて、門の SCOPE の値と同じ。"""
    path = os.path.join(ROOT, "prototypes", "opclass.py")
    src = open(path, encoding="utf-8").read()
    scope = MC.gate_scope(src)
    assert scope and "周期" in scope
    import ast
    tree = ast.parse(src)
    node = [s for s in tree.body if isinstance(s, ast.Assign) and getattr(s.targets[0], "id", "") == "SCOPE"][-1]
    assert scope == ast.literal_eval(node.value)


def test_get_all_requests_the_page_size_it_stops_on(monkeypatch):
    """E #522 7355358207: the request's per_page and the "last page" test are one constant. The fake answers the
    first page with exactly the per_page asked and the second with 3 items: a request of 99 with a stop at 100 (the
    mutant E found) reads one page only and fails here."""
    import re as _re
    asked = []

    def fake(cmd, *a, **kw):
        url = cmd[-1]
        asked.append(url)
        size = int(_re.search(r"per_page=(\d+)", url).group(1))
        page = int(_re.search(r"page=(\d+)$", url).group(1))
        return json.dumps([{"i": i} for i in range(size if page == 1 else 3)]).encode()
    monkeypatch.setattr(MC.subprocess, "check_output", fake)
    got = MC._get_all("repos/x/y/issues/1/comments")
    assert len(asked) == 2 and len(got) == MC.PAGE + 3
    assert all("per_page=%d&" % MC.PAGE in u for u in asked)


def test_either_slot_needs_at_least_one_ok():
    """E #522 7692982211 hole 1: a "C|E" place (README.md) with no verdict at all is refused (all([]) is true: the
    slot must also see one OK)."""
    assert MC.rule_for("README.md") == "C|E"
    ok, r = MC.decide(H, [], ["README.md"])
    assert not ok and any(x.startswith("C か E") for x in r)


def test_rules_match_the_head_of_the_path():
    """E #522 7692982211 hole 2: the place rules match the head of the path (or a glob), not anywhere in it."""
    assert MC.rule_for("tests/x.py") == "E" and MC.rule_for("tools/ops/x.py") == "E"
    assert MC.rule_for("prototypes/tests/x.py") == "C,E"            # not tests/
    assert MC.rule_for("cases/tools/ops/x.py") == "C,E"             # not tools/ops/
    assert MC.rule_for("x/basilisk_cupy/y.py") == "C,E"             # not basilisk_cupy/
    assert MC.rule_for("docs/notes/170_external_survey.md") == "C"


def test_file_rules_match_exactly():
    """C #522 7693150589 1: a rule naming a file matches that file only; directory rules ("/") and name prefixes ("_")
    match the head of the path."""
    for p in ("README.md.evil", "docs/operations.mdx", "README.md/x", "docs/development.md.bak"):
        assert MC.rule_for(p) == "C,E", p
    assert MC.rule_for("README.md") == "C|E" and MC.rule_for("docs/development.md") == "C|E"
    assert MC.rule_for("tools/derive_ccd.py") == "C" and MC.rule_for("design/a/b.md") == "C"


PROOFS = ["formal/CrestFormal/CcdFacts.lean", "formal/CrestFormal/a/b.lean", "formal/CrestFormal.lean", "formal/README.md"]
NOT_PROOFS = ["formal/check.py", "formal/lakefile.toml", "formal/lean-toolchain", "formal/lake-manifest.json", "formal/ci/formal.yml",
              "formal/.gitignore", "formal/new.py", "formal/README.md.x", "formal/CrestFormal.lean.x", "formal/CrestFormalX/a.lean",
              "formal/CrestFormal", "x/formal/CrestFormal/a.lean", "tests/test_x.py", "tools/ops/x.py", "README.md", "design/x.md"]
LEAN = "\n- `python3 -I formal/check.py`：`通った：定理 118・宣言 261`（公理 3 秒）"


def _e(body="", verdict="OK", at="2026-12-02T14:01:00Z"):
    c = _c("E", verdict, at)
    return {**c, "body": c["body"] + body}


def test_proofs_by_c_need_e_only():
    """User's approval #145 7971488609, scope B #684 7971489309."""
    for p in PROOFS:
        assert MC.required([p], branch="c/684-proofs") == ["E"], p
        for b in (None, "", "a/x", "e/x", "cc/x", "C/x", "x/c/y"):                 # another writer, or unread: both
            assert MC.required([p], branch=b) == ["C", "E"], (p, b)
    for p in NOT_PROOFS:                                                        # one other file brings both back
        assert MC.required(PROOFS + [p], branch="c/684-proofs") in (["C", "E"],), p
        assert not MC.is_proof(p), p
    assert MC.required(PROOFS, extra=("C",), branch="c/x") == ["C", "E"]             # a label or the body can still add C
    assert MC.required(None, branch="c/x") == ["C", "E"] and MC.required([], branch="c/x") == ["C", "E"]
    assert MC.required(["basilisk_cupy/a.py"], branch="c/x") == ["C"]                # the other rules do not see the branch


def test_proofs_merge_only_with_e_and_the_lean_check():
    c_ok, ok = _c("C", "OK", "2026-12-02T14:00:00Z"), _e(LEAN)
    kw = dict(files=PROOFS, branch="c/684-proofs")
    assert MC.decide(H, [ok], **kw)[0]
    assert not MC.decide(H, [], **kw)[0] and not MC.decide(H, [c_ok], **kw)[0]       # the writer's OK does not count
    assert not MC.decide(H, [_e()], **kw)[0]                                    # no line of the Lean check
    for line in ("\n`formal/check.py`：`通らない：定理 3`", "\n`formal/check.py` は流していない", "\n通った：定理 118",
                 "\n`formal/check.py`：`通った：定理 0`", "\n`formal/check.py`\n通った：定理 118"):
        assert not MC.decide(H, [_e(line)], **kw)[0], line
    assert not MC.decide(H, [{**c_ok, "body": c_ok["body"] + LEAN}, _e()], **kw)[0]  # the line must be in E's OK
    assert not MC.decide(H, [ok, _e("", "要修正", "2026-12-02T15:00:00Z")], **kw)[0]
    assert not MC.decide(H, [ok, _e("", "OK", "2026-12-02T15:00:00Z")], **kw)[0]     # only the latest OK is read
    assert not MC.decide("b" * 40, [ok], **kw)[0]                               # another head
    mixed = dict(files=PROOFS + ["formal/check.py"], branch="c/684-proofs")
    assert not MC.decide(H, [ok], **mixed)[0] and MC.decide(H, [c_ok, ok], **mixed)[0]
    assert not MC.decide(H, [c_ok, _e()], **mixed)[0]                           # the Lean check there too
    other = dict(files=PROOFS, branch="a/x")
    assert not MC.decide(H, [ok], **other)[0] and MC.decide(H, [c_ok, ok], **other)[0]
    assert MC.decide(H, [c_ok, _e()], files=["formal/check.py"], branch="c/x")[0]       # not a proof: as before


def test_the_rules_files_need_c_and_e():
    """C #522 7693150589 2: the files that decide the reviews and the merge need C and E; the rest of tools/ops/ is E."""
    for p in ("tools/ops/merge_check.py", "tools/ops/merge_pr.sh", "tools/ops/post_checked.sh",
              "tools/ops/hooks/pre.py", "tests/test_merge_check.py", "docs/operations.md"):
        assert MC.rule_for(p) == "C,E", p
        assert MC.required([p]) == ["C", "E"], p
    assert MC.required(["tools/ops/job_state.py"]) == ["E"] and MC.required(["tests/test_job_state.py"]) == ["E"]


def test_a_cut_file_list_needs_c_and_e():
    """C #522 7693150589 3: a PR's file list of FILES_MAX (about 3000, where GitHub cuts it) or more is read as unknown
    places: C and E, even if every listed file is in a weaker place."""
    weak = [{"filename": "tools/ops/x%d.py" % i} for i in range(MC.FILES_MAX)]
    assert MC.rule_files(weak) is None and MC.required(MC.rule_files(weak)) == ["C", "E"]
    assert MC.required(MC.rule_files(weak[:-1])) == ["E"]


def test_files_max_is_github_cut():
    """E #522 7693495673 (1): the cut is fixed at GitHub's about 3000 files (300000 would never trigger)."""
    assert MC.FILES_MAX == 3000


FAKE_GH_MANY = r'''#!/usr/bin/env python3
import json, os, re, sys
d = os.path.dirname(os.path.abspath(__file__))
path = next((a for a in sys.argv[1:] if a.startswith("repos/")), "")
rest = path.split("/", 3)[3] if path.count("/") >= 3 else ""
if rest == "pulls/7":
    print(json.dumps({"sha": "2a0d7a160836f9eaa3c7f46a5f9896702473087a", "body": "本文", "labels": []}))
elif rest.startswith("issues/7/comments"):
    page = int(re.search(r"page=(\d+)$", rest).group(1)) if "page=" in rest else 1
    print(open(os.path.join(d, "comments.json")).read() if page == 1 else "[]")
elif rest.startswith("pulls/7/files"):
    page = int(re.search(r"page=(\d+)$", rest).group(1))
    n = 3000
    lo, hi = (page - 1) * 100, min(page * 100, n)
    print(json.dumps([{"filename": "tools/ops/x%d.py" % i, "status": "added", "additions": 1, "deletions": 0}
                      for i in range(lo, hi)]))
else:
    sys.exit(1)
'''


def test_main_reads_a_cut_list_as_both(tmp_path):
    """E #522 7693495673 (2): main uses rule_files -- a PR listing 3000 files, all in a place E alone may review,
    needs C and E, and E's OK alone does not pass."""
    b = tmp_path / "bin"
    b.mkdir()
    (b / "gh").write_text(FAKE_GH_MANY)
    (b / "gh").chmod(0o755)
    (b / "comments.json").write_text(json.dumps([com("【E 品質保証】#7 head `2a0d7a1`：**判定：OK**", "2026-12-14T10:00:00Z")]),
                                     encoding="utf-8")
    env = dict(os.environ, PATH="%s:%s" % (b, os.environ["PATH"]))
    r = subprocess.run(["python3", copied(tmp_path), "7"], env=env, capture_output=True, text=True)
    out = json.loads(r.stdout)
    assert r.returncode == 1 and out["required"] == ["C", "E"], r.stdout + r.stderr
    assert out["ok"] is False and any(x.startswith("C：") for x in out["reasons"])


WORDS = ["docs/notes/190_x.md", "docs/theory/deps.yaml", "design/842_x.md"]


def test_words_only_takes_one_reviewer_only_for_texts():
    """User's instruction #145 8082481233 item 3: F's line in the PR's body names the one reviewer of a words-only PR."""
    w = MC.words_only
    for who, other in ("CE", "EC"):
        body = "本文\r\n字だけ：%s\r\n終わり" % who
        assert w(WORDS, body, "f/x") == who and w(WORDS, "字だけ: " + who, "d/x") == who
        assert MC.required(WORDS, words=who) == [who]
        assert MC.required(WORDS, (other,), "f/x", who) == ["C", "E"]                       # a label can still add the other
        for bad in ("tools/ops/merge_check.py", "docs/operations.md", "formal/README.md", "design/checks/x.py", "design/x.json",
                    "basilisk_cupy/a.py", "README.md", "docs/figures/a.png", "docs/notes.md", "CLAUDE.md", "docs/notes/x.md.py"):
            assert w(WORDS + [bad], body, "f/x") is None, bad
    assert w(MC.rule_files([{"filename": "docs/notes/a.md", "previous_filename": "tests/test_a.py"}]), "字だけ：C", "f/x") is None
    for body in (None, "", "字だけ：C・E", "字だけ：D", "字だけ：C\n字だけ：E", "字だけ：C\n字だけ：", "> 字だけ：C", "- 字だけ：C", "この PR は字だけ：C",
                 "字だけ：C（E は要らない）", "字だけ：c"):
        assert w(WORDS, body, "f/x") is None, body
    for files in (None, []):
        assert w(files, "字だけ：C", "f/x") is None
    for body, branch in (("字だけ：C", "c/x"), ("字だけ：E", "qa/x"), ("字だけ：E", "e/x"), ("字だけ：C", None), ("字だけ：C", ""),
                         ("字だけ：C", "audit/x"), ("字だけ：C", "formal/x"), ("字だけ：E", "t2-floor"), ("字だけ：E", "x/f/y")):
        assert w(WORDS, body, branch) is None, branch                                       # no review of one's own words
    assert w(WORDS, "字だけ：E", "c/x") == w(WORDS, "字だけ：E", "audit/x") == "E" and w(WORDS, "字だけ：C", "qa/x") == "C"
    for b in ("a/x", "b/x", "d/x", "design/x", "f/x", "g/ops/work"):
        assert w(WORDS, "字だけ：C", b) == "C" and w(WORDS, "字だけ：E", b) == "E", b


def test_words_only_merges_with_that_reviewers_words():
    said = "\n- 字だけを確かめた。\n"
    ok = {**_c("C", "OK", "2026-12-02T14:00:00Z")}
    good = {**ok, "body": ok["body"] + said}
    kw = dict(files=WORDS, branch="f/x", words="C")
    assert MC.decide(H, [good], **kw) == (True, [])
    assert not MC.decide(H, [ok], **kw)[0]                                                  # an OK given before the line was written
    assert not MC.decide(H, [{**ok, "body": ok["body"] + "\n字だけを確かめたとは言えない"}], **kw)[0]
    assert not MC.decide(H, [], **kw)[0] and not MC.decide("b" * 40, [good], **kw)[0]
    e_ok, e_ng = _e(said, "OK", "2026-12-02T15:00:00Z"), _e(said, "要修正", "2026-12-02T15:00:00Z")
    assert not MC.decide(H, [e_ok], **kw)[0]                                                # the other one alone is not enough
    assert MC.decide(H, [good, e_ok], **kw)[0] and not MC.decide(H, [good, e_ng], **kw)[0]     # but its refusal stops the merge
    assert MC.decide(H, [e_ng, good, _e("", "OK", "2026-12-02T16:00:00Z")], **kw)[0]
    assert not MC.decide(H, [good], files=WORDS, branch="f/x")[0]                              # without the line: C and E as before


def test_main_reads_the_words_line(monkeypatch, capsys):
    """The whole tool on a faked gh: the line works from the body, and a push or an old OK is refused."""
    ok = _c("C", "OK", "2026-12-02T14:00:00Z")
    good = {**ok, "body": ok["body"] + "\n方式の同一性：該当なし\n字だけを確かめた\n"}

    def run(body, files, comments=(good,), branch="f/x"):
        def fake(cmd, **k):
            path = cmd[2]
            if "/files?" in path:
                return json.dumps([{"filename": f, "status": "modified", "deletions": 0} for f in files]).encode()
            if "/comments?" in path:
                return json.dumps(list(comments)).encode()
            assert "/pulls/9" in path, cmd
            return json.dumps(dict(sha=H, body=body, labels=[], branch=branch)).encode()
        monkeypatch.setattr(MC.subprocess, "check_output", fake)
        monkeypatch.setattr(MC, "problem_reasons", lambda *a: [])
        monkeypatch.setattr(MC.subprocess, "run", lambda *a, **k: pytest.fail("本物の命令を呼んだ"))
        code = MC.main(["9"])
        return code, json.loads(capsys.readouterr().out)["required"]
    assert run("字だけ：C", WORDS) == (0, ["C"])
    assert run("", WORDS) == (1, ["C", "E"])
    assert run("字だけ：C", WORDS + ["design/checks/a.py"]) == (1, ["C", "E"])
    assert run("字だけ：C", WORDS, branch="c/x") == (1, ["C", "E"])
    assert run("字だけ：E", WORDS) == (1, ["E"])


# ---- 役の表と切り替えの値（ai-research-harness #294 の【11】） ----------------------------------------------------------
def _v(weight, lines=(), word="成る", t="2026-12-27T02:00:00Z", head=H):
    return com("\n".join(["【V 検証】%s | 対象 %s | %s" % (weight, head, word)] + ["%s：r/%s.md %s" % (k, c, c * 40)
                                                                           for k, c in lines]), t)


V3 = (("独立", "a"), ("通し", "b"), ("最終", "c"))


def _result(c, **over):
    """A result file of the sub on v/1-<c>（基盤 #295 の欄）; a field given as None is left out."""
    d = dict({"副": "V-1-" + c, "枝": "v/1-" + c, "先に見た物": "無し"}, **over)
    return "# 結果\n" + "".join("- %s：%s\n" % (k, v) for k, v in d.items() if v is not None)


def _vcheck(files=("basilisk_cupy/a.py",), branch="t/1-x", over={}, on=True, status="diverged"):
    """v_reasons on fakes: the result commit "aaa…" holds r/a.md, written by the sub V-1-a on v/1-a. over: the fields
    of one file, by its letter."""
    def fetch_at(sha):
        return lambda path: None if path != "r/%s.md" % sha[0] else _result(sha[0], **over.get(sha[0], {})).encode()
    return lambda body: MC.v_reasons(body, H, list(files), branch, lambda h: None if h[0] == "d" else (h + h[0] * 40)[:40],
                                     fetch_at, lambda name, sha: on, lambda a, b: status)


def test_v_is_read_but_fills_the_slots_only_after_the_switch(monkeypatch):
    assert MC.SATISFY == "V"                     # the roles moved (ai-research-harness #294)
    monkeypatch.setattr(MC, "SATISFY", "C+E")
    v, ng = _v("中", V3[:1]), _v("中", V3[:1], "要修正", "2026-12-27T03:00:00Z")
    c_ng = _c("C", "要修正", "2026-12-27T01:00:00Z", head="b" * 40)
    assert MC.latest_ok([v], "V") == v and MC.one(H, [v], "V")[0] and MC.latest_ok([v, ng], "V") is None     # form read
    for files in (None, ["tools/ops/x.py"], ["basilisk_cupy/a.py"], ["README.md"]):
        assert not MC.decide(H, [v], files, v_check=_vcheck())[0], files                    # V fills neither slot
    assert MC.extra_from(["needs:v"], "要る監修：V") == () and MC.words_only(WORDS, "字だけ：V", "f/x") is None
    for b in ("v/x", "t/x", "n/x", "k/x", "p/x"):                                           # the new branch heads are read
        assert MC.words_only(WORDS, "字だけ：C", b) == "C" and MC.words_only(WORDS, "字だけ：E", b) == "E", b
    monkeypatch.setattr(MC, "SATISFY", "V")
    ok = lambda comments, **kw: MC.decide(H, comments, v_check=_vcheck(**kw))[0]           # noqa: E731
    assert ok([c_ng, v]) and not ok([v, ng]) and not MC.decide(H, [v])[0]                  # no line check: no pass
    assert not ok([_c("C", "要修正", "2026-12-27T01:00:00Z"), v])         # an old NG on this head stays
    assert not ok([com("【V 検証】#1 head `2a0d7a1`：**判定：OK**", "2026-12-27T02:00:00Z")])   # the old form
    assert MC.extra_from(["needs:v"], "") == ("C", "E")
    assert MC.words_only(WORDS, "字だけ：V", "f/x") == "C" and MC.words_only(WORDS, "字だけ：V", "v/x") is None
    assert MC.words_only(WORDS, "字だけ：C", "v/x") is None                                    # V's own words: not by V


def test_v_result_lines(monkeypatch):
    monkeypatch.setattr(MC, "SATISFY", "V")
    measured = (("独立", "a"), ("一人目", "b"))
    good = [(_v("重", V3), {}), (_v("重", measured), {}), (_v("中", V3[:1]), {}), (_v("軽"), {"files": WORDS})]
    for body, kw in good:
        assert _vcheck(**kw)(body["body"]) == [], body["body"]
    bad = [
        (_v("重", V3[:2]), {}, "要る行が無い：最終"),
        (_v("重", (V3[0], V3[2])), {}, "要る行が無い：通し"),
        (_v("重", V3[:2] + measured[1:]), {}, "要る行が無い：最終"),                 # 一人目 does not replace 最終
        (_v("重", measured), {"files": ["formal/CrestFormal/a.lean"]}, "要る行が無い"),
        (_v("中"), {}, "要る行が無い：独立"),
        (_v("軽"), {}, "軽は"),
        (_v("重", (V3[0], ("通し", "a"), V3[2])), {}, "ほかの行と同じ"),
        (_v("重", V3 + (("独立", "e"),)), {}, "2 つ以上"),
        (_v("中", (("独立", "d"),)), {}, "が無い"),                                  # no such commit
        (_v("中", V3[:1], head="b" * 40), {}, "今の head"),
        (_v("中", V3[:1]), {"over": {"a": {"副": None}}}, "副 の欄が無い"),
        (_v("中", V3[:1]), {"over": {"a": {"枝": None}}}, "枝 の欄が無い"),
        (_v("中", V3[:1]), {"over": {"a": {"先に見た物": ""}}}, "先に見た物 の欄が無い"),
        (_v("重", V3), {"over": {"b": {"副": "`v-1-A`"}}}, "副が同じ"),              # one sub on two branches
        (_v("重", V3), {"over": {"c": {"枝": "v/1-b"}}}, "枝が同じ"),
        (_v("中", V3[:1]), {"over": {"a": {"枝": "qa/1-a"}}}, "V の枝"),
        (_v("中", V3[:1]), {"over": {"a": {"枝": "v/x...main"}}}, "V の枝"),
        (_v("中", V3[:1]), {"over": {"a": {"副": "T-1-x"}}}, "書き手の物"),
        (_v("中", V3[:1]), {"over": {"a": {"枝": "t/1-x"}}}, "書き手の物"),
        (_v("中", V3[:1]), {"on": False}, "の上に無い"),
        (_v("重", V3), {"status": "ahead"}, "一方が他方を含む"),
        (_v("重", V3), {"status": None}, "一方が他方を含む"),
        (com("【V 検証】重 | 対象 %s | 成る\n独立：r/a.md %s\n通し：r/a.md %s\n最終：r/c.md %s"
             % (H, "a" * 40, "a" * 39 + "b", "c" * 40), "t"), {}, "ファイルが同じ"),
        (_v("中", V3[:1]), {"branch": "v/1-own"}, "書き手"),
        (_v("中", V3[:1]), {"branch": None}, "書き手"),
        (com("【V 検証】中 | 対象 %s | 成る\n独立：r/a.md" % H, "t"), {}, "行の形"),
        (com("【V 検証】中 | 対象 %s | 成る\n独立：r/x.md %s" % (H, "a" * 40), "t"), {}, "が無い"),     # no such file
    ]
    for body, kw, frag in bad:
        r = _vcheck(**kw)(body["body"])
        assert any(frag in x for x in r), (frag, body["body"], r)


def test_v_written_weight_is_never_read_looser(monkeypatch):
    """The V card's first lines 重・定理 / 重・測り are read; the written form can only add to what is needed."""
    measured = (("独立", "a"), ("一人目", "b"))
    for body in (_v("重・定理", V3), _v("重・測り", measured)):
        assert MC.verdict(body["body"]) == "OK" and _vcheck()(body["body"]) == [], body["body"]
    bad = [
        (_v("重・定理", measured), {}, "要る行が無い：通し・最終"),
        (_v("重・定理", V3[:2]), {}, "要る行が無い：最終"),
        (_v("重・測り", V3), {}, "測りの形でない"),
        (_v("重・測り", V3[:1]), {}, "測りの形でない"),
        (_v("重・測り", measured), {"files": ["formal/CrestFormal/a.lean"]}, "測りの形でない"),
    ]
    for body, kw, frag in bad:
        r = _vcheck(**kw)(body["body"])
        assert any(frag in x for x in r), (frag, body["body"], r)


def test_main_checks_the_v_lines_without_real_gh(monkeypatch, capsys):
    """main under "V": the commits, the branch and the result file are asked of (a fake) gh and nothing else."""
    monkeypatch.setattr(MC, "SATISFY", "V")
    body = _v("中", V3[:1])["body"] + "\n方式の同一性：該当なし"

    def run(status):
        def output(cmd, **k):
            data = ([{"filename": "tools/ops/x.py", "status": "added", "deletions": 0}] if "/files?" in cmd[2] else
                    [com(body, "2026-12-27T02:00:00Z")] if "/comments?" in cmd[2] else
                    dict(sha=H, body="", labels=[], branch="k/x"))
            return json.dumps(data).encode()

        def call(cmd, **k):
            url = cmd[2]
            if url.endswith("/commits/" + "a" * 40):
                return subprocess.CompletedProcess(cmd, 0, "a" * 40 + "\n", "")
            if url.endswith("/compare/v%2F1-a..." + "a" * 40):
                return subprocess.CompletedProcess(cmd, 0, status + "\n", "")
            if url.endswith("/contents/r/a.md?ref=" + "a" * 40):
                d = {"content": base64.b64encode(_result("a").encode()).decode(), "encoding": "base64", "size": 9}
                return subprocess.CompletedProcess(cmd, 0, json.dumps(d), "")
            pytest.fail("偽物に無い呼び出し：%r" % (cmd,))
        monkeypatch.setattr(MC.subprocess, "check_output", output)
        monkeypatch.setattr(MC.subprocess, "run", call)
        monkeypatch.setattr(MC, "problem_reasons", lambda *a: [])            # asked in its own tests below
        return MC.main(["9"]), json.loads(capsys.readouterr().out)["reasons"]
    assert run("behind") == (0, []) and run("identical") == (0, [])
    assert run("diverged")[0] == 1


# ---- open problem tickets (ai-research-harness #304): the rules are the harness's; here only that they are asked ----
def test_problem_tickets_are_asked_and_refuse(tmp_path, monkeypatch):
    seen = {}
    monkeypatch.setattr(MC, "REPO", "repos/t0m0h1r0/basilisk-cupy")                              # the old name: the tickets know the new one

    class Stub:
        bosses = staticmethod(lambda: "P")

        @staticmethod
        def stops(repo, number, body, branch, files, get, heads):
            seen.update(repo=repo, number=number, body=body, branch=branch, files=files, heads=heads)
            return ["問題の票 x の止める範囲に当たる"]
    got = MC.problem_reasons("9", "対策：#7", "t/9-x", ["a.md"], lambda: Stub)
    assert got == ["問題の票 x の止める範囲に当たる"]
    assert seen == dict(repo="ccd-two-phase", number=9, body="対策：#7", branch="t/9-x", files=["a.md"], heads="P")
    assert "照らせない" in MC.problem_reasons("9", "", None, None, lambda: object())[0]          # any failure refuses
    assert MC.load_problems((str(tmp_path / "none"),)) is None
    assert "照らす道具" in MC.problem_reasons("9", "", None, None, lambda: None)[0]


def test_a_problem_ticket_refuses_the_whole_check(tmp_path):
    """main as a program: both OKs and nothing else wrong; the ticket alone makes it exit 1."""
    def run(stops):
        text = open(os.path.join(OPS, "merge_pr.sh")).read()
        return _run_merge_pr(tmp_path / ("s%d" % len(stops)), text, stops)
    assert "--match-head-commit" in run([])
    assert run(["止まる"]) == ""


# ---- #917: a 【V comment without 判定 or a hex hash is an (UNREAD) verdict, and only ever tightens the gate ------------
def _mc917(old=None, new=None):
    """A fresh copy of merge_check, with one place of its source changed (a mutant)."""
    path = os.path.join(OPS, "merge_check.py")
    with open(path, encoding="utf-8") as f:
        src = f.read()
    if old is not None:
        assert src.count(old) == 1, "変異の当て先が 1 つでない：%r" % old
        src = src.replace(old, new)
    M = importlib.util.module_from_spec(spec)
    exec(compile(src, path, "exec"), M.__dict__)
    return M


def _battery917(M, monkeypatch, empty):
    """Failed expectations (empty = ok). gh is faked first: nothing to find on PATH, no token, no config."""
    import contextlib
    import io
    import shutil
    import types
    monkeypatch.setenv("PATH", str(empty))
    monkeypatch.setenv("GH_CONFIG_DIR", str(empty))
    for k in ("GH_TOKEN", "GITHUB_TOKEN"):
        monkeypatch.delenv(k, raising=False)
    api = {"probe-917": "fake-917"}

    def output(cmd, **k):
        assert cmd[:2] == ["gh", "api"], cmd
        return json.dumps(next(v for key, v in api.items() if key in cmd[2])).encode()
    M.subprocess = types.SimpleNamespace(check_output=output, run=lambda *a, **k: pytest.fail("偽物に無い呼び出し"))
    M.problem_reasons = lambda *a: []
    assert shutil.which("gh") is None                                                  # the fake is what is used
    assert M.subprocess.check_output(["gh", "api", "probe-917"]) == b'"fake-917"'

    f = []
    bare = "【V 検証】中 | 対象 abc | 要修正\n理由は下"
    for b in (bare, "【V】要修正", "\n  【V 検証】受けた"):
        if M.verdict(b) != "UNREAD":
            f.append("V heading is not UNREAD: %r" % b)
    for b in ("【C 監修】引き継ぎ：戻します", "【E 品質保証】受けた", "引き継ぎ\n【V 検証】の話", "V：要修正"):
        if M.verdict(b) is not None:
            f.append("not a V heading, yet a verdict: %r" % b)
    oks = [com(C_OK, "2026-12-02T14:02:00Z"), com(E_OK, "2026-12-02T14:03:00Z")]
    if not M.decide(H, oks)[0]:
        f.append("control: two OKs pass")
    if M.decide(H, oks + [com(bare, "2026-12-02T14:04:00Z")])[0]:
        f.append("a later unreadable V keeps the old OKs")
    ng = _v("中", (), "要修正", "2026-12-02T14:00:00Z")
    if M.decide(H, [ng] + oks)[0]:
        f.append("control: V's NG on this head stays")
    if M.decide(H, [ng, com(bare, "2026-12-02T14:01:00Z")] + oks)[0]:
        f.append("a bare V comment removes V's NG on this head")

    api["/files?"] = [{"filename": "tools/ops/x.py", "status": "added", "deletions": 0}]   # an E-only place
    api["/pulls/9"] = dict(sha=H, body="", labels=[], branch="k/x")

    def main(c_extra):
        c_ok = com("【C 監修】#9（head `2a0d7a1`）：**判定：OK**" + c_extra, "2026-12-02T14:00:00Z")
        api["/comments?"] = [c_ok, com(bare, "2026-12-02T14:01:00Z"), com(E_OK, "2026-12-02T14:02:00Z")]
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = M.main(["9"])
        return code, json.loads(out.getvalue())["reasons"]
    if main("\n方式の同一性：該当なし") != (0, []):
        f.append("control: E's later OK passes an E-only PR")
    code, why = main("")
    if code != 1 or not any("方式の同一性" in x for x in why):
        f.append("a bare V comment drops C's identity check")
    return f


def test_917_v_heading_is_a_verdict(monkeypatch, tmp_path):
    assert _battery917(_mc917(), monkeypatch, tmp_path) == []


@pytest.mark.parametrize("old,new", [
    ('return "UNREAD" if not v else', 'return None if not v else'),                      # an unreadable V: not a verdict
    (' and not body.lstrip().startswith(ROLES["V"]["heading"]):', ':'),                 # the early return as before
    (' and not bare(c["body"])]', ']'),
    ('[c for c in comments if not bare(c.get("body", ""))], s)', 'comments, s)'),
], ids=["unreadable_v_dropped", "early_return", "sticky_guard", "identity_guard"])
def test_917_mutants_fail(old, new, monkeypatch, tmp_path):
    assert _battery917(_mc917(old, new), monkeypatch, tmp_path) != []


# ---- #1039: a PR that still has a needs: label is refused (gh and git are fakes; nothing real is reached) -----------
def _battery_needs(M, monkeypatch, empty):
    """Failed expectations (empty = ok). gh is faked first: nothing to find on PATH, no token, no config."""
    import contextlib
    import io
    import shutil
    import types
    monkeypatch.setenv("PATH", str(empty))
    monkeypatch.setenv("GH_CONFIG_DIR", str(empty))
    for k in ("GH_TOKEN", "GITHUB_TOKEN"):
        monkeypatch.delenv(k, raising=False)
    api = {"probe-1039": "fake-1039"}

    def output(cmd, **k):
        assert cmd[:2] == ["gh", "api"], cmd
        return json.dumps(next(v for key, v in api.items() if key in cmd[2])).encode()
    M.subprocess = types.SimpleNamespace(check_output=output, run=lambda *a, **k: pytest.fail("偽物に無い呼び出し"))
    M.problem_reasons = lambda *a: []
    assert shutil.which("gh") is None                                                  # the fake is what is used
    assert M.subprocess.check_output(["gh", "api", "probe-1039"]) == b'"fake-1039"'

    api["/files?"] = [{"filename": "design/x.md", "status": "added", "deletions": 0}]           # a C-only place
    c_ok = com(C_OK, "2026-12-02T14:00:00Z")
    e_ok = com(E_OK, "2026-12-02T14:01:00Z")

    def main(labels, comments=(c_ok, e_ok), body=""):
        api["/comments?"] = list(comments)
        api["/pulls/9"] = dict(sha=H, body=body, labels=labels, branch="k/x")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = M.main(["9"])
        return code, json.loads(out.getvalue())["reasons"]

    f = []
    for labels in ([], ["owner:k", "status:review", "needs-v", "x needs:v"]):
        if main(labels) != (0, []):
            f.append("control: no needs: label passes %r" % labels)
    for label in ("needs:c", "needs:e", "needs:v", "Needs:V", "needs:user"):
        code, why = main(["owner:k", label])
        if code != 1 or len(why) != 1 or "札 %s が残っている" % label not in why[0]:
            f.append("a left label passes: " + label)
    code, why = main(["needs:v", "needs:e"])
    if code != 1 or not any("needs:e・needs:v" in x for x in why):
        f.append("every left label is named")
    code, why = main(["needs:e"], comments=(c_ok,))                  # the label still asks for E, as before
    if code != 1 or "E：判定のコメントが無い" not in why:
        f.append("the label no longer adds its slot")
    if main([], comments=(c_ok,)) != (0, []):
        f.append("control: C alone passes a C-only place")
    code, why = main([], comments=(c_ok,), body="要る監修：E")         # what keeps the request after the label is off
    if code != 1 or why != ["E：判定のコメントが無い"]:
        f.append("the body's line does not keep the slot")
    return f


def test_needs_label_refused(monkeypatch, tmp_path):
    assert _battery_needs(_mc917(), monkeypatch, tmp_path) == []


@pytest.mark.parametrize("old,new", [
    ("    reasons += needs_reasons(pr.get(\"labels\"))\n", ""),
    ("if l.lower().startswith(NEEDS))", "if l.lower() in [v[\"label\"] for v in ROLES.values()])"),
    ("if l.lower().startswith(NEEDS))", "if l.startswith(NEEDS))"),
], ids=["not_checked", "role_labels_only", "case_sensitive"])
def test_needs_mutants_fail(old, new, monkeypatch, tmp_path):
    assert _battery_needs(_mc917(old, new), monkeypatch, tmp_path) != []


FAKE_GH_NEEDS = r"""#!/usr/bin/env bash
d="$(dirname "$0")"
case "$*" in
  "pr view 498 --json baseRefName --jq .baseRefName") echo main ;;
  *"pulls/498 --jq "*) echo '{"sha": "2a0d7a160836f9eaa3c7f46a5f9896702473087a", "body": "", "labels": '"$(cat "$d/labels")"'}' ;;
  *"pulls/498/files"*) echo '[{"filename": "a.py", "status": "added", "additions": 3, "deletions": 0}]' ;;
  *"issues/498/comments"*) cat "$d/comments.json" ;;
  "pr merge 498"*) echo "$*" >> "$d/merge.log"; echo merged ;;
  "pr view 498 --json state --jq .state") echo MERGED ;;
  *) echo "unexpected gh $*" >&2; exit 9 ;;
esac
"""


def test_merge_pr_refuses_a_needs_label(tmp_path):
    """merge_pr.sh as a program, in an environment built from nothing; stops before it if gh or git is not the fake."""
    script = pathlib.Path(copied(tmp_path)).parent / "merge_pr.sh"
    b = tmp_path / "bin"
    b.mkdir()
    (b / "gh").write_text(FAKE_GH_NEEDS)
    (b / "git").write_text("#!/usr/bin/env bash\nexit 0\n")
    for name in ("gh", "git"):
        (b / name).chmod(0o755)
    (b / "comments.json").write_text(json.dumps([com(C_OK, "2026-12-02T14:00:00Z"), com(E_OK, "2026-12-02T14:01:00Z")]),
                                     encoding="utf-8")
    env = {"PATH": os.pathsep.join([str(b), os.path.dirname(sys.executable), "/usr/bin", "/bin"]), "HOME": str(tmp_path),
           "GH_CONFIG_DIR": str(tmp_path), "TMPDIR": str(tmp_path), "LANG": "C.UTF-8"}
    found = subprocess.run(["bash", "-c", "command -v gh; command -v git"], env=env, capture_output=True, text=True)
    assert found.stdout.split() == [str(b / "gh"), str(b / "git")], found.stdout          # otherwise nothing is run

    def run(labels):
        (b / "labels").write_text(json.dumps(labels))
        return subprocess.run(["bash", str(script), "498"], cwd=tmp_path, env=env, capture_output=True, text=True)
    r = run(["needs:v"])
    assert r.returncode == 1 and "needs:v が残っている" in r.stdout and not (b / "merge.log").exists(), r.stdout + r.stderr
    r = run([])
    assert "--match-head-commit" in (b / "merge.log").read_text(), r.stdout + r.stderr
