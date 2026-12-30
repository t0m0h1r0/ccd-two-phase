#!/usr/bin/env bash
# #1179 の「止める範囲」を、今の門（tools/ops/merge_check.py・merge_pr.sh と基盤の problems.py）に偽の環境で当てる試験。
# GitHub には繋がない：gh と git は偽物、token は渡さない、proxy は閉じた口に向ける（OS の段の通信の遮断ではない）。
#
#   WORK_DIR=<自分の作業の場所の下の、在る空でもよい場所（/tmp の外）> ARH_TOOL=<基盤の共有の写しの根> \
#     bash design/checks/1179_tomeru/tameshi.sh
#
#   WORK_DIR    必須。この下に 1 回ごとの場所を作る（消さない）。
#   ARH_TOOL    必須。tools/ops/problems.py・roles.py と profiles/basilisk-cupy/project.toml を持つ共有の写しの根（読むだけ）。
#   REPO_DIR    任意。origin/main を持つ研究のリポジトリの作業の木（既定：この台本の在る木）。
#   TICKET_JSON 任意。#1179 の写し（既定：この台本の隣の ticket1179.json）。
# 終了：0＝全部が期待の通り、1＝違う物が在る、2＝準備ができない（何も試していない）。
set -u -o pipefail

die() { echo "tameshi: $1" >&2; exit 2; }

here=$(cd "$(dirname "$0")" && pwd) || die "台本の場所が分からない"
[ -n "${WORK_DIR:-}" ] || die "WORK_DIR が無い"
[ -n "${ARH_TOOL:-}" ] || die "ARH_TOOL が無い"
REPO_DIR=${REPO_DIR:-$here/../../..}
TICKET_JSON=${TICKET_JSON:-$here/ticket1179.json}
[ -d "$WORK_DIR" ] || die "WORK_DIR が在るディレクトリでない"
work=$(cd "$WORK_DIR" && pwd -P) || die "WORK_DIR に入れない"
case "$work/" in /tmp/*|/dev/shm/*) die "WORK_DIR が /tmp かメモリの上" ;; esac
[ -s "$TICKET_JSON" ] || die "票の写しが無い"

D=$(mktemp -d "$work/1179.XXXXXX") || die "試験の場所が作れない"
mkdir -p "$D/bin" "$D/home" "$D/ghconf" "$D/tmp" "$D/cwd" "$D/case" \
  "$D/ccd-two-phase/tools/ops" "$D/ai-research-harness/tools/ops" "$D/ai-research-harness/profiles/basilisk-cupy" \
  || die "試験の場所の中が作れない"

# 道具の写し（書き換えない）。研究の側は origin/main の字、基盤の側は共有の写し。
main_sha=$(git -C "$REPO_DIR" rev-parse --verify origin/main) || die "origin/main が読めない"
for f in merge_check.py merge_pr.sh resolve_index_conflicts.py; do
  git -C "$REPO_DIR" show "$main_sha:tools/ops/$f" > "$D/ccd-two-phase/tools/ops/$f" || die "origin/main の $f が取れない"
done
for f in tools/ops/problems.py tools/ops/roles.py profiles/basilisk-cupy/project.toml; do
  cp "$ARH_TOOL/$f" "$D/ai-research-harness/$f" || die "共有の写しの $f が写せない"
  cmp -s "$ARH_TOOL/$f" "$D/ai-research-harness/$f" || die "写しが元と違う：$f"
done
cp "$TICKET_JSON" "$D/ticket1179.json" || die "票の写しが写せない"

# 偽の gh：$FAKE_DIR の中の用意した答えだけを返す。答えのファイルが無い呼び出しは失敗（読めない場合）。書く呼び出しは失敗。
cat > "$D/bin/gh" <<'GH'
#!/usr/bin/env bash
set -u
[ "$*" = "api probe-1179" ] && { echo fake-gh-1179; exit 0; }
d=${FAKE_DIR:?}
printf '%s\n' "$*" >> "$d/calls.log"
give() { [ -f "$d/$1" ] || { echo "fake gh: 読めない（$1 が無い）" >&2; exit 1; }; cat "$d/$1"; exit 0; }
deny() { echo "fake gh: 書く呼び出しか知らない呼び出し：$*" >&2; printf 'DENIED %s\n' "$*" >> "$d/calls.log"; exit 1; }
for a in "$@"; do
  case "$a" in -X*|-F*|-f*|--method*|--field*|--raw-field*|--input*) deny "$@" ;; esac
done
case "${1:-} ${2:-}" in
  "pr view")
    case "$*" in
      *"--json baseRefName "*) echo main; exit 0 ;;
      *"--json state "*) echo OPEN; exit 0 ;;
      *"--json headRefOid "*) give head.txt ;;
      *"--json headRefName "*) give branch.txt ;;
      *) deny "$@" ;;
    esac ;;
  "api "*)
    path=$2; [ "$path" = --paginate ] && path=${3:-}
    r=repos/t0m0h1r0
    case "$path" in
      "$r/ccd-two-phase/issues?state=open&labels="*) give tickets_ccd.json ;;
      "$r/ai-research-harness/issues?state=open&labels="*) give tickets_arh.json ;;
      "$r/ccd-two-phase/issues/1179/comments?"*) give tcomments.json ;;
      "$r/ccd-two-phase/pulls/9001") give pr.json ;;
      "$r/ccd-two-phase/pulls/9001/files?"*) give files.json ;;
      "$r/ccd-two-phase/issues/9001/comments?"*) give comments.json ;;
      *) deny "$@" ;;
    esac ;;
  *) deny "$@" ;;
esac
GH
# 偽の git：merge_pr.sh がマージの後の道で呼ぶ。何もせず失敗する。
cat > "$D/bin/git" <<'GIT'
#!/usr/bin/env bash
[ "$*" = probe-1179 ] && { echo fake-git-1179; exit 0; }
printf 'git %s\n' "$*" >> "${FAKE_DIR:?}/calls.log"
exit 1
GIT
chmod +x "$D/bin/gh" "$D/bin/git" || die "偽物に実行の印が付かない"

fake_env=(env -i "PATH=$D/bin:/usr/bin:/bin" "HOME=$D/home" "GH_CONFIG_DIR=$D/ghconf" "TMPDIR=$D/tmp" LANG=C.UTF-8
  PYTHONDONTWRITEBYTECODE=1 GH_HOST=invalid.invalid GH_PROMPT_DISABLED=1
  HTTP_PROXY=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 ALL_PROXY=http://127.0.0.1:9
  http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 all_proxy=http://127.0.0.1:9)

# 一番先に、偽物が使われる事を確かめる。違えば何もしない。
[ "$("${fake_env[@]}" bash --noprofile --norc -c 'command -v gh')" = "$D/bin/gh" ] || die "gh が偽物でない。何もしない"
[ "$("${fake_env[@]}" bash --noprofile --norc -c 'command -v git')" = "$D/bin/git" ] || die "git が偽物でない。何もしない"
[ "$("${fake_env[@]}" gh api probe-1179)" = fake-gh-1179 ] || die "偽の gh が答えない。何もしない"
[ "$("${fake_env[@]}" git probe-1179)" = fake-git-1179 ] || die "偽の git が答えない。何もしない"
[ "$("${fake_env[@]}" python3 -I -c 'import shutil; print(shutil.which("gh"))')" = "$D/bin/gh" ] || die "python から見る gh が偽物でない"

echo "origin/main ${main_sha}"
(cd "$D" && sha256sum ccd-two-phase/tools/ops/merge_check.py ccd-two-phase/tools/ops/merge_pr.sh \
  ai-research-harness/tools/ops/problems.py ai-research-harness/tools/ops/roles.py \
  ai-research-harness/profiles/basilisk-cupy/project.toml ticket1179.json) || die "版が記せない"

"${fake_env[@]}" python3 -I -X utf8 - "$D" <<'PY'
import datetime as dt
import json
import os
import subprocess
import sys

D = sys.argv[1]
MC = D + "/ccd-two-phase/tools/ops/merge_check.py"
MP = D + "/ccd-two-phase/tools/ops/merge_pr.sh"
TICKET = json.load(open(D + "/ticket1179.json", encoding="utf-8"))
HEAD = "a" * 40
NOW = dt.datetime.now(dt.timezone.utc)
results = []


def comment(body):
    t = NOW.strftime("%Y-%m-%dT%H:%M:%SZ")
    return {"author_association": "OWNER", "created_at": t, "updated_at": t, "body": body}


def make(name, files, body="本文", branch="k/shiken", override=()):
    """1 つの場合の答えを置く。override：(ファイル名, 中の字 または None＝置かない)。"""
    d = "%s/case/%02d" % (D, len(results) + 1)
    os.mkdir(d)
    entries = []
    for f in files:
        e = dict(f) if isinstance(f, dict) else {"filename": f}
        e.setdefault("status", "added")
        e.setdefault("additions", 1)
        e.setdefault("deletions", 0)
        entries.append(e)
    oks = [comment("【C 監修】#9001（head `%s`）の確認：**判定：OK**。\n方式の同一性：該当なし" % HEAD[:7]),
           comment("【E 品質保証】#9001（head `%s`）：**判定：OK**" % HEAD[:7])]
    data = {
        "pr.json": json.dumps({"sha": HEAD, "body": body, "labels": [], "branch": branch}, ensure_ascii=False),
        "files.json": json.dumps(entries),
        "comments.json": json.dumps(oks, ensure_ascii=False),
        "tickets_ccd.json": json.dumps([TICKET], ensure_ascii=False),
        "tickets_arh.json": "[]",
        "tcomments.json": "[]",
        "head.txt": HEAD + "\n",
        "branch.txt": (branch or "") + "\n",
    }
    data.update(dict(override))
    for k, v in data.items():
        if v is not None:
            with open(d + "/" + k, "w", encoding="utf-8") as h:
                h.write(v)
    return d


def run(cmd, d):
    env = dict(os.environ, FAKE_DIR=d)
    p = subprocess.run(cmd, cwd=D + "/cwd", env=env, capture_output=True, text=True, timeout=120)
    with open(d + "/out.log", "w", encoding="utf-8") as h:
        h.write(p.stdout + "\n--- stderr ---\n" + p.stderr)
    calls = open(d + "/calls.log", encoding="utf-8").read() if os.path.exists(d + "/calls.log") else ""
    return p, calls


def record(name, want, got, note=""):
    ok = want == got
    results.append(ok)
    print("%02d %s | 期待=%s | 実際=%s | %s%s" % (len(results), name, want, got, "OK" if ok else "NG",
                                               (" | " + note[:200]) if note and not ok else ""))


def check(name, want, files, **kw):
    """merge_check.py を流す。通る／票で止まる（訳は票の 1 件だけ）／ほかの訳。"""
    d = make(name, files, **kw)
    p, _ = run(["python3", MC, "9001"], d)
    try:
        out = json.loads(p.stdout)
        reasons = out["reasons"]
    except (ValueError, KeyError, TypeError):
        got, note = "判定の出力なし（終了 %d）" % p.returncode, p.stderr.strip().split("\n")[-1]
    else:
        note = " / ".join(reasons)
        if p.returncode == 0 and not reasons:
            got = "通る"
        elif p.returncode == 1 and len(reasons) == 1 and "ccd-two-phase#1179 の止める範囲に当たる" in reasons[0]:
            got = "票で止まる"
        elif p.returncode == 1 and len(reasons) == 1 and "範囲が読めない" in reasons[0]:
            got = "範囲が読めず止まる"
        elif p.returncode == 1 and len(reasons) == 1 and ("問題の票が取れない" in reasons[0] or "照らせない" in reasons[0]):
            got = "票が取れず止まる"
        else:
            got = "ほかの訳（終了 %d、%d 件）" % (p.returncode, len(reasons))
    record(name, want, got, note)


def wrapper(name, want, files, **kw):
    """merge_pr.sh を流す。門で拒否（マージの呼び出し無し）か、マージの呼び出しに届くか（偽の gh が失敗させる）。"""
    d = make(name, files, **kw)
    p, calls = run(["bash", MP, "9001"], d)
    tried = any(x.startswith("DENIED pr merge 9001") for x in calls.split("\n"))
    if tried:
        got = "マージの呼び出しに届く"
    elif p.returncode == 1 and "merge refused" in p.stdout and "ccd-two-phase#1179" in p.stdout:
        got = "門で拒否"
    else:
        got = "ほか（終了 %d）" % p.returncode
    record("merge_pr.sh：" + name, want, got, p.stdout.strip() + p.stderr.strip())


HIT = "tools/ops/merge_check.py"
ROWS = [("行1", HIT), ("行2", "tools/ops/merge_pr.sh"), ("行3", "tools/ops/post_checked.sh"),
        ("行4（下のファイル）", "tools/ops/hooks/x.py"), ("行5", "tests/test_merge_check.py")]
for label, path in ROWS:
    check("当たる %s %s" % (label, path), "票で止まる", [path])
check("当たる 行4（深い下）", "票で止まる", ["tools/ops/hooks/a/b.sh"])
check("当たる 改名の元が範囲", "票で止まる", [{"filename": "docs/y.py", "previous_filename": HIT, "status": "renamed"}])
check("当たる 改名の先が範囲", "票で止まる", [{"filename": HIT, "previous_filename": "docs/y.py", "status": "renamed"}])
check("当たる 当たらない物と混ざる", "票で止まる", ["docs/x.md", HIT])

for path in ["docs/x.md", "tools/ops/merge_check.py.bak", "tools/ops/hooks_x.py", "tools/ops/resolve_index_conflicts.py",
             "docs/decisions.md", "Tools/ops/merge_check.py"]:
    check("当たらない %s" % path, "通る", [path])
check("当たらない 枝と本文が #1179 を名指す（範囲は道だけ）", "通る", ["docs/x.md"], body="票：#1179\nCloses #1179", branch="t/1179-x")

for label, body in [("対策：#1179", "対策：#1179"), ("箇条・半角コロン・並び", "説明\n- 対策:#5、#1179"),
                    ("リポジトリ名つき", "対策：ccd-two-phase#1179"), ("CRLF", "説明\r\n対策：#1179\r\n"),
                    ("コードの囲みの中の例", "例：\n```\n対策：#1179\n```"), ("HTML の注の中", "<!--\n対策：#1179\n-->")]:
    check("対策の行で通る（%s）" % label, "通る", [HIT], body=body)
for label, body in [("後ろに字", "対策：#1179（案）"), ("太字", "**対策**：#1179"), ("別の番号", "対策：#1178"),
                    ("別のリポジトリ", "対策：ai-research-harness#1179"), ("文の中", "この PR は対策：#1179 です")]:
    check("対策の行にならない（%s）" % label, "票で止まる", [HIT], body=body)

today = NOW.astimezone(dt.timezone(dt.timedelta(hours=9))).date().isoformat()
lift = json.dumps([comment("【P 統括】止めを外す：#9001 | 期限 %s | 理由：試験" % today)], ensure_ascii=False)
check("P の外しのコメントが在る（守りの場所なので外れない）", "票で止まる", [HIT], override=[("tcomments.json", lift)])

check("読めない 研究の票の一覧が失敗", "票が取れず止まる", ["docs/x.md"], override=[("tickets_ccd.json", None)])
check("読めない 基盤の票の一覧が失敗", "票が取れず止まる", ["docs/x.md"], override=[("tickets_arh.json", None)])
check("読めない 一覧が JSON でない", "票が取れず止まる", ["docs/x.md"], override=[("tickets_ccd.json", "<html>")])
check("読めない 一覧が配列でない", "票が取れず止まる", ["docs/x.md"],
      override=[("tickets_ccd.json", '{"message":"x"}')])
check("読めない 一覧が失敗、本文に対策の行", "票が取れず止まる", [HIT], body="対策：#1179",
      override=[("tickets_ccd.json", None)])
for label, body in [("欄が無い", "**何が起きたか**：x"), ("欄が 2 つ", TICKET["body"] + "\n**止める範囲**：無し"),
                    ("行が読めない", "**止める範囲**：\n- 門の全部")]:
    check("読めない 票の範囲（%s）" % label, "範囲が読めず止まる", ["docs/x.md"],
          override=[("tickets_ccd.json", json.dumps([dict(TICKET, body=body)], ensure_ascii=False))])
check("読めない PR の変えたファイル", "判定の出力なし（終了 1）", [HIT], override=[("files.json", None)])
check("一覧に票が無い（閉じた・札が外れた）", "通る", [HIT], override=[("tickets_ccd.json", "[]")])

for label, path in ROWS:
    wrapper("当たる %s" % label, "門で拒否", [path])
wrapper("当たらない", "マージの呼び出しに届く", ["docs/x.md"])
wrapper("当たるが本文に対策の行", "マージの呼び出しに届く", [HIT], body="対策：#1179")

n, m = sum(results), len(results)
print("合否：%d/%d" % (n, m))
sys.exit(0 if n == m else 1)
PY
rc=$?
echo "記録の場所：WORK_DIR の下の ${D##*/}（case/NN に答え・呼び出し・出力）"
exit $rc
