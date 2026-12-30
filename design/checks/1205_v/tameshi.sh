#!/usr/bin/env bash
# PR #1205 の edit_issue_lines.py を、隔離した偽の環境で試す（本物の gh・認証・通信・漏えいの一覧を使わない）。
#   REPO_DIR=<研究のリポジトリの作業の木> WORK_DIR=</tmp の外の書ける場所> bash tameshi.sh
# 道具の字は head から git show で写し、書き換えない。消す命令は使わない（作業の場所は残る）。
# 1 行 = 1 場合：「合|否 名 期待[…] 実際[…]」。「記」の行は観察で、合否に数えない。
set -u
: "${REPO_DIR:?}" "${WORK_DIR:?}"
HEAD_SHA=912cef3911b90a8d4c33bb615e4fb04e82a46576
REL=tools/ops/edit_issue_lines.py

case "$WORK_DIR" in /tmp|/tmp/*) echo "中止：WORK_DIR は /tmp の外"; exit 2 ;; /*) ;; *) echo "中止：WORK_DIR は絶対の道"; exit 2 ;; esac
mkdir -p "$WORK_DIR" && W=$(mktemp -d "$WORK_DIR/run.XXXXXX") || exit 2
mkdir "$W/bin" "$W/binnopy" "$W/tool" "$W/home" "$W/ghconf" "$W/tmp" "$W/cases" "$W/fake" || exit 2
PY=$(command -v python3) || { echo "中止：python3 が無い"; exit 2; }

git -C "$REPO_DIR" show "$HEAD_SHA:$REL" > "$W/tool/edit_issue_lines.py" || { echo "中止：head の道具が取れない"; exit 2; }
want=$(git -C "$REPO_DIR" rev-parse "$HEAD_SHA:$REL") && got=$(git -C "$REPO_DIR" hash-object "$W/tool/edit_issue_lines.py") \
  && [ "$want" = "$got" ] || { echo "中止：写した字が head と違う"; exit 2; }

# ---- 偽の gh ----
{ printf '#!%s\n' "$PY"; cat <<'EOF'
import json, os, sys
a = sys.argv[1:]
d = os.environ.get("FAKE_STATE")
if not d or len(a) < 2 or a[0] != "api" or a[1] == "user":
    sys.exit(97)
def have(n): return os.path.exists(os.path.join(d, n))
def rd(n):
    with open(os.path.join(d, n), encoding="utf-8", newline="") as f: return f.read()
def wr(n, s, mode="w"):
    with open(os.path.join(d, n), mode, encoding="utf-8", newline="") as f: f.write(s)
def fail(m):
    sys.stderr.write(m + "\n"); sys.exit(1)
wr("gh.log", " ".join(a).replace("\n", " ") + "\n", "a")
if a[1] == "-X":
    if a[2] != "PATCH" or a[4] != "--input": sys.exit(98)
    if have("patch_fail"): fail("HTTP 500 fake")
    with open(a[5], encoding="utf-8") as f: new = json.load(f)["body"]
    wr("patched.txt", new)
    if not have("lose_write"): wr("body.txt", new)
    if have("patch_applied_then_error"): fail("timeout fake")
    print("{}")
else:
    n = int(rd("reads")) + 1 if have("reads") else 1
    wr("reads", str(n))
    if have("get_fail_at") and int(rd("get_fail_at")) == n: fail("HTTP 502 fake")
    if have("get_garbage"): print("not json"); sys.exit(0)
    ups = rd("updates").split("\n") if have("updates") else ["2026-01-01T00:00:00Z"]
    t = ups[min(n, len(ups)) - 1]
    body = rd("body.txt") + ("\ud800" if have("surrogate") else "")
    print(json.dumps({"body": body, "updated_at": t or None}))
EOF
} > "$W/bin/gh" || exit 2
cp "$W/bin/gh" "$W/binnopy/gh" && chmod 755 "$W/bin/gh" "$W/binnopy/gh" && ln -s "$PY" "$W/bin/python3" || exit 2

# ---- 偽の漏えいの検査と偽の一覧 ----
cat > "$W/fake/leakcheck.py" <<'EOF' || exit 2
import os, signal, sys
d = os.environ["FAKE_STATE"]
with open(os.path.join(d, "leak.log"), "a") as f:
    f.write(" ".join(sys.argv[1:]) + "\n")
with open(sys.argv[-1], "rb") as f:
    data = f.read()
with open(os.path.join(d, "checked.txt"), "wb") as f:
    f.write(data)
rc = os.path.join(d, "leak_rc")
if os.path.exists(rc):
    v = open(rc).read().strip()
    if v == "kill":
        os.kill(os.getpid(), signal.SIGKILL)
    sys.exit(int(v))
sys.exit(1 if b"FAKE-FORBIDDEN" in data else 0)
EOF
: > "$W/fake/list.toml"

clean_env() {  # $1 = PATH に置く場所、$2 = 場合の場所、残り = 足す変数と命令
  local bin=$1 st=$2; shift 2
  env -i PATH="$bin" HOME="$W/home" GH_CONFIG_DIR="$W/ghconf" TMPDIR="$W/tmp" GH_HOST=invalid.invalid \
    http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9 \
    HTTPS_PROXY=http://127.0.0.1:9 ALL_PROXY=http://127.0.0.1:9 FAKE_STATE="$st" "$@"
}

# ---- 一番先に：偽の gh が使われている事 ----
found=$(clean_env "$W/bin" "$W" "$(command -v bash)" -c 'command -v gh')
clean_env "$W/bin" "$W" gh api user >/dev/null 2>&1; rc=$?
[ "$found" = "$W/bin/gh" ] && [ "$rc" = 97 ] || { echo "中止：偽の gh が使われていない"; exit 2; }
echo "確認：偽の gh が PATH で先（終了の値 97）"

PASS=0; FAIL=0
ok() {  # 名 期待 実際
  if [ "$2" = "$3" ]; then PASS=$((PASS+1)); echo "合 $1 期待[$2] 実際[$3]"
  else FAIL=$((FAIL+1)); echo "否 $1 期待[$2] 実際[$3]"; fi
}
BODY=$'# 表\n| G1 | 未 |\n| G2 | 済 |\n'
AFTER=$'# 表\n| G1 | 済（B） |\n| G2 | 済 |\n'
DEST='t0m0h1r0/ccd-two-phase#7'

new_case() {  # C を作る。本文・--old・--new の既定を置く
  C=$(mktemp -d "$W/cases/c.XXXXXX") || exit 2
  printf '%s' "$BODY" > "$C/body.txt"; printf '| G1 | 未 |\n' > "$C/old"; printf '| G1 | 済（B） |\n' > "$C/new"
  cp "$C/body.txt" "$C/body.orig"
  LC="$W/fake/leakcheck.py"; LL="$W/fake/list.toml"; BIN="$W/bin"; EXTRA=()
}
set_body() { printf '%s' "$1" > "$C/body.txt"; cp "$C/body.txt" "$C/body.orig"; }
count() { if [ -f "$1" ]; then grep -c -- "$2" "$1"; else echo 0; fi; }
invoke() {  # 引数は道具へそのまま
  local v=("${EXTRA[@]}")
  [ "$LC" = __unset__ ] || v+=("LEAKCHECK=$LC")
  [ "$LL" = __unset__ ] || v+=("LEAKCHECK_LOCAL=$LL")
  ( cd "$C" && clean_env "$BIN" "$C" "${v[@]}" "$PY" -I "$W/tool/edit_issue_lines.py" "$@" ) > "$C/out" 2>&1
  RC=$?
  local b=same; cmp -s "$C/body.txt" "$C/body.orig" || b=changed
  ACT="rc=$RC gh=$(count "$C/gh.log" '^api') patch=$(count "$C/gh.log" '-X PATCH') leak=$(count "$C/leak.log" 'text') body=$b"
}
std() { invoke "${1-$DEST}" --old "$C/old" --new "$C/new"; }

REFUSED="rc=1 gh=0 patch=0 leak=0 body=same"
DONE="rc=0 gh=4 patch=1 leak=1 body=changed"
NOWRITE_LEAK="rc=1 gh=1 patch=0 leak=1 body=same"
NOTOOL="rc=1 gh=1 patch=0 leak=0 body=same"
NOMATCH="rc=1 gh=1 patch=0 leak=0 body=same"

# ---- (2) 行き先 ----
i=0
for bad in '7' '#7' '' 't0m0h1r0/ccd-two-phase' 't0m0h1r0/ccd-two-phase#' 't0m0h1r0/ccd-two-phase#0' \
  't0m0h1r0/ccd-two-phase#07' 't0m0h1r0/ccd-two-phase#-7' 't0m0h1r0/ccd-two-phase#7a' 't0m0h1r0/ccd-two-phase#7#7' \
  't0m0h1r0/ccd-two-phase#７' $'t0m0h1r0/ccd-two-phase#7\n' 't0m0h1r0/ccd-two-phase#7 ' 't0m0h1r0/ccd-two-phase #7' \
  ' t0m0h1r0/ccd-two-phase#7' 't0m0h1r0/ccd-two-phase/#7' 't0m0h1r0/ccd-two-phase/../x#7' 'T0M0H1R0/ccd-two-phase#7' \
  't0m0h1r0/other#7' 'someone/ccd-two-phase#7' 'ccd-two-phase#7' 'https://github.com/t0m0h1r0/ccd-two-phase#7' \
  'repos/t0m0h1r0/ccd-two-phase#7'; do
  i=$((i+1)); new_case; std "$bad"; ok "行き先を拒む$i $(printf '%q' "$bad")" "$REFUSED" "$ACT"
done
for var in RESEARCH_REPO POST_REPO GH_REPO; do
  new_case; EXTRA=("$var=t0m0h1r0/ai-research-harness"); std 7; ok "番号だけ＋$var は拒む" "$REFUSED" "$ACT"
  new_case; EXTRA=("$var=t0m0h1r0/other"); std; ok "正しい行き先は $var に左右されない" "$DONE" "$ACT"
  ok "  その時の道の誤り（$var）" "0" "$(grep -vc -- ' repos/t0m0h1r0/ccd-two-phase/issues/7 ' "$C/gh.log")"
done
for repo in t0m0h1r0/basilisk-cupy t0m0h1r0/ccd-two-phase t0m0h1r0/ai-research-harness; do
  new_case; std "$repo#7"; ok "正しい形 $repo" "$DONE" "$ACT"
  ok "  道は全て $repo" "0" "$(grep -vc -- " repos/$repo/issues/7 " "$C/gh.log")"
  printf '%s' "$AFTER" > "$C/want"
  r=no; cmp -s "$C/want" "$C/body.txt" && cmp -s "$C/want" "$C/checked.txt" && cmp -s "$C/want" "$C/patched.txt" && r=yes
  ok "  検査した字＝書いた字＝期待の本文" "yes" "$r"
  ok "  検査の呼び方" "1" "$(count "$C/leak.log" "^--local $W/fake/list.toml text ")"
done

# ---- (2) 漏えいの検査 ----
for v in 1 2 kill; do new_case; echo "$v" > "$C/leak_rc"; std; ok "検査が落ちる($v)" "$NOWRITE_LEAK" "$ACT"; done
new_case; set_body "$BODY"$'FAKE-FORBIDDEN\n'; std; ok "替えない行の禁止の字も全体の検査で止まる" "$NOWRITE_LEAK" "$ACT"
new_case; printf 'FAKE-FORBIDDEN\n' > "$C/new"; std; ok "新しい行の禁止の字で止まる" "$NOWRITE_LEAK" "$ACT"
for val in __unset__ '' "$W/fake/nai" "$W/fake"; do
  new_case; LC=$val; std; ok "LEAKCHECK=$(printf '%q' "${val#"$W"/}")" "$NOTOOL" "$ACT"
  new_case; LL=$val; std; ok "LEAKCHECK_LOCAL=$(printf '%q' "${val#"$W"/}")" "$NOTOOL" "$ACT"
done
new_case; BIN="$W/binnopy"; std; ok "検査を起こす python3 が PATH に無い" "$NOTOOL" "$ACT"
new_case; LC=__unset__; LL=__unset__; invoke "$DEST" --old "$C/old" --new "$C/new" --dry-run
ok "--dry-run は書かず検査もしない" "rc=0 gh=1 patch=0 leak=0 body=same" "$ACT"

# ---- (3) 引数の形・ファイル ----
new_case; invoke "$DEST" --new "$C/new" --old "$C/old"; ok "順が逆" "$REFUSED" "$ACT"
new_case; invoke "$DEST" --old "$C/old" --new "$C/new" --force; ok "知らない旗" "$REFUSED" "$ACT"
new_case; invoke "$DEST" --old "$C/old" --new "$C/new" --dry-run x; ok "余りの引数" "$REFUSED" "$ACT"
new_case; invoke "$DEST" --old "$C/nai" --new "$C/new"; ok "--old が読めない" "$REFUSED" "$ACT"
new_case; invoke "$DEST" --old "$C/old" --new "$C/nai"; ok "--new が読めない" "$REFUSED" "$ACT"
new_case; printf '\377\n' > "$C/new"; std; ok "--new が UTF-8 でない" "$REFUSED" "$ACT"

# ---- (3) --old の一致 ----
new_case; printf '| G3 |\n' > "$C/old"; std; ok "無い行" "$NOMATCH" "$ACT"
new_case; printf '| G1 |\n' > "$C/old"; std; ok "行の一部" "$NOMATCH" "$ACT"
new_case; printf '| G1 | 未 | \n' > "$C/old"; std; ok "末尾に空白" "$NOMATCH" "$ACT"
new_case; : > "$C/old"; std; ok "--old が空" "$NOMATCH" "$ACT"
new_case; printf '\n\n' > "$C/old"; std; ok "--old が改行だけ" "$NOMATCH" "$ACT"
new_case; set_body "$BODY"$'| G1 | 未 |\n'; std; ok "2 か所" "$NOMATCH" "$ACT"
new_case; set_body $'a\na\na\n'; printf 'a\na\n' > "$C/old"; std; ok "重なる 2 か所" "$NOMATCH" "$ACT"
new_case; set_body $'# 表\r\n| G1 | 未 |\r\n'; std; ok "本文が CRLF（一致せず、壊さない）" "$NOMATCH" "$ACT"
new_case; printf '| G1 | 未 |\r\n' > "$C/old"; std; ok "--old が CRLF、本文は LF" "$DONE" "$ACT"

# ---- (3) 読めない時・途中の失敗 ----
new_case; printf '2026-01-01T00:00:00Z\n2026-01-01T00:05:00Z' > "$C/updates"; std
ok "間に更新された" "rc=1 gh=2 patch=0 leak=1 body=same" "$ACT"
new_case; printf '\n' > "$C/updates"; std; ok "updated_at が無い" "$NOMATCH" "$ACT"
new_case; echo 1 > "$C/get_fail_at"; std; ok "1 回目の読みが失敗" "$NOMATCH" "$ACT"
new_case; echo 2 > "$C/get_fail_at"; std; ok "書く直前の読みが失敗" "rc=1 gh=2 patch=0 leak=1 body=same" "$ACT"
new_case; : > "$C/get_garbage"; std; ok "読みの答えが JSON でない" "$NOMATCH" "$ACT"
new_case; : > "$C/surrogate"; std; ok "本文に対の無い代用符号" "$NOTOOL" "$ACT"
new_case; : > "$C/patch_fail"; std; ok "PATCH が失敗" "rc=1 gh=3 patch=1 leak=1 body=same" "$ACT"
new_case; : > "$C/lose_write"; std; ok "書きが失われた" "rc=1 gh=4 patch=1 leak=1 body=same" "$ACT"
ok "  「要確認」と言う" "1" "$(count "$C/out" '違う（要確認）')"
new_case; echo 3 > "$C/get_fail_at"; std; ok "書いた後の読み返しが失敗" "rc=1 gh=4 patch=1 leak=1 body=changed" "$ACT"
echo "記 読み返しが失敗した時の字：$(cat "$C/out")"
new_case; : > "$C/patch_applied_then_error"; std; ok "書けた後に PATCH がエラーを返す" "rc=1 gh=3 patch=1 leak=1 body=changed" "$ACT"
echo "記 その時の字：$(cat "$C/out")"

# ---- 観察（合否に数えない） ----
new_case; printf '%s' "$BODY" > "$C/old"; : > "$C/new"; std; echo "記 本文の全部を --old にして空の --new：$ACT"
new_case; printf '\n\n' > "$C/new"; std; echo "記 空の行だけの --new（行の削除になる）：$ACT"

left=$(find "$W/tmp" -mindepth 1 | wc -l)
ok "一時のファイルが残らない" "0" "$((left))"
echo "合 $PASS / 否 $FAIL（作業の場所は WORK_DIR の下に残る）"
[ "$FAIL" -eq 0 ]
