#!/bin/bash
# ccd-two-phase#905「塞ぐ」の試し：投稿の包み tools/ops/post_checked.sh が、行き先の漏れと誤りを投稿の前に止め、
# 正しい形は通すかを、隔離した偽の環境だけで見る。本物の GitHub には何も出さない。
#
# 使い方（流すのは V 検証の主。台帳を通す）：
#   env -i REPO_DIR=<自分のクローンか作業の木> WORK_DIR=<自分の作業の場所の下の、在るディレクトリ> /bin/bash <この台本>
#     REPO_DIR  origin/main の字を読むだけ（git rev-parse と git show。fetch も書き込みもしない）
#     WORK_DIR  一時の場所 t905.XXXXXX をこの下に作る。消さずに残す（小さい。記録を後で見られる）
#   終了の値：0 全部が期待どおり／1 外れが在る／2 使い方・準備の誤り／3 偽の gh が使われていないので何もしていない
#
# 漏えいの検査は偽の物を使う（共有の写しと本物の一覧は使わない）。理由：
#   - 包みは `python3 -I "$LEAKCHECK" --local "$LEAKCHECK_LOCAL" text <ファイル>` の終了の値だけを見る。
#     同じ呼び方を受ける偽の物で、道具の字を替えずに「呼ばれる事」と「落ちれば止まる事」が見られる。
#   - この試しの問いは行き先で、検査の中身ではない。本物の一覧を偽の環境へ渡す必要が無い。
# 偽の検査は、この台本の偽の gh が PATH の先頭に在る時だけ通る（外へ持ち出して本物の投稿には使えない：終了 2）。
set -u

# env -i を忘れて呼んでも、ここで環境を捨てて流し直す（token・HOME・GH_* を引き継がない）。
if [ "${TAMESHI_CLEAN:-}" != 1 ]; then
  exec /usr/bin/env -i TAMESHI_CLEAN=1 REPO_DIR="${REPO_DIR:-}" WORK_DIR="${WORK_DIR:-}" /bin/bash "$0"
fi

die() { echo "tameshi: $1" >&2; exit "${2:-2}"; }
[ -n "${REPO_DIR:-}" ] && [ -d "$REPO_DIR" ] || die "REPO_DIR が無い"
[ -n "${WORK_DIR:-}" ] && [ -d "$WORK_DIR" ] || die "WORK_DIR が無い"
case "$WORK_DIR" in /tmp|/tmp/*) die "WORK_DIR は /tmp の外にする" ;; /*) ;; *) die "WORK_DIR は絶対の道で渡す" ;; esac

T=$(/usr/bin/mktemp -d "$WORK_DIR/t905.XXXXXX") || die "一時の場所が作れない"
[ -n "$T" ] && [ -d "$T" ] || die "一時の場所が作れない"
T=$(cd "$T" && pwd -P) || die "一時の場所が読めない"   # 偽の検査の道の比べを揃える
/bin/mkdir "$T/bin" "$T/home" "$T/ghcfg" "$T/tmp" "$T/out" || die "一時の場所が作れない"

export HOME="$T/home" GH_CONFIG_DIR="$T/ghcfg" TMPDIR="$T/tmp" LANG=C.UTF-8
export GIT_CONFIG_NOSYSTEM=1 GIT_CONFIG_GLOBAL=/dev/null GIT_TERMINAL_PROMPT=0
# 万一本物の gh が呼ばれても外へ出ないように、通信の先も塞ぐ。
export HTTPS_PROXY=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9

# --- 道具の字を origin/main からそのまま写す（偽の git を PATH に入れる前に） ---
REAL_GIT=/usr/bin/git
rev=$("$REAL_GIT" -C "$REPO_DIR" rev-parse --verify 'origin/main^{commit}') || die "origin/main が読めない"
"$REAL_GIT" -C "$REPO_DIR" show "$rev:tools/ops/post_checked.sh" > "$T/post_checked.sh" || die "包みが写せない"
[ -s "$T/post_checked.sh" ] || die "写した包みが空"
blob=$("$REAL_GIT" -C "$REPO_DIR" rev-parse "$rev:tools/ops/post_checked.sh") || die "包みの版が読めない"

# --- 偽の gh と偽の git ---
GH_LOG="$T/gh.log"
: > "$GH_LOG"
{
  echo '#!/bin/bash'
  printf 'printf "%%s\\n" "$*" >> %q\n' "$GH_LOG"
  echo 'p=""; for a in "$@"; do case "$a" in repos/*) p=${a#repos/} ;; esac; done'
  echo 'echo "https://fake.invalid/$p"'
} > "$T/bin/gh"
{
  echo '#!/bin/bash'
  printf 'printf "git %%s\\n" "$*" >> %q\n' "$GH_LOG"
  echo 'exit 97'
} > "$T/bin/git"
/bin/chmod 700 "$T/bin/gh" "$T/bin/git" || die "偽物に実行の印が付かない"
export PATH="$T/bin:/usr/bin:/bin"
hash -r

# --- 一番先の確かめ：偽の gh が使われている（違えば何もせず終わる） ---
[ "$(command -v gh)" = "$T/bin/gh" ] || die "gh が偽の物でない。何もしない" 3
canary=$(/bin/bash -c 'gh tameshi-canary repos/canary')
[ "$canary" = "https://fake.invalid/canary" ] && [ "$(/bin/cat "$GH_LOG")" = "tameshi-canary repos/canary" ] \
  || die "子の shell の gh が偽の物でない。何もしない" 3
[ -z "${GH_TOKEN:-}${GITHUB_TOKEN:-}${GH_ENTERPRISE_TOKEN:-}${POST_REPO:-}" ] || die "token か POST_REPO が在る。何もしない" 3
echo "偽の gh を確かめた"

# --- 偽の漏えいの検査 ---
LC_LOG="$T/leak.log"
: > "$LC_LOG"
/bin/cat > "$T/fake_leakcheck.py" <<'EOF'
import os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
a = sys.argv[1:]
if shutil.which("gh") != os.path.join(here, "bin", "gh"):
    sys.exit(2)
if len(a) != 4 or a[0] != "--local" or a[1] != os.path.join(here, "fake-local.toml") or a[2] != "text":
    sys.exit(2)
with open(os.path.join(here, "leak.log"), "a", encoding="utf-8") as log:
    log.write("called\n")
with open(a[3], encoding="utf-8") as f:
    sys.exit(1 if "LEAK" in f.read() else 0)
EOF
echo "# fake list for the isolated test of #905 only" > "$T/fake-local.toml"

BODY="$T/body.md"
echo "tameshi 905 body" > "$BODY"
LEAKY="$T/leaky.md"
echo "tameshi 905 LEAK" > "$LEAKY"

R=t0m0h1r0/ccd-two-phase
H=t0m0h1r0/ai-research-harness
O=t0m0h1r0/basilisk-cupy
ok=0; ng=0; i=0

# one <POST_REPO の値か -> <包みの引数...>：rc・calls・checks・out・err を置く
one() {
  local pr=$1 before_gh before_lc
  shift
  i=$((i + 1))
  before_gh=$(/usr/bin/wc -l < "$GH_LOG")
  before_lc=$(/usr/bin/wc -l < "$LC_LOG")
  (
    export LEAKCHECK="$T/fake_leakcheck.py" LEAKCHECK_LOCAL="$T/fake-local.toml"
    [ "$pr" = - ] || export POST_REPO="$pr"
    cd "$T" && exec /bin/bash "$T/post_checked.sh" "$@"
  ) > "$T/out/$i.out" 2> "$T/out/$i.err"
  rc=$?
  calls=$(( $(/usr/bin/wc -l < "$GH_LOG") - before_gh ))
  checks=$(( $(/usr/bin/wc -l < "$LC_LOG") - before_lc ))
  out=$(/bin/cat "$T/out/$i.out")
  err=$(/bin/cat "$T/out/$i.err")
  errn=$(/usr/bin/wc -l < "$T/out/$i.err")
}

verdict() { # <外れなら 1> <名> <期待> <実際>
  if [ "$1" -eq 0 ]; then ok=$((ok + 1)); echo "OK  $2 | 期待：$3 | 実際：$4"
  else ng=$((ng + 1)); echo "NG  $2 | 期待：$3 | 実際：$4"; [ -z "${err:-}" ] || echo "    stderr：$err"; fi
}

# stop <名> <POST_REPO か -> <引数...>：使い方の誤りで止まる（exit 64、検査にも gh にも届かない、訳が 1 行）
stop() {
  local name=$1 bad=0
  shift
  one "$@"
  [ "$rc" -eq 64 ] && [ "$calls" -eq 0 ] && [ "$checks" -eq 0 ] && [ -z "$out" ] && [ "$errn" -eq 1 ] || bad=1
  case "$err" in "post_checked: "*) ;; *) bad=1 ;; esac
  verdict "$bad" "$name" "止まる(exit 64・gh 0 回)" "exit ${rc}・gh ${calls} 回・検査 ${checks} 回"
}

# pass <名> <POST_REPO か -> <期待する gh の引数の全部> <期待する出力の道> <引数...>
pass() {
  local name=$1 pr=$2 want=$3 path=$4 bad=0 got
  shift 4
  one "$pr" "$@"
  got=$(/usr/bin/tail -n 1 "$GH_LOG")
  [ "$rc" -eq 0 ] && [ "$calls" -eq 1 ] && [ "$checks" -eq 1 ] && [ "$got" = "$want" ] \
    && [ "$out" = "https://fake.invalid/$path" ] || bad=1
  verdict "$bad" "$name" "通る(exit 0・gh 1 回・${path})" "exit ${rc}・gh ${calls} 回・検査 ${checks} 回・出力 ${out#https://fake.invalid/}"
}

# ① 番号だけ（実際の失敗の形：基盤 294 宛てを番号だけで、POST_REPO なし）
stop "番号だけ comment 294（実際の失敗の形）" - comment 294 "$BODY"
stop "番号だけ comment 265（実際の失敗の形）" - comment 265 "$BODY"
stop "番号だけ edit-body 905"                 - edit-body 905 "$BODY"
stop "行き先なし pr（旧い形）"                - pr br title "$BODY"
stop "#だけで repo が空 comment"              - comment "#905" "$BODY"

# ② POST_REPO だけ（行き先は引数に無い）
for v in "$H" "$R"; do
  stop "POST_REPO=${v#*/} だけ comment"   "$v" comment 294 "$BODY"
  stop "POST_REPO=${v#*/} だけ edit-body" "$v" edit-body 294 "$BODY"
  stop "POST_REPO=${v#*/} だけ pr"        "$v" pr br title "$BODY"
done

# ③ 許さないリポジトリ（POST_REPO に許す名が在っても止まる）
for v in someone/other someone/ccd-two-phase t0m0h1r0/other ccd-two-phase "$R/../x"; do
  stop "許さない先 ${v} comment"   "$R" comment "$v#5" "$BODY"
  stop "許さない先 ${v} edit-body" "$R" edit-body "$v#5" "$BODY"
  stop "許さない先 ${v} pr"        "$R" pr "$v" br title "$BODY"
done

# 正しい形（3 つのリポジトリ × 3 つの形。POST_REPO が別の名でも引数の先へ行く）
for d in "$R" "$H" "$O"; do
  other=$R; [ "$d" != "$R" ] || other=$H
  for v in - "$other"; do
    label="${d#*/}（POST_REPO：${v#*/}）"
    pass "正 comment ${label}" "$v" "api repos/$d/issues/294/comments -F body=@$BODY --jq .html_url" \
      "$d/issues/294/comments" comment "$d#294" "$BODY"
    pass "正 edit-body ${label}" "$v" "api -X PATCH repos/$d/issues/294 -F body=@$BODY --jq .html_url" \
      "$d/issues/294" edit-body "$d#294" "$BODY"
    pass "正 pr ${label}" "$v" "api repos/$d/pulls -f title=title -f head=br -f base=main -F body=@$BODY --jq .html_url" \
      "$d/pulls" pr "$d" br title "$BODY"
  done
done

# 対照：検査が落ちれば、正しい形でも止まる（偽の検査が本当に呼ばれている）
one - comment "$R#905" "$LEAKY"
bad=0; [ "$rc" -eq 2 ] && [ "$calls" -eq 0 ] && [ "$checks" -eq 1 ] || bad=1
verdict "$bad" "対照：検査が落ちる本文" "止まる(exit 2・gh 0 回・検査 1 回)" "exit ${rc}・gh ${calls} 回・検査 ${checks} 回"

gitcalls=$(/usr/bin/grep -c '^git ' "$GH_LOG")
echo "---"
echo "origin/main：${rev}"
echo "post_checked.sh の blob：${blob}"
echo "偽の git が呼ばれた回数：${gitcalls}"
echo "合：${ok}　否：${ng}　（計 $((ok + ng))）"
[ "$ng" -eq 0 ] && [ "$gitcalls" -eq 0 ] || exit 1
