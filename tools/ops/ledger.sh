#!/bin/bash
# 計算の台帳の唯一の入口（本体は同じ場所の budget.py。使い方と置き方は ledger.md）：
#   ledger.sh run NAME CORE_HOURS GB -- COMMAND ... | ask NAME CORE_HOURS GB | done NAME | other NAME HOURS | meter | hold PID | loose | show
# このホストの値は、git の外の 1 つの設定 /opt/arh-tool-local/ledger.conf だけから読む。呼ぶ側の環境変数では替えられない
# （別の置き場・狭い範囲で呼ぶと、全部の役で 1 つの枠にならないため）。どれかが無い・形が違う時は始めない。
set -u
conf=/opt/arh-tool-local/ledger.conf
die() { echo "ledger: 始めない：$*" >&2; exit 2; }
here=$(cd "$(dirname "$(readlink -f "$0")")" && pwd) || die "入口の場所が読めない"
unset BUDGET_DIR BUDGET_ROOT BUDGET_PAUSE BUDGET_PYTHON BUDGET_LIMIT BUDGET_RAISE BUDGET_GB_RAISE BUDGET_PROC BUDGET_DT BUDGET_MIN
[ -f "$conf" ] && [ -r "$conf" ] || die "設定 $conf が無い"
. "$conf" || die "設定が読めない"
for k in BUDGET_DIR BUDGET_ROOT BUDGET_PAUSE BUDGET_PYTHON; do
  [ -n "${!k:-}" ] || die "設定に $k が無い"
done
dirs() {   # $1=名、$2=「:」区切りの道。全部が、在るディレクトリの絶対の道（リンクを含まない形）
  local p list
  IFS=: read -r -a list <<< "$2"
  for p in "${list[@]}"; do
    p=${p%/}
    [[ "$p" == /* ]] && [ -d "$p" ] && [ "$(readlink -e "$p")" = "$p" ] || die "$1 の道が、絶対の実のディレクトリでない"
  done
}
[[ "$BUDGET_DIR" != *:* ]] || die "BUDGET_DIR は 1 つ"
dirs BUDGET_DIR "$BUDGET_DIR"; dirs BUDGET_ROOT "$BUDGET_ROOT"; dirs BUDGET_PAUSE "$BUDGET_PAUSE"
export BUDGET_DIR BUDGET_ROOT BUDGET_PAUSE
exec "$BUDGET_PYTHON" -I -B "$here/budget.py" "$@"
