#!/bin/bash
# 計算の台帳の唯一の入口（本体は同じ場所の budget.py。使い方は ledger.md）：
#   ledger.sh run NAME CORE_HOURS GB -- COMMAND ... | ask NAME CORE_HOURS GB | done NAME | other NAME HOURS | meter | loose | show
# 場所は固定しない。BUDGET_DIR（台帳の置き場。git の外）と BUDGET_ROOT（数える作業の場所。: で区切る）は必ず入れる。
# BUDGET_PAUSE（止めてよい場所。既定は BUDGET_ROOT）と BUDGET_PYTHON（既定は python3）は任意。
set -u
here=$(cd "$(dirname "$(readlink -f "$0")")" && pwd) || exit 1
: "${BUDGET_DIR:?台帳の置き場（git の外）を入れる}"
: "${BUDGET_ROOT:?数える作業の場所を入れる}"
export BUDGET_DIR BUDGET_ROOT BUDGET_PAUSE="${BUDGET_PAUSE:-$BUDGET_ROOT}"
exec "${BUDGET_PYTHON:-python3}" -I -B "$here/budget.py" "$@"
