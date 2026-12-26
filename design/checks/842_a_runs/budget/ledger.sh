#!/bin/bash
# the one way in: ledger.sh run NAME CORE_HOURS GB -- COMMAND ... (starts only after a yes) | ask NAME CORE_HOURS GB | done NAME | other NAME HOURS | show
export BUDGET_ROOT=@WORK@:@TEAM@ BUDGET_PAUSE=@A@:@TEAM@
exec @PY@ -I @A@/budget/budget.py "$@"
