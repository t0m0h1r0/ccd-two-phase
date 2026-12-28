#!/bin/bash
# The counted run of one grid (2 threads, as the kept runs n24, n36), then the identity check and the tables.
# honban.sh NAME 24        |  honban.sh NAME 36 KEPT_RUN_DIR      (run under one ledger reservation NAME; PY set; outputs in _out/NAME)
me_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); name=$1 n=$2 kept=$3; o=$me_dir/_out/$name; top=$(cd "$me_dir/../../.." && pwd)
case $n in 24) ;; 36) [ -f "$kept/log" ] || { echo "36 needs the kept record"; exit 2; };; *) echo "grid 24 or 36"; exit 2;; esac
[ -e "$o" ] && { echo "$o exists"; exit 2; }
"$me_dir/hashiru.sh" wrap "$n" 2 "$o" || exit 1
if [ "$n" = 24 ]; then "$PY" "$top/crest/step/setups/stop_tau_h4/check24.py" "$o" > "$o/onaji.txt"; else "$PY" "$me_dir/kurabe.py" record "$o" "$kept" > "$o/onaji.txt"; fi
rc=$?; cat "$o/onaji.txt"
if [ $rc -ne 0 ]; then echo "identity check failed (exit $rc): the counts are not used"; exit $rc; fi
"$PY" "$me_dir/matome.py" "$o" > "$o/hyou.md" && cat "$o/hyou.md"
