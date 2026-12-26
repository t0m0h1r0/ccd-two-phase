#!/bin/bash
# TABLE.md 32aa6134: 12 runs with the lines of (c), at most 4 at once, one thread each, ordered so that the memory together stays under 24 GB; then the residual gate of every step. Nothing measured goes to the terminal.
cd @A@/cstop
one() { set -- $1; export DR=$2 SHIFT=$3; d=runs/$4; [ -e $d/log ] && { echo "$4 exists"; return; }; ./run_s.sh $1 1 ts.py $d > $d.out 2>&1; e=$?; [ $e = 0 ] || { echo "$4 run exit $e $(tail -1 $d.out | cut -c1-200)"; return; }; ./run_s.sh $1 1 ts_gate.py $d > $d.gate.out 2>&1; echo "$4 run 0 gate $? $(date -u +%H:%M)"; }; export -f one
[ "$1" = item ] && { one "$2"; exit; }
printf '%s\n' "60 100 .3 s60p" "24 1 0 r1_24" "24 1000 0 r1000_24" "36 1 0 r1_36" "60 100 -.3 s60m" "36 1000 0 r1000_36" "36 100 .3 s36p" "36 100 -.3 s36m" "48 1 0 r1_48" "48 1000 0 r1000_48" "48 100 .3 s48p" "48 100 -.3 s48m" | xargs -P4 -I{} bash -c 'one "{}"'
echo "ALL ENDED $(date -u +%H:%M)"
