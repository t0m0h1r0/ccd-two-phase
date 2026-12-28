#!/bin/bash
# the two N = 60 runs of TABLE.md 32aa6134 with 4 threads, as the centre run (n60_run); then the residual gate in 4 groups
cd ${A}/cstop
one() { export DR=100 SHIFT=$2; d=runs/$1; ./run_s.sh 60 4 ts.py $d > $d.out 2>&1; e=$?; [ $e = 0 ] || { echo "$1 run exit $e"; return; }; echo "$1 run 0 $(tail -1 $d.out) $(date -u +%H:%M)"; for a in 1 39 77 115; do b=$((a + 37)); [ $b -gt 150 ] && b=150; ./run_s.sh 60 1 ts_gate.py $d $(seq $a $b) > $d.gate$a.out 2>&1 & done; wait; cat $d/gate_*.jsonl | sort -t: -k2 -n > $d/gate.jsonl; echo "$1 gate lines $(wc -l < $d/gate.jsonl) $(date -u +%H:%M)"; }
one s60p .3 & one s60m -.3 & wait; echo "S60 ENDED"
