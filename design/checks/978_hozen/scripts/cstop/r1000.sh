#!/bin/bash
# r1000_60 (B 8074406401, TABLE_1000.md 4a80f4fc): same scripts as r1000_36/48 (ts.py, centre), 4 threads as the other N = 60 runs; starts when at most 2 of my heavy jobs run (so <= 6 cores) and >= 16 GB are available. Then the gate in 4 groups, and grid 48 of the ladder stage, P4 -> P1.
A=${A}; cd $A/cstop
mine() { n=0; for p in $(pgrep -x python); do d=$(readlink /proc/$p/cwd); t=$(awk '{print $3}' /proc/$p/stat 2>/dev/null); case "$d" in $A/*) [ "$t" != T ] && n=$((n+1));; esac; done; echo $n; }
avail() { awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo; }
slot() { while [ $(mine) -gt $1 ] || [ $(avail) -lt 16 ]; do sleep 30; done; echo "start $2 $(date -u +%H:%M) mine $(mine) avail $(avail)"; }
export DR=1000 SHIFT=0; d=runs/r1000_60; [ -e $d/log ] && { echo exists; exit 1; }
slot 2 r1000_60; ./run_s.sh 60 4 ts.py $d > $d.out 2>&1; e=$?; echo "r1000_60 run exit $e $(tail -1 $d.out | cut -c1-160) $(date -u +%H:%M)"; [ $e = 0 ] || exit 1
( pids=; for a in 1 39 77 115; do b=$((a + 37)); [ $b -gt 150 ] && b=150; ./run_s.sh 60 1 ts_gate.py $d $(seq $a $b) > $d.gate$a.out 2>&1 & done; wait; cat $d/gate_*.jsonl | sort -t: -k2 -n > $d/gate.jsonl; echo "r1000_60 gate lines $(wc -l < $d/gate.jsonl) $(date -u +%H:%M)" ) &
sleep 90; cd $A/lad; unset DR SHIFT
for x in "P4_48 48 .1 0 0" "P1_48 48 1 .5303300858899106 .5303300858899106"; do slot 5 "$x"; ./go.sh $x >> q48_out.txt 2>&1 & sleep 90; done
wait; echo "R1000 QUEUE ENDED $(date -u +%H:%M)"
