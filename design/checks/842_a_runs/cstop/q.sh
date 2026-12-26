#!/bin/bash
# one queue (B, order of 2026-12-25 06:30Z): momentum test (pillar C) -> rest of (b2), density ratio 1000 at N = 48 first -> (1) -> (2). An item starts when fewer than 6 of my heavy jobs run and >= 16 GB are available; running jobs are never stopped.
A=@A@; s=.7071067811865476
mine() { n=0; for p in $(pgrep -x python); do d=$(readlink /proc/$p/cwd); t=$(awk '{print $3}' /proc/$p/stat 2>/dev/null); case "$d" in $A/*) [ "$t" != T ] && n=$((n+1));; esac; done; echo $n; }
avail() { awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo; }
slot() { while [ $(mine) -ge 6 ] || [ $(avail) -lt 16 ]; do sleep 30; done; echo "$1 $(date -u +%H:%M) mine $(mine) avail $(avail)"; }
for r in T1a T1b; do slot "resume $r"; for p in $(pgrep -f "python mom.py runs/$r$"); do [ "$(readlink /proc/$p/cwd)" = $A/mom ] && kill -CONT $p; done; sleep 20; done
for x in "T1c 24 1e-3 $s $s 96 0 none" "T1d 24 1e3 1 0 96 0 none" "T1e 24 1e3 .6 .8 96 0 none" "T1f 24 1e3 $s $s 96 0 none" "T2h 24 1e-3 .6 .8 96 .05 none" "T2l 24 1e3 .6 .8 96 .05 none" "T1g 48 1e-3 .6 .8 96 0 none"; do slot "start $x"; $A/mom/all.sh item "$x" >> $A/mom/main.txt 2>&1 & sleep 60; done
cd $A/cstop; for x in "48 1000 0 r1000_48" "48 1 0 r1_48" "48 100 .3 s48p" "48 100 -.3 s48m"; do n=${x##* }; while ! grep -q "^$n exists" space.txt; do pgrep -f "^/bin/bash ./space.sh" > /dev/null || break; sleep 30; done; slot "start $x"; d=runs/$n; grep -q placeholder $d/log 2>/dev/null && rm $d/log && rmdir $d; ./space_item.sh item "$x" >> space.txt 2>&1 & sleep 90; done
for x in "k48_12 48 1000 12" "k48_24 48 1000 24" "k48_48 48 1000 48" "h24_12 24 100 12" "h24_48 24 100 48"; do slot "start $x"; ./g.sh 1 "$x" >> next_g.txt 2>&1 & sleep 90; done
wait; echo "QUEUE ENDED $(date -u +%H:%M)"
