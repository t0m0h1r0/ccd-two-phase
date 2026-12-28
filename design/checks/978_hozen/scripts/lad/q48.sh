#!/bin/bash
# grid 48 of the ladder stage: P3, P4, P1 (LINES.md 570e8a6d, scripts 26a0a6e6), each when fewer than 6 of my heavy jobs run and >= 16 GB are available
A=${A}; cd $A/lad
mine() { n=0; for p in $(pgrep -x python); do d=$(readlink /proc/$p/cwd); t=$(awk '{print $3}' /proc/$p/stat 2>/dev/null); case "$d" in $A/*) [ "$t" != T ] && n=$((n+1));; esac; done; echo $n; }
avail() { awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo; }
for x in "P3_48 48 1 0 0" "P4_48 48 .1 0 0" "P1_48 48 1 .5303300858899106 .5303300858899106"; do while [ $(mine) -ge 6 ] || [ $(avail) -lt 16 ]; do sleep 30; done; echo "start $x $(date -u +%H:%M) mine $(mine) avail $(avail)"; ./go.sh $x >> q48_out.txt 2>&1 & sleep 60; done; wait; echo "Q48 ENDED $(date -u +%H:%M)"
