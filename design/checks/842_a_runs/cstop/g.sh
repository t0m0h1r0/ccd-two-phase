#!/bin/bash
# g.sh WORKERS "name N DR STEPS" ... : runs with the lines of (c), centre placement, one thread each, then the residual gate of every step. Nothing measured goes to the terminal.
cd @A@/cstop; W=$1; shift
one() { set -- $1; export DR=$3 SHIFT=0 STEPS=$4; d=runs/$1; [ -e $d/log ] && { echo "$1 exists"; return; }; ./run_g.sh $2 1 tg.py $d > $d.out 2>&1; e=$?; [ $e = 0 ] || { echo "$1 run exit $e $(tail -1 $d.out | cut -c1-200)"; return; }; ./run_g.sh $2 1 tg_gate.py $d > $d.gate.out 2>&1; echo "$1 run 0 gate $? $(tail -1 $d.out) $(date -u +%H:%M)"; }; export -f one
printf '%s\n' "$@" | xargs -P$W -I{} bash -c 'one "{}"'
