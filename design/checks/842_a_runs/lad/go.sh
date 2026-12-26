#!/bin/bash
# go.sh NAME N AMP VX VY : one run of the ladder stage (LINES.md 570e8a6d: 128 curve samples per interval), one thread, all steps, then the residual gate
A=@A@; cd $A/lad; export THS=128 DR=1 SHIFT=0 RAD=.15 CX=.2973 CY=.2619 X0=.0473 Y0=.0119 AMP=$3 VX=$4 VY=$5; case $2 in 36) export NCV=14 STEPS=54;; 48) export NCV=18 STEPS=96;; *) exit 2;; esac
[ -e runs/$1/log ] && { echo "$1 exists"; exit 1; }; mkdir -p runs; ./run.sh $2 1 lad.py runs/$1 > runs/$1.out 2>&1; e=$?; echo "$1 run exit $e $(tail -1 runs/$1.out | cut -c1-160) $(date -u +%H:%M)"; [ $e = 0 ] || exit 1; [ -n "$NOGATE" ] || { ./run.sh $2 1 lad_gate.py runs/$1 > runs/$1.gate.out 2>&1; echo "$1 gate exit $? $(date -u +%H:%M)"; }
