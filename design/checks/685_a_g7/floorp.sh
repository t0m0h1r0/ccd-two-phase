#!/bin/bash
# added row (E's fixed table, second form): the perturbed runs with the stop lines of the runs (1/10) against the same with DEEP=1 (every iteration goes on past its line), 64 steps: floorp.sh DR OUTDIR. The first form (1/100) cannot be run: P-L misses the line of Theta in step 1.
cd "$(dirname "$0")"; export DR=$1 U0=.6 U1=.8 STEPS=64 CQ=.001; O=$2; mkdir -p $O
for x in "L10 L" "L10d L 1" "S10 S" "S10d S 1"; do set -- $x; grep -q '"done": true' $O/$1/log 2>/dev/null && continue; (export PERT=$2; [ -n "$3" ] && export DEEP=1; ./run_7.sh 24 g7.py $O/$1 > $O/$1.out 2>&1) || { echo "$1 did not end: $(tail -1 $O/$1.out | cut -c1-200)"; exit 1; }; done
for p in L S; do ./run_7.sh 24 gd.py $O/pair_$p.jsonl $O/${p}10 $O/${p}10d || exit 1; done
