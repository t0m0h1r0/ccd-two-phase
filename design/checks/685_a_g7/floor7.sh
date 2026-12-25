#!/bin/bash
# tool row of the fixed tables (E baa66576), before the runs: floor7.sh DR OUTDIR. Two unperturbed runs, 64 steps, stop lines 1/10 and 1/100 of the present ones; the starts of P-L and P-S (one step each) give D(0). Verdict of floor.py: largest D of the pair <= 1e-4 of the smaller D(0).
cd "$(dirname "$0")"; export DR=$1 U0=.6 U1=.8; O=$2; mkdir -p $O; r() { STEPS=$2 CQ=$3 PERT=$4 ./run_7.sh 24 g7.py $O/$1 > $O/$1.out 2>&1 || { echo "$1 did not end: $(tail -1 $O/$1.out | cut -c1-200)"; exit 1; }; }
r z10 64 .001 none; r z100 64 .0001 none; r l0 1 .001 L; r s0 1 .001 S
STEPS=64 CQ=.001 ./run_7.sh 24 gd.py $O/floor.jsonl $O/z10 $O/z100 && STEPS=64 CQ=.001 ./run_7.sh 24 gd.py $O/start.jsonl $O/z10 $O/l0 $O/s0 && STEPS=64 ./run_7.sh 24 floor.py $O
