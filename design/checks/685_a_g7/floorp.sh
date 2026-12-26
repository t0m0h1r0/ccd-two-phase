#!/bin/bash
# proposed row (E decides before any value of the runs): the PERTURBED runs with the stop lines 1/10 and 1/100, 64 steps, against each other: floorp.sh DR OUTDIR. The unperturbed pair of floor7.sh is the same run twice (every iteration ends at round-off at once), so it cannot see the lines.
cd "$(dirname "$0")"; export DR=$1 U0=.6 U1=.8 STEPS=64; O=$2; mkdir -p $O
for x in "L10 .001 L" "L100 .0001 L" "S10 .001 S" "S100 .0001 S"; do set -- $x; CQ=$2 PERT=$3 ./run_7.sh 24 g7.py $O/$1 > $O/$1.out 2>&1 || { echo "$1 did not end: $(tail -1 $O/$1.out | cut -c1-200)"; exit 1; }; done
for p in L S; do ./run_7.sh 24 gd.py $O/pair_$p.jsonl $O/${p}10 $O/${p}100 || exit 1; done
echo "largest |D| of each pair against 1e-4 D(0) of the same perturbation (D(0) from floor7.sh): read by E"
