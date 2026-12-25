#!/bin/bash
# the three runs of one density ratio: runs7.sh DR OUTDIR (only after floor7.sh is ok). States and D(t) are written, nothing is judged here.
cd "$(dirname "$0")"; export DR=$1 U0=.6 U1=.8 STEPS=320 CQ=.001; O=$2; mkdir -p $O; for x in "p0 none" "pl L" "ps S"; do set -- $x; PERT=$2 ./run_7.sh 24 g7.py $O/$1 > $O/$1.out 2>&1; echo "$1 exit $? $(tail -1 $O/$1.out | cut -c1-160)"; done
./run_7.sh 24 gd.py $O/D.jsonl $O/p0 $O/pl $O/ps
