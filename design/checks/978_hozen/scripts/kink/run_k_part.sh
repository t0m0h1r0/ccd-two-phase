#!/bin/bash
# run.sh N threads script args
A=${A}; cd $A/kink; : ${SHIFT:?}; ulimit -v ${VLIM:-12582912}; case $1 in 24) M=${STEPS:?};; 36) M=${STEPS:?};; 48) M=${STEPS:?};; 60) M=${STEPS:?};; *) exit 2;; esac
export PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/cstop PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=$2 OMP_NUM_THREADS=$2 RHO=${DR:?} RV=100 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 N=$1 NC=$((2*$1/3)) M SHIFT; export THS_=${THS_:-64}; export NTH=$((THS_*NC))
case "$4" in */kk48_48f) unset CQ; export DEEP=1;; esac      # floor row, second form (E, #842): the same stop lines, every iteration goes on past its line
exec ${PY} ${A}/budget/cost_run.py --out "$4.$(basename "$3" .py)${PART:+_$PART}.cost.json" -- ${A}/budget/envgate.py --case "NTH=$NTH,RHO=$RHO,RV=$RV,M=$M,SHIFT=$SHIFT${CQ:+,CQ=$CQ}${DEEP:+,DEEP=$DEEP}" "${@:3}"
