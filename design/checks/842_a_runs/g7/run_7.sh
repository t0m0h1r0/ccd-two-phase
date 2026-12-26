#!/bin/bash
# run.sh N args ; env DR U0 U1 STEPS CX CY SHAPE K
A=@A@; cd $A/g7; ulimit -v 12582912; export PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/cstop:$A/g7 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RHO=${DR:?} RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 N=$1 NC=$((2*$1/3)) M=$(($1*$1/18)); export NTH=$((64*NC))
exec @PY@ @A@/budget/cost_run.py --out "$3.$(basename "$2" .py).cost.json" -- @A@/budget/envgate.py --case "RHO=$RHO,M=$M${CQ:+,CQ=$CQ}${DEEP:+,DEEP=$DEEP}" "${@:2}"
