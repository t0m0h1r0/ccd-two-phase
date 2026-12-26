#!/bin/bash
# run.sh N threads script args
A=@A@; cd $A/cstop; ulimit -v ${VLIM:-12582912}; case $1 in 24) M=24;; 36) M=54;; 48) M=96;; 60) M=150;; *) exit 2;; esac
export PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/cstop PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=$2 OMP_NUM_THREADS=$2 RHO=1e2 RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 N=$1 NC=$((2*$1/3)) M; export NTH=$((128*NC)) SHIFT
exec @PY@ @A@/budget/cost_run.py --out "$4.$(basename "$3" .py).cost.json" -- @A@/budget/envgate.py --case "NTH=$NTH" "${@:3}"
