#!/bin/bash
# run.sh N threads script args
A=@A@; cd $A/lad; : ${SHIFT:?}; ulimit -v ${VLIM:-12582912}; case $1 in 24) M=${STEPS:?};; 36) M=${STEPS:?};; 48) M=${STEPS:?};; 60) M=${STEPS:?};; *) exit 2;; esac
export PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/cstop:$A/lad PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=$2 OMP_NUM_THREADS=$2 RHO=${DR:?} RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 N=$1 NC=${NCV:?} M SHIFT RAD CX CY AMP VX VY X0 Y0; export THS=${THS:-64}; export NTH=$((THS*NC))
exec @PY@ "${@:3}"
