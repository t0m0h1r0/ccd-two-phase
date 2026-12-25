# run.sh RUNDIR MODE NC
A=${ADIR:?}
export TADIR=$A/ta PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/ta PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RHO=1e2 RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 N=48 NC=$3 M=96 NTH=2048
exec ${PY:-python3} -s kread.py $1 $2
