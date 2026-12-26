A=$A_DIR
export TADIR=$A/ta BADIR=$A/scratch-ba CSRUNS=$A/cstop/runs MOM=/nonexistent PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/cstop:$A/ta
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RHO=${RHO:-1} RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 SHIFT=0
N=$1 NC=$((2*$1/3)); case $1 in 24) M=24;; 36) M=54;; 48) M=96;; esac; export N NC M NTH=$((64*NC))
cd $(dirname $0); exec $LIB_DIR/.venv/bin/python s_read.py run
