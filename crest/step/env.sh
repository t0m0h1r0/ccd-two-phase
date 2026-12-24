# source env.sh PROBLEM N [THREADS] : environment of one run. PROBLEM = seriesT | theoremA | A0 | A1 | A2 | A3 | A3m (for the last five set PLACE=0|1|2)
# The scheme itself has no other switches. Python 3.13, requirements/cpu.lock.
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); export PYTHONPATH=$here:$here/setups${PYTHONPATH:+:$PYTHONPATH} PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=${3:-1} OMP_NUM_THREADS=${3:-1}
export N=$2 NC=$((2*$2/3)) RHO=1e2 RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0; unset NTH CASE3 UPRIME CTRL
case $1 in
  seriesT) case $2 in 24) export M=32;; 36) export M=72;; 48) export M=128;; 60) export M=200;; esac;;                       # tau = 1.8 h^2, T = 0.1
  theoremA) export NTH=$((64*NC)); case $2 in 24) export M=24;; 36) export M=54;; 48) export M=96;; 60) export M=150;; esac;;  # T = 0.075 (set in setups/ta.py)
  A0|A1|A2|A3|A3m) export CASE3=$1 PLACE=${PLACE:-0} UPRIME=30 CTRL=outer; [ $1 = A3m ] || export RV=1e2; case $2 in 24) export M=32;; 36) export M=72;; 48) export M=128;; 72) export M=288;; esac;;
  *) echo "unknown problem $1"; return 1;;
esac
