# source env.sh N NC M THREADS : environment of series T. Set before: CREST_TOOL_PATH = directories of the research scripts (r3t.py ..., ba.py, fastpy.py), separated by ':'
: "${CREST_TOOL_PATH:?set CREST_TOOL_PATH}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$(cd "$(dirname "${BASH_SOURCE[0]}")/../python" && pwd)" OPENBLAS_NUM_THREADS=$4 OMP_NUM_THREADS=$4 MKL_NUM_THREADS=$4 NUMBA_NUM_THREADS=8
export XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 RHO=1e2 RV=1 NGQ=12 NGCT=24 CASE=tgs WT=mass PAD=1 N=$1 NC=$2 M=$3
