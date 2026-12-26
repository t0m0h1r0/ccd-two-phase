# run.sh RUNNAME steps...   env from the run's head (go.sh of A's ladder)
A=${A_DIR:?}; R=$1; shift
eval $(python3 -c "
import json; h=json.loads(open('$A/lad/runs/$R/log').readline())['head']
print('export RAD=%r CX=%r CY=%r AMP=%r VX=%r VY=%r X0=%r Y0=%r N=%d NC=%d M=%d THS=%d NTH=%d' % (h['R'], h['center'][0], h['center'][1], h['amplitude'], h['V'][0], h['V'][1], h['x0'][0], h['x0'][1], h['N'], h['Nc'], h['M'], h['NTH']//h['Nc'], h['NTH']))")
export LADDIR=$A/lad PYTHONPATH=$A/venv-sci/lib/python3.13/site-packages:$A/scratch-ba:$A/scratch-r2:$A/perf:$A/cstop:$A/lad PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RHO=1 RV=1 CASE=tgs WT=mass PAD=1 NGQ=12 NGCT=24 XCROSS=1 R2DROPN=1 FINALPROJ=ne R2ETA=0 SHIFT=0
exec ${PY:-python3} -s lad_read.py $A/lad/runs/$R "$@"
