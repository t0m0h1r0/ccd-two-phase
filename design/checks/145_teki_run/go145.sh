#!/bin/bash
# go145.sh DIR [run|gate|both|step|field|runner] [arguments of run145.py]: one run of 145_teki_LINES.md, through the environment gate. The name is the last part of DIR. PYTHON = python with requirements/cpu.lock
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$(cd "$me/../../.." && pwd); py=${PYTHON:?set PYTHON}; dir=$1; what=${2:-both}; shift; [ $# -gt 0 ] && shift; name=$(basename "$dir")
case $name in S0_24|S1_24|S2_24) N=24 K=80;; W_24|Wp_24) N=24 K=120;; S1_36|S2_36) N=36 K=180;; W_36) N=36 K=270;; W_48) N=48 K=480;; *) echo "unknown run $name"; exit 2;; esac
unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
source "$root/crest/step/env.sh" theoremA $N 1 && export PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 RHO=1e3 M=$K MKL_NUM_THREADS=1
g="$py $root/crest/step/envgate.py --case RHO=1e3,M=$K"
if [ $what = step ] || [ $what = field ] || [ $what = runner ]; then $g "$me/tools145.py" "$dir" --$what; exit $?; fi
if [ $what != gate ]; then $g "$me/run145.py" "$dir" "$@" || exit $?; fi
if [ $what != run ]; then $g "$me/gate145.py" "$dir" || exit $?; fi
