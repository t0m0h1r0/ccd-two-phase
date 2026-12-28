#!/bin/bash
# go980.sh DIR run|tameshi [run980.py の引数]：1 本を環境の門を通して流す。DIR の最後の名 = 形_滴_格子_位置。PYTHON = requirements/cpu.lock の python
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$(cd "$me/../../.." && pwd); py=${PYTHON:?set PYTHON}; dir=$1; what=$2; shift 2; name=$(basename "$dir"); IFS=_ read -r kind drop N pos <<< "$name"
case $N in 16) K=142;; 24) K=320;; 36) K=720;; 48) K=1280;; 60) K=2000;; *) echo "unknown grid: $name"; exit 2;; esac
case $drop in l) r=1e3;; h) r=1e-3;; *) echo "unknown drop: $name"; exit 2;; esac
unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
source "$root/crest/step/env.sh" theoremA "$N" 1 && export PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 RHO=$r M=$K MKL_NUM_THREADS=1
g=("$py" "$root/crest/step/envgate.py" --case "RHO=$r,M=$K")
case $what in run) exec "${g[@]}" "$me/run980.py" "$dir" "$@";; tameshi) exec "${g[@]}" "$me/tameshi980.py" "$dir" "$@";; *) echo "run | tameshi"; exit 2;; esac
