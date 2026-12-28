#!/bin/bash
# gowb980.sh DIR run|chi|chi3|gate|tameshi_wb [引数]：go980.sh と同じ形で、中が重い滴の波（W_h_*）と B（B_*）だけを wb980.py で流す（chi3 は W_l_* も）。--kazu FILE は格子 16 以下（chi だけは格子 24 以上も）
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$(cd "$me/../../.." && pwd); py=${PYTHON:?set PYTHON}; dir=$1; what=$2; shift 2; name=$(basename "$dir"); IFS=_ read -r kind drop N rest <<< "$name"
kz=(); a=("$@"); for ((i = 0; i < ${#a[@]}; i++)); do [ "${a[i]}" = --kazu ] && kz=(--kazu "${a[i + 1]}"); done
c=(); [[ "$what" = chi || "$what" = chi3 ]] && c=(--chi)      # chi は歩を流さない
e=$("$py" -B "$me/wb980.py" --env "$name" "${kz[@]}" "${c[@]}") || { echo "NOT STARTED $name"; exit 3; }
unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
source "$root/crest/step/env.sh" theoremA "$N" 1 && export PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e
g=("$py" "$root/crest/step/envgate.py" --case "${e// /,}")
case $what in run|chi|chi3|gate|tameshi_wb) exec "${g[@]}" "$me/wb980.py" "$dir" "$what" "$@";; *) echo "run | chi | chi3 | gate | tameshi_wb"; exit 2;; esac
