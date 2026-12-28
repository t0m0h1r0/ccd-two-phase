#!/bin/bash
# go980.sh DIR run|tameshi|chi|gate|bn [引数]：1 本を環境の門を通して流す。DIR の最後の名 = 形_滴_格子_位置[_歩の数]。引数に --kazu FILE が在れば、数もそこから重ねる（格子 16 以下）。PYTHON = requirements/cpu.lock の python
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$(cd "$me/../../.." && pwd); py=${PYTHON:?set PYTHON}; dir=$1; what=$2; shift 2; name=$(basename "$dir"); IFS=_ read -r kind drop N rest <<< "$name"
kz=(); a=("$@"); for ((i = 0; i < ${#a[@]}; i++)); do [ "${a[i]}" = --kazu ] && kz=(--kazu "${a[i + 1]}"); done
c=(); [ "$what" = chi ] && c=(--chi)      # chi は歩を流さない
e=$("$py" -B "$me/kotei980.py" --env "$name" "${kz[@]}" "${c[@]}") || { echo "NOT STARTED $name"; exit 3; }
unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
source "$root/crest/step/env.sh" theoremA "$N" 1 && export PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e
g=("$py" "$root/crest/step/envgate.py" --case "${e// /,}")
case $what in run) exec "${g[@]}" "$me/run980.py" "$dir" "$@";; tameshi|chi|gate|bn) exec "${g[@]}" "$me/${what}980.py" "$dir" "$@";; *) echo "run | tameshi | chi | gate | bn"; exit 2;; esac
