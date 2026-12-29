#!/bin/bash
# tameshi1099.sh tameshi|hakaru OUT 名 [--kazu FILE]。KI = 走りの版の写し（読むだけ）、PYTHON。走りの置き場は読まない。環境は tomari1099.sh と同じ字。台帳を通して流す
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); what=$1 out=$2 name=$3; shift 3; root=${KI:?set KI}; py=${PYTHON:?set PYTHON}
IFS=_ read -r kind drop N rest <<< "$name"; w=kotei980.py; case $name in B_*|W_h_*) w=wb980.py;; esac
e=$("$py" -B "$root/design/checks/980_dai/$w" --env "$name" "$@") || { echo "NOT STARTED $name"; exit 3; }
mkdir -p "$out" || exit 3
unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
source "$root/crest/step/env.sh" theoremA "$N" 1 && export KI=$root PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e
exec "$py" "$root/crest/step/envgate.py" --case "${e// /,}" "$me/tameshi1099.py" "$what" "$out/$name" "$name" "$@"
