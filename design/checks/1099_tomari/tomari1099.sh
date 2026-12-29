#!/bin/bash
# tomari1099.sh OUT 走りの置き場 名 [--kazu FILE]：KI = 走りの木（読むだけ）、PYTHON = 走りの python。OUT は走りの置き場の外。
# 走りの置き場/名/log の died の行が n なら、走りの置き場/名/s_{n-1}.npz を読む。環境は go980.sh（中が重い滴の波と B は gowb980.sh）の 6〜9 行と同じ字で作り、門 envgate.py を通す
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); out=$1 oki=$2 name=$3; shift 3; root=${KI:?set KI}; py=${PYTHON:?set PYTHON}
IFS=_ read -r kind drop N rest <<< "$name"; w=kotei980.py; case $name in B_*|W_h_*) w=wb980.py;; esac
s=$("$py" -I -B -c 'import json,sys; n=[json.loads(l)["died"] for l in open(sys.argv[1]) if l.startswith("{\"died\"")][-1]; print(f"s_{n-1:03d}.npz")' "$oki/$name/log") || { echo "止めた：died の行が無い"; exit 3; }
e=$("$py" -B "$root/design/checks/980_dai/$w" --env "$name" "$@") || { echo "NOT STARTED $name"; exit 3; }
case "$(realpath -m "$out")/" in "$(realpath -m "$oki")"/*) echo "止めた：OUT が走りの置き場の中"; exit 3;; esac
mkdir -p "$out" || exit 3
unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
source "$root/crest/step/env.sh" theoremA "$N" 1 && export KI=$root PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e
exec "$py" "$root/crest/step/envgate.py" --case "${e// /,}" "$me/tomari1099.py" "$out/$name" "$oki/$name/log" "$oki/$name/$s" "$@"
