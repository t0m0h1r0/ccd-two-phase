#!/bin/bash
# theta1044.sh OUT 走りの置き場 表の版 [名…]：KI = 走りの木、PYTHON = requirements/cpu.lock の python。名が無ければ、対照 MA_h_36_1 → 止まった本 MA_h_36_2。対照が合わなければ、次を流さない
# 環境は、走りの木の go980.sh の 6〜9 行と同じ字で作る（門 envgate.py も通す）。門の記録は OUT に出る（走りの置き場には書かない）
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); out=$1 oki=$2 hyou=$3; shift 3; root=${KI:?set KI}; py=${PYTHON:?set PYTHON}; [ $# = 0 ] && set -- MA_h_36_1 MA_h_36_2; mkdir -p "$out" || exit 3
GIT_OPTIONAL_LOCKS=0 git -C "$root" diff --quiet d9b645a3293e7c3847b9e080009188883f1d69bc -- crest/step design/checks/980_dai || { echo "止めた：走りの木が、走りの版と違う"; exit 3; }
ulimit -t "${BYOU:-72}"      # 1 本の CPU 秒の上限（2 本で .04 コア時間）
for name in "$@"; do
  IFS=_ read -r kind drop N rest <<< "$name"
  e=$("$py" -B "$root/design/checks/980_dai/kotei980.py" --env "$name") || { echo "NOT STARTED $name"; exit 3; }
  ( unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
    source "$root/crest/step/env.sh" theoremA "$N" 1 && export KI=$root PYTHONPATH=$root/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e
    exec "$py" "$root/crest/step/envgate.py" --case "${e// /,}" "$me/theta1044.py" "$out/$name" "$oki/$name/s_002.npz" --hyou "$hyou" ) || { r=$?; echo "ここまで：$name 符号 $r"; exit $r; }
done
