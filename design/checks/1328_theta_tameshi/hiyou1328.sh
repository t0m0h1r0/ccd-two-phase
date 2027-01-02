#!/bin/bash
# hiyou1328.sh 走りの木 走りの版 OUT [格子…]：作り物の状態を作り、本物の写しを通して秒を出す（格子の既定は 16 と 24）。KI の判定の走りは読まない
# KUMI（M4|G7|B|W、既定 M4）と MAE・ICHI（作り物の名の前と末、既定 MA_h・2）で、組ごとの入口を試せる
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); ki=${1:?} ban=${2:?} o=${3:?}; shift 3; [ $# = 0 ] && set -- 16 24; py=${PYTHON:?set PYTHON}
ki=$(cd "$ki" && pwd) || exit 3; mkdir -p "$o" || exit 3; [ -z "$(ls -A "$o")" ] || { echo "OUT が空でない"; exit 2; }; o=$(cd "$o" && pwd)
ulimit -v "${KB:-2097152}"
kumi=${KUMI:-M4}; case $kumi in B|W) iri=wb980.py; export DAIKO=wb980 ;; *) iri=kotei980.py; export DAIKO=run980 ;; esac
for N in "$@"; do
  name=${MAE:-MA_h}_${N}_${ICHI:-2}; f=$o/r/$name/s_002.npz
  e=$("$py" -B "$ki/design/checks/980_dai/$iri" --env "$name") || { echo "NOT STARTED $name"; exit 3; }
  ( cd "$o" && unset PYTHONPATH; source "$ki/crest/step/env.sh" theoremA "$N" 1 && export KI=$ki PYTHONPATH=$ki/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e &&
    ulimit -t 900 && exec "$py" -B "$ki/crest/step/envgate.py" --case "${e// /,}" "$me/theta1328.py" "$o/t/$name" --tsukuru "$f" ) || { echo "作れない N=$N"; exit 3; }
  BYOU=1200 bash "$me/theta1328.sh" "$kumi" "$ki" "$ban" "$f" 256 512 auto theta 1.0 "$o/out$N" || exit 3
done
