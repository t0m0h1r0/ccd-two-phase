#!/bin/bash
# theta1328.sh 組 走りの木 走りの版 状態のファイル 点1 点2 相(auto|L|H) 呼び出し why の値 OUT [--hyou SHA] [--daiko 名]
# 走りの名は、状態のファイルの親の置き場の名。状態と走りの木は読むだけ。書くのは OUT だけ。PYTHON = requirements/cpu.lock の python
# 環境の作り方は、#1044 の theta1044.sh の字（W・B の走りの環境と同じかは未確認）
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); [ $# -ge 10 ] || { echo "使い方は台本の 2 行目"; exit 2; }
kumi=$1 ki=$2 ban=$3 jotai=$4 m1=$5 m2=$6 so=$7 yobi=$8 why=$9 out=${10}; shift 10; py=${PYTHON:?set PYTHON}
ki=$(cd "$ki" && pwd) || exit 3
name=$(basename "$(dirname "$jotai")"); IFS=_ read -r _ _ N _ <<< "$name"
case "$(realpath -m "$out")/" in "$(realpath -m "$(dirname "$jotai")")"/*|"$(realpath -m "$ki")"/*) echo "止めた：OUT が、状態の置き場か走りの木の中"; exit 3;; esac
GIT_OPTIONAL_LOCKS=0 git -C "$ki" diff --quiet "$ban" -- crest/step design/checks/980_dai || { echo "止めた：走りの木が、走りの版と違う"; exit 3; }
mkdir -p "$out" || exit 3; out=$(cd "$out" && pwd)
ulimit -t "${BYOU:-600}"; ulimit -v "${KB:-2097152}"      # CPU 秒と、メモリ（2 GB）の上限
case $kumi in B|W) iriguchi=wb980.py ;; *) iriguchi=kotei980.py ;; esac
e=$("$py" -B "$ki/design/checks/980_dai/$iriguchi" --env "$name") || { echo "NOT STARTED $name"; exit 3; }
( unset CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG PLACE CREST_STEP CREST_STOP DIAG BLK PYTHONPATH
  source "$ki/crest/step/env.sh" theoremA "$N" 1 && export KI=$ki PYTHONPATH=$ki/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e && cd "$out" &&
  exec "$py" -B "$ki/crest/step/envgate.py" --case "${e// /,}" "$me/theta1328.py" "$out/$name" --kumi "$kumi" --jotai "$(realpath "$jotai")" --ten "$m1" "$m2" --so "$so" --yobidashi "$yobi" --why "$why" "$@" )
