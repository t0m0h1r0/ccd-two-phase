#!/bin/bash
# tameshi980.sh OUT [toku|kumi|hashiri|yomi|zenbu]：小さい試し（格子 16 だけ）。台帳の名は OUT の最後の名と同じにする
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$(cd "$me/../../.." && pwd); o=${1%/}; w=${2:-zenbu}; bad=0; mkdir -p "$o"; kz=(--kazu "$me/tameshi_kazu.json"); t() { echo "== ${*##*/}"; "$@" || { bad=1; echo "== 符号が 0 でない（BAD）"; }; }
nashi() { ( source "$root/crest/step/env.sh" theoremA 16 1; export RHO=1e3 M=142; "$PYTHON" "$me/tameshi980.py" "$1" ); }
if [ $w = toku ] || [ $w = zenbu ]; then      # 答えの分かる例（1 歩を流さない）
  t nashi --te; t nashi --nami; fi
if [ $w = kumi ] || [ $w = zenbu ]; then      # d_n の手の式、ずらし
  for n in MD_l_16_2 PS_l_16_1 PL_h_16_1; do t bash "$me/go980.sh" "$o/$n" tameshi --shiki "${kz[@]}"; done
  t bash "$me/go980.sh" "$o/PS_l_16_2" tameshi --zurashi "${kz[@]}"; fi
if [ $w = hashiri ] || [ $w = zenbu ]; then    # 走りの口
  rm -rf "$o/PS_l_16_1" "$o/sai" "$o/kuchi" "$o/W_l_16_1"; p=PS_l_16_1/ari/PS_l_16_1
  t bash "$me/dougu980.sh" 17 "$o/PS_l_16_1" "${kz[@]}"; t "$PYTHON" "$me/tameshi980.py" --hazure "$o/$p" "$o/PS_l_16_1/nashi/PS_l_16_1"
  for n in 2 1; do t bash "$me/go980.sh" "$o/sai/PS_l_16_1" run --steps $n "${kz[@]}"; done; t "$PYTHON" "$me/tameshi980.py" --saikai "$o/sai/PS_l_16_1" "$o/$p"
  t bash "$me/dougu980.sh" 2 "$o/W_l_16_1" "${kz[@]}"; t bash "$me/go980.sh" "$o/W_l_16_1" chi "${kz[@]}"
  k=$(sed -n 's/.*"rec": {"k": \([0-9]*\), "cells": \[[1-9].*/\1/p' "$o/$p/log" | head -1); t bash "$me/go980.sh" "$o/$p" gate 1 "$k" "${kz[@]}"; t bash "$me/go980.sh" "$o/W_l_16_1/ari/W_l_16_1" gate 1 "${kz[@]}"
  for n in MA_h MC_l S1_h S3_h PLe_l P0m_l PSm_h; do t bash "$me/go980.sh" "$o/kuchi/${n}_16_1" run --steps 1 "${kz[@]}"; done
fi
if [ $w = hashiri ] || [ $w = yomi ] || [ $w = zenbu ]; then    # 固定の表の無い間は、格子 24 が始まらない
  if [ -n "$(sed -n 's/.*"hyou": {"v": null.*/kara/p' "$me/kotei980.json")" ]; then bash "$me/go980.sh" "$o/kuchi/MA_l_24_1" run --steps 1 | grep -x "NOT STARTED MA_l_24_1" && [ ! -e "$o/kuchi/MA_l_24_1/log" ] || { bad=1; echo "BAD 固定の表の無い格子 24 が始まった"; }; fi; fi
if [ $w = yomi ]; then    # 在る走り（hashiri）の読み直しだけ。歩は流さない
  t nashi --te; for p in PS_l_16_1 W_l_16_1; do t "$PYTHON" "$me/tameshi980.py" --hazure "$o/$p/ari/$p" "$o/$p/nashi/$p"; done; fi
echo "tameshi: $bad"; exit $bad
