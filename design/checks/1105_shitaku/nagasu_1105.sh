#!/bin/bash
# #1105 の読み（診断）の起こし。M4 a〜c の 12 本の全部の歩に、読みの台本 a・b を掛ける。
# 流してよいのは、M4 段 3 の済みと読みの後、986-shou3 の行が main に入り、P 統括の 1 行が在る時だけ。
# 使い方：LEDGER=台帳の入口 PYTHON=python M4=M4 の置き場（hon の親） YA=A の版の木 YB=B の版の木 OUT=新しい出口の置き場（作業の場所の下）
#         bash nagasu_1105.sh a|b      （a と b を別の列で 1 本ずつ。CPU 0〜7、数値のスレッド 1）
set -u
w=${1:?a か b}; : "${LEDGER:?}" "${PYTHON:?}" "${M4:?}" "${YA:?}" "${YB:?}" "${OUT:?}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DJ=$HERE/daihon_m4_abc.json                                   # 版 242c7efd の 17 ファイル（a〜c の全部の段で同じ版）
H=5079d2778f08b3798aebed0543a518ef2d6b65ffd4033310509ee12358ad7270   # M4 の固定の表の SHA-256
case $w in
  a) T=$YA; V=2eee851ae379f4685f8b104d5e609daa81f06b44; y=$YA/design/checks/1105_yomi_a/yomi.py; extra=() ;;
  b) T=$YB; V=8eff98355bc6d8c396180d8c2aaf5225d61dab7d; y=$YB/design/checks/1105_yomi_b/yomi.py; extra=(--mem-gb 4) ;;
  *) echo "a か b"; exit 2 ;;
esac
[ "$(git -C "$T" rev-parse HEAD)" = "$V" ] && s=$(git -C "$T" status --porcelain) && [ -z "$s" ] || { echo "読みの木が版どおりでない：$w"; exit 2; }
mkdir -p "$OUT" || exit 2
for n in MA_l_24_1 MA_h_24_1 MA_l_36_1 MA_h_36_1 MA_l_36_2 MA_h_36_2 MA_l_36_3 MA_h_36_3 MC_l_36_1 MC_h_36_1 MA_l_48_1 MA_h_48_1; do
  case $n in *_24_*) k=0.4 ;; *_36_*) k=0.8 ;; *) k=1.5 ;; esac
  o=$OUT/N-1105-$w-$n                                          # 引数の末が台帳の名
  [ -e "$o" ] && continue                                     # 出口が在る本は流し直さない
  bash "$LEDGER" run "N-1105-$w-$n" "$k" 2 -- bash -c 'ulimit -v 4194304; exec taskset -c 0-7 "$@"' yomi "$PYTHON" -I -B "$y" "$M4/hon/$n" --hyou "$H" --daihon "$DJ" "${extra[@]}" --out "$o" || { echo "止まった：$w $n（P 統括へ）"; exit 1; }
done
