#!/bin/bash
# tameshi980.sh OUT：小さい試しの全部（格子 16 だけ）。台帳の名は OUT の最後の名と同じにする
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); o=${1%/}; bad=0; mkdir -p "$o"; t() { echo "== ${*##*/}"; "$@" || { bad=1; echo "== 符号が 0 でない（BAD）"; }; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=$me/../../../crest/step t "$PYTHON" "$me/tameshi980.py" --te
t bash "$me/go980.sh" "$o/S2_l_16_2" tameshi --shiki
t bash "$me/go980.sh" "$o/PS_l_16_1" tameshi --shiki
t bash "$me/go980.sh" "$o/PL_h_16_1" tameshi --shiki
t bash "$me/go980.sh" "$o/PS_l_16_2" tameshi --zurashi
rm -rf "$o/PS_l_16_1" "$o/sai"
t bash "$me/dougu980.sh" 17 "$o/PS_l_16_1"
t "$PYTHON" "$me/tameshi980.py" --hazure "$o/PS_l_16_1/ari/PS_l_16_1" "$o/PS_l_16_1/nashi/PS_l_16_1"
for n in 2 1; do t bash "$me/go980.sh" "$o/sai/PS_l_16_1" run --steps $n; done
t "$PYTHON" "$me/tameshi980.py" --saikai "$o/sai/PS_l_16_1" "$o/PS_l_16_1/ari/PS_l_16_1"
exit $bad
