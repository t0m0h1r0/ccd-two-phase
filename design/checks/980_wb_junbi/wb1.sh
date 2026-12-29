#!/bin/bash
# Y の木で：答えの分かる例（25・4・15 行）。2 つめは格子 16 の 1 歩だけ
set -u; cd "$(dirname "$0")/.." || exit 9; o=_out/wb1; mkdir $o $o/betsu || exit 8; ulimit -v $((4*1048576)); export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
git rev-parse HEAD > $o/han.txt; git status --porcelain -- . ../../../crest/step >> $o/han.txt
( source ../../../crest/step/env.sh theoremA 16 1; RHO=1e-3 M=142 "$PYTHON" tameshi_omoi980.py ) > $o/tameshi.txt 2>$o/err1.txt; echo "omoi 符号 $?"
bash gowb980.sh $o/betsu/B_h_16_1 tameshi_wb >> $o/tameshi.txt 2>$o/err2.txt; echo "tameshi_wb 符号 $?"
( source ../../../crest/step/env.sh theoremA 16 1; RHO=1e3 M=142 "$PYTHON" tameshi980.py --nami ) >> $o/tameshi.txt 2>$o/err3.txt; echo "nami 符号 $?"
grep -E '^[0-9]+ rows' $o/tameshi.txt
