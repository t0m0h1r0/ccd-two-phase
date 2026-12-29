#!/bin/bash
# Y の木で：答えの分かる例、格子 24・16 時刻の A を 2 つの台本で、照らし。歩は流さない
set -u; cd "$(dirname "$0")/.." || exit 9; o=_out/junbi; mkdir -p $o/a $o/b; ulimit -v $((4*1048576)); export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
git rev-parse HEAD > $o/han.txt; git status --porcelain -- . ../../../crest/step >> $o/han.txt
( source ../../../crest/step/env.sh theoremA 16 1; RHO=1e3 M=142 "$PYTHON" tameshi980.py --nami ) > $o/nami.txt 2>&1; echo "nami 符号 $?"
bash go980.sh $o/a/W_l_24_1 chi > $o/chi_24_1.txt 2>&1; echo "chi 符号 $?"
bash gowb980.sh $o/b/W_l_24_1 chi3 > $o/chi3_24_1.txt 2>&1; echo "chi3 符号 $?"
"$PYTHON" -B w980.py --terasu $o/chi_24_1.txt $o/chi3_24_1.txt > $o/terasu.txt 2>&1; echo "terasu 符号 $?"
