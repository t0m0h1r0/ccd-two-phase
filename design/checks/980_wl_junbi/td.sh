set -u; cd "$(dirname "$0")/.."; o=$PWD/_out/$1; mkdir $o || exit 9; ulimit -v $((3*1048576)); export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for k in W Wh B; do "$PYTHON" -B tameshi_dougu980.py $o/nise_$k $k > $o/$k.txt 2>&1; echo "$k 符号 $?：$(tail -1 $o/$k.txt | cut -c1-900)"; done
