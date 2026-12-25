cd "$(dirname "$0")"; . ./env.sh; ulimit -v 12000000; N_=$1; case $N_ in 36) M_=54;; 48) M_=96;; esac; NC_=$((2*N_/3)); T_=$((64*NC_))
export $(sed -n 3p run.sh | sed 's/^export //' | sed "s/N=24 NC=16 M=24 NTH=1024/N=$N_ NC=$NC_ M=$M_ NTH=$T_/"); exec $PY -s run_ym.py
