# usage: bash runrho1.sh box_r.py  (the argument only names the job for the ledger)
cd $(dirname $0); for a in $GRIDS; do set -- ${a/:/ }; RHO=1 RUNPFX=r1 STEPS=$2 bash run_r.sh $1 >> r1_$1.txt 2>&1 || exit 1; done
