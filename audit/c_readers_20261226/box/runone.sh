# usage: bash runone.sh RHO N STEPS box_r.py  (the last argument only names the job for the ledger)
cd $(dirname $0); RHO=$1 RUNPFX=r$1 STEPS=$3 bash run_r.sh $2 >> r$1_$2.txt 2>&1
