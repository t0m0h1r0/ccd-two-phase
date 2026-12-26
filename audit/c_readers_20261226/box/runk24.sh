# usage: bash runk.sh box_k.py  (the argument only names the job for the ledger)
cd $(dirname $0)
for a in "1000 24 8" "1 24 24"; do set -- $a
  RHO=$1 RUNPFX=r$1 STEPS=$3 bash run_k.sh $2 > k$1_$2.txt 2>&1; rc=$?; echo "rho=$1 N=$2 rc=$rc $(date -u +%T)"; grep "^N \|Error" k$1_$2.txt; grep "^peak" k$1_$2.txt; [ $rc = 0 ] || { tail -20 k$1_$2.txt; exit 1; }
done
