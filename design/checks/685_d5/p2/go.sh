ulimit -v 4000000; export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
for a in "0 1" "0 .1" "0 .001" "1 1" "1 .1" "1 .001"; do timeout 600 ../../venv/bin/python -I p2.py run $a; echo "exit $? ($a)"; done
