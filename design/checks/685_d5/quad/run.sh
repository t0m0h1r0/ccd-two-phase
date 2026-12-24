ulimit -v 2000000; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
timeout 580 ../../venv/bin/python q3.py flux > o_flux3.txt 2>&1
