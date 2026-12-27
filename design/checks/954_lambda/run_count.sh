#!/bin/bash
# the count, grids 24 36 48, one process each, one time. Start through the ledger only (README). $1 = venv python, $2 = the reservation name.
cd "$(dirname "$0")" || exit 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
ulimit -v 4194304
"$1" -B -I count.py 24 "$2" && "$1" -B -I count.py 36 "$2" && "$1" -B -I count.py 48 "$2"
