#!/bin/bash
# the count: ONE start, both placements. Grid 48 first; 24 and 36 only if 48 left room (cap .4 core-hours = 1440 s; thread 1, so wall ~ CPU).
# Start through the ledger only (README). $1 = venv python, $2 = the reservation name.
cd "$(dirname "$0")" || exit 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
ulimit -v 4194304
timeout 1200 "$1" -B -I count.py 48 "$2" || exit 1
for N in 24 36; do
  if [ "$SECONDS" -ge 600 ]; then echo "grid $N skipped: $SECONDS s used"; continue; fi
  timeout $((1200 - SECONDS)) "$1" -B -I count.py "$N" "$2" || exit 1
done
