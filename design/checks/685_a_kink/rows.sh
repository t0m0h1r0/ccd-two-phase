#!/bin/bash
cd "$(dirname "$0")"
export DR=1000 SHIFT=0; STEPS=96 ./run_k.sh 48 1 rows.py formulas || exit 1
for x in "24 24" "36 54" "48 96"; do set -- $x; STEPS=$2 ./run_k.sh $1 1 rows.py load rows_$1.json || exit 1; done; STEPS=96 ./run_k.sh 48 1 rows.py slopes rows_24.json rows_36.json rows_48.json
