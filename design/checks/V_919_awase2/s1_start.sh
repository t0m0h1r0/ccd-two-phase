#!/bin/bash
# s1_start.sh PYTHON TREE ROOT_OF_THE_RUNS: four short runs of s1_start.py, one thread
set -u; py=$1; export TREE=$2; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); ulimit -v 1500000; ulimit -t 120
for N in 24 36; do for f in "" fast; do (source $TREE/crest/step/env.sh theoremA $N 1; $py -B $me/s1_start.py "$3" S1_$N $f); done; done
