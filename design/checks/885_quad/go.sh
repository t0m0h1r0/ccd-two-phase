#!/bin/bash
# go.sh RUN THREADS tools k | go.sh RUN THREADS count OUT k[:8] ... : environment of crest/step for one of the six runs; the gate script is the one that wrote its gate.jsonl.
# STATES = the folder of the runs, PY = python of requirements/cpu.lock.
set -e; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); root=$me/../../..; run=$1; th=$2; mode=$3; shift 3; S=$root/crest/step/setups
case $run in n24|n36) gate=$S/ta_gate.py; r=1e2;; n48) gate=$S/stop_tau_h4/gate.py; r=1e2;; r1000_24|r1000_36|r1000_48) gate=$S/stop_tau_h4/ts_gate.py; r=1e3;; *) echo "not one of the six runs"; exit 2;; esac
source $root/crest/step/env.sh theoremA ${run##*[n_]} $th; export RHO=$r SHIFT=0 PYTHONPATH=$S/stop_tau_h4:$PYTHONPATH; ulimit -v ${VLIM:-12582912}
export KERNEL=$(mktemp -d)/kernel.so; trap 'rm -r "$(dirname "$KERNEL")"' EXIT; gcc -O3 -march=native -fcx-limited-range -fno-math-errno -shared -fPIC -o $KERNEL $me/kernel.c -lm
${PY:?} $me/quad.py $mode $gate ${STATES:?}/$run "$@"
