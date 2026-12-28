#!/bin/bash
# hashiru.sh {wrap|plain|jiken} N THREADS OUT [--t12]   (PY = the Python of requirements/cpu.lock). One process; the ledger is taken by the caller.
set -e
me_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); top=$(cd "$me_dir/../../.." && pwd); S=$top/crest/step/setups/stop_tau_h4
mode=$1 n=$2 th=$3 out=$4; shift 4
if [ "$n" = 12 ]; then source "$top/crest/step/env.sh" theoremA 24 "$th"; export N=12 NC=8 M=6 NTH=512; else source "$top/crest/step/env.sh" theoremA "$n" "$th"; fi
export PYTHONPATH=$S:$PYTHONPATH SHIFT=0
ulimit -v ${VLIM:-12582912}; cd "$top"; exec "${PY:?set PY}" "$me_dir/kazoe.py" "$mode" "$out" "$@"
