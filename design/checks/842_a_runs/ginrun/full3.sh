#!/bin/bash
# E fe0fb974: grid 24 (density ratio 100, all steps) is r24; grid 48, density ratio 1000, all steps with and without the gate; the present gate on the saved states; control 5 at both grids
cd @A@/ginrun; L=../budget/ledger.sh; W=@A@/wt-gate/crest/step; X=@A@/venv-sci/lib/python3.13/site-packages
E() { env -i PATH=/usr/bin:/bin HOME=@HOME@ LANG=C.UTF-8 bash -c "source $W/env.sh theoremA $1 1; export RHO=$2 PYTHONPATH=$W/setups/stop_tau_h4:\$PYTHONPATH:$X SHIFT=0 CREST_STOP=tau_h4 CREST_STEP=sparse; P=@PY@; G=$W/setups/stop_tau_h4/$4; $3" 2>&1 | tail -4 | cut -c1-300; }
# grid 48, density ratio 1000, all steps: with the gate, without it, then the present gate in 2 groups. Starts after the measurement column (QUEUE 3 ENDED) and E's new lines (ok_gate). R/h^4 and the gate values are not looked at.
until [ -e ../budget/ok_gate ] && grep -q "QUEUE 3 ENDED" ../budget/queue3.txt && grep -q "QUEUE 4 ENDED" ../budget/queue4.txt && grep -q "QUEUE 5 ENDED" ../budget/queue5.txt; do sleep 120; done
until $L ask A-r48g 4.5 3.4 > /dev/null; do sleep 60; done; rm -rf f48 f48n; (E 48 1000 "NOGATE=1 \$P run_gate.py f48n" ts_gate.py) & E 48 1000 "\$P run_gate.py f48" ts_gate.py; wait; $L done A-r48g > /dev/null
until $L ask A-r48h 2.5 6 > /dev/null; do sleep 60; done; for a in 1 49; do E 48 1000 "\$P \$G f48 $(seq -s' ' $a $((a+47)))" ts_gate.py & done; wait; cat f48/gate_*.jsonl | sort -t: -k2 -n > f48/gate.jsonl; $L done A-r48h > /dev/null; echo FULL3 ENDED $(date -u +%H:%M)
