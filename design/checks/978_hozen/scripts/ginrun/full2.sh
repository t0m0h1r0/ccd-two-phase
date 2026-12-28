#!/bin/bash
# E fe0fb974: grid 24 (density ratio 100, all steps) is r24; grid 48, density ratio 1000, all steps with and without the gate; the present gate on the saved states; control 5 at both grids
cd ${A}/ginrun; L=../budget/ledger.sh; W=${A}/wt-gate/crest/step; X=${A}/venv-sci/lib/python3.13/site-packages
E() { env -i PATH=/usr/bin:/bin HOME=${H} LANG=C.UTF-8 bash -c "source $W/env.sh theoremA $1 1; export RHO=$2 PYTHONPATH=$W/setups/stop_tau_h4:\$PYTHONPATH:$X SHIFT=0 CREST_STOP=tau_h4 CREST_STEP=sparse; P=${PY}; G=$W/setups/stop_tau_h4/$4; $3" 2>&1 | tail -4 | cut -c1-300; }
# second pass after the change of the shift in strain_dual (3dd83d0b -> next commit): everything with the gate again; f48n (no gate) goes on from the first pass
rm -rf f48 r24b q24_* q48_*; E 48 1000 "\$P run_gate.py f48" ts_gate.py & 
until $L ask A-g24 .5 1.4 > /dev/null; do sleep 60; done; E 24 100 "\$P run_gate.py r24b && \$P \$G r24b" gate.py; $L done A-g24 > /dev/null
until $L ask A-gc3 .15 1.4 > /dev/null; do sleep 45; done; for n in 24 48; do for e in 0 1e-9; do E $n 100 "\$P pert.py q${n}_$e $e && \$P \$G q${n}_$e 1" gate.py; done; done; $L done A-gc3 > /dev/null
wait; echo "with gate done $(date -u +%H:%M)"; for a in 1 49; do E 48 1000 "\$P \$G f48 $(seq -s' ' $a $((a+47)))" ts_gate.py & done; wait; cat f48/gate_*.jsonl | sort -t: -k2 -n > f48/gate.jsonl; until grep -q '"done": true' f48n/log; do sleep 30; done; $L done A-r48g > /dev/null; echo FULL2 ENDED $(date -u +%H:%M)
