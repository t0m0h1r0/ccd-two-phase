#!/bin/bash
# grid 24 all steps, grid 48 first 6 steps, against the gate script with the same stop lines on the same states
cd ${A}/ginrun; until ../budget/ledger.sh ask A-ginrun .5 3.4; do sleep 60; done; W=${A}/wt-gate/crest/step; X=${A}/venv-sci/lib/python3.13/site-packages; rm -rf r24 r48 r48n
env -i PATH=/usr/bin:/bin HOME=${H} LANG=C.UTF-8 bash -c "source $W/env.sh theoremA 24 1; export PYTHONPATH=\$PYTHONPATH:$X SHIFT=0 CREST_STOP=tau_h4 CREST_STEP=sparse; P=${PY}; \$P run_gate.py r24 2>&1 | tail -3; PYTHONPATH=$W/setups/stop_tau_h4:\$PYTHONPATH \$P $W/setups/stop_tau_h4/gate.py r24 | tail -1; \$P cmpg.py r24 r24"
env -i PATH=/usr/bin:/bin HOME=${H} LANG=C.UTF-8 bash -c "source $W/env.sh theoremA 48 1; export PYTHONPATH=\$PYTHONPATH:$X SHIFT=0 CREST_STOP=tau_h4 CREST_STEP=sparse; P=${PY}; NOGATE=1 \$P run_gate.py r48n 6 2>&1 | tail -1; \$P run_gate.py r48 6 2>&1 | tail -3; PYTHONPATH=$W/setups/stop_tau_h4:\$PYTHONPATH \$P $W/setups/stop_tau_h4/gate.py r48 1 2 3 4 5 6 | tail -1; mv r48/gate_1_2_3_4_5_6.jsonl r48/gate.jsonl; \$P cmpg.py r48 r48; python3 -c \"
import json
for r in ('r48n','r48'): s=[q['rec']['secs'] for q in map(json.loads,open(r+'/log')) if 'rec' in q and q['rec']['k']]; print(r,'seconds a step',[round(b-a,1) for a,b in zip(s,s[1:])])\""
../budget/ledger.sh done A-ginrun > /dev/null; date -u
