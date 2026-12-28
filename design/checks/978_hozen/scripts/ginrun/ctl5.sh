#!/bin/bash
# E fe0fb974: grid 24 (density ratio 100, all steps) is r24; grid 48, density ratio 1000, all steps with and without the gate; the present gate on the saved states; control 5 at both grids
cd ${A}/ginrun; L=../budget/ledger.sh; W=${A}/wt-gate/crest/step; X=${A}/venv-sci/lib/python3.13/site-packages
E() { env -i PATH=/usr/bin:/bin HOME=${H} LANG=C.UTF-8 bash -c "source $W/env.sh theoremA $1 1; export RHO=$2 PYTHONPATH=$W/setups/stop_tau_h4:\$PYTHONPATH:$X SHIFT=0 CREST_STOP=tau_h4 CREST_STEP=sparse; P=${PY}; G=$W/setups/stop_tau_h4/$4; $3" 2>&1 | tail -4 | cut -c1-300; }
until $L ask A-gc2 .12 3.4 > /dev/null; do sleep 45; done; for n in 24 48; do for e in 0 1e-9; do rm -rf q${n}_$e; E $n 100 "\$P pert.py q${n}_$e $e && \$P \$G q${n}_$e 1" gate.py; done; done; $L done A-gc2 > /dev/null; echo CTL ENDED
