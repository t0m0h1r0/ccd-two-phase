#!/bin/bash
# E fe0fb974: grid 24 (density ratio 100, all steps) is r24; grid 48, density ratio 1000, all steps with and without the gate; the present gate on the saved states; control 5 at both grids
cd @A@/ginrun; L=../budget/ledger.sh; W=@A@/wt-gate/crest/step; X=@A@/venv-sci/lib/python3.13/site-packages
E() { env -i PATH=/usr/bin:/bin HOME=@HOME@ LANG=C.UTF-8 bash -c "source $W/env.sh theoremA $1 1; export RHO=$2 PYTHONPATH=$W/setups/stop_tau_h4:\$PYTHONPATH:$X SHIFT=0 CREST_STOP=tau_h4 CREST_STEP=sparse; P=@PY@; G=$W/setups/stop_tau_h4/$4; $3" 2>&1 | tail -4 | cut -c1-300; }
# grid 24, density ratio 1000 (E's addition): with the gate, without it, the present gate; one at a time, in a free place only
heavy() { @PY@ - <<'E'
import importlib.util; s=importlib.util.spec_from_file_location("q1","@A@/budget/queue.py"); q=importlib.util.module_from_spec(s); s.loader.exec_module(q); print(q.heavy())
E
}
until [ "$(heavy)" -lt 3 ] && $L ask A-k24 .4 1.4 > /dev/null; do sleep 15; done; rm -rf k24 k24n; E 24 1000 "\$P run_gate.py k24 && NOGATE=1 \$P run_gate.py k24n && \$P \$G k24" ts_gate.py; $L done A-k24 > /dev/null; echo K24 ENDED $(date -u +%H:%M)
