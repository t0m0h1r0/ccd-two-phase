#!/bin/bash
# run.sh N RHO STEPS      (E: in-run gate against the gate script; lines 757_e_gate). Run from anywhere.
set -e
S=${STEPDIR:?}; O=${OUT:?}/n$1_r$2; mkdir -p $O; cd $O
source $S/env.sh theoremA $1 1; export RHO=$2 SHIFT=0 CREST_STEP=sparse CREST_STOP=tau_h4 M=$3 PYTHONPATH=$S:$S/setups:${SCIPY_PATH:?}
PY=${PY:-python3}
python3 - "$S" "$3" <<'P'
import sys; S, K = sys.argv[1], sys.argv[2]; s = open(S + "/setups/ta_run.py").read()
for a, b in (("D.r == 100.", "D.r == float(os.environ['RHO'])"), ("sys.path.insert", "sys.path.insert")):
    if a != b: assert s.count(a) == 1; s = s.replace(a, b)
a = "D.setup(); TAU = D.TAU;"; assert s.count(a) == 1
open("without.py", "w").write(s); open("with_gate.py", "w").write(s.replace(a, "D.setup(); import gate_run; gate_run.install(); TAU = D.TAU;"))
P
$PY without.py without > without.out 2>&1; echo "without $?"
$PY with_gate.py with_gate > with_gate.out 2>&1; echo "with_gate $?"
export PYTHONPATH=$S/setups/stop_tau_h4:$PYTHONPATH; unset CREST_STEP
$PY $S/setups/stop_tau_h4/ts_gate.py with_gate > gate.out 2>&1; echo "gate $?"
