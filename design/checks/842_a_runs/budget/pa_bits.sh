#!/bin/bash
# tool row: the branch with PA=0 against the present version's own record (density ratio 1000, N = 24, centre: runs/r1000_24), first 2 steps, same machine, 1 thread
W=@A@/wt-pa/crest/step; O=@A@/budget/pa_bits; mkdir -p $O; cd $O; source $W/env.sh theoremA 24 1; export RHO=1000 SHIFT=0 NST=2 PA=0 PYTHONPATH=$W/setups/pillar_a:$PYTHONPATH:@A@/venv-sci/lib/python3.13/site-packages
P=@PY@; $P $W/setups/pillar_a/tg.py $O/run && $P - <<'E2'
import numpy as np
for f in ("s_000", "s_001", "st_001", "s_002", "st_002"):
    a, b = np.load(f"run/{f}.npz"), np.load(f"@A@/cstop/runs/r1000_24/{f}.npz"); print(f, sorted(a) == sorted(b) and all(a[k].tobytes() == b[k].tobytes() for k in a))
E2
