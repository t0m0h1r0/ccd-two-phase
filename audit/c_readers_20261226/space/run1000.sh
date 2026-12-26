# C second reading, density 1000, centre, N=36/48/60 (TABLE_1000.md 4a80f4fc). tspace.py unchanged.
set -e
H=$C_DIR/handover/space; A=$A_DIR
for N in 36 48 60; do
  ( cd $C_DIR/wt/en/crest/step; source env.sh theoremA $N 1; export RHO=1e3 PYTHONPATH=$PYTHONPATH:$H
    head -1 $A/cstop/runs/r1000_$N/log | cut -c1-200
    timeout 3000 $C_DIR/venv/bin/python -c "import sys; sys.path.insert(0,'$H'); import tspace; tspace.measure('$A/cstop/runs/r1000_$N',0.0,'$H/o1000_$N.json')" )
  echo done $N
done
