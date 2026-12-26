set -e
H=$C_DIR/handover/space; A=$A_DIR
for spec in "36 0 $A/cstop/runs/n36" "48 0 $A/cstop/runs/n48" "60 0 $A/ta/runs/n60_run" "36 0.3 $A/cstop/runs/s36p" "48 0.3 $A/cstop/runs/s48p" "60 0.3 $A/cstop/runs/s60p" "36 -0.3 $A/cstop/runs/s36m" "48 -0.3 $A/cstop/runs/s48m" "60 -0.3 $A/cstop/runs/s60m"; do
  set -- $spec
  ( cd $C_DIR/wt/en/crest/step; source env.sh theoremA $1 1; export PYTHONPATH=$PYTHONPATH:$H; timeout 3000 $C_DIR/venv/bin/python -c "import sys; sys.path.insert(0,'$H'); import tspace; tspace.measure('$3',float('$2'),'$H/o_${1}_${2}.json')" ) && echo done $1 $2
done
