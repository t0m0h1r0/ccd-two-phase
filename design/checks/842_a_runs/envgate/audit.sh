#!/bin/bash
# every run of the present version, one step each, clean environment; threads as in the run
A=@A@; H=$A/envgate; O=$H/out; mkdir -p $O; : > $H/audit.jsonl; P0=(env -i PATH=/usr/bin:/bin HOME=@HOME@ LANG=C.UTF-8)
g() { l=$1; shift; "$@" 2>&1 | tail -n 3 | grep -E '^\{"run"|Error|exit' >> $H/audit.jsonl || echo "{\"run\": \"$l\", \"failed\": true}" >> $H/audit.jsonl; rm -rf "$O/$l" "$O/$l.driver"; }
s() { l=$1 d=$2 sh=$3 n=$4 t=$5 drv=$6 dir=$7; shift 7; g $l "${P0[@]}" DR=$d SHIFT=$sh "$@" $A/cstop/$RUN $n $t $H/one.py $l $A/$drv $A/$dir/$l $O/$l; }
case $1 in
small) RUN=run.sh; for n in 24 36; do s n$n 100 0 $n 2 cstop/tac.py cstop/runs; done
  RUN=run_s.sh; for r in 1 1000; do for n in 24 36; do s r${r}_$n $r 0 $n 1 cstop/ts.py cstop/runs; done; done; s s36p 100 .3 36 1 cstop/ts.py cstop/runs; s s36m 100 -.3 36 1 cstop/ts.py cstop/runs
  RUN=run_g.sh; for m in 6 12 48; do s h24_$m 100 0 24 1 cstop/tg.py cstop/runs STEPS=$m; done; s h36_9 100 0 36 1 cstop/tg.py cstop/runs STEPS=9;;
big) RUN=run.sh; s n48 100 0 48 2 cstop/tac.py cstop/runs; RUN=run_t.sh; for m in 12 24 48; do s t$m 100 0 48 1 cstop/tt.py cstop/runs STEPS=$m; done
  RUN=run_s.sh; for r in 1 1000; do s r${r}_48 $r 0 48 1 cstop/ts.py cstop/runs; done; s s48p 100 .3 48 1 cstop/ts.py cstop/runs; s s48m 100 -.3 48 1 cstop/ts.py cstop/runs
  RUN=run_g.sh; for m in 12 24 48; do s k48_$m 1000 0 48 1 cstop/tg.py cstop/runs STEPS=$m; done;;
huge) RUN=run_s.sh; s s60p 100 .3 60 4 cstop/ts.py cstop/runs; s s60m 100 -.3 60 4 cstop/ts.py cstop/runs; RUN=run.sh; s n60_run 100 0 60 4 ta/ta.py ta/runs;;
esac
