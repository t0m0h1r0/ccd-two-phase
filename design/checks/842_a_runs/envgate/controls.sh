#!/bin/bash
# would the audit have seen it? run n24 (2 threads), first step, one variable of the list UNSET at another value each time
A=@A@; H=$A/envgate; O=$H/ctl; mkdir -p $O; : > $H/controls.jsonl
for v in CQ=.001 DEEP=1 TH=0 SGM=.2 NG=12 NONORMAL=1 FQ=1.5 FV=1 LS=-1 SG=0 MUL=2 OFF=.2,.3 UDIR=1,0 R2SEED=2 STIFFREC=1 EXT=1 FCURVE=1 SWAP=1 Q0=1 QF=1 NST=1 TAG=x CASE3=A1 PLACE=1 UPRIME=30 CTRL=outer NONE=1; do
 r=$(env -i PATH=/usr/bin:/bin HOME=@HOME@ LANG=C.UTF-8 DR=100 SHIFT=0 $v $A/cstop/run.sh 24 2 $H/one.py "$v" $A/cstop/tac.py $A/cstop/runs/n24 $O/x 2>&1 | grep -E '^\{"run"|Error|exit' | tail -1); [ -n "$r" ] || r="no output"; echo "$v | $r" >> $H/controls.jsonl; rm -rf $O/x $O/x.driver; done
