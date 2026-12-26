#!/bin/bash
# pillar C (mom) and circle, density ratio 1 (lad): first step again in a clean environment
A=@A@; H=$A/envgate; O=$H/out2; mkdir -p $O; : > $H/audit2.jsonl; P0="env -i PATH=/usr/bin:/bin HOME=@HOME@ LANG=C.UTF-8"
r() { l=$1; shift; "$@" 2>&1 | grep -E '^\{"run"|Error|exit' | tail -1 | sed "s/^/$l | /" >> $H/audit2.jsonl; rm -rf $O/$l $O/$l.driver; }
s=.7071067811865476; while read n N DR U0 U1 ST SHAPE K; do T=$(python3 -c "print(1.8/$N**2*96)"); r $n $P0 DR=$DR U0=$U0 U1=$U1 STEPS=$ST SHAPE=$SHAPE K=$K CX=$(python3 -c "print(.5473-$U0*$T/2)") CY=$(python3 -c "print(.5119-$U1*$T/2)") $H/mom_run.sh $N $H/one.py $n $A/mom/mom.py $A/mom/runs/$n $O/$n; done <<E
T1a 24 1e-3 1 0 96 0 none
T1b 24 1e-3 .6 .8 96 0 none
T1c 24 1e-3 $s $s 96 0 none
T1d 24 1e3 1 0 96 0 none
T1e 24 1e3 .6 .8 96 0 none
T1f 24 1e3 $s $s 96 0 none
T2h 24 1e-3 .6 .8 96 .05 none
T2l 24 1e3 .6 .8 96 .05 none
T1g 48 1e-3 .6 .8 96 0 none
E
L="THS=128 DR=1 SHIFT=0 RAD=.15 CX=.2973 CY=.2619 X0=.0473 Y0=.0119"; v=.5303300858899106
r P1_36 $P0 $L AMP=1 VX=$v VY=$v NCV=14 STEPS=54 $A/lad/run.sh 36 1 $H/one.py P1_36 $A/lad/lad.py $A/lad/runs/P1_36 $O/P1_36
for x in "P3_48 1 0 0" "P4_48 .1 0 0" "P1_48 1 $v $v"; do set -- $x; r $1 $P0 $L AMP=$2 VX=$3 VY=$4 NCV=18 STEPS=96 $A/lad/run.sh 48 1 $H/one.py $1 $A/lad/lad.py $A/lad/runs/$1 $O/$1; done
