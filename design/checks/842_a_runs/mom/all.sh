#!/bin/bash
# TABLE.md 634531f8. controls first; the ten runs only if both controls show dP above 1e-11 (own points). At most 2 at once, behind the (b2) runs.
cd @A@/mom; mkdir -p runs
one() { set -- $1; n=$1; export DR=$3 U0=$4 U1=$5 STEPS=$6 SHAPE=$7 K=$8; T=$(python3 -c "print(1.8/$2**2*96)"); export CX=$(python3 -c "print(.5473-$U0*$T/2)") CY=$(python3 -c "print(.5119-$U1*$T/2)"); ./run.sh $2 runs/$n > runs/$n.out 2>&1; echo "$n exit $? $(tail -1 runs/$n.out | cut -c1-160) $(date -u +%H:%M)"; }; export -f one
s=.7071067811865476
if [ "$1" = controls ]; then printf '%s\n' "K1 24 1e-3 .6 .8 24 0 K1" "K2 24 1e-3 .6 .8 24 0 K2" | xargs -P2 -I{} bash -c 'one "{}"'; exit; fi
[ "$1" = item ] && { one "$2"; exit; }
printf '%s\n' "T1a 24 1e-3 1 0 96 0 none" "T1b 24 1e-3 .6 .8 96 0 none" "T1c 24 1e-3 $s $s 96 0 none" "T1d 24 1e3 1 0 96 0 none" "T1e 24 1e3 .6 .8 96 0 none" "T1f 24 1e3 $s $s 96 0 none" "T2h 24 1e-3 .6 .8 96 .05 none" "T2l 24 1e3 .6 .8 96 .05 none" "T1g 48 1e-3 .6 .8 96 0 none" | xargs -P2 -I{} bash -c 'one "{}"'; echo "ALL ENDED $(date -u +%H:%M)"
