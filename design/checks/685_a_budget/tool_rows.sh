#!/bin/bash
# known answers: a busy process with 2 threads' worth of work (2 children) must be counted by CPU, then paused at the line. Runs in its own directory with a small limit; touches only processes working in that directory.
set -u; P=$1; T=$(mktemp -d); H=$(cd "$(dirname "$0")" && pwd); export BUDGET_ROOT=$T/w BUDGET_DIR=$T/s BUDGET_LIMIT=${LIM:-.02} BUDGET_DT=1 BUDGET_MIN=5; mkdir $T/w $T/s; B="$P -I $H/budget.py"
$B ask x .001 1; echo "row1 no meter -> refuse: exit $?"
$B meter & M=$!; sleep 2
$B ask big .03 1; echo "row2 over the day -> refuse: exit $?"
$B ask mem .001 25; echo "row3 over the memory -> refuse: exit $?"
$B ask ok .004 1; echo "row4 fits -> exit $?"
$B ask ok2 .017 1; echo "row5 fits alone, not with the reservation -> refuse: exit $?"
$B done ok
$B ask m1 .0001 20; $B ask m2 .0001 20; echo "row9 20 GB twice -> the second refused: exit $?"; $B ask m3 .0001 3; echo "row10 3 GB beside it -> exit $?"; $B done m1 > /dev/null; $B done m3 > /dev/null
(cd $T/w && exec $P -c 'b = bytearray(1500 << 20); b[::4096] = b"1"*len(b[::4096]); import time; time.sleep(60)' runs/mm) & G=$!; sleep 4
$B ask mm 0 2; $B ask m4 0 21.9; echo "row11 a resumed job is not counted twice (2 + 21.9) -> exit $?"; $B done m4 > /dev/null; $B ask m5 0 22.1; echo "row12 (2 + 22.1) -> refuse: exit $?"; $B done mm > /dev/null; $B ask m6 0 23; echo "row13 the same job without a reservation (1.5 + 23) -> refuse: exit $?"; kill $G
$B ask own .006 0; (cd $T/w && exec timeout 5 $P -c 'while True: pass' runs/stranger) ; sleep 1.5; $B show; echo "row14 5 s of a stranger must not use up the reservation: used of own = 0 above"; (cd $T/w && exec timeout 5 $P -c 'while True: pass' runs/own); $B show; echo "row15 5 s of its own do: about .0014 above"; $B done own > /dev/null
(cd $T/w && exec $P -c 'while True: pass') & A=$!; (cd $T/w && exec $P -c 'while True: pass') & C=$!
sleep 8; $B show; echo "row6 kernel CPU of the two: $(ps -o cputimes= -p $A,$C | tr '\n' ' ') s; used should be their sum / 3600"
(cd $T/w && exec $P -c 'import time; time.sleep(60)') & S=$!; sleep 26; $B show; echo "row7 at .0196 h = 70 s total both must be paused: $(ps -o stat= -p $A,$C | tr '\n' ' '), the short tool not: $(ps -o stat= -p $S)"
$B ask after .0001 0; echo "row8 after the pause -> refuse: exit $?"
kill -KILL $A $C $S $M; wait 2>/dev/null; rm -r "$T"
