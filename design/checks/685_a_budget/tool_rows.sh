#!/bin/bash
# known answers: a busy process with 2 threads' worth of work (2 children) must be counted by CPU, then paused at the line. Runs in its own directory with a small limit; touches only processes working in that directory.
set -u; P=$1; T=$(mktemp -d); H=$(cd "$(dirname "$0")" && pwd); export BUDGET_ROOT=$T/w BUDGET_DIR=$T/s BUDGET_LIMIT=${LIM:-.02} BUDGET_RAISE="0 0 0" BUDGET_GB_RAISE="0 0 0" BUDGET_DT=1 BUDGET_MIN=5; mkdir $T/w $T/s; B="$P -I $H/budget.py"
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
kill -KILL $A $C $S $M; wait 2>/dev/null
echo "--- the raised limit (real numbers 24 / 96, only the time window is moved)"; export BUDGET_LIMIT=24; rm -r $T/s; mkdir $T/s $T/w/own $T/w/other; N=$(date +%s); export BUDGET_RAISE="96 $((N+6)) $((N+16))" BUDGET_PAUSE=$T/w/own
$B meter & M=$!; sleep 2; $B other seed 20
$B ask a1 10 1; echo "row16 before the start, 20+10 -> refuse: exit $?"; sleep 5
$B ask a2 10 1; echo "row17 inside, 20+10 -> exit $?"; $B ask a3 66 1; echo "row18 inside, 20+10+66 = 96 > 95.5 -> refuse: exit $?"; $B ask a4 65 1; echo "row19 inside, 95 -> exit $?"; $B done a4 > /dev/null; $B ask a5 1 24; echo "row20 inside, memory 1+24 -> refuse: exit $?"; $B done a2 > /dev/null; sleep 10
$B ask a6 10 1; echo "row21 after the end, 20+10 -> refuse: exit $?"; $B ask a7 1 1; echo "row22 after the end, 21 -> exit $?"; $B done a7 > /dev/null
$B run b1 10 1 -- touch $T/w/started; echo "row26 run after a NO -> refuse: exit $?, started: $(ls $T/w | grep -c started)"
$B run b2 1 1 -- bash -c "touch $T/w/started; exit 7" > /dev/null; echo "row27 run after a yes -> exit $? (the command's own 7), started: $(ls $T/w | grep -c started), still reserved: $($B show | grep -c b2)"
$B run b3 1 1 touch $T/w/started2; echo "row28 without -- -> usage: exit $?, started: $(ls $T/w | grep -c started2), reserved: $($B show | grep -c b3)"
N=$(date +%s); export BUDGET_GB_RAISE="40 $((N+4)) $((N+12))"; $B ask g1 .1 30; echo "row32 memory before the raise, 30 -> refuse: exit $?"; sleep 5; $B ask g2 .1 30; echo "row33 inside, 30 -> exit $?"; $B ask g3 .1 11; echo "row34 inside, 30 + 11 > 40 -> refuse: exit $?"; $B ask g4 .1 9; echo "row35 inside, 39 -> exit $?"; $B done g4 > /dev/null; sleep 8; $B ask g5 .1 1; echo "row36 after the end, 30 held + 1 > 24 -> refuse: exit $?"; $B done g2 > /dev/null; $B ask g6 .1 23; echo "row37 after the end, 23 -> exit $?"; $B done g6 > /dev/null; export BUDGET_GB_RAISE="0 0 0"
echo "row38 the built-in times: $(env -u BUDGET_RAISE -u BUDGET_GB_RAISE $P -I -c "import runpy, time; g = runpy.run_path('$H/budget.py'); f = lambda t: time.strftime('%Y-%m-%d %H:%M', time.gmtime(t)); print(g['BASE'], g['UP'], f(g['T0']), f(g['T1']), '|', g['GB0'], g['GB1'], f(g['G0']), f(g['G1']))")"
export BUDGET_RAISE="96 0 9999999999"; $B ask a8 10 1; echo "row23 inside again -> exit $?"; $B done a8 > /dev/null; $B close > /dev/null; $B ask a9 10 1; echo "row24 closed early -> refuse: exit $?"
(cd $T/w/own && exec $P -c 'while True: pass') & A=$!; (cd $T/w/other && exec $P -c 'while True: pass') & C=$!; S=$M; sleep 7; $B other seed 5; sleep 3; echo "row25 at the line own is paused, another role's is not: $(ps -o stat= -p $A) $(ps -o stat= -p $C)"
kill -KILL $A $C $M; wait 2>/dev/null
echo "--- two places"; export BUDGET_LIMIT=.02 BUDGET_RAISE="0 0 0"; rm -r $T/s; mkdir $T/s $T/one $T/two $T/three $T/two/sub $T/twox; export BUDGET_ROOT=$T/one:$T/two:$T/three/ BUDGET_PAUSE=$T/one:$T/two
$B meter & M=$!; sleep 2; J=(); for w in one two/sub three twox; do (cd $T/$w && exec $P -c 'while True: pass') & J+=($!); done; sleep 6
echo "row29 counted: one, two/sub, three; not twox: used $($B show | grep -o '"used": [0-9.]*' | cut -d' ' -f2) h, the three by the kernel $(python3 -c "print(round(sum(map(int, '$(ps -o cputimes= -p ${J[0]},${J[1]},${J[2]} | tr '\n' ' ')'.split()))/3600, 3))") h"
sleep 20; echo "row30 at the line one and two/sub are paused, three and twox go on: $(for j in ${J[@]}; do ps -o stat= -p $j | cut -c1; done | tr '\n' ' ')"
kill -KILL ${J[@]} $M; wait 2>/dev/null; rm -r $T/s; mkdir $T/s; export BUDGET_ROOT=$T/one; $B meter & M=$!; (cd $T/two && exec $P -c 'while True: pass') & A=$!; sleep 6; kill $M; wait $M 2>/dev/null; export BUDGET_ROOT=$T/one:$T/two; $B meter & M=$!; sleep 3; echo "row31 a place added while a job runs there: only what comes after counts: $($B show | grep -o '"used": [0-9.]*' | cut -d' ' -f2) h, the job in all $(python3 -c "print(round($(ps -o cputimes= -p $A)/3600, 4))") h"
export BUDGET_LIMIT=24; kill -KILL $A $M; wait 2>/dev/null; rm -r "$T"
