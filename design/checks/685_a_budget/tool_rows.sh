#!/bin/bash
# known answers: a busy process with 2 threads' worth of work (2 children) must be counted by CPU, then paused at the line. Runs in its own directory with a small limit; touches only processes working in that directory.
set -u; P=$1; T=$(mktemp -d); H=$(cd "$(dirname "$0")" && pwd); export BUDGET_ROOT=$T/w BUDGET_DIR=$T/s BUDGET_LIMIT=.01 BUDGET_DT=1 BUDGET_MIN=5; mkdir $T/w $T/s; B="$P -I $H/budget.py"
$B ask x .001 1; echo "row1 no meter -> refuse: exit $?"
$B meter & M=$!; sleep 2
$B ask big .02 1; echo "row2 over the day -> refuse: exit $?"
$B ask mem .001 25; echo "row3 over the memory -> refuse: exit $?"
$B ask ok .004 1; echo "row4 fits -> exit $?"
$B ask ok2 .007 1; echo "row5 fits alone, not with the reservation -> refuse: exit $?"
$B done ok
(cd $T/w && exec $P -c 'while True: pass') & A=$!; (cd $T/w && exec $P -c 'while True: pass') & C=$!
sleep 8; $B show; echo "row6 kernel CPU of the two: $(ps -o cputimes= -p $A,$C | tr '\n' ' ') s; used should be their sum / 3600"
(cd $T/w && exec $P -c 'import time; time.sleep(60)') & S=$!; sleep 14; $B show; echo "row7 at .0098 h = 35 s total both must be paused: $(ps -o stat= -p $A,$C | tr '\n' ' '), the short tool not: $(ps -o stat= -p $S)"
$B ask after .0001 0; echo "row8 after the pause -> refuse: exit $?"
kill -KILL $A $C $S $M; wait 2>/dev/null; rm -r "$T"
