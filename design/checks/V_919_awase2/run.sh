#!/bin/bash
# everything of one yes of the ledger. run.sh PYTHON TREE SCRATCH ROOT_OF_THE_RUNS [stages]; one core, one thread; the runs are only read, never --open
set -u; py=$1; export TREE=$2; S=$3; runs=$4; what=${5:-"fake real tables starts read2 runner"}; here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# PYTHON: numpy 2.5.5, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0 (requirements/cpu.lock); SCRATCH: an empty folder
[ -n "$S" ] && [ -d "$S" ] && [ -d "$runs" ] || exit 2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$S/tmp; ulimit -v 2000000; ulimit -t 1100; mkdir -p "$S/tmp" "$S/out"; o=$S/out; R=$TREE/design/checks/145_teki_run/read145.py
for w in $what; do t=$SECONDS; case $w in
fake) mkdir "$S/work" && timeout 1100 $py -B "$here/fake2.py" "$S/work" > $o/fake.txt 2>&1; c=$?;;
real) PYTHONPATH=$TREE/crest/step timeout 200 $py -B $R "$runs" > $o/real1.txt 2>&1; c=$?; timeout 200 $py -B $TREE/design/checks/145_teki_read2.py "$runs" > $o/real2.txt 2>&1; c="$c $?"; timeout 200 $py -B "$here/kagi.py" "$runs" > $o/kagi.txt 2>&1; c="$c $?";;
tables) mkdir "$S/tt" && PYTHONPATH=$TREE/crest/step timeout 500 $py -B "$here/tools_all.py" "$S/tt" > $o/tables.txt 2>&1; c=$?;;
starts) PYTHONPATH=$TREE/crest/step timeout 120 $py -B $TREE/design/checks/145_teki_run/tools145.py --starts > $o/starts.txt 2>&1; c=$?;;
read2) timeout 240 $py -B $TREE/design/checks/145_teki_read2.py --tools > $o/read2.txt 2>&1; c=$?;;
runner) mkdir "$S/rr" && (cd $TREE && env -i PATH=/usr/bin:/bin HOME=$S LANG=C.UTF-8 PYTHON=$py PYTHONDONTWRITEBYTECODE=1 timeout 240 bash design/checks/145_teki_run/go145.sh "$S/rr/S1_24" runner) > $o/runner.txt 2>&1; c=$?;;
esac; echo "$w: end $c, $((SECONDS - t)) s"; done
