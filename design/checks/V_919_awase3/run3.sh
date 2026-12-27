#!/bin/bash
# everything of one yes of the ledger. run3.sh PYTHON TREE EMPTY_FOLDER ROOT_OF_THE_RUNS; one core, one thread; the runs are only read, never --open
# PYTHON: numpy 2.5.5, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0 (requirements/cpu.lock)
set -u; py=$1; export TREE=$2; S=$3; runs=$4; here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); [ -n "$S" ] && [ -d "$S" ] && [ -d "$runs" ] || exit 2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$S/tmp; ulimit -v 2000000; ulimit -t 850; mkdir "$S/tmp" "$S/work" "$S/tt"; R=$TREE/design/checks/145_teki_run/read145.py; B=$TREE/design/checks/145_teki_read2.py
mouths() { PYTHONPATH=$TREE/crest/step timeout 100 $py -B $R "$runs" > $S/real1_plain_$1.txt 2>&1; echo "first, no env.sh: $?"; (source $TREE/crest/step/env.sh theoremA 24 1; timeout 100 $py -B $R "$runs") > $S/real1_env_$1.txt 2>&1; echo "first, env.sh: $?"; timeout 100 $py -B $B "$runs" > $S/real2_$1.txt 2>&1; echo "second: $?"; }
mouths a
(source $TREE/crest/step/env.sh theoremA 24 1; timeout 850 $py -B "$here/fake3.py" "$S/work") > $S/fake.txt 2>&1; echo "fake: $?"
(source $TREE/crest/step/env.sh theoremA 24 1; timeout 200 $py -B "$here/../V_919_awase2/tools_all.py" "$S/tt") > $S/tables.txt 2>&1; echo "tables: $?"
timeout 200 $py -B $B --tools > $S/read2.txt 2>&1; echo "read2: $?"
mouths b
