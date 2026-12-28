#!/bin/bash
# trial (N = 12, 6 steps, 1 thread): positive controls, plain run, wrapped run, bit comparison, tables.  tameshi.sh NAME   (run under one ledger reservation NAME; PY set)
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); name=$1; o=$here/_out/tameshi
rm -rf "${o:?}"; mkdir -p "$o/jiken" "$o/plain" "$o/wrap"
"$here/hashiru.sh" jiken 12 1 "$o/jiken/$name" && \
SECONDS=0 && "$here/hashiru.sh" plain 12 1 "$o/plain/$name" --t12 && echo "plain wall $SECONDS s" && \
SECONDS=0 && "$here/hashiru.sh" wrap 12 1 "$o/wrap/$name" --t12 && echo "wrap wall $SECONDS s" && \
"$PY" "$here/kurabe.py" bits "$o/plain/$name" "$o/wrap/$name" && "$PY" "$here/matome.py" "$o/wrap/$name"
