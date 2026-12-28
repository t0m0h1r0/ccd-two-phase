#!/bin/bash
# control of kurabe.py record on the trial outputs: same pair -> 0; a copy with one energy moved by 1e-9 -> 1.   kurabe_tameshi.sh NAME
me_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); o=$me_dir/_out/tameshi; n=$1; m=$o/moved/$n; rm -rf "${o:?}/moved"; mkdir -p "$o/moved"
cp -r "$o/plain/n1018_tameshi" "$m"
"$PY" "$me_dir/kurabe.py" record "$o/wrap/n1018_tameshi" "$o/plain/n1018_tameshi"; echo "same pair: exit $?"
"$PY" - "$m/log" <<'P'
import sys, json
L = [json.loads(l) for l in open(sys.argv[1])]; r = [q["rec"] for q in L if "rec" in q][3]; r["E"] *= 1 + 1e-9
open(sys.argv[1], "w").write("".join(json.dumps(q) + "\n" for q in L))
P
"$PY" "$me_dir/kurabe.py" record "$o/wrap/n1018_tameshi" "$m"; echo "moved: exit $?"
