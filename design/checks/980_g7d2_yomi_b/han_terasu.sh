#!/bin/bash
# bash han_terasu.sh OUT（空の置き場）：Y の crest と 980_dai を取り出し、環境を env.sh と kotei980.py で作って han_terasu.py を流す。走りは流さない。台帳を通して呼ぶ
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); out=$1; py=${PYTHON:?set PYTHON}
Y=1ac5b3661cbaa6545c041132f07030537a9f6276
mkdir -p "$out" && [ -z "$(ls -A "$out")" ] && out=$(cd "$out" && pwd) && git -C "$me/../../.." archive --format=tar "$Y" -- crest design/checks/980_dai > "$out/y.tar" && tar -xf "$out/y.tar" -C "$out" || exit 2
e=$("$py" -B "$out/design/checks/980_dai/kotei980.py" --env P0_l_24_1) || exit 3
source "$out/crest/step/env.sh" theoremA 24 1 && export PYTHONPATH=$out/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e || exit 4
exec "$py" -B "$me/han_terasu.py" "$out"
