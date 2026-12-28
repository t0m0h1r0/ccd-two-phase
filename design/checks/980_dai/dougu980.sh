#!/bin/bash
# dougu980.sh STEPS OUT [run980.py の引数]：道具の走り。OUT の最後の名が走りの名（例 .../PS_l_24_1）で、台帳の名も同じにする。足しの無し（OUT/nashi/名）と有り（OUT/ari/名）を同じ歩まで流し、照らす。重い滴の波と B は GO980=<gowb980.sh の道>
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); n=$1; out=${2%/}; shift 2; name=$(basename "$out")
bash "${GO980:-$me/go980.sh}" "$out/nashi/$name" run --steps "$n" --nashi "$@" || exit $?
bash "${GO980:-$me/go980.sh}" "$out/ari/$name" run --steps "$n" "$@" || exit $?
"$PYTHON" "$me/dougu980.py" "$out/ari/$name" "$out/nashi/$name"
