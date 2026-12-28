#!/bin/bash
# dougu980.sh STEPS OUT：道具の走り。最後の引数 OUT の最後の名が走りの名（例 .../PS_l_24_1）で、台帳の名も同じにする。足しの有り（OUT/ari/名）と無し（OUT/nashi/名）を同じ歩まで続けて流し、照らす
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); n=$1; out=${2%/}; name=$(basename "$out")
bash "$me/go980.sh" "$out/nashi/$name" run --steps "$n" --nashi || exit $?
bash "$me/go980.sh" "$out/ari/$name" run --steps "$n" || exit $?
"$PYTHON" "$me/dougu980.py" "$out/ari/$name" "$out/nashi/$name"
