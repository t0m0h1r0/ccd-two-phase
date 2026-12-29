#!/bin/bash
# 5 回目：a は丑を直した 735aee56、b は 4924c8c9 のまま。作った入力だけ。
# 使い方：REPO=このリポジトリの木 DAICHOU=台帳の入口 PY=仮想環境の python bash nagasu5.sh 台本.py コア時間
set -eu
: "${REPO:?}" "${DAICHOU:?}" "${PY:?}"
BA=$(cd "$(dirname "$0")" && pwd); w="$BA/_w5"
A=735aee5645de86449418cdfc830e1fa20d48006d; B=4924c8c9ff653d642957c1af33cd3b16510204aa; Y=f14db4ffaba82f4ad487ba5900d69b877bec9f41
k="$w/ki"
if [ ! -d "$k" ]; then
  mkdir -p "$k/tools/ops"
  git -C "$REPO" archive "$Y" crest/step design/checks/980_dai | tar -x -C "$k"
  git -C "$REPO" archive "$A" design/checks/980_wl_yomi_a | tar -x -C "$k"
  git -C "$REPO" archive "$B" design/checks/980_wl_yomi_b | tar -x -C "$k"
  cat > "$k/tools/ops/open_gate.py" <<'EOP'
"""偽の門（突き合わせだけ）。git を呼ばない"""
import os
def require_open(han, kumi, repo=None):
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calls.txt"), "a").write("NISE %s %s\n" % (han, kumi)); return "0" * 40
EOP
fi
git -C "$REPO" show ec57618c49f8af9b0fc9b3236569455dbcfa151c:design/checks/980_LINES_W_light_256.md > "$k/hyou.md"
cp "$BA"/{baai.py,baai2.sed,baai3.sed,baai4.sed,tasu2.py,tasu3.py,tasu4.py,tsukuru4.py,tsuki4_wl.py,hashi4_wl.py} "$w/"
[ -f "$BA/$1" ] && cp "$BA/$1" "$w/$1"
( cd "$w" && sed -f baai2.sed baai.py > baai2.py && sed -f baai3.sed baai2.py > baai3.py && sed -f baai4.sed baai3.py > baai4.py )
o=$(mktemp -d "$w/oki.XXXXXX")
export WL_KI="$k" WL_OKI="$o" WL_OUT="$w/${1%.py}.json"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v $((2 * 1048576))
cd "$w"
r=0; "$DAICHOU" run "V-wl2m-5-${1%.py}" "$2" 2 -- timeout 500 "$PY" -B "$w/$1" || r=$?
echo "終わりの符号 $r"; exit $r
