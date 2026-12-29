#!/bin/bash
# 波 W（軽い滴）の段 2 の読みの台本 a・b の突き合わせ。作った入力だけ。
# 2 回目（a c4594271、b 1cd7e71a。nagasu.sh と版と置き場だけが違う）
# 使い方：REPO=このリポジトリの木 DAICHOU=台帳の入口 PY=仮想環境の python bash nagasu.sh 台本.py コア時間
set -eu
: "${REPO:?}" "${DAICHOU:?}" "${PY:?}"
BA=$(cd "$(dirname "$0")" && pwd); w="$BA/_w2"
A=c4594271697ae7532e9aca0bab9ed1426a46bf3a; B=1cd7e71a9506424ac4c4cb741d46651956aba7ce; Y=f14db4ffaba82f4ad487ba5900d69b877bec9f41
OLD=e61b9d9853cb0fecd98ced3b7f447c25128b668e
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
# 段 1 の突き合わせの道具（4 回目）を写し、a の読む所だけ yomu_wla2 に差し替える
for f in baai.py baai2.sed baai3.sed baai4.sed tasu2.py tasu3.py tasu4.py tsukuru4.py tsuki4_wl.py; do git -C "$REPO" show "$OLD:design/checks/980_wl_tsuki/$f" > "$w/$f"; done
( cd "$w" && sed -f baai2.sed baai.py > baai2.py && sed -f baai3.sed baai2.py > baai3.py && sed -f baai4.sed baai3.py > baai4.py
  sed -e 's/^import tsukuru4 as K, yomu_wla as A, yomi as B$/import tsukuru4 as K, yomu_wla as A, yomu_wla2 as W, yomi as B/' \
      -e 's/return A\.hashiri(root, name), B\.load/return W.hashiri(root, name), B.load/' \
      -e 's/oa = A\.hantei({n: Q\[n\]\[0\] for n in NA}, 2, /oa = W.hantei({n: Q[n][0] for n in NA}, /' tsuki4_wl.py > kyuu.py
  sed -i 's/start0=None, log=True,/start0=None, log=True, y1=None, y1_diff={},/g' baai4.py
  test "$(grep -c 'W\.hashiri\|W\.hantei\|yomu_wla2 as W' kyuu.py)" = 3 )
export WL_KI="$k" WL_OUT="$w/${1%.py}.json"
o=$(mktemp -d "$w/oki.XXXXXX"); export WL_OKI="$o"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v $((2 * 1048576))
[ -f "$BA/$1" ] && cp "$BA/$1" "$w/$1"
cd "$w"
r=0; "$DAICHOU" run "V-wl2m-6-${1%.py}" "$2" 2 -- timeout 500 "$PY" -B "$w/$1" || r=$?
echo "終わりの符号 $r"; exit $r
