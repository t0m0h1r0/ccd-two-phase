#!/bin/bash
# 波 W（軽い滴、256 点）の読みの台本 a・b の突き合わせ。作った入力だけ。
# 環境変数：REPO＝このリポジトリの木（2 本の版が在る）、DAICHOU＝台帳の入口、PY＝仮想環境の python、BA＝この置き場。
# 使い方：bash nagasu.sh 台本.py [台帳に渡すコア時間]
set -eu
: "${REPO:?}" "${DAICHOU:?}" "${PY:?}" "${BA:?}"
A=e1b233f4a7372c7d4f380abe3a2da11ae81e2752; B=163ea96f862d898832d36f6788a378e053c117f2; Y=f14db4ffaba82f4ad487ba5900d69b877bec9f41
k="$BA/ki3"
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
o=$(mktemp -d "$BA/oki.XXXXXX")
export WL_KI="$k" WL_OKI="$o" WL_OUT="$BA/${1%.py}.json"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v $((2 * 1048576))
cd "$BA"
r=0; "$DAICHOU" run V-wl-tsuki "${2:-.05}" 2 -- timeout 420 "$PY" -B "$BA/$1" || r=$?
echo "終わりの符号 $r。置き場 ${o##*/}"; exit $r
