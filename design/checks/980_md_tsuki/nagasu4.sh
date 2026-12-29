#!/bin/bash
# bash nagasu4.sh  （環境変数：REPO＝このリポジトリの木、DAICHOU＝台帳の入口、PY＝仮想環境の python、BA＝この置き場）
set -eu
: "${REPO:?}" "${DAICHOU:?}" "${PY:?}" "${BA:?}"
t=$(mktemp -d "$BA/ki.XXXXXX"); mkdir -p "$t/ki/tools/ops" "$t/ki/design/checks/980_md_yomi_a" "$t/ki/design/checks/980_md_yomi_b"
g() { git -C "$REPO" show "$1"; }
g c153624d4bcca4c09d60d601818591e951837fe3:design/checks/980_md_yomi_a/yomi_md_a.py > "$t/ki/design/checks/980_md_yomi_a/yomi_md_a.py"
g 93a0cfd1f0ac32eb7ea525cfc2bb09ffff3978fe:design/checks/980_md_yomi_b/yomi_md_b.py > "$t/ki/design/checks/980_md_yomi_b/yomi_md_b.py"
g 36db540866356018064984311d51d96c7cb3451e:design/checks/980_dai/kotei980.json > "$t/kotei980.json"
g 5085c57baeff86bb292e09b184e67c7971ea7cf8:design/checks/980_LINES_M4_d.md > "$t/hyou.md"
cat > "$t/ki/tools/ops/open_gate.py" <<'EOP'
"""偽の門（突き合わせだけ）。git を呼ばない"""
import os
def require_open(han, kumi, repo=None):
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "calls.txt"), "a").write("NISE %s %s\n" % (han, kumi)); return "0" * 40
EOP
export TSUKI_KI="$t/ki" TSUKI_KOTEI="$t/kotei980.json" TSUKI_HYOU="$t/hyou.md" TSUKI_OKI="$t/oki" TSUKI_OUT="$BA/kekka4.json"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$BA"
"$DAICHOU" run V-d-tsuki "${H:-.08}" 1.5 -- "$PY" -I -B "$BA/tsuki_md2.py" V-d-tsuki
echo "$t"
