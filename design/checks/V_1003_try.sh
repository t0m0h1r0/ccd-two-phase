#!/bin/bash
# 偽の台帳だけで、置き場の移し替えの順を追う。引数：$1=本体 budget.py（PR の版）、$2=python、$3=偽の置き場を作る先。
# 偽の /proc は空（実の処理は読まず、信号も送らない）。env -i で呼ぶ。
set -u
T=$(mktemp -d -p "$3" v1003.XXXXXX) || exit 2
mkdir "$T/body" "$T/w" "$T/proc" "$T/entry"
cp "$1" "$T/body/budget.py"
PY=$2
L() { local d=$1; shift; env -i BUDGET_DIR="$T/$d" BUDGET_ROOT="$T/w" BUDGET_PROC="$T/proc" BUDGET_LIMIT=24 BUDGET_RAISE="24 0 0" BUDGET_GB_RAISE="24 0 0" "$PY" -I -B "$T/body/budget.py" "$@"; }
stamp() {   # 偽の置き場の state.json に「今、計器が動いた」を書く（計器の代わり）
  "$PY" -I -B -c 'import json,sys,time; f=sys.argv[1]; d=json.load(open(f)); d["days"][time.strftime("%Y-%m-%d",time.gmtime())]["meter"]=time.time(); json.dump(d,open(f,"w"))' "$T/$1/state.json"; }
new() { mkdir "$T/$1" "$T/$2"; L "$1" show >/dev/null; stamp "$1"; }

echo "== A: 古い計器を止めた直後の ask -> state.json を写す -> run の終わりは元の置き場へ"
new a_old a_new
L a_old ask jobA 10 4
cp "$T/a_old/state.json" "$T/a_new/state.json"
L a_old done jobA >/dev/null
echo "old:"; L a_old show
echo "new:"; L a_new show
echo "== A2: 写した後の ask は、写し取った meter の時刻で通る（新しい計器は無い）"
L a_new ask jobB 1 1

echo "== B: 入口を替えた後、state.json を写す前の呼び出し"
new b_old b_new
L b_new other roleX 5 >/dev/null
echo "new before copy:"; L b_new show
cp "$T/b_old/state.json" "$T/b_new/state.json"
echo "new after copy:"; L b_new show

echo "== C: 写す前に失敗して戻し方を流す（新しい側は空の state.json）"
new c_old c_new
L c_old other roleX 7 >/dev/null
L c_new show >/dev/null
echo "old before rollback:"; L c_old show
cp "$T/c_new/state.json" "$T/c_old/state.json"
echo "old after rollback:"; L c_old show

echo "== D: 別名で書いて mv した入口は、直接には起こせるか"
printf '#!/bin/bash\necho ok\n' > "$T/entry/ledger.sh.new"
mv "$T/entry/ledger.sh.new" "$T/entry/ledger.sh"
"$T/entry/ledger.sh"
echo "exit=$?"
echo "made: $T"
