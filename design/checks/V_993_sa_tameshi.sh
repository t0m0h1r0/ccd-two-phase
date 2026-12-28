#!/bin/bash
# PR #993 の入口 ledger.sh だけを、偽の本体・偽の Python・偽の設定で試す（本物の台帳・設定・budget.py は使わない）。
#   env -i PATH=/usr/bin:/bin bash V_993_sa_tameshi.sh 入口の元 新しい空の置き場（絶対の道）
set -u
src=$1; T=$2
[[ "$T" == /* ]] && [ ! -e "$T" ] || { echo "置き場は、まだ無い絶対の道にする"; exit 9; }
mkdir -p "$T/bin" "$T/dir" "$T/root1" "$T/root2" "$T/other" "$T/evil" "$T/empty" || exit 9
ln -s "$T/root1" "$T/link"
# 入口の写し：注釈を除き、設定の固定の道だけを偽の道に替える
sed -e '/^#[^!]/d' -e "s|^conf=.*|conf=$T/fake.conf|" "$src" > "$T/bin/ledger.sh"
echo 'raise SystemExit("FAKE BODY")' > "$T/bin/budget.py"
printf '%s\n' '#!/bin/bash' 'echo "FAKE-PYTHON args: ${*##*/}"' '/usr/bin/env | /usr/bin/grep ^BUDGET_ | /usr/bin/sort' > "$T/fakepy"
chmod +x "$T/bin/ledger.sh" "$T/fakepy"
# 本物に届かない事を先に確かめる。だめなら何も流さない
echo "== 写しと元の違い（注釈を除く）"
diff <(sed '/^#[^!]/d' "$src") "$T/bin/ledger.sh" | sed "s|$T|T|g"
[ "$(grep -c "^conf=$T/fake.conf\$" "$T/bin/ledger.sh")" = 1 ] || { echo "置き換えが効いていない"; exit 9; }
if grep -nE '(^|[^A-Za-z0-9_.])/(opt|root|home|tmp|mnt|srv|data)' <(sed "s|$T|T|g" "$T/bin/ledger.sh"); then echo "本物の道が残っている"; exit 9; fi
echo "== 偽物だけを指す事を確かめた"

good() { printf '%s\n' "BUDGET_DIR=$T/dir" "BUDGET_ROOT=$T/root1:$T/root2" "BUDGET_PAUSE=$T/root1" "BUDGET_PYTHON=$T/fakepy" > "$T/fake.conf"; }
t() {   # $1=場合の名、残り=呼ぶ側の環境変数
  local n=$1 out rc; shift
  out=$(cd "$T/empty" && env -i PATH=/usr/bin:/bin "$@" "$T/bin/ledger.sh" ask N 1 1 2>&1); rc=$?
  printf -- '-- %s: exit %s\n%s\n' "$n" "$rc" "$out" | sed "s|$T|T|g"
}
with() { good; sed -i "/^$1=/d" "$T/fake.conf"; echo "$1=$2" >> "$T/fake.conf"; }

t "設定が無い"
mkdir "$T/fake.conf"; t "設定がディレクトリ"; rmdir "$T/fake.conf"
: > "$T/fake.conf"; t "設定が空"
good; t "正しい設定"
for k in BUDGET_DIR BUDGET_ROOT BUDGET_PAUSE BUDGET_PYTHON; do good; sed -i "/^$k=/d" "$T/fake.conf"; t "$k が欠けた設定（呼ぶ側は入れている）" "$k=$T/other"; done
good; echo 'if (' >> "$T/fake.conf"; t "文法の壊れた設定"
good; sed -i 's/$/\r/' "$T/fake.conf"; t "行末が CRLF の設定"
with BUDGET_ROOT "$T/root1 $T/root2"; t "ROOT を空白で区切った設定"
good; t "呼ぶ側が BUDGET_* を全部入れる" BUDGET_DIR="$T/other" BUDGET_ROOT="$T/other" BUDGET_PAUSE="$T/other" BUDGET_PYTHON=/bin/true BUDGET_LIMIT=999 "BUDGET_RAISE=999 0 9999999999" "BUDGET_GB_RAISE=999 0 9999999999" BUDGET_PROC=/nonexistent BUDGET_DT=1 BUDGET_MIN=1 BUDGET_LOOSE=stop
with BUDGET_ROOT other; t "ROOT が相対"
with BUDGET_ROOT "$T/nai"; t "ROOT が無い道"
with BUDGET_ROOT "$T/link"; t "ROOT がリンク"
with BUDGET_ROOT "$T/root1:$T/nai"; t "ROOT の 2 つ目が無い道"
with BUDGET_ROOT "$T/root1::$T/root2"; t "ROOT に空の部分"
with BUDGET_ROOT ":"; t "ROOT が : だけ"
with BUDGET_ROOT "/"; t "ROOT が /"
with BUDGET_PAUSE "$T/link"; t "PAUSE がリンク"
with BUDGET_DIR "$T/dir:$T/other"; t "DIR が 2 つ"
with BUDGET_DIR "$T/fakepy"; t "DIR がファイル"
with BUDGET_DIR "$T/dir/"; t "DIR の末尾に /"
with BUDGET_PYTHON "$T/nai"; t "PYTHON が無い道"
with BUDGET_PYTHON true; t "PYTHON が名前だけ（true）"
printf '%s\n' '#!/bin/bash' 'echo "CALLER-PATH-PYTHON"' > "$T/evil/python3"; chmod +x "$T/evil/python3"
with BUDGET_PYTHON python3; t "PYTHON が名前だけで、呼ぶ側の PATH に別の python3" PATH="$T/evil:/usr/bin:/bin"
good; echo 'export BUDGET_LIMIT=999' >> "$T/fake.conf"; t "設定が export で枠を替える"
good; echo 'BUDGET_LOOSE=stop' >> "$T/fake.conf"; t "設定に LOOSE（export なし）"
good; t "PATH に道具が無い" PATH="$T/empty"
printf '%s\n' "BUDGET_DIR=$T/other" "BUDGET_ROOT=$T/other" "BUDGET_PAUSE=$T/other" "BUDGET_PYTHON=$T/fakepy" > "$T/evil/other.conf"
echo "readonly conf=$T/evil/other.conf" > "$T/evil/benv"
good; t "BASH_ENV で設定の道を固定" BASH_ENV="$T/evil/benv"
echo "== 終わり"
