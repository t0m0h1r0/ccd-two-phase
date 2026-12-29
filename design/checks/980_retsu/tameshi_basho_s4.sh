#!/bin/bash
# basho_s4.sh の試し。偽の木と偽の置き場だけ。使い方：bash tameshi_basho_s4.sh <空のディレクトリ>
set -u
[ -d "${1-}" ] && [ -z "$(ls -A "$1")" ] || { echo "空のディレクトリを渡す"; exit 2; }
T=$(cd "$1" && pwd)
B=$(cd "$(dirname "$0")" && pwd)/basho_s4.sh
D=$T/ki/design/checks/980_dai
mkdir -p "$D" "$T/ki/crest/step"
printf '{\n "hyou": {\n  "SM": {"v": "0a1b"}\n }\n}\n' > "$D/kotei980.json"
g() { git -C "$T/ki" -c user.name=t -c user.email=t@invalid "$@" > /dev/null 2>&1; }
g init && g add -A && g commit -m t || { echo "偽の木が作れない"; exit 2; }
c=$(git -C "$T/ki" rev-parse HEAD)
ok=0 ng=0
t() { # 名 期待の符号 期待の 2 行目
  local out rc
  out=$(cd "$D" && O=$T/out bash "$B")
  rc=$?
  if [ "$rc" = "$2" ] && [ "$(sed -n 2p <<< "$out")" = "$3" ]; then echo "通る：$1"; ok=$((ok + 1)); else echo "外れ：$1（符号 $rc）"; ng=$((ng + 1)); fi
}
S="出力の場所：まだ無いか空 → 始める時"
Z="出力の場所：同じ段の続き（在る本は全部済み）"
N="出力の場所：空でない → 流さない"
hj() { printf '{"commit": "%s", "mita": "%s", "dan": %s, "utc": "x"}' "$1" "$2" "$3" > "$T/out/hajime.json"; }
atarashii() { rm -rf "$T/out"; mkdir "$T/out"; hj "$c" 8200730962 4; }
hon() { mkdir -p "$T/out/hon/$1"; : > "$T/out/hon/$1/deguchi.json"; echo "{\"utc\": \"x\", \"e\": \"$2\", \"names\": [\"$1\"]}" >> "$T/out/namae.jsonl"; }

t "置き場が無い" 0 "$S"
mkdir "$T/out"; t "空" 0 "$S"
atarashii; t "断られた後（本が無い）" 0 "$Z"
atarashii; : > "$T/out/gamen.txt"; : > "$T/out/deguchi.json"; : > "$T/out/deguchi.jsonl"; hon S2_l_48_1 済み; hon S2_h_48_1 済み; t "在る本が全部済み" 0 "$Z"
atarashii; hon S2_l_48_1 済み; rm "$T/out/hon/S2_l_48_1/deguchi.json"; t "途中の本" 1 "$N"
atarashii; hon S2_l_48_1 走行中; t "済みの札が無い" 1 "$N"
atarashii; hon S2_l_48_1 止まった; hon S2_l_48_1 済み; t "止まった札" 1 "$N"
atarashii; hon S2_l_48_1 済み; rm "$T/out/namae.jsonl"; t "名の記録が無い" 1 "$N"
atarashii; hj 0000 8200730962 4; t "違う commit" 1 "$N"
atarashii; hj "$c" 8200730962 5; t "違う段" 1 "$N"
atarashii; hj "$c" 1111111111 4; t "違う許しの番号" 1 "$N"
atarashii; printf '{"commit": "%s", "mi' "$c" > "$T/out/hajime.json"; t "壊れた hajime.json" 1 "$N"
atarashii; rm "$T/out/hajime.json"; : > "$T/out/gamen.txt"; t "hajime.json が無い" 1 "$N"
atarashii; : > "$T/out/TOMERU_S"; t "知らない物（TOMERU_S）" 1 "$N"
atarashii; hon S2_l_60_1 済み; t "知らない名の本" 1 "$N"
atarashii; : > "$T/out/hon"; t "hon がファイル" 1 "$N"
atarashii; echo x > "$D/kaeta"; t "木に替えが在る" 1 "$Z"; rm "$D/kaeta"

atarashii; hon S2_l_48_1 済み; echo '{"utc": "x", "e": "止まった", "names": ["S2_h_48_1"]}' >> "$T/out/namae.jsonl"; t "ディレクトリの無い止まった札" 1 "$N"
atarashii; hon S2_l_48_1 済み; echo '{"utc": "x", "e": "走行中", "names": ["S2_h_48_1"]}' >> "$T/out/namae.jsonl"; t "ディレクトリの無い走行中の名" 1 "$N"
atarashii; hon S2_l_48_1 走行中; hon S2_l_48_1 済み; t "走行中の後に済みは通る" 0 "$Z"
atarashii; printf '\nx' >> "$T/out/hajime.json"; t "hajime.json の後ろのごみ" 1 "$N"
tm() { local out rc; out=$(cd "$D" && O=$2 bash "$B"); rc=$?; if [ "$rc" = 1 ] && [ "$(sed -n 2p <<< "$out")" = "$N" ]; then echo "通る：$1"; ok=$((ok + 1)); else echo "外れ：$1（符号 $rc）"; ng=$((ng + 1)); fi; }
tm "置き場の道が空" ""
tm "置き場の道が相対" "out"
tm "置き場の親が無い" "$T/nai/out"
ln -s "$T/nai" "$T/kire"; tm "置き場が切れたリンク" "$T/kire"

sj() { echo "{\"utc\": \"x\", \"e\": \"$1\", \"names\": [\"S2_h_48_1\"]}" >> "$T/out/namae.jsonl"; }
atarashii; hon S2_l_48_1 済み; sj 走行中; sj 始めない; t "走行中から始めないへ戻した名は通る" 0 "$Z"
atarashii; hon S2_l_48_1 済み; sj 始めない; sj 走行中; t "最後が走行中の名" 1 "$N"
atarashii; hon S2_l_48_1 済み; sj 走行中; sj 止まった; sj 始めない; t "止まったが 1 度在る" 1 "$N"
atarashii; hon S2_l_48_1 済み; sj 走行中; sj 始めない; mkdir -p "$T/out/hon/S2_h_48_1"; t "始めないでも途中の置き場が在る" 1 "$N"

echo "結果：通る $ok 外れ $ng"
[ "$ng" = 0 ]
