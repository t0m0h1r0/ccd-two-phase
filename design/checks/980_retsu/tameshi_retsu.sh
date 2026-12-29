#!/bin/bash
# retsu.sh の試し。偽の組（sleep と exit）だけ。使い方：bash tameshi_retsu.sh <空のディレクトリ>
set -u
[ -d "${1-}" ] && [ -z "$(ls -A "$1")" ] || { echo "空のディレクトリを渡す"; exit 2; }
T=$(cd "$1" && pwd)
R=$(cd "$(dirname "$0")" && pwd)/retsu.sh
echo "MemAvailable: 99999999 kB" > "$T/meminfo"
export RETSU_SHU=1 RETSU_MEMINFO="$T/meminfo"
ok=0 ng=0

t() { # 名 命令...
  local na=$1; shift
  if "$@" > /dev/null 2>&1; then echo "通る：$na"; ok=$((ok + 1)); else echo "外れ：$na"; ng=$((ng + 1)); fi
}
ba() { D=$T/$1; mkdir "$D"; : > "$D/retsu.tsv"; export RETSU_SHIMEKIRI="@$(($(date +%s) + $2))"; }
gyo() { # 名 j 最小 GB 前提 依る名 命令（照らしは TERASHI=）
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "${TERASHI-}" "$6" "$D" "$7" >> "$D/retsu.tsv"
}
hashiru() { bash "$R" "$D" >> "$D/retsu.log" 2>&1 < /dev/null; }
matsu() { local i; for i in $(seq 100); do grep -q -- "$1" "$D/retsu.log" 2>/dev/null && return 0; sleep 0.2; done; return 1; }
aru() { grep -q -- "$1" "$D/retsu.log"; }
nai() { [ ! -e "$1" ]; }
ichi() { [ "$(grep -c -- "$1" "$D/retsu.log")" = 1 ]; }
mae() { # 字1 が 字2 より前
  local a b
  a=$(grep -n -m1 -- "$1" "$D/retsu.log" | cut -d: -f1)
  b=$(grep -n -m1 -- "$2" "$D/retsu.log" | cut -d: -f1)
  [ -n "$a" ] && [ -n "$b" ] && [ "$a" -lt "$b" ]
}
saidai6() { # ログを順に足し引きして、本数の和が 6 を越えない
  awk '$2 == "起こす" { sub("J=", "", $4); j[$3] = $4; s += $4; if (s > m) m = s }
       $2 == "終わり" { s -= j[$3]; j[$3] = 0 }
       END { exit !(m > 0 && m <= 6) }' "$D/retsu.log"
}

ba honsu 40
gyo a 4 2 1 "" "" 'echo {J} > a.J; sleep 3'
gyo b 4 2 1 "" "" 'sleep 3'
gyo c 4 2 1 "" "" 'sleep 1'
hashiru
t "本数：a は J=4" aru "起こす a J=4 "
t "本数：b は空きの J=2" aru "起こす b J=2 "
t "本数：和が 6 以下" saidai6
t "本数：{J} が実の本数" grep -qx 4 "$D/a.J"
t "列が片づいて終わる" aru "終わる：列が片づいた"

ba gb 40
gyo a 4 1 15 "" "" 'sleep 3'
gyo b 4 1 15 "" "" 'sleep 3'
gyo c 1 1 1 "" "" 'sleep 1'
hashiru
t "GB：a は J=2" aru "起こす a J=2 "
t "GB：b は a の終わりの後" mae "終わり a " "起こす b "
t "GB：c は b を追い越さない" mae "起こす b " "起こす c "

ba tomari 10
gyo a 1 1 1 "" "" 'exit 4'
gyo b 1 1 1 "" a 'sleep 1'
gyo c 1 1 1 "" b 'sleep 1'
gyo e 1 1 1 "false" "" 'sleep 1'
gyo d 1 1 1 "true" "" 'sleep 1'
hashiru
t "止まり：a の符号 4" aru "終わり a 符号=4"
t "止まり：b は起こさない（1 度）" ichi "起こさない：依る名が止まり 名=b "
t "止まり：c も起こさない" aru "起こさない：依る名が止まり 名=c "
t "止まり：b の .pid が無い" nai "$D/b.pid"
t "止まり：c の .pid が無い" nai "$D/c.pid"
t "前提が外れた e は起きない" nai "$D/e.pid"
t "ほかの d は済む" grep -qx 0 "$D/d.owari"
t "前提の結果のファイル" test -e "$D/d.basho.txt"
t "打ち切りで終わる" aru "終わる：打ち切り"

ba soto 40
sleep 30 &
S=$!
printf '%s\t5\t1\n' "$S" > "$D/soto.tsv"
gyo a 3 1 1 "" "" 'sleep 5'
hashiru &
P=$!
matsu "起こす a "
bash "$R" "$D" > "$D/ni.log" 2>&1 < /dev/null
ni=$?
gyo b 1 1 1 "" "" 'sleep 1'
wait "$P"
t "外の PID：a は J=1" aru "起こす a J=1 "
t "2 本目は始まらない（符号 1）" test "$ni" = 1
t "2 本目の字" grep -q "始めない" "$D/ni.log"
t "後から足した b は a の後" mae "終わり a " "起こす b "
kill "$S"; wait "$S" 2>/dev/null

ba okoshinaoshi 40
true &
Z=$!
wait "$Z"
echo "$Z" > "$D/d.pid"
echo "1 1024" > "$D/d.j"
gyo d 1 1 1 "" "" 'sleep 1'
gyo e 1 1 1 "" d 'sleep 1'
gyo a 6 6 1 "" "" 'echo x >> a.kaisu; sleep 6'
gyo b 1 1 1 "" "" 'sleep 1'
bash "$R" "$D" >> "$D/retsu.log" 2>&1 < /dev/null &
P=$!
matsu "起こす a "
kill "$P"; wait "$P" 2>/dev/null
hashiru
t "起こし直し：a は 1 度だけ" ichi "起こす a "
t "起こし直し：a の命令は 1 回" test "$(wc -l < "$D/a.kaisu")" = 1
t "起こし直し：a を数え b は後" mae "終わり a " "起こす b "
t "死んで .owari の無い d は止まり" aru "終わり d 符号=なし"
t "d に依る e は起こさない" nai "$D/e.pid"

ba memori 4
echo "MemAvailable: 1000 kB" > "$D/meminfo"
gyo a 1 1 1 "" "" 'sleep 1'
RETSU_MEMINFO="$D/meminfo" hashiru
t "メモリが足りなければ起こさない" nai "$D/a.pid"

ba terashi 40
echo "v1" > "$D/onaji.basho.mae.txt"
echo "v1" > "$D/chigau.basho.mae.txt"
TERASHI="echo v2" gyo chigau 1 1 1 "" "" "sleep 1"
TERASHI="echo v1" gyo nashi 1 1 1 "" "" "sleep 1"
gyo ato 1 1 1 "" chigau "sleep 1"
TERASHI="echo v1" gyo onaji 1 1 1 "" "" "sleep 1"
hashiru
t "照らし：同じなら起きて済む" grep -qx 0 "$D/onaji.owari"
t "照らし：記録に SHA-256" grep -Eq "^ima_sha256=[0-9a-f]{64}$" "$D/onaji.kiroku.txt"
t "照らし：違えば起こさない" nai "$D/chigau.pid"
t "照らし：違う理由は 1 行" ichi "名=chigau 理由=mae と字が違う"
t "照らし：違う組に依る行も起こさない" nai "$D/ato.pid"
t "照らし：mae 無しは起こさない" nai "$D/nashi.pid"
t "照らし：mae 無しの理由" ichi "名=nashi 理由=mae が無い"

echo "結果：通る $ok 外れ $ng"
[ "$ng" = 0 ]
