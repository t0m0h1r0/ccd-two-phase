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

# 聞き直し（偽の組と偽の断りの字だけ）
N=$T/nise.sh
cat > "$N" <<'EOF'
# 名 断る回数（断りの出力は <名>.de）
echo x >> "$1.kaisu"
if [ "$(wc -l < "$1.kaisu")" -le "$2" ]; then cat "$1.de"; exit 5; fi
echo "済み 1・外れ 0・流していない 0"
EOF
K='台帳が断った：gumi_a: NO (day would reach 1.5e+03 > 1200 core-hours)'
FUTSUU="$K
待ち：$K
始めない・続きが在る：$K
X へ 1 行（試し）：組 gumi_a｜止まった本 無し｜始まらない本 A・B
済み 3・外れ 0・流していない 2"
kyouwa() { echo "$1" > "$D/kyou"; export RETSU_KYOU_FILE="$D/kyou"; }
oku() { mkdir -p "$D/out_$1"; echo "$D/out_$1/hon" > "$D/$1.deba"; }
nise() { oku "$1"; printf '%s\n' "$3" > "$D/$1.de"; gyo "$1" 1 1 1 "" "${4-}" "bash '$N' $1 $2"; } # 名 断る回数 出力 依る名
kai() { [ "$(wc -l < "$D/$1.kaisu")" = "$2" ]; }
naiji() { ! grep -q -- "$1" "$D/retsu.log"; }
hiniti() { local i; for i in $(seq 100); do grep -qx "$2" "$D/$1.matsu" 2>/dev/null && return 0; sleep 0.2; done; return 1; }
ura() { bash "$R" "$D" >> "$D/retsu.log" 2>&1 < /dev/null & P=$!; }

ba hibi 60
kyouwa 2030-01-01
gyo z 1 1 1 "" "" 'sleep 1'
nise a 1 "$FUTSUU"
gyo b 1 1 1 'test -e ato.go' "" 'sleep 1'
gyo c 1 1 1 "" a 'grep -qx 0 a.owari'
ura
matsu "聞き直し待ち 名=a "
touch "$D/ato.go"
sleep 3
t "①前の行は起きる" aru "起こす z "
t "①同じ日は起きない" kai a 1
t "①後の行は待つ" nai "$D/b.pid"
t "①依る行は待つ" nai "$D/c.pid"
t "①依る行を止まりにしない" naiji "起こさない"
t "①待ちの日" grep -qx 2030-01-01 "$D/a.matsu"
kyouwa 2030-01-02
wait "$P"
t "①翌日に起きて済む" grep -qx 0 "$D/a.owari"
t "①起こしたのは 2 回" kai a 2
t "①後の行は聞き直しの後" mae "聞き直す a " "起こす b "
t "①依る行は済みの後" grep -qx 0 "$D/c.owari"
t "①待ちの記録は 1 度" ichi "聞き直し待ち 名=a "
t "①前の回を残す" grep -q "台帳が断った" "$D/a.log.kaime1"
t "①聞き直しの記録" grep -q "回数=1 断り=台帳が断った：gumi_a: NO (day would reach" "$D/a.kikinaoshi"

ba hoka 60
kyouwa 2030-01-01
nise p 9 '台帳が断った：gumi_p: NO (paused today)'
nise m 9 '台帳が断った：gumi_m: NO (memory would reach 30 > 24 GB)'
nise w 9 ''
nise x 9 "$K
台帳が断った：gumi_x: NO (paused today)"
hashiru
kyouwa 2030-01-02
hashiru
for n in p m w x; do
  t "②ほかの断りは起きない $n" kai "$n" 1
  t "②待ちにしない $n" nai "$D/$n.matsu"
done

ba tomatta 60
kyouwa 2030-01-01
nise k 9 "$K"
mkdir -p "$D/out_k/hon/hashiri1"
nise h 9 "$K
X へ 1 行（試し）：組 h｜止まった本 A｜始まらない本 無し"
nise s 9 "$K
本 A 外れ 1"
hashiru
kyouwa 2030-01-02
hashiru
nise j 9 "$K
済み 3・外れ 1・流していない 2"
hashiru
kyouwa 2030-01-03
hashiru
t "③締めの行の外れ 1 は起きない" kai j 1
for n in k h s; do
  t "③止まった走りの組は起きない $n" kai "$n" 1
  t "③待ちにしない $n" nai "$D/$n.matsu"
done

ba nidome 60
kyouwa 2030-01-01
nise a 9 "$K"
ura
matsu "聞き直し待ち 名=a "
kyouwa 2030-01-02
hiniti a 2030-01-02
sleep 3
t "④日が替わって 1 回だけ起きる" kai a 2
kill "$P"; wait "$P" 2>/dev/null
ura
sleep 3
t "④起こし直しても同じ日は起きない" kai a 2
t "④待ちの日は新しい回の日" grep -qx 2030-01-02 "$D/a.matsu"
kill "$P"; wait "$P" 2>/dev/null

ba kazudake 60
kyouwa 2030-01-01
echo "走りの頭（hyou・ten）：0 個" > "$D/a.src"
cp "$D/a.src" "$D/a.basho.mae.txt"
TERASHI="cat a.src" nise a 1 "$K"
ura
matsu "聞き直し待ち 名=a "
echo "走りの頭（hyou・ten）：3 個" > "$D/a.src"
kyouwa 2030-01-02
wait "$P"
t "⑤個の数だけ違えば起きる" kai a 2
t "⑤済む" grep -qx 0 "$D/a.owari"

ba jichigai 60
kyouwa 2030-01-01
echo "走りの頭（hyou・ten）：0 個 v1" > "$D/a.src"
cp "$D/a.src" "$D/a.basho.mae.txt"
TERASHI="cat a.src" nise a 1 "$K"
gyo b 1 1 1 "" a 'sleep 1'
ura
matsu "聞き直し待ち 名=a "
echo "走りの頭（hyou・ten）：3 個 v2" > "$D/a.src"
kyouwa 2030-01-02
wait "$P"
t "⑤ほかの字が違えば起きない" kai a 1
t "⑤理由" ichi "名=a 理由=mae と字が違う"
t "⑤依る行は起こさない" nai "$D/b.pid"

ba debanashi 60
kyouwa 2030-01-01
nise a 9 "$K"
rm "$D/a.deba"
nise e 9 "$K"
: > "$D/e.deba"
hashiru
kyouwa 2030-01-02
hashiru
t "⑥.deba が無ければ起きない" kai a 1
t "⑥.deba が空なら起きない" kai e 1
ba sonota 60
kyouwa 2030-01-01
nise r 9 "$K"
printf '%s\n' "$K" > "$D/r.de"
sed -i '$d' "$D/retsu.tsv"
gyo r 1 1 1 "" "" "echo x >> r.kaisu; cat r.de; exit 4"
nise q 9 "台帳が断った：gumi_q: NO (paused today)、$K"
nise u 9 "$K
名: NO (paused today)"
nise v 9 "$K
道具の走りで止まった（died）"
nise y 9 "$K"
echo "$D/out_y/hom" > "$D/y.deba"
hashiru
kyouwa 2030-01-02
hashiru
t "⑦符号が 5 でなければ起きない" kai r 1
t "⑦1 行に断り 2 つは起きない" kai q 1
t "⑦生の NO が在れば起きない" kai u 1
t "⑦died が在れば起きない" kai v 1
t "⑦.deba の打ち間違いは起きない" kai y 1

ba herudake 60
kyouwa 2030-01-01
echo "走りの頭（hyou・ten）：3 個" > "$D/a.src"
cp "$D/a.src" "$D/a.basho.mae.txt"
TERASHI="cat a.src" nise a 1 "$K"
ura
matsu "聞き直し待ち 名=a "
echo "走りの頭（hyou・ten）：2 個" > "$D/a.src"
kyouwa 2030-01-02
wait "$P"
t "⑧個の数が減れば起きない" kai a 1

ba fuda 60
kyouwa 2030-01-01
for n in b c a; do nise $n 1 "$K"; mkdir -p "$D/out_$n/hon/r1"; : > "$D/out_$n/hon/r1/deguchi.json"; done
echo '{"utc": "x", "e": "済み", "names": ["r1"]}' > "$D/out_a/namae_1.jsonl"
echo '{"utc": "x", "e": "走行中", "names": ["r1"]}' > "$D/out_b/namae_1.jsonl"
echo '{"utc": "x", "e": "止まった", "names": ["r1"]}
{"utc": "x", "e": "済み", "names": ["r1"]}' > "$D/out_c/namae_1.jsonl"
ura
matsu "聞き直し待ち 名=a "
kyouwa 2030-01-02
wait "$P"
t "⑨札が済みなら起きる" kai a 2
t "⑨札が済みでなければ起きない" kai b 1
t "⑨止まった札が在れば起きない" kai c 1

ba futatsu 60
kyouwa 2030-01-01
echo "v 始め" > "$D/a.src"
cp "$D/a.src" "$D/a.basho.mae.txt"
echo "v 続き" > "$D/a.basho.mae2.txt"
TERASHI="cat a.src" nise a 1 "$K"
ura
matsu "聞き直し待ち 名=a "
echo "v 続き" > "$D/a.src"
kyouwa 2030-01-02
wait "$P"
t "⑩聞き直しは続きの字でも起きる" kai a 2

ba hajime2 40
echo "v 始め" > "$D/a.basho.mae.txt"
echo "v 続き" > "$D/a.basho.mae2.txt"
TERASHI="echo v 続き" gyo a 1 1 1 "" "" "sleep 1"
hashiru
t "⑩始めの起動は続きの字では起きない" nai "$D/a.pid"

ba m4kata 60
kyouwa 2030-01-01
nise o 9 "段 3 本A 始めない メモリの待ち
$K"
nise s 9 "$K
本A 途中で止まった"
nise i 9 "$K
INVALID"
nise a 1 "段 3 本A 始めない $K
$K"
ura
matsu "聞き直し待ち 名=a "
kyouwa 2030-01-02
wait "$P"
t "⑪続きが在るの付かない日の線の断りは起きる" kai a 2
t "⑪続きが在るの付かないほかの断りは起きない" kai o 1
t "⑪途中で止まったは起きない" kai s 1
t "⑪INVALID は起きない" kai i 1

unset RETSU_KYOU_FILE

echo "結果：通る $ok 外れ $ng"
[ "$ng" = 0 ]
