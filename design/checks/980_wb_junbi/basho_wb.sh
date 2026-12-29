cd "$(dirname "$0")/.."; eval "$(sed -n '/^basho() {/,/return $w; }$/p' WB_JOUKEN.md)"; T=$PWD/_out/basho_t; [ -e "$T" ] && exit 8; c=$(git rev-parse HEAD)
m() { O=$T/$k/$1; mkdir -p "$O"; printf 'x\n25 rows, 0 bad 秒 3\n4 rows, 0 bad\n' > "$O/tameshi.txt"; }; lg() { mkdir -p "$O/hon/$1"; printf '{"head": {"name": "%s", "hyou": "%s", "notes": {}, "ten": %s, "kn": true}}\n{"rec": 1}\n' "$1" "$2" "$3" > "$O/hon/$1/log"; }
t() { echo "-- $k：$1"; basho $k; echo "符号 $?"; }
for k in Wh B; do h=$(sed -n '/^ "hyou": {/,/^ }/s/^  "'$k'": {"v": "\([0-9a-f]*\)".*/\1/p' kotei_wb980.json); h2=$(sed -n '6s/.*"v": "\([0-9a-f]*\)".*/\1/p' kotei980.json)
m kara; t 始め; m tsuzuki; echo "{\"commit\": \"$c\", \"naru\": \"1\"}" > "$O/hajime.json"; lg nise_1 $h 256; lg nise_2 $h 256; t 続き; lg nise_3 $h 64; t 点が違う; rm -r "$O/hon/nise_3"; lg nise_3 $h2 256; t "表が違う（軽い滴の表）"; rm -r "$O/hon/nise_3"; echo '{"commit": "0"}' > "$O/hajime.json"; t 版が違う; m gomi; mkdir "$O/twb"; t "空でない（答えの例の記録が中に在る）"; done
