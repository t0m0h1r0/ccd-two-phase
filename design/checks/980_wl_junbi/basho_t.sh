cd "$(dirname "$0")/.."; source _out/basho.sh; T=$PWD/_out/basho_t; rm -rf "$PWD/_out/basho_t"; h=$(sed -n '6s/.*"v": "\([0-9a-f]*\)".*/\1/p' kotei980.json); c=$(git rev-parse HEAD)
m() { O=$T/$1; mkdir -p "$O"; printf 'x\n15 rows, 0 bad\n' > "$O/nami.txt"; }; lg() { mkdir -p "$O/hon/$1"; printf '{"head": {"name": "%s", "hyou": "%s", "notes": {}, "ten": %s, "kn": true}}\n{"rec": 1}\n' "$1" "$2" "$3" > "$O/hon/$1/log"; }
t() { echo "-- $1"; basho; echo "符号 $?"; }
m kara; t 始め; m tsuzuki; echo "{\"commit\": \"$c\", \"naru\": \"1\"}" > "$O/hajime.json"; lg nise_1 $h 256; lg nise_2 $h 256; t 続き; lg nise_3 $h 64; t 点が違う; rm -r "$O/hon/nise_3"; lg nise_3 ${h/8/9} 256; t 表が違う; rm -r "$O/hon/nise_3"; echo '{"commit": "0"}' > "$O/hajime.json"; t 版が違う; m gomi; touch "$O/x"; t 空でない
