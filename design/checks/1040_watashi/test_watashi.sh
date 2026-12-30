#!/bin/bash
# tools/ops/watashi.sh の試験（#1040）。投稿も書く呼びも無い。使うのは一時の置き場の中の渡しの字だけで、終わりに消す。
# 流し方は同じ場所の README.md。
set -u
here=$(cd "$(dirname "$0")" && pwd) || exit 2
tool=$here/../../../tools/ops/watashi.sh
[ -f "$tool" ] || { echo "道具が無い" >&2; exit 2; }
tmp=$(mktemp -d) || exit 2
[ -n "$tmp" ] && [ -d "$tmp" ] || exit 2
trap 'rm -rf -- "$tmp"' EXIT

n=0 bad=0
report() {   # $1=名、$2=望む符号、$3=出た符号
  n=$((n + 1))
  if [ "$2" -eq "$3" ]; then echo "ok $1"; else echo "NG $1（望む $2、出た $3）"; bad=$((bad + 1)); fi
}
t() {   # $1=名、$2=望む符号、残り=渡しの行
  local name=$1 want=$2
  shift 2
  printf '%s\n' "$@" > "$tmp/w.txt"
  bash "$tool" check "$tmp/w.txt" > "$tmp/out" 2>&1
  report "$name" "$want" "$?"
}

g='流してよい：済み 8150000000'
c='上限：0.5 4'
l='台帳：v-terashi 0.1 1'
o='覆い：要る 偽の命令と偽の環境'

# 正しい渡しは通る
t 通る_全部 0 '問い：x' "$g" "$c" "$l" "$o"
t 通る_計算しない 0 '流してよい：まだ' '上限：無し' '台帳：計算しない' '覆い：要らない'
t 通る_上限ちょうど 0 '流してよい：要らない' "$c" '台帳：v-a 0.5 4' "$o"
t 通る_上限無し 0 "$g" '上限：無し' "$l" "$o"
printf '%s\n%s\n%s\n%s' "$g" "$c" "$l" "$o" > "$tmp/w.txt"
bash "$tool" check "$tmp/w.txt" > "$tmp/out" 2>&1
report 通る_終わりの改行無し 0 "$?"

# 票の失敗の形（渡しの字は作り直した物で、その時の字ではない）
t 失敗1_覆いの行が無い 3 "$g" "$c" "$l"
t 失敗2_台帳のコア時間が上限超え 3 "$g" "$c" '台帳：v-a 0.6 1' "$o"
t 失敗2_台帳のGBが上限超え 3 "$g" "$c" '台帳：v-a 0.1 8' "$o"
t 失敗3_流してよいの前 3 '流してよい：まだ' "$c" "$l" "$o"
t 失敗5_台帳の行が無い 3 "$g" "$c" '計算（重い物）はしない' "$o"

# 形の外れ
t 外れ_行頭でない 3 "$g" "$c" "  $l" "$o"
t 外れ_行が2回 3 "$g" "$c" "$l" '台帳：計算しない' "$o"
t 外れ_番号の無い済み 3 '流してよい：済み' "$c" "$l" "$o"
t 外れ_台帳の字が自由 3 "$g" "$c" '台帳：小さい' "$o"
t 外れ_覆いが空 3 "$g" "$c" "$l" '覆い：要る '
t 外れ_覆いの埋め残し 3 "$g" "$c" "$l" '覆い：要る 覆いの形>'
t 外れ_覆いの埋め残し2 3 "$g" "$c" "$l" '覆い：要る 覆いの形'
t 通る_覆いに山かっこ 0 "$g" "$c" "$l" "覆い：要る 本文は <<'EOF' で渡す"

bash "$tool" form > "$tmp/form.txt" 2>&1
report form_出る 0 "$?"
bash "$tool" check "$tmp/form.txt" > "$tmp/out" 2>&1
report form_埋めずには通らない 3 "$?"

bash "$tool" check "$tmp/nai" > "$tmp/out" 2>&1
report 使い方_ファイルが無い 2 "$?"
bash "$tool" > "$tmp/out" 2>&1
report 使い方_引数が無い 2 "$?"

# 渡しの字を出力に写さない
t 中身を出さない_下ごしらえ 3 "$g" "$c" '台帳：himitsu-no-ji' "$o"
grep -q himitsu "$tmp/out"
report 中身を出さない 1 "$?"

echo "結果：$n 件、NG $bad 件"
[ "$bad" -eq 0 ]
