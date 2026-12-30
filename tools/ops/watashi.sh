#!/bin/bash
# 副への渡しの、流す条件の 4 行を照らす（#1040）。主が副を起こす前に自分で呼ぶ道具で、呼ばなければ何も止めない（門でも hook でもない）。
#   watashi.sh form        空の 4 行を出す（渡しに写して埋める）
#   watashi.sh check FILE  FILE（渡しの字）の 4 行を照らす。通る：符号 0。外れ：符号 3 と訳。使い方の誤り・読めない：符号 2
# 4 行は行頭に 1 回ずつ。値は次の形だけ（前後に字や空白を足さない）。
#   流してよい：まだ ｜ 済み <コメントの番号> ｜ 要らない
#   上限：無し ｜ <コア時間> <GB>                  （票の上限の字から写す）
#       「無し」は票に上限の字が無い時だけ。「要らない」は票に流す前の許し・覆いの条件が無い時だけ。台帳の数は、この渡しで申請する合計。
#   台帳：計算しない ｜ <名> <コア時間> <GB>       （ledger.sh run に渡す 3 つ）
#   覆い：要らない ｜ 要る <覆いの形>
# 外れにする組：「まだ」なのに台帳に数が在る。台帳の数が上限を超える。
# 見るのは字の形とこの 2 つの組だけ。票の字と合うか、番号のコメントが「流してよい」か、覆いが足りるか、副が守るかは見ない。
# FILE の中身は出さず、何も書かず、何も流さない（外の命令は awk と cat だけ）。
set -u
LC_ALL=C

usage() { echo "usage: watashi.sh form | check FILE" >&2; exit 2; }

if [ "$#" -eq 1 ] && [ "$1" = form ]; then
  cat <<'EOF'
流してよい：<まだ｜済み コメントの番号｜要らない>
上限：<無し｜コア時間 GB>
台帳：<計算しない｜名 コア時間 GB>
覆い：<要らない｜要る 覆いの形>
EOF
  exit 0
fi
[ "$#" -eq 2 ] && [ "$1" = check ] || usage
[ -f "$2" ] && [ -r "$2" ] || { echo "watashi: 渡しのファイルが読めない" >&2; exit 2; }

n_go=0 n_cap=0 n_led=0 n_cov=0
go='' cap='' led='' cov=''
while IFS= read -r line || [ -n "$line" ]; do
  case $line in
    "流してよい："*) n_go=$((n_go + 1)); go=${line#"流してよい："} ;;
    "上限："*) n_cap=$((n_cap + 1)); cap=${line#"上限："} ;;
    "台帳："*) n_led=$((n_led + 1)); led=${line#"台帳："} ;;
    "覆い："*) n_cov=$((n_cov + 1)); cov=${line#"覆い："} ;;
  esac
done < "$2"

bad=0
ng() { echo "watashi: 外れ：$*"; bad=1; }
once() {   # $1=行の名、$2=在った回数
  [ "$2" -eq 1 ] || ng "行頭の「$1：」の行が $2 回（1 回だけ要る）"
}
once 流してよい "$n_go"
once 上限 "$n_cap"
once 台帳 "$n_led"
once 覆い "$n_cov"

num='([0-9]+(\.[0-9]+)?|\.[0-9]+)'
re_go='^(まだ|要らない|済み [0-9]+)$'
re_cap="^(無し|$num $num)\$"
re_led="^(計算しない|[A-Za-z0-9_.-]+ $num $num)\$"

[ "$n_go" -ne 1 ] || [[ $go =~ $re_go ]] || ng "「流してよい：」の値の形が違う"
[ "$n_cap" -ne 1 ] || [[ $cap =~ $re_cap ]] || ng "「上限：」の値の形が違う"
[ "$n_led" -ne 1 ] || [[ $led =~ $re_led ]] || ng "「台帳：」の値の形が違う"
if [ "$n_cov" -eq 1 ]; then
  case $cov in
    要らない) ;;
    "要る "*[!\ ]*) [[ $cov != *覆いの形* && $cov != *'｜'* ]] || ng "「覆い：」に空の形の字が残っている" ;;
    *) ng "「覆い：」の値の形が違う" ;;
  esac
fi

# 組の照らしは、4 行の形が全部通った時だけ
if [ "$bad" -eq 0 ] && [ "$led" != 計算しない ]; then
  [ "$go" != まだ ] || ng "「流してよい」の前なのに、台帳に計算が在る"
  if [ "$cap" != 無し ]; then
    read -r cap_h cap_gb <<< "$cap"
    read -r _ led_h led_gb <<< "$led"
    awk -v a="$led_h" -v b="$cap_h" 'BEGIN { exit !(a + 0 <= b + 0) }' || ng "台帳のコア時間が上限を超える"
    awk -v a="$led_gb" -v b="$cap_gb" 'BEGIN { exit !(a + 0 <= b + 0) }' || ng "台帳の GB が上限を超える"
  fi
fi

[ "$bad" -eq 0 ] || exit 3
echo "watashi: 通る（4 行の形と組だけを見た）"
