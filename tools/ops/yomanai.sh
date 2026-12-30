#!/bin/bash
# 副への渡しの「読まない物」の欄を照らす（#1178 案 3）。主が副を起こす前に自分で呼ぶ道具で、呼ばなければ何も止めない（門でも hook でもない）。
#   yomanai.sh form                              空の 2 欄を出す
#   yomanai.sh check 渡しのファイル 一覧のファイル 役ID   役ID は渡し先の役（P T N V K のどれか 1 つ）
# 符号：0 通る ／ 1 拒む（訳を全部出す） ／ 2 照らせない
# 使い方と残る穴は design/checks/1178_yomanai/README.md。
# 渡しと一覧の中身は、流さず、展開せず、固定の字として照らすだけ。何も書かない。
set -u -f
LC_ALL=C
shopt -u nocasematch

usage() { echo "usage: yomanai.sh form | check 渡しのファイル 一覧のファイル 役ID(P T N V K)" >&2; exit 2; }

if [ "$#" -eq 1 ] && [ "$1" = form ]; then
  printf '%s\n' '読む物：' '読まない物：'
  exit 0
fi
[ "$#" -eq 4 ] && [ "$1" = check ] || usage
watashi=$2 ichiran=$3 yaku=$4
case $yaku in
  P|T|N|V|K) ;;
  *) echo "yomanai: 照らせない：役ID は P T N V K のどれか 1 つ" >&2; exit 2 ;;
esac
[ -f "$watashi" ] && [ -r "$watashi" ] || { echo "yomanai: 照らせない：渡しのファイルが読めない" >&2; exit 2; }
[ -f "$ichiran" ] && [ -r "$ichiran" ] || { echo "yomanai: 照らせない：一覧のファイルが読めない" >&2; exit 2; }

bom=$'\xef\xbb\xbf'
trim() {   # 前後の空白（全角も）を落として REPLY に入れる
  local s=$1 before=
  while [ "$s" != "$before" ]; do
    before=$s
    s=${s#[[:space:]]}; s=${s%[[:space:]]}
    s=${s#"　"}; s=${s%"　"}
  done
  REPLY=$s
}

# 一覧：行頭が「- 読まない物｜」の行だけを読む
prefix='- 読まない物｜'
re_dare='^(全役|[PTNVK](・[PTNVK])*)$'
names=()   # この役に効く名
rows=0 broken=0 ln=0
while IFS= read -r line || [ -n "$line" ]; do
  ln=$((ln + 1))
  [ "$ln" -ne 1 ] || line=${line#"$bom"}
  line=${line%$'\r'}
  case $line in
    "$prefix"*) ;;
    *)
      # 一覧の行らしいのに形が違う物（字下げ、半角の |）は、黙って読み飛ばさない
      trim "$line"
      case $REPLY in
        "$prefix"*|"- 読まない物|"*) echo "yomanai: 照らせない：一覧の $ln 行目の行頭の形が違う" >&2; broken=1 ;;
      esac
      continue ;;
  esac
  rest=${line#"$prefix"}
  # 残りは「名｜番号｜誰」で、区切りはちょうど 2 つ
  if [[ $rest != *"｜"*"｜"* || $rest == *"｜"*"｜"*"｜"* ]]; then
    echo "yomanai: 照らせない：一覧の $ln 行目の欄の数が違う" >&2; broken=1; continue
  fi
  name=${rest%%"｜"*}
  rest=${rest#*"｜"}
  trim "${rest%%"｜"*}"; ban=$REPLY
  trim "${rest#*"｜"}"; dare=$REPLY
  trim "$name"; name=$REPLY
  name=${name#\`}; name=${name%\`}
  trim "$name"; name=$REPLY
  if [ -z "$name" ] || [ -z "$ban" ]; then
    echo "yomanai: 照らせない：一覧の $ln 行目の名か決めの番号が空" >&2; broken=1; continue
  fi
  if ! [[ $dare =~ $re_dare ]]; then
    echo "yomanai: 照らせない：一覧の $ln 行目の「誰に効く」が空か知らない字" >&2; broken=1; continue
  fi
  rows=$((rows + 1))
  if [[ $dare == 全役 || $dare == *"$yaku"* ]]; then names+=("$name"); fi
done < "$ichiran"
[ "$broken" -eq 0 ] || exit 2
[ "$rows" -gt 0 ] || { echo "yomanai: 照らせない：一覧に「$prefix」の行が無い" >&2; exit 2; }

# 渡し：欄は行頭の見出し。同じ行の後ろと、続く「- 」の行が中身。空でない別の行で終わる
n_yomu=0 n_yomanai=0 yomu='' yomanai='' cur='' ln=0 odd=''
add() {   # $1=今の欄に足す字
  case $cur in
    yomu) yomu+=$1$'\n' ;;
    yomanai) yomanai+=$1$'\n' ;;
  esac
}
while IFS= read -r line || [ -n "$line" ]; do
  ln=$((ln + 1))
  [ "$ln" -ne 1 ] || line=${line#"$bom"}
  line=${line%$'\r'}
  case $line in
    "読む物："*) n_yomu=$((n_yomu + 1)); cur=yomu; add "${line#"読む物："}" ;;
    "読まない物："*) n_yomanai=$((n_yomanai + 1)); cur=yomanai; add "${line#"読まない物："}" ;;
    "- "*) add "${line#"- "}" ;;
    [[:space:]]*|"　"*|"* "*|"+ "*)
      # 欄の続きに見える別の書き方は、中身を見ずに通さないで拒む
      trim "$line"
      if [ -n "$REPLY" ] && [ -n "$cur" ]; then odd+=" $ln"; fi ;;
    *) trim "$line"; [ -z "$REPLY" ] || cur='' ;;
  esac
done < "$watashi"

bad=0
ng() { echo "yomanai: 拒む：$*"; bad=1; }
field() {   # $1=欄の名、$2=在った回数、$3=中身
  if [ "$2" -eq 0 ]; then ng "「$1：」の欄が無い"; return; fi
  [ "$2" -eq 1 ] || ng "「$1：」の欄が $2 回在る（1 回だけ）"
  local s=${3//　/}
  [[ $s == *[![:space:]]* ]] || ng "「$1：」の欄が空"
}
field 読む物 "$n_yomu" "$yomu"
field 読まない物 "$n_yomanai" "$yomanai"
[ -z "$odd" ] || ng "欄の続きは「- 」で始まる行だけ（字下げ・「* 」の行が在る：行$odd）"

# $1 の中に $2 が、前後を英数字・_・-・. に続けずに在るか
has_name() {
  local rest=$1 name=$2 prev='' before after left right
  while [[ $rest == *"$name"* ]]; do
    before=${rest%%"$name"*}
    after=${rest#*"$name"}
    if [ -n "$before" ]; then left=${before: -1}; else left=$prev; fi
    right=${after:0:1}
    if [[ $left != [A-Za-z0-9_.-] && $right != [A-Za-z0-9_.-] ]]; then return 0; fi
    # 重なる出方も見るので、1 バイトだけ進める
    prev=${name:0:1}
    rest=${name:1}$after
  done
  return 1
}

for name in ${names[@]+"${names[@]}"}; do
  has_name "$yomanai" "$name" || ng "一覧の名が「読まない物」の欄に無い：$name"
  # 読む物の側は部分の一致で拒む（多く拒む向き）
  [[ $yomu != *"$name"* ]] || ng "一覧の名が「読む物」の欄に在る：$name"
done

[ "$bad" -eq 0 ] || exit 1
echo "yomanai: 通る（役 $yaku に効く名 ${#names[@]} 件。2 欄の字だけを見た）"
