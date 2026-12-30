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
      # 一覧の行らしいのに形が違う物（字下げ、空白、記号、半角の |）は、黙って読み飛ばさない
      s=${line// /}; s=${s//$'\t'/}; s=${s//"　"/}
      s=${s//\*/}; s=${s#-}; s=${s#+}; s=${s#"・"}; s=${s#"•"}
      case $s in
        "読まない物｜"*|"読まない物|"*) echo "yomanai: 照らせない：一覧の $ln 行目の行頭の形が違う" >&2; broken=1 ;;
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
  name=${name#\*\*}; name=${name%\*\*}
  name=${name#\`}; name=${name%\`}
  trim "$name"; name=$REPLY
  if [ -z "$name" ] || [ -z "$ban" ]; then
    echo "yomanai: 照らせない：一覧の $ln 行目の名か決めの番号が空" >&2; broken=1; continue
  fi
  if [[ $name == *[[:space:]]* || $name == *"　"* || $name == *"、"* || $name == *"，"* || $name == *,* ]]; then
    echo "yomanai: 照らせない：一覧の $ln 行目の名に空白か読点が在る（1 行に名は 1 つ）" >&2; broken=1; continue
  fi
  if ! [[ $dare =~ $re_dare ]]; then
    echo "yomanai: 照らせない：一覧の $ln 行目の「誰に効く」が空か知らない字" >&2; broken=1; continue
  fi
  rows=$((rows + 1))
  if [[ $dare == 全役 || $dare == *"$yaku"* ]]; then names+=("$name"); fi
done < "$ichiran"
[ "$broken" -eq 0 ] || exit 2
[ "$rows" -gt 0 ] || { echo "yomanai: 照らせない：一覧に「$prefix」の行が無い" >&2; exit 2; }

# 渡し：欄は行頭の見出し。同じ行の後ろと、すぐ続く「- 」の行が中身。欄は空行で終わる。
# 欄の中の「- 」でない行と、空行の後の最初の行が箇条・字下げに見える物は、中身を見ずに通さないで拒む
n_yomu=0 n_yomanai=0 yomu='' yomanai='' cur='' ln=0 odd='' after=0 head_bad=''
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
  # 票のひな型（task.md）の欄の名も読む：「入力とその版」＝読む物、「読ませない物」＝読まない物
  case $line in
    "読む物："*|"**読む物**："*|"**入力とその版**："*)
      n_yomu=$((n_yomu + 1)); cur=yomu; after=0; add "${line#*"："}"; continue ;;
    "読まない物："*|"読ませない物："*|"**読まない物**："*|"**読ませない物**："*)
      n_yomanai=$((n_yomanai + 1)); cur=yomanai; after=0; add "${line#*"："}"; continue ;;
    "**問い"*"**："*|"**効く物**："*|"**依存**："*|"**守る決まり**："*|"**合否の線**："*|"**重さ**："*|"**モデルと理由**："*|"**終わりの条件**："*|"**上限**："*)
      cur=''; after=0; continue ;;
  esac
  trim "$line"; t=$REPLY
  if [ -z "$t" ]; then
    if [ -n "$cur" ]; then cur=''; after=1; fi
    continue
  fi
  s=${t// /}; s=${s//"　"/}; s=${s//\*/}; s=${s//\#/}
  case $s in
    "読む物："*|"読む物:"*|"読まない物："*|"読まない物:"*) head_bad+=" $ln"; continue ;;
  esac
  if [ -n "$cur" ]; then
    case $line in "- "*) add "${line#"- "}" ;; *) odd+=" $ln" ;; esac
  elif [ "$after" -eq 1 ]; then
    case $line in
      [[:space:]0-9]*|"　"*|-*|\**|+*|"・"*|"•"*) odd+=" $ln" ;;
      *) after=0 ;;
    esac
  fi
done < "$watashi"

bad=0
ng() { echo "yomanai: 拒む：$*"; bad=1; }
field() {   # $1=欄の名、$2=在った回数、$3=中身
  if [ "$2" -eq 0 ]; then ng "「$1：」の欄が無い"; return; fi
  [ "$2" -eq 1 ] || ng "「$1：」の欄が $2 回在る（1 回だけ）"
  local s=${3//　/}
  [[ $s == *[![:space:]]* ]] || ng "「$1：」の欄が空（書き漏れ。禁止事項が無ければ「無し」と書く）"
}
field 読む物 "$n_yomu" "$yomu"
field 読まない物 "$n_yomanai" "$yomanai"
[ -z "$odd" ] || ng "欄の続きは「- 」で始まる行だけで、欄の後は空行と地の文で区切る（行$odd）"
[ -z "$head_bad" ] || ng "欄の見出しに似て形の違う行が在る（行頭の「読む物：」「読まない物：」だけ：行$head_bad）"

# 「読まない物」の側：読点で分けた 1 項が、名そのものである時だけ「在る」
items=${yomanai//"、"/$'\n'}; items=${items//"，"/$'\n'}; items=${items//,/$'\n'}
listed=()
while IFS= read -r item; do
  trim "$item"; item=$REPLY
  item=${item#\*\*}; item=${item%\*\*}
  item=${item#\`}; item=${item%\`}
  trim "$item"
  [ -z "$REPLY" ] || listed+=("$REPLY")
done <<< "$items"

# 3 つを分ける：禁止事項あり／「無し」と明示／書き漏れ（欄が無い・空・ひな型の括弧書きのまま）
nashi=0
if [ "${#listed[@]}" -eq 1 ]; then
  s=${listed[0]%"。"}; s=${s#"（"}; s=${s%"）"}; s=${s#"「"}; s=${s%"」"}
  case $s in "無し"|"なし"|"無し（"*|"なし（"*) nashi=1 ;; esac
fi
trim "$yomanai"
[[ $nashi -eq 1 || $REPLY != "（"*"）" ]] || ng "「読まない物：」の欄が括弧書きだけ（ひな型のままは書き漏れ）"

for name in ${names[@]+"${names[@]}"}; do
  found=0
  for item in ${listed[@]+"${listed[@]}"}; do
    [ "$item" != "$name" ] || found=1
  done
  [ "$found" -eq 1 ] || ng "一覧の名が「読まない物」の欄に無い：$name（読点で分けて、名だけを書く）"
  # 読む物の側は、大文字と小文字を区けない部分の一致で拒む（多く拒む向き）
  lower=${name,,}
  [[ ${yomu,,} != *"$lower"* ]] || ng "一覧の名が「読む物」の欄に在る：$name"
done

[ "$bad" -eq 0 ] || exit 1
if [ "$nashi" -eq 1 ]; then jotai='禁止事項は「無し」と明示'; else jotai='禁止事項あり'; fi
echo "yomanai: 通る（役 $yaku に効く名 ${#names[@]} 件。$jotai。2 欄の字だけを見た）"
