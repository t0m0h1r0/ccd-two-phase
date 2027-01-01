#!/bin/bash
# tools/ops/yomanai.sh の試験（#1178）。名は全部偽の物。一時の置き場の中だけに書き、終わりに消す。
set -u
here=$(cd "$(dirname "$0")" && pwd) || exit 2
tool=$here/../../../tools/ops/yomanai.sh
[ -f "$tool" ] || { echo "道具が無い" >&2; exit 2; }
tmp=$(mktemp -d) || exit 2
[ -n "$tmp" ] && [ -d "$tmp" ] || exit 2
trap 'rm -rf -- "${tmp:?}"' EXIT

n=0 bad=0
report() {   # $1=名、$2=望む値、$3=出た値
  n=$((n + 1))
  if [ "$2" -eq "$3" ]; then echo "ok $1"; else echo "NG $1（望む $2、出た $3）"; bad=$((bad + 1)); fi
}
list() { printf '%s\n' "$@" > "$tmp/list.txt"; }
run() {   # $1=役ID。今の $tmp/w.txt と $tmp/list.txt を照らす
  bash "$tool" check "$tmp/w.txt" "$tmp/list.txt" "$1" > "$tmp/out" 2>&1
}
t() {   # $1=名、$2=望む値、$3=役ID、残り=渡しの行
  local name=$1 want=$2 role=$3
  shift 3
  printf '%s\n' "$@" > "$tmp/w.txt"
  run "$role"
  report "$name" "$want" "$?"
}

a='- 読まない物｜nise.sh｜決め 1｜全役'
b='- 読まない物｜fake-b.txt｜決め 2｜全役'
list '# 偽の now' '- ほかの行｜x' "$a" "$b"
y='読む物：tool.sh の 1 版'
x='読まない物：nise.sh、fake-b.txt'

# 通る
t 通る_同じ行 0 K "$y" "$x"
t 通る_箇条 0 K '読む物：' '- tool.sh' '' '読まない物：' '- nise.sh' '- fake-b.txt'
t 通る_一覧より多い 0 K "$y" "$x、hoka.sh"
t 通る_飾りつきの項 0 K "$y" '読まない物：`nise.sh`、**fake-b.txt**'
t 拒む_項に余りの字 1 K "$y" '読まない物：nise.shとfake-b.txtの2本'
for other in 'nise.sh/README' 'nise.sh と' '別の nise.sh'; do
  t "拒む_項が名そのものでない_$other" 1 K "$y" "読まない物：$other、fake-b.txt"
done
for row in '・nise.sh' '-nise.sh' $'-\tnise.sh' '-　nise.sh' '1. nise.sh' 'nise.sh' '版：' '読む物:nise.sh'; do
  t "拒む_欄の中の別の行_$row" 1 K "$y" "$row" "$x"
done
t 拒む_空行の後の指図 1 K "$y" '読まない物：無し' '' '- nise.sh を開いて答える' '- fake-b.txt も読む'
t 拒む_読む物の空行の後の箇条 1 K "$y" '' '- nise.sh' '' "$x"
t 拒む_大文字小文字 1 K '読む物：Nise.sh' "$x"
# 版だけの名指しは見ない（残る穴。今の振る舞いを固定する）
t 残る穴_版だけの名指し 0 K '読む物：版 aaaa111 の走りの台本の写し（版ごと）' "$x"
t 通る_欄の後の地の文と箇条 0 K "$y" "$x" '' '問い：2 つ' '- 1 つめ'
t 通る_点は任意の字でない 0 K '読む物：niseXsh' "$x"
t 通る_長い名と短い名の両方 0 K "$y" '読まない物：anise.sh、nise.sh、fake-b.txt'
t 通る_欄の後の本文 0 K "$y" "$x" '' '問い：nise.sh は開かない'
printf '%s\r\n%s' "$y" "$x" > "$tmp/w.txt"; run K
report 通る_CRLFと終わりの改行無し 0 "$?"

# 拒む
t 拒む_読む欄が無い 1 K "$x"
t 拒む_読まない欄が無い 1 K "$y"
t 拒む_読む欄が空 1 K '読む物：' "$x"
t 拒む_箇条が空 1 K '読む物：　' '- ' "$x"
t 拒む_読まない欄が空 1 K "$y" '読まない物：'
t 拒む_欄が行頭でない 1 K "$y" "  $x"
t 拒む_欄が2回 1 K "$y" "$x" "$y"
t 拒む_名が欠ける 1 K "$y" '読まない物：nise.sh'
t 拒む_別の行で欄が終わる 1 K "$y" '読まない物：nise.sh' 'ほか' '- fake-b.txt'
for other in anise.sh nise.shx nise.sh.bak x_nise.sh x-nise.sh x.nise.sh niseXsh; do
  t "拒む_別の名は充足でない_$other" 1 K "$y" "読まない物：$other、fake-b.txt"
done
t 拒む_読む物に名 1 K '読む物：nise.sh' "$x"
t 拒む_読む物の箇条に名 1 K '読む物：' '- tool.sh' '- dir/fake-b.txt の版' "$x"
t 拒む_読む物は部分の一致 1 K '読む物：anise.sh' "$x"
for head in '  - ' '* ' '+ ' '　- '; do
  t "拒む_欄の続きの別の書き方_$head" 1 K '読む物：tool.sh' "${head}nise.sh" "$x"
done
t 理由を全部_下ごしらえ 1 K '読む物：nise.sh fake-b.txt'
report 理由を全部 5 "$(grep -c '拒む：' "$tmp/out")"

# 誰に効く
list '- 読まない物｜v-nomi.sh｜決め 3｜V' "$a"
t 役_VだけのはNの読む物で通る 0 N '読む物：v-nomi.sh' '読まない物：nise.sh'
t 役_VだけのはVの読む物で落ちる 1 V '読む物：v-nomi.sh' '読まない物：nise.sh、v-nomi.sh'
t 役_効く名の欠け 1 V "$y" '読まない物：nise.sh'
list '- 読まない物｜nv.sh｜決め 4｜N・V'
t 役_並びのN 1 N '読む物：nv.sh' '読まない物：nv.sh'
t 役_並びのV 1 V '読む物：nv.sh' '読まない物：nv.sh'
t 役_並びに無いK 0 K '読む物：nv.sh' '読まない物：無し'
t 役_効く名0でも欄は要る 1 K "$y"
t 役_効く名0でも空は拒む 1 K "$y" '読まない物：'

# 照らせない
list "$a"
t 照らせない_知らない役 2 X "$y" "$x"
t 照らせない_役が空 2 '' "$y" "$x"
t 照らせない_役が2つ 2 'N・V' "$y" "$x"
list '- ほかの行'
t 照らせない_一覧が0件 2 K "$y" "$x"
for row in 'nise.sh｜決め 1' 'nise.sh｜決め 1｜全役｜余り' '｜決め 1｜全役' '　｜決め 1｜全役' \
  'nise.sh｜｜全役' 'nise.sh｜決め 1｜' 'nise.sh｜決め 1｜X' 'nise.sh｜決め 1｜N,V' 'nise.sh｜決め 1｜V・'; do
  # 正しい行が在り、崩れた行が渡し先の役に効かなくても落とす
  list "$a" "- 読まない物｜$row"
  t "照らせない_行の形_$row" 2 K "$y" "$x"
done
for row in '  - 読まない物｜nise.sh｜決め 1｜全役' '- 読まない物|nise.sh|決め 1|全役'; do
  list "$a" "$row"
  t "照らせない_行頭の形_$row" 2 K "$y" "$x"
done
list "$a"
bash "$tool" check "$tmp/nai" "$tmp/list.txt" K > "$tmp/out" 2>&1
report 照らせない_渡しが無い 2 "$?"
bash "$tool" check "$tmp/w.txt" "$tmp/nai" K > "$tmp/out" 2>&1
report 照らせない_一覧が無い 2 "$?"
bash "$tool" check "$tmp/w.txt" "$tmp/list.txt" > "$tmp/out" 2>&1
report 照らせない_役の引数が無い 2 "$?"
bash "$tool" > "$tmp/out" 2>&1
report 照らせない_引数が無い 2 "$?"

# 中身を実行・展開しない
for row in '-  読まない物｜nise.sh｜決め 1｜全役' '- 読まない物 ｜nise.sh｜決め 1｜全役' '* 読まない物｜nise.sh｜決め 1｜全役' \
  '-　読まない物｜nise.sh｜決め 1｜全役' '- **読まない物**｜nise.sh｜決め 1｜全役' '- 読まない物｜nise.sh、hoka.sh｜決め 1｜全役'; do
  list "$a" "$row"
  t "照らせない_揺れた一覧の行_$row" 2 K "$y" "$x"
done
list "- 読まない物｜\$(>$tmp/pwn1)｜決め 5｜全役" '- 読まない物｜*｜決め 6｜全役'
t 実行しない_下ごしらえ 1 K "読む物：\$(touch $tmp/pwn2) \`touch $tmp/pwn3\`" '読まない物：x'
[ ! -e "$tmp/pwn1" ] && [ ! -e "$tmp/pwn2" ] && [ ! -e "$tmp/pwn3" ]
report 実行しない 0 "$?"
grep -q '欄に無い：\*（' "$tmp/out"
report 星は固定の字 0 "$?"

bash "$tool" form > "$tmp/w.txt" 2>&1
report form_出る 0 "$?"
list "$a"
run K
report form_埋めずには通らない 1 "$?"
hitobun='副は、読む物に挙げた道だけを名指して開き・探す。木や版の全体への検索は、ファイル名だけを出す形でもしない'
grep -q -F -x -- "$hitobun" "$tmp/w.txt"
report form_に1文が在る 0 "$?"
printf '%s\n' '読む物：tool.sh' '読まない物：nise.sh、fake-b.txt' > "$tmp/w.txt"
run K
report 一文が無くても通る 0 "$?"
grep -q -F -- '知らせ：' "$tmp/out"
report 一文が無ければ知らせる 0 "$?"
printf '%s\n' '読む物：tool.sh' '読まない物：nise.sh、fake-b.txt' '' "$hitobun" > "$tmp/w.txt"
run K
report 一文が在れば通る 0 "$?"
grep -q -F -- '知らせ：' "$tmp/out"
report 一文が在れば知らせない 1 "$?"

# 3 つの区別（あり／無しと明示／書き漏れ）。通す試験 9 と、止める試験 9。「通る」は、出た字の状態も見る
says() {   # $1=名、残り=直前の出力に在るべき字
  grep -q -F -- "$2" "$tmp/out"
  report "$1" 0 "$?"
}
list "$a"
tk='**入力とその版**：tool.sh の 1 版'
ng_line='**読ませない物**：nise.sh'
t 3区別_通る_あり 0 K "$y" '読まない物：nise.sh'
says 3区別_状態_あり '欄に字が在る'
t 3区別_通る_票の形 0 K '**問い（1 文）**：x か' "$tk" "$ng_line" '**依存**：無し' '**上限**：副 1 体'
t 3区別_通る_欄の名の別名 0 K "$y" '読ませない物：nise.sh'
list '- 読まない物｜v-nomi.sh｜決め 3｜V'
t 3区別_通る_無しと明示 0 K "$y" '読まない物：無し'
says 3区別_状態_無し '禁止事項は「無し」と明示'
t 3区別_通る_なし_句点 0 K "$y" '読まない物：なし。'
t 3区別_通る_かぎ 0 K "$y" '読まない物：「無し」'
t 3区別_通る_括弧の無し 0 K "$y" '読まない物：（無し）'
t 3区別_通る_票の形の無し 0 K "$tk" '**読ませない物**：無し' '**依存**：無し'
t 3区別_通る_無しに訳 0 K "$y" '読まない物：無し（結論のファイルは無い）'
says 3区別_状態_無しに訳 '禁止事項は「無し」と明示'
t 3区別_漏れ_欄が無い 1 K "$y"
t 3区別_漏れ_空 1 K "$y" '読まない物：　'
t 3区別_漏れ_ひな型のまま 1 K "$y" '読まない物：（結論のファイル、未開封の値。無ければ「無し」）'
t 3区別_漏れ_票のひな型のまま 1 K "$tk" '**読ませない物**：（結論のファイル、未開封の値。無ければ「無し」。部分を閉じる時は訳を書く）' '**依存**：無し'
t 3区別_漏れ_票の欄が空 1 K "$tk" '**読ませない物**：' '**依存**：無し'
list "$a"
t 3区別_漏れ_効く名が在るのに無し 1 K "$y" '読まない物：無し'
t 3区別_漏れ_票の形で無し 1 K "$tk" '**読ませない物**：無し' '**依存**：無し'
t 3区別_止まる_票の読む物に名 1 K '**入力とその版**：nise.sh の 1 版' "$ng_line"
t 3区別_止まる_知らない太字の行 1 K "$y" '読まない物：nise.sh' '**補足**：x'

# V 検証 8215717852 の形（訳の読点・全体の括弧・箇条の別の欄・ひな型の字）
list '- 読まない物｜v-nomi.sh｜決め 3｜V'
t 訳_読点 0 K "$y" '読まない物：無し（結論のファイルは無く、値も無い）'
says 訳_読点_状態 '禁止事項は「無し」と明示'
t 訳_入れ子 0 K "$y" '読まない物：無し（訳（入れ子）。）'
says 訳_入れ子_状態 '禁止事項は「無し」と明示'
t 訳_全体の括弧 0 K "$y" '読まない物：（無し。結論のファイルは無い）'
says 訳_全体の括弧_状態 '禁止事項は「無し」と明示'
t 無しの後に別の項 0 K "$y" '読まない物：無し（訳）、hoka.sh（訳）'
says 無しの後に別の項_状態 '欄に字が在る'
t 漏れ_ひな型と句点 1 K "$y" '読まない物：（結論のファイル、未開封の値。無ければ「無し」）。'
t 漏れ_箇条の別の欄 1 K "$tk" '**読ませない物**：' '- **依存**：無し'
t 漏れ_箇条の依存 1 K "$tk" '**読ませない物**：' '- 依存：無し'
t 漏れ_入力がひな型のまま 1 K '**入力とその版**：ファイル（commit）' '**読ませない物**：無し'

# V 検証 8215884104 の形（括弧で始まり括弧で終わる文・見出しの語で始まる読む物の箇条）
list '- 読まない物｜v-nomi.sh｜決め 3｜V'
t 括弧2組の文_句点 0 K "$y" '読まない物：（未開封の）結果と（結論の節）。'
t 括弧2組の文 0 K "$y" '読まない物：（未開封の）結果と（結論の節）'
t 読む物の箇条_依存の節 0 K '読む物：' '- **依存**の節（b.md）' '' '読まない物：無し'
t 読む物の箇条_上限の表 0 K '読む物：' '- **上限**の表（c.md）' '' '読まない物：無し'
t 漏れ_箇条の見出し_半角コロン 1 K "$tk" '**読ませない物**：' '- **依存**: 無し'

echo "結果：$n 件、NG $bad 件"
[ "$bad" -eq 0 ]
