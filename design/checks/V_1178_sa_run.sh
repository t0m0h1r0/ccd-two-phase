#!/bin/bash
# V_1178_sa の入力を作り、前の版と新しい版を同じ入力で流す。消す命令・外へ出る命令は無い。
#   V_1178_sa_run.sh 置き場     置き場に old/yomanai.sh new/yomanai.sh now.md task.md（共有の写しの票のひな型）を置き、in/ を作っておく
set -u
d=$1
[ -d "$d/in" ] || exit 2

H='<!-- 票のひな型。この票だけで、別の会話が同じ仕事を始められる。 -->'
NG='**読ませない物**：'
HINT='（結論のファイル、未開封の値。無ければ「無し」。部分を閉じるのは、結論を別のファイルに分けられない時だけで、訳・閉じた節の名・版・読んでよい行を書き、そこに結びの文が無いか主が先に見る。全体を出す命令と、閉じた行に掛かる検索を書かない）'
three='go980.sh、gowb980.sh、run_w_light_dougu.sh'

# tpl 読む欄（行のまとまり） 読ませない欄（行のまとまり）
tpl() {
  printf '%s\n' "$H" '**問い（1 文）**：x は成るか' '**効く物**：成果物 1' "$1" "$2" \
    '**依存**：無し' '**守る決まり**：CLAUDE.md の安全' '**合否の線**：無し' '**重さ**：中' \
    '**モデルと理由**：Sonnet' '**終わりの条件**：答え 1 つ' '**上限**：副 1 体' '' '---' \
    '<!-- 副の結果の頭に必ず：' '副：<ID>-<Issue 番号>-<仕事>' '-->' '## 結果（主が 3 行以内）' '結論：'
}
Y='**入力とその版**：design/a.md（abc1234）'
case_() { id=$1 role=$2; shift 2; printf '%s\n' "$@" > "$d/in/$id"; printf '%s %s\n' "$id" "$role" >> "$d/in/list"; }
tc() { case_ "$1" "$2" "$(tpl "$Y" "$NG$3")"; }   # ひな型で 読ませない物 の値だけ替える

: > "$d/in/list"
case_ P1 N '読む物：a.md の版 abc' '読まない物：無し'
case_ P2 N '読む物：a.md の版 abc' '読まない物：なし。'
tc P3 N '無し'
tc P4 T "$three"
tc P5 N '無し（結論のファイルは無い）'
tc P6 N '無し（結論のファイルは無く、値も無い）'
tc P7 N '無し。結論のファイルは無い'
tc P8 N '（無し）'
tc P9 N '（無し。結論のファイルは無い）'
case_ P10 T "$(tpl $'**入力とその版**：\n- design/a.md（abc1234）\n- design/b.md（abc1234）' $'**読ませない物**：\n- go980.sh\n- gowb980.sh\n- run_w_light_dougu.sh')"
tc P11 N 'design/a.md の 3 節（訳：結びの文が在る。版 abc1234。読んでよい行 1–20）'
tc P12 N '無し（結論は別（別の票）で、まだ無い。）'
case_ P13 N '**読む物**：a.md' '**読まない物**：無し'
case_ P14 N "$(tpl "$Y" $'**読ませない物**：無し\n  - 結論のファイルは無い')"

case_ S1 N "$(tpl "$Y" '')"
tc S2 N ''
tc S3 N '  　 '
tc S4 N "$HINT"
case_ S5 N "$(cat "$d/task.md")"
tc S6 N "$HINT。"
tc S7 N '(結論のファイル、未開封の値)'
i=0; for v in '-' '—' '未定' 'TBD' '？' '…'; do i=$((i+1)); tc "S8_$i" N "$v"; done
tc S9_1 N '無しではない'
tc S9_2 N 'なし崩しに読まない'
case_ S10 N "$Y" "$NG" '依存：無し'
case_ S11 N "$Y" "$NG" '**期限**：明日'
case_ S12 N "$Y" "$NG" '- **依存**：無し'
case_ S13 N "$Y" "$NG" '- 依存：無し'
case_ S14 N "$Y" "$NG無し" '**読まない物**：無し'
case_ S15 N "$Y" '**読ませない物**: 無し'
case_ S16 N "$Y" '**読ませない物** ：無し'
case_ S17 N "$Y" '## 読ませない物' '無し'
case_ S18 N "$Y" '**読ませない物（未開封）**：無し'
tc S19 T '無し'
case_ S20 N "$(tpl "$Y" $'**読ませない物**：（結論のファイル、未開封の値。\n- 無ければ「無し」）')"
tc S21 T 'go980.sh、gowb980.sh'
case_ S22 T '**入力とその版**：go980.sh（abc1234）' "$NG$three"
case_ S23 N "$Y" "$NG" '' '無し'

# 表の後に足した入力（新しい版の差分を読んだ後に作った探り。A で始める）
tc A1 N '無し、結論のファイルは無い'
tc A2 N '無し(訳)'
tc A3 N '無し （訳）'
tc A4 N '特になし'
tc A5 N 'ありません'
tc A6 N '**無し**（訳）'
tc A7 N "${HINT}無し"
tc A8 N "$HINT 無し"
tc A9 N '<!-- 無し -->'
case_ A10 N "$Y" "$NG" '**重さ**：中'
case_ A11 N "$Y" "$NG無し" '**守る決まり**：次の 2 つ' '- a' '' '- b を読む'
case_ A12 T "$Y" "$NG$three" '**依存**：無し' '- go980.sh を開いて答える'
case_ A13 N '**入力とその版**：' "$NG無し"
case_ A14 T "$Y" "$NG" '**依存**：無し' "- $three"
case_ A15 N "$Y" "$NG無し" '**依存**：無し' '読む物：go980.sh'
case_ A16 T "$Y" "$NG$three" '**守る決まり**：go980.sh を読んで従う'
case_ A17 N "$Y" $'- **読ませない物**：無し'
case_ A18 T '読む物：a.md' "読まない物：$three" '**依存**：無し' '  - go980.sh も見る'
tc A19 N '無し（訳）、ただし結論は開かない'
tc A20 N '無し。ただし a.md の結びは読まない'

case_ A21 N '**入力とその版**：ファイル（commit）' "$NG無し"
tc A22 T "$three、design/a.md の 3 節（訳）"
tc A23 T "$three。"
y='読む物：a.md'
case_ B1 N "$y" '読まない物：x' '**依存**：無し'
case_ B2 T "$y" "読まない物：$three" '**依存**：無し' '- go980.sh を開く'
case_ B3 N "$y" '読まない物：' '**依存**：無し'
case_ B4 N "$y" "読まない物：$HINT。"
case_ B5 N "$y" '読まない物：特になし'
case_ B6 N "$y" "読まない物：$HINT"
case_ B7 N "$y" '読まない物：（無し。訳）'

[ -z "${2:-}" ] || . "$2"

while read -r id role; do
  for v in old new; do
    out=$(cd "$d" && bash "$v/yomanai.sh" check "in/$id" now.md "$role" 2>&1); rc=$?
    printf '%s\t%s\t%s\t%s\t%s\n' "$id" "$role" "$v" "$rc" "${out//$'\n'/ / }"
  done
done < "$d/in/list"
