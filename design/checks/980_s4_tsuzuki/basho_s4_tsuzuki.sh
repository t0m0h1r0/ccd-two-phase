# S 段 4 の「続き」の照らし（残り 3 本）。読むだけ。cd は版 518dbfa2 の 980_dai、O は置き場。
c=$(git rev-parse HEAD); t=$(git status --porcelain -- . ../../../crest/step | wc -l); w=0
h=$(sed -n '/^ "hyou": {/,/^ }/s/^  "SM": {"v": "\([0-9a-f]*\)".*/\1/p' kotei980.json)
echo "木 $c（替えた所 $t）｜hyou.SM ${h:-空}"
[ "$c" = 518dbfa25892275e9ebfa3f620d37662d68449bc ] && [ "$t" = 0 ] && [ -n "$h" ] || w=1
if grep -qF "\"commit\": \"$c\"" "$O/hajime.json" 2>/dev/null && grep -qE '"dan": 4[,}]' "$O/hajime.json"; then echo "始めの記録：同じ版・段 4"; else echo "始めの記録：違うか無い → 流さない"; w=1; fi
for n in S2_l_48_1 S2_h_48_1 S2_l_48_2; do
  if [ -f "$O/hon/$n/deguchi.json" ]; then echo "$n：出口の記録が在る"; else echo "$n：出口の記録が無い → 流さない"; w=1; fi
done
for n in S2_h_48_2 S2_l_48_3 S2_h_48_3; do
  if [ ! -e "$O/hon/$n" ]; then echo "$n：未着手"; else echo "$n：置き場が在る → 流さない"; w=1; fi
done
if [ ! -r "$O/namae.jsonl" ] || grep -a -q -E '"e": "(止まった|外れ)"' "$O/namae.jsonl" || [ -e "$O/TOMERU_S" ]; then echo "止まり・外れ・TOMERU_S が在るか、名の記録が読めない → 流さない"; w=1; else echo "名の記録に止まり・外れ無し、TOMERU_S 無し"; fi
if pgrep -f -- "s45980\.py $O " > /dev/null; then echo "この置き場の台本が走っている → 流さない"; w=1; else echo "この置き場の台本：走っていない"; fi
( exit $w )
