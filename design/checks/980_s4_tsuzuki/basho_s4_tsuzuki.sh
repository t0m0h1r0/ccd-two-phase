# S 段 4 の「続き」の照らし。読むだけ。cd は版 518dbfa2 の 980_dai、O は置き場。
# NOKORI＝まだ始まっていない本の名（空白で区切る。無ければ残り 3 本）。6 本の内の NOKORI でない本は、出口の記録が在って最大メモリが 8 GB 以下。
NOKORI=${NOKORI:-S2_h_48_2 S2_l_48_3 S2_h_48_3}
c=$(git rev-parse HEAD); t=$(git status --porcelain -- . ../../../crest/step | wc -l); w=0
h=$(sed -n '/^ "hyou": {/,/^ }/s/^  "SM": {"v": "\([0-9a-f]*\)".*/\1/p' kotei980.json)
echo "木 $c（替えた所 $t）｜hyou.SM ${h:-空}"
[ "$c" = 518dbfa25892275e9ebfa3f620d37662d68449bc ] && [ "$t" = 0 ] && [ -n "$h" ] || w=1
if grep -qF "\"commit\": \"$c\"" "$O/hajime.json" 2>/dev/null && grep -qE '"dan": 4[,}]' "$O/hajime.json"; then echo "始めの記録：同じ版・段 4"; else echo "始めの記録：違うか無い → 流さない"; w=1; fi
kazu=0
for n in S2_l_48_1 S2_h_48_1 S2_l_48_2 S2_h_48_2 S2_l_48_3 S2_h_48_3; do
  case " $NOKORI " in
    *" $n "*)
      kazu=$((kazu + 1))
      if [ ! -e "$O/hon/$n" ]; then echo "$n：未着手"; else echo "$n：置き場が在る → 流さない"; w=1; fi ;;
    *)
      g=$(sed -nE 's/^ *"GB": ([0-9]+(\.[0-9]+)?),?$/\1/p' "$O/hon/$n/deguchi.json" 2>/dev/null)
      if [ -n "$g" ] && awk -v g="$g" 'BEGIN { exit !(g > 0 && g <= 8) }'; then echo "$n：出口の記録が在り、最大メモリ 8 GB 以下"
      else echo "$n：出口の記録が無いか、最大メモリが 8 GB 以下と読めない → 流さない"; w=1; fi ;;
  esac
done
set -- $NOKORI
if [ "$kazu" != "$#" ] || [ "$kazu" = 0 ]; then echo "NOKORI の名が 6 本の名でない → 流さない"; w=1; fi
if [ ! -r "$O/namae.jsonl" ] || grep -a -q -E '"e": "(止まった|外れ)"' "$O/namae.jsonl" || [ -e "$O/TOMERU_S" ]; then echo "止まり・外れ・TOMERU_S が在るか、名の記録が読めない → 流さない"; w=1; else echo "名の記録に止まり・外れ無し、TOMERU_S 無し"; fi
if pgrep -f -- "s45980\.py $O " > /dev/null; then echo "この置き場の台本が走っている → 流さない"; w=1; else echo "この置き場の台本：走っていない"; fi
( exit $w )
