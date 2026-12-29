# S 段 4 の出力の場所の照らし（始める時と、同じ段の続き）。読むだけ（値は開かない：hajime.json・名の記録・済みの印の在るかだけ）。cd は 980_dai、O は置き場。
# 符号 0：置き場がまだ無いか空（始める時）／hajime.json の commit・段・許しの番号が今と同じで、在る本が全部済み（続き）。ほかは 1。
M=8200730962 # 列の S4 の行の --mita と同じ番号
c=$(git rev-parse HEAD); w=0
if s=$(git --no-optional-locks status --porcelain -- . ../../../crest/step); then t=0; [ -z "$s" ] || t=$(wc -l <<< "$s"); else t=不明; fi
h=$(sed -n '/^ "hyou": {/,/^ }/s/^  "SM": {"v": "\([0-9a-f]*\)".*/\1/p' kotei980.json)
echo "木 $c（替えた所 $t）｜hyou.SM ${h:-空}"
[ "$t" = 0 ] && [ -n "$h" ] || w=1
tsuzuki() {
  local f=$O/hajime.json r=$O/namae.jsonl e n
  [ -d "$O" ] && [ -r "$O" ] && [ -x "$O" ] && [ -f "$f" ] && [ -r "$f" ] || return 1
  [ "$(grep -c '' "$f")" = 1 ] || return 1
  # 名の記録に「止まった」が 1 つでも在る・名の最後の札が「走行中」なら、続きにしない（走りのディレクトリが無くても）。
  # 台帳が断った名は「走行中」の後に「始めない」へ戻る事が在るので、名ごとに最後の札を見る
  if [ -e "$r" ]; then
    [ -f "$r" ] && [ -r "$r" ] || return 1
    grep -aq '"e": "止まった"' "$r" && return 1
    while IFS= read -r n; do
      case $(grep -aF "$n" "$r" | grep -aE '"e": "(走行中|済み|始めない)"' | tail -n 1) in
        *'"e": "済み"'* | *'"e": "始めない"'*) ;;
        *) return 1 ;;
      esac
    done < <(grep -a '"e": "走行中"' "$r" | grep -ao '"S[23]_[a-z0-9_]*"')
  fi
  [ "$(wc -l < "$f")" -le 1 ] && grep -qxE "\{\"commit\": \"$c\", \"mita\": \"$M\", \"dan\": 4, \"utc\": \"[^\"]+\"\}" "$f" || return 1
  for e in "$O"/* "$O"/.[!.]* "$O"/..?*; do
    [ -e "$e" ] || [ -L "$e" ] || continue
    case ${e##*/} in
      hajime.json | gamen.txt | deguchi.jsonl | deguchi.json | namae.jsonl) [ -f "$e" ] || return 1 ;;
      hon) [ -d "$e" ] && [ -r "$e" ] && [ -x "$e" ] || return 1 ;;
      *) return 1 ;;
    esac
  done
  for e in "$O"/hon/* "$O"/hon/.[!.]* "$O"/hon/..?*; do
    [ -e "$e" ] || [ -L "$e" ] || continue
    n=${e##*/}
    [[ $n =~ ^S2_[lh]_48_[123]$ ]] && [ -d "$e" ] && [ -f "$e/deguchi.json" ] && [ -f "$r" ] && [ -r "$r" ] || return 1
    grep -a '"e": "止まった"' "$r" | grep -aqF "\"$n\"" && return 1
    grep -a '"e": "済み"' "$r" | grep -aqF "\"$n\"" || return 1
  done
}
michi() { [[ ${O-} == /?* ]] && [ -d "${O%/*}/" ] && [ ! -L "$O" ]; } # 道の打ち間違いを「まだ無い」にしない
kara() { [ ! -e "$O" ] && return 0; local l; [ -d "$O" ] && l=$(ls -A "$O") && [ -z "$l" ]; }
if ! michi; then echo "出力の場所：空でない → 流さない"; w=1
elif kara; then echo "出力の場所：まだ無いか空 → 始める時"
elif tsuzuki; then echo "出力の場所：同じ段の続き（在る本は全部済み）"
else echo "出力の場所：空でない → 流さない"; w=1; fi
( exit $w )
