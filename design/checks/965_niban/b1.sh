#!/bin/bash
# #965 の B1（計器つきの走り）。固定の表 V_965_kotei.md（e105f79a）の 4.1 節の順：段 A（格子 24・計器なし、計器つき）→ kurabe.py → 36・48、格子ごとに mon.py。
# 流すのは承認と台帳の後だけ（まだ流していない。bash -n の構文の確かめだけ）。keiki.jsonl の値は読まず、画面にも出さない（画面は名と出口の番号だけ）。
#   LEDGER=共有の台帳の入口（HOST.md） [PY=python] [OKIBA=置き場の名] bash design/checks/965_niban/b1.sh
# 置き場は session-n の作業の場所の直下の名（既定 965_b1）。中：tree/（499157c4 の crest/step と 943_keiki）・out/・logs/・exit.tsv。在れば始めない（2 度流さない）。
set -u -o pipefail
COMMIT=499157c408c09299a1b79b223bd28df4e1316647
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd) || exit 2
SESSION=$(cd "$HERE/../../../../.." && pwd) || exit 2
OKIBA=${OKIBA:-965_b1}
[[ $OKIBA =~ ^[A-Za-z0-9_]+$ ]] || { echo "b1: OKIBA must be a plain name"; exit 2; }
BASE=$SESSION/$OKIBA
PY=${PY:-$SESSION/wt/943k/design/checks/943_keiki/_out/venv/bin/python}
: "${LEDGER:?b1: set LEDGER to the entry of the shared ledger (HOST.md)}"
case $BASE in /tmp/*) echo "b1: not under /tmp"; exit 2;; esac
[ -x "$PY" ] || { echo "b1: no python at PY"; exit 2; }
[ -r "$LEDGER" ] || { echo "b1: LEDGER cannot be read"; exit 2; }
[ ! -e "$BASE" ] || { echo "b1: $OKIBA exists already"; exit 2; }
avail=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
[ "${avail:-0}" -ge $((16*1048576)) ] || { echo "b1: less than 16 GB available, NOT STARTED"; exit 2; }

mkdir -p "$BASE/tree" "$BASE/out" "$BASE/logs" "$BASE/tmp" || exit 2
export TMPDIR=$BASE/tmp
TOP=$(git -C "$HERE" rev-parse --show-toplevel) || exit 2      # archive の道は、呼んだ場所から数える
git -C "$TOP" archive "$COMMIT" crest/step design/checks/943_keiki | tar -x -C "$BASE/tree" || { echo "b1: the tree of $COMMIT could not be taken out"; exit 2; }
T=$BASE/tree
K=$T/design/checks/943_keiki
{
  echo "commit	$COMMIT"
  echo "script	$(sha256sum "$HERE/b1.sh" | cut -d' ' -f1)"
  # 版の記録（判定には使わない）。python を起こさず、入れた物の名から読む
  echo "packages	$(ls -d "$(dirname "$PY")"/../lib/python*/site-packages/*.dist-info 2>/dev/null | sed 's:.*/::; s:\.dist-info$::' | tr '\n' ' ')"
  echo "name	started	exit"
} > "$BASE/exit.tsv"

# step NAME N CORE_HOURS LEDGER_GB ULIMIT_GB -- script args ...   1 本を台帳に通す。出力は全部 logs/NAME.txt へ。CODE と STARTED を残す
step() {
  local log=$BASE/logs/$1.txt short=$1 n=$2 ch=$3 gb=$4 as=$5 name=b$2
  # 台帳は、名が子の引数の末尾の部分に在る時だけ CPU をその予約に数える：出力の置き場の名（a24・bN）を予約の名にする
  [ "$1" = a24 ] && name=a24
  shift 6
  (
    set +u
    source "$T/crest/step/env.sh" theoremA "$n" 1 || exit 96
    export SHIFT=0
    ulimit -v $((as*1048576)) || exit 97
    cd "$T" && exec bash "$LEDGER" run "$name" "$ch" "$gb" -- "$PY" -B -I "$@"
  ) > "$log" 2>&1
  CODE=$?
  STARTED=no; grep -q "^$name: yes" "$log" && STARTED=yes
  printf '%s\t%s\t%s\n' "$short" "$STARTED" "$CODE" >> "$BASE/exit.tsv"
  echo "$short: started=$STARTED exit=$CODE"
  # 台帳が断った時は、くり返さず、ここで終える
  [ "$STARTED" = yes ] || { echo "b1: the ledger did not start $short; stopped"; exit 3; }
}

GATE=$T/crest/step/envgate.py
# 段 A：格子 24 を計器なしと計器つきで 1 本ずつ。どちらかが落ちるか、ビットで違えば、3 格子とも値を開かないので、そこで止める
step a24 24 .15 2 4 -- "$GATE" "$K/run_keiki.py" "$BASE/out/a24" --nashi
[ "$CODE" = 0 ] || { echo "b1: stage A (without instrument) failed; stopped"; exit 1; }
step b24 24 .3 2 4 -- "$GATE" "$K/run_keiki.py" "$BASE/out/b24"
[ "$CODE" = 0 ] || { echo "b1: stage A (with instrument) failed; stopped"; exit 1; }
step kurabe 24 .02 1 4 -- "$K/kurabe.py" --N 24 "$BASE/out/a24" "$BASE/out/b24"
[ "$CODE" = 0 ] || { echo "b1: stage A differs or is incomplete; no grid is to be read; stopped"; exit 1; }
# mon.py の出口：0＝よい／1＝外れ／3＝挙がった量だけ読めない。1 が 1 格子でも出れば 3 格子とも値を開かない（P 統括の決め 8137439548）ので、残りは流さずに止める
stopped() { echo "b1: $1; no grid is to be opened and step 2 stops; stopped"; exit 1; }
step mon24 24 .02 1 4 -- "$K/mon.py" --N 24 "$BASE/out/b24"
case $CODE in 0|3) ;; *) stopped "mon.py did not pass at N = 24";; esac
for spec in "36 1.0 3 6" "48 2.7 5 8"; do
  read -r n ch gb as <<< "$spec"
  step "b$n" "$n" "$ch" "$gb" "$as" -- "$GATE" "$K/run_keiki.py" "$BASE/out/b$n"
  [ "$CODE" = 0 ] || stopped "the run at N = $n failed"
  step "mon$n" "$n" .02 1 4 -- "$K/mon.py" --N "$n" "$BASE/out/b$n"
  case $CODE in 0|3) ;; *) stopped "mon.py did not pass at N = $n";; esac
done
echo "b1: finished; exit numbers in $OKIBA/exit.tsv"
