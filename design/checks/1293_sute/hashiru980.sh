#!/bin/bash
# hashiru980.sh MODE TREE K ORIG OUT   (MODE = jiken | wrap; PY = the Python of requirements/cpu.lock). One process; the ledger is taken by the caller.
# jiken: TREE of 242c7efd, K = 0, ORIG = -.   wrap: TREE of the version of the run named by the last part of OUT, K = 4 | 320, ORIG = the fixed directory of the original run.
# Does: checks, env.sh and kotei980.env(), ulimit -v / -t, envgate.py, kazoe980.py, then hyou980.py (SHA-256 of the states, judgement, tables). The paper: README.md.
set -u
die() { echo "NOT STARTED $*" >&2; exit 2; }
[ $# -eq 5 ] || die "引数は MODE 木 K 元 OUT の 5 つ"
mode=$1 tree=$2 K=$3 orig=$4 out=$5
me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd) || die "台本の場所"
: "${PY:?set PY}"
tree=$(cd "$tree" && pwd -P) || die "木が無い"
out=$(realpath -m "$out") || die "OUT"
case $out/ in /tmp/*) die "OUT は /tmp に置かない";; "$tree"/*) die "OUT は木の外";; esac
[ -e "$out" ] && die "$out が在る（新しい置き場を使う）"
name=$(basename "$out")

# the three scripts: committed, unchanged and pushed
vers=()
for f in kazoe980.py hashiru980.sh hyou980.py; do
  git -C "$me" ls-files --error-unmatch "$f" >/dev/null 2>&1 || die "$f が commit に無い"
  git -C "$me" diff --quiet HEAD -- "$f" || die "$f に commit していない替えが在る"
  v=$(git -C "$me" log -1 --format=%H -- "$f") && [ -n "$v" ] || die "$f の版が読めない"
  [ -n "$(git -C "$me" branch -r --contains "$v")" ] || die "$f の版 $v が push されていない"
  vers+=("$v")
done

S=7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9; M4=242c7efd8fe4379ca98ec1edf45500895c6a62a0; G7=1ac5b3661cbaa6545c041132f07030537a9f6276
case $mode in
  jiken) [ "$K" = 0 ] && [ "$orig" = - ] || die "jiken は K = 0、元は -"; want=$M4; sec=720;;
  wrap)
    case $name in
      S0_l_24_1) want=$S; full=2520;;
      MA_l_24_1) want=$M4; full=7200;;
      P0_l_24_1) want=$G7; full=9000;;
      *) die "紙に無い走りの名 $name";;
    esac
    case $K in 4) sec=360;; 320) sec=$full;; *) die "K は 4 か 320";; esac
    orig=$(cd "$orig" && pwd -P) || die "元の置き場が無い（流さず P 統括へ）"
    [ "$(basename "$orig")" = "$name" ] || die "元の置き場の名が走りの名と違う"
    for ((i = 0; i <= K; i++)); do
      n=$(printf '%03d' "$i")
      [ -f "$orig/s_$n.npz" ] || die "元に s_$n.npz が無い（流さず P 統括へ）"
      [ "$i" = 0 ] || [ -f "$orig/st_$n.npz" ] || die "元に st_$n.npz が無い（流さず P 統括へ）"
    done;;
  *) die "MODE は jiken か wrap";;
esac
have=$(git -C "$tree" rev-parse HEAD) && [ "$have" = "$want" ] || die "木の版が違う（要る版 $want）"
st=$(git -C "$tree" status --porcelain -- crest/step design/checks/980_dai) && [ -z "$st" ] || die "木に commit していない替えが在る"

unset PYTHONPATH
source "$tree/crest/step/env.sh" theoremA 24 1 || die "env.sh"
export PYTHONPATH=$tree/crest/step/setups/stop_tau_h4:$tree/design/checks/980_dai:$PYTHONPATH MKL_NUM_THREADS=1
case_args=()
if [ "$mode" = wrap ]; then
  kv=$("$PY" "$tree/design/checks/980_dai/kotei980.py" --env "$name") || die "kotei980.env"
  export $kv
  [ "$M" = 320 ] || die "歩の数が 320 でない（M=$M）"
  case_args=(--case "RHO=$RHO,RV=$RV,M=$M,NTH=$NTH")
fi

mkdir -p "$(dirname "$out")" || die "OUT の親"
(
  ulimit -v 3145728 && [ "$(ulimit -v)" = 3145728 ] || { echo "NOT STARTED メモリの上限を付けられない" >&2; exit 2; }
  ulimit -t "$sec" && [ "$(ulimit -t)" = "$sec" ] || { echo "NOT STARTED CPU の上限を付けられない" >&2; exit 2; }
  cd "$tree" && exec "$PY" "$tree/crest/step/envgate.py" ${case_args[@]+"${case_args[@]}"} "$me/kazoe980.py" "$out" "$mode" "$tree" "$K"
)
rc=$?
if [ "$mode" = jiken ]; then
  [ -d "$out" ] && printf 'tree %s\nkazoe980.py %s\nhashiru980.sh %s\nhyou980.py %s\nrc %s\n' "$have" "${vers[@]}" "$rc" > "$out/ban.txt"
  [ "$rc" = 0 ] && echo "対照は全部通った" || echo "対照が外れた（rc $rc）：本を流さない。回り道をせず主へ"
  exit "$rc"
fi
"$PY" "$me/hyou980.py" "$out" "$orig" "$K" "$rc" "$have" "${vers[@]}"
