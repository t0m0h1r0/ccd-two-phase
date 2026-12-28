#!/bin/bash
# tameshi_theta1044.sh OUT：theta1044 の試し。KI = 走りの木（読むだけ）、PYTHON。走りの置き場は読まない。偽のリポジトリ（外につながらない）で、許しの門と版の照らしを見る。台帳を通して流す
set -u; me=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); o=${1:?}; mkdir -p "$o"; [ -z "$(ls -A "$o")" ] || { echo "OUT が空でない"; exit 2; }; o=$(cd "$o" && pwd); bad=0
row() { if [ "$2" = 0 ]; then echo "通る $1"; else echo "外れ $1"; bad=1; fi; }
"$PYTHON" -B "$me/tameshi_theta1044.py" --go || bad=1
# 偽のリポジトリ：main の now.md に、許しの行を後から足す
g() { git -C "$o/nise" -c user.name=nise -c user.email=nise -c core.hooksPath=/dev/null "$@"; }
git init -q --bare -b main "$o/moto.git"; git init -q -b main "$o/nise"; g remote add origin "$o/moto.git"; d=$o/nise/design/checks/1044_tomari; mkdir -p "$d" "$o/nise/tools/ops" "$o/nise/docs"
cp "$me"/theta1044.py "$me"/theta1044.sh "$me"/SHIKEN.md "$d/"; cp "$me/../../../tools/ops/open_gate.py" "$o/nise/tools/ops/"; printf '# now\n## 未開封の値\n- 無し\n' > "$o/nise/docs/now.md"; g add -A; g commit -qm 1; g push -q origin main; v=$(g rev-parse HEAD)
[ "$(g remote get-url origin)" = "$o/moto.git" ]; row "偽のリポジトリの先は、手元の空のリポジトリ" $?; [ "$bad" = 0 ] || exit 1
n=MA_h_16_2; t() { bash "$d/theta1044.sh" "$@" 2>&1; }
s=$(t "$o/a" "$o/nai" "$v" $n); [[ $s == *"開かない"* && $s != *"止めた"* ]]; row "許しの行が無ければ、状態を読む前に止まる" $?
printf -- '- 許す：%s 1044-theta\n' "$v" >> "$o/nise/docs/now.md"; g commit -qam 2; g push -q origin main
s=$(t "$o/b" "$o/nai" "$v" $n); [[ $s == *"止めた：FileNotFoundError（中身は出さない）"* && $s != *"$o/nai"* ]]; row "許しの行が在れば進み、例外は型の名だけ" $?
echo "# x" >> "$d/SHIKEN.md"; s=$(t "$o/c" "$o/nai" "$v" $n); [[ $s == *"表の版と、台本か紙の字が違う"* ]]; row "紙が表の版と違えば止まる" $?; cp "$me/SHIKEN.md" "$d/"
s=$(t "$o/c" "$o/nai" HEAD $n); [[ $s == *"表の版と、台本か紙の字が違う"* ]]; row "版が 40 字の SHA でなければ止まる" $?
# 格子 16 で新しく 3 歩流し、その s_002 から 3 歩目の列を出して比べる
bash "$KI/design/checks/980_dai/go980.sh" "$o/r/$n" run --steps 3 > /dev/null 2>&1; row "格子 16 を 3 歩流した" $?
t "$o/e" "$o/r" "$v" $n > "$o/deta16.txt"; row "格子 16 の列が出る" $?; "$PYTHON" -B "$me/tameshi_theta1044.py" --kuraberu "$o/r/$n/log" "$o/deta16.txt" || bad=1
[ "$(grep -cvE '^MA_h_16_2 3 歩目 線 [-0-9.e]+$|^  (64|128|256) 点 [LH]：[-0-9.e ]+$' "$o/deta16.txt")" = 0 ]; row "列と線のほかの字が出ない" $?; [ "$(ls "$o/e")" = "$n.theta1044.env.json" ]; row "書いたファイルは、環境の門の記録だけ" $?
# 格子 36 の円と、作った渦の状態で、秒とメモリ
if [ "${OOKII:-1}" = 1 ]; then m=S0_h_36_1; e=$("$PYTHON" -B "$KI/design/checks/980_dai/kotei980.py" --env $m); ( unset PYTHONPATH; source "$KI/crest/step/env.sh" theoremA 36 1; export PYTHONPATH=$KI/crest/step/setups/stop_tau_h4:$PYTHONPATH SHIFT=0 MKL_NUM_THREADS=1 $e; "$PYTHON" "$KI/crest/step/envgate.py" --case "${e// /,}" "$me/tameshi_theta1044.py" "$o/t/$m" --tsukuru "$o/t/$m" "$o/r/$m/s_002.npz" )
  row "格子 36 の円の状態を作った" $?; /usr/bin/env "$PYTHON" -c 'import resource, subprocess, sys; r = subprocess.run(sys.argv[2:], stdout=open(sys.argv[1], "w"), stderr=subprocess.STDOUT).returncode; u = resource.getrusage(resource.RUSAGE_CHILDREN); print("格子 36 の円：CPU %.1f 秒、最大 %.2f GB、符号 %d" % (u.ru_utime + u.ru_stime, u.ru_maxrss/2**20, r)); sys.exit(r)' "$o/deta36.txt" bash "$d/theta1044.sh" "$o/f" "$o/r" "$v" $m; row "格子 36 の円の列が出る" $?; fi
[ $bad = 0 ] && echo "全部通った" || echo "外れが在る"; exit $bad
