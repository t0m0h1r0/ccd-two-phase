#!/bin/bash
# Y の木で：w980.py が偽の台帳まで届く事と、始まらない例。走りは 1 つも起きない（偽の台帳は、呼ばれた事を書いて必ず断る。中の命令は起こさない）
set -u; cd "$(dirname "$0")/.." || exit 9; H=$PWD; o=$H/_out/junbi/u; [ -e $o ] && exit 8; mkdir -p $o; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; W=$1
cat > $o/nise_daicho.sh <<E
echo "\$@" >> $o/yobareta.txt; echo "\$2: NO (nise)"; echo "\$2: not started"; exit 1
E
go() { local n=$1 k=$2; shift 2; ( cd $k && "$PYTHON" -B w980.py $o/$n --ledger $o/nise_daicho.sh --naru 8170125442 "$@" ) > $o/$n.txt 2>&1; echo "$n 符号 $?｜$(tail -1 $o/$n.txt)｜偽の台帳が呼ばれた回数 $(cat $o/yobareta.txt 2>/dev/null | wc -l)"; }
echo "使えるメモリ $(awk '/MemAvailable/{printf "%d", $2/1048576}' /proc/meminfo) GB"
bash $o/nise_daicho.sh run nise_x 1 1 -- touch $o/okita; [ -e $o/okita ] && echo "偽の台帳が命令を起こした" && exit 7; rm $o/yobareta.txt
mkdir -p $o/xki; git -C ../../.. archive $W design/checks/980_dai crest/step tools/ops | tar x -C $o/xki; mkdir $o/A_x; cp _out/junbi/nami.txt $o/A_x/; go A_x $o/xki/design/checks/980_dai --dan 0        # X：2 欄が空
mkdir $o/B_nami_nai; go B_nami_nai $H --dan 0
mkdir $o/C_hazure; sed '$s/0 bad/1 bad: x/' _out/junbi/nami.txt > $o/C_hazure/nami.txt; go C_hazure $H --dan 0
mkdir $o/D_dan1; cp _out/junbi/nami.txt $o/D_dan1/; go D_dan1 $H --dan 1; go D_dan1 $H --dan 2 --kime 1
mkdir $o/E_kimenashi; go E_kimenashi $H --dan 2
mkdir $o/F_todoku; cp _out/junbi/nami.txt $o/F_todoku/; go F_todoku $H --dan 0; cat $o/yobareta.txt | sed "s#$H#<980_dai>#g"; cat $o/F_todoku/hajime.json; echo
for d in 0 1 2; do "$PYTHON" -B w980.py $o/yotei --ledger $o/nise_daicho.sh --naru 8170125442 --dan $d --yotei; done
"$PYTHON" -B - <<'E'
import w980 as W; KO = W.KO; k = KO.Kazu(); N = W.G.ZENBU; e = {n: KO.env(k, n) for n in N}; b = {n: k.bussei(n) for n in N}
print("14 本：", len(N), "NTH", sorted({(n.split("_")[2], e[n]["NTH"]) for n in N}), "点", {b[n]["ten"] for n in N}, "T", {b[n]["T"] for n in N}); print("歩の数", {n: b[n]["M"] for n in N}); print("eps", k["W.eps"], "窓", round(W.mado(k["W.eps"]), 1), "chi の前の条件の外れ", W.chi_mae(W.CHI, k["W.eps"]), "空", [n for n in N if k.karappo(n)], "空の欄", repr(W.W.kara(type("s", (), dict(TEN_="W", HY="W"))())))
E
