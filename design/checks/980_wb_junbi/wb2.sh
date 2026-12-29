#!/bin/bash
# Y の木で：wb_dan980.py が偽の台帳まで届く事と、始まらない例。走りは 1 つも起きない（偽の台帳は、呼ばれた事を書いて必ず断る。中の命令は起こさない）
set -u; cd "$(dirname "$0")/.." || exit 9; H=$PWD; o=$H/_out/wb2; [ -e $o ] && exit 8; mkdir -p $o; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; X=$1; T=$H/_out/wb1/tameshi.txt
cat > $o/nise_daicho.sh <<F
echo "\$@" >> $o/yobareta.txt; echo "\$2: NO (nise)"; echo "\$2: not started"; exit 1
F
go() { local n=$1 k=$2 g=$3 m=$(cat $o/yobareta.txt 2>/dev/null | wc -l); shift 3; ( cd $k && "$PYTHON" -B wb_dan980.py $g $o/$n --ledger $o/nise_daicho.sh --naru 8170295794 "$@" ) > $o/$n.txt 2>&1; echo "$n $g $* 符号 $?｜$(tail -1 $o/$n.txt | cut -c1-330)｜偽の台帳が呼ばれた回数 $(($(cat $o/yobareta.txt 2>/dev/null | wc -l) - m))"; }
bash $o/nise_daicho.sh run nise_x 1 1 -- touch $o/okita; [ -e $o/okita ] && echo "偽の台帳が命令を起こした" && exit 7; rm $o/yobareta.txt
oki() { mkdir $o/$1; [ -n "${2:-}" ] && head -n $2 $T > $o/$1/tameshi.txt; :; }; Z=$(wc -l < $T); N4=$(grep -n '^4 rows' $T | cut -d: -f1); N25=$(grep -n '^25 rows' $T | cut -d: -f1)
mkdir -p $o/xki; git -C ../../.. archive $X design/checks/980_dai crest/step tools/ops | tar x -C $o/xki
for g in Wh B; do
  oki A_x_$g $Z; go A_x_$g $o/xki/design/checks/980_dai $g --dan 0      # X：欄が空
  oki B_nai_$g; go B_nai_$g $H $g --dan 0
  mkdir $o/C_hazure_$g; sed '$s/0 bad/1 bad: x/' $T > $o/C_hazure_$g/tameshi.txt; go C_hazure_$g $H $g --dan 0
  oki D_dan1_$g $Z; go D_dan1_$g $H $g --dan 1 --kime 1
  oki E_kime_$g $Z; go E_kime_$g $H $g --dan $([ $g = Wh ] && echo 2 || echo 1)
  oki F_todoku_$g $Z; go F_todoku_$g $H $g --dan 0; sed "s#$H#<980_dai>#g" $o/F_todoku_$g/hajime.json; echo
done
oki G_25dake_Wh $N25; go G_25dake_Wh $H Wh --dan 0
oki G_25to4_Wh $N4; go G_25to4_Wh $H Wh --dan 0
oki G_25to4_B $N4; go G_25to4_B $H B --dan 0      # 15 行が無い：B_l だけ待つ
oki H_dan2_B $Z; go H_dan2_B $H B --dan 2 --kime 1
echo "偽の台帳が受けた字："; sed "s#$H#<980_dai>#g" $o/yobareta.txt | cut -c1-240
for d in 0 1 2; do "$PYTHON" -B wb_dan980.py Wh $o/yoteiwh --ledger $o/nise_daicho.sh --naru 8170295794 --dan $d --yotei; done; for d in 0 1; do "$PYTHON" -B wb_dan980.py B $o/yoteib --ledger $o/nise_daicho.sh --naru 8170295794 --dan $d --yotei; done
mkdir -p $o/ow/hon/W_h_48_1; echo '{}' > $o/ow/hon/W_h_48_1/deguchi.json
"$PYTHON" -B - $o <<'F'
import sys, argparse; O = sys.argv[1]; sys.argv = ["x"]; import wb_dan980 as S; KO, G, WL = S.KO, S.G, S.WL; k = KO.Kazu()
for g in ("Wh", "B"):
    S.soroeru(g); N = G.ZENBU; A = [*G.DOUGU, *N]; e = {n: KO.env(k, n) for n in A}; b = {n: k.bussei(n) for n in A}
    print(g, "本", len(N), {n: b[n]["M"] for n in N}, "道具", G.DOUGU, G.STEPS, "NTH", sorted({(n.split("_")[2], e[n]["NTH"]) for n in A}), "点", {b[n]["ten"] for n in A}, "T", {b[n]["T"] for n in A}, "空", [n for n in A if k.karappo(n)], "hyou", {k.d["hyou", KO.hyou(n)] for n in A})
print("chi の条件の外れ：Wh", S.chi_T(S.KIROKU), WL.chi_mae(S.CHIH, k.d["W", "epsh"]), "B", WL.chi_mae(["B_l_48_1"], k.d["W", "eps"], kari=False), WL.chi_mae(["B_h_48_1"], k.d["W", "epsh"], kari=False), "窓", round(S.mado(k.d["W", "epsh"]), 1))
b = object.__new__(S.B); b.out = O + "/F_todoku_B"; b.o = argparse.Namespace(dan=1, chikiroku=S.KIROKU, karui=None, omoi=O + "/ow")
print("--karui を渡さず、--omoi だけ：B_l", b.jouken("B_l_48_1"), "B_h", b.jouken("B_h_48_1"))
F
