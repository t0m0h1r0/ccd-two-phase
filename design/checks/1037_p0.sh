#!/usr/bin/env bash
# ccd-two-phase#1037 段 2 を流す 1 枚（紙 1037_p0_kotei.md の 9 節）。計算の台帳が通した時だけ、台帳の入口から流す。python は、計算の仮想環境の物が先に見つかる事。
#   bash design/checks/1037_p0.sh shiken 出力の場所    格子 24 の門と対照と、一定の速度での通しの試し（timeout 100）
#   bash design/checks/1037_p0.sh honban 出力の場所    格子 24（timeout 180）→ 36（timeout 420）→ 語。24 が 0 でない符号（「読めない」は 4）で終わったら 36 は流さない
if [ $# -ne 2 ]; then echo "使い方：1037_p0.sh shiken|honban 出力の場所"; exit 2; fi
ugoki=$1; basho=$(realpath -m -- "$2") || exit 2
cd "$(dirname "${BASH_SOURCE[0]}")/../.." || exit 2
ulimit -v 2097152 || exit 2
nagasu() {      # 格子 秒の上限 動き
  source crest/step/env.sh theoremA "$1" 1 || return 2
  timeout "$2" python crest/step/envgate.py design/checks/1037_p0.py "$basho/$1" "$3"
}
case $ugoki in
  shiken) nagasu 24 100 shiken; exit $? ;;
  honban)
    nagasu 24 180 honban; fugo=$?
    if [ $fugo -eq 0 ]; then nagasu 36 420 honban; fugo=$?; else echo "格子 24 が符号 $fugo で終わった。36 は流さない"; fi
    python design/checks/1037_p0.py "$basho" verdict; go=$?
    if [ $fugo -ne 0 ]; then exit $fugo; fi
    exit $go ;;
  *) echo "動きは shiken か honban"; exit 2 ;;
esac
