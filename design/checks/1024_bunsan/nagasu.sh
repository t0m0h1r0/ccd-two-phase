#!/bin/bash
# 根の台本を順に流す（$1 = python、$2 以降 = 部分の名）。出力は out_<部分>.txt
cd "$(dirname "$0")" || exit 1
P=$1; shift
for k in "$@"; do case $k in ronbun|hako|hako2) f=1024_terashi.py;; *) f=1024_kon.py;; esac; "$P" $f "$k" > "out_$k.txt" 2>&1 || echo "失敗 $k"; done
