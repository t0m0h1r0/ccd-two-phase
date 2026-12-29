#!/bin/bash
# bash sai_matome.sh W：比べ → 違いのまとめ → 足した場合の読み → 線の片側（台帳の run に包んで呼ぶ）
set -eu; me=$(cd "$(dirname "$0")" && pwd); w=$1; P=${PYTHON:?set PYTHON}
$P -I -B "$me/awase.py" "$w" "$me/awase2.json"
$P -I -B "$me/matome.py" "$me/awase2.json"
$P -I -B "$me/sai_miru.py" "$w"
$P -I -B "$me/katagawa.py" "$w"
