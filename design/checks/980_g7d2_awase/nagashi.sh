#!/bin/bash
# bash nagashi.sh W 段階（junbi を先に。台帳の run に包んで呼ぶ）
set -eu; me=$(cd "$(dirname "$0")" && pwd); w=$1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
P=${PYTHON:?set PYTHON}
G=$(git -C "$me" rev-parse --absolute-git-dir)
case $2 in
  tsukuru) bash "$me/junbi.sh" "$w" && GIT_DIR=$G $P -B "$me/tsukuru_awase.py" "$w" ;;
  a|b) GIT_DIR=$G $P -B "$me/nagasu.py" $2 "$w" ;;
  awase) $P -B "$me/awase.py" "$w" "$me/awase2.json" ;;
esac
