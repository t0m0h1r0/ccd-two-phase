#!/bin/bash
# bash sakai2.sh W W2：行 3・4 の境だけを作り直して 2 本に流す（W は junbi 済みの置き場。台帳の run に包んで呼ぶ）
set -eu; me=$(cd "$(dirname "$0")" && pwd); w=$1; w2=$2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 GIT_DIR=$(git -C "$me" rev-parse --absolute-git-dir)
P=${PYTHON:?set PYTHON}
mkdir -p "$w2"; ln -sfn "$w/a" "$w2/a"; ln -sfn "$w/b" "$w2/b"
$P -B "$me/tsukuru_awase.py" "$w" "$w2"
$P -B "$me/nagasu.py" a "$w2"; $P -B "$me/nagasu.py" b "$w2"
$P -B "$me/awase.py" "$w2" "$me/awase_sakai2.json"
$P -B "$me/kuwashiku.py" "$w2"
