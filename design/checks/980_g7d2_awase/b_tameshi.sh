#!/bin/bash
# bash b_tameshi.sh W：台本 b の tameshi.py の全部を、取り出した写しで流す（junbi 済みの W。台帳の run に包んで呼ぶ）
set -eu; me=$(cd "$(dirname "$0")" && pwd); w=$1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 GIT_DIR=$(git -C "$me" rev-parse --absolute-git-dir)
rm -rf "$w/tameshi_b"; exec ${PYTHON:?set PYTHON} -B "$w/b/design/checks/980_g7d2_yomi_b/tameshi.py" "$w/tameshi_b"
