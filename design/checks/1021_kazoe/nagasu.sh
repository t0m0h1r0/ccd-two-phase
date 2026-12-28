#!/bin/bash
# nagasu.sh 名 何を … ：#1021 の並進の側の数え。台帳を通して呼ぶ（名は台帳の予約の名）。環境変数 PY ＝仮想環境の python。
#   tameshi 場所        道具の試し（作り物だけ）
#   ochinai 場所        ten.py が落ちないか（格子 24 の 1 歩。値は場所の中のファイルだけ）
#   jikan 場所          格子 24 の 1 歩の時間（時間だけ）
#   hon 場所            格子 24・36・48 の荷重 → 6.3 の照らし → 値のファイル
# 上限：全部で 2 コア時間・1 GB。芯の時間は RLIMIT_CPU（荷重 1200・1800・2700 s、照らし 1200 s）、メモリは RLIMIT_AS。
set -u -o pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); step=$here/../../../crest/step; what=$2; out=$3; mkdir -p "$out/raw"
ten() {  # 格子 出力 芯の秒 余りの引数：走りと同じ環境（theoremA・スレッド 2・SHIFT=0）
  (ulimit -v 1048576; ulimit -t "$3"; exec env -i PATH=/usr/bin:/bin HOME=/nonexistent LANG=C.UTF-8 PY="$PY" MKL_NUM_THREADS=2 bash -c 'source "$1/env.sh" theoremA "$2" 2; export PYTHONPATH="$1/setups/stop_tau_h4:$PYTHONPATH" SHIFT=0; shift 2; exec "$PY" "$@"' _ "$step" "$1" "$here/ten.py" "$1" "$2" "${@:4}")
}
one() { (ulimit -v 1048576; ulimit -t "$1"; shift; exec env -i PATH=/usr/bin:/bin HOME=/nonexistent LANG=C.UTF-8 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 "$PY" "$@"); }
case $what in
  tameshi) one 1200 "$here/tameshi.py" "$out/raw/tameshi";;
  ochinai|jikan) ten 24 "$out/raw/ochinai_24.json" 600 --ho 1;;
  hon)
    if ls "$out"/raw/ten_* "$out"/atai* > /dev/null 2>&1; then echo "もう流した物が在る"; exit 2; fi
    for g in 24:1200 36:1800 48:2700; do
      n=${g%:*}; ten "$n" "$out/raw/ten_$n.json" "${g#*:}" 2> "$out/raw/err_$n"; rc=$?
      if [ $rc -eq 137 ] || [ $rc -eq 152 ] || { [ $rc -ne 0 ] && grep -q MemoryError "$out/raw/err_$n"; }; then echo "格子 $n：上限で止めた（$rc）"; touch "$out/raw/ten_$n.tometa"
      elif [ $rc -ne 0 ]; then echo "格子 $n：台本が落ちた（$rc）。照らしは流さない"; exit 3; fi
    done
    one 1200 "$here/seki.py" "$out";;
  *) echo "何を？"; exit 2;;
esac
