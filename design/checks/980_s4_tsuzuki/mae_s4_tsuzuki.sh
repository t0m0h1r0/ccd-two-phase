# S 段 4 の「続き」の行の前提（読むだけ。予約はしない）。使い方：LEDGER=台帳の入口 bash mae_s4_tsuzuki.sh コア時間 GB
# 符号 0 の時だけ起こす。0 でない間、順の台本はこの行を起こさずに、次の周（60 秒）で見直す（「始めない」は書かれない）。
# 見る物：①使えるメモリ 16 GB 以上 ②今日の使った分＋生きている予約の残り＋足すコア時間が台帳の線以下
#         ③大きい方（予約の GB の和・台帳が見た今の GB）＋足す GB が、台帳のメモリの上限（40 GB）以下。読めない時は入らない扱い。
h=${1:?足すコア時間が要る}; g=${2:?足す GB が要る}
kb=$(awk '/^MemAvailable:/ { print $2 }' "${MEMINFO:-/proc/meminfo}")
if [ "${kb:-0}" -lt 16777216 ]; then echo "使えるメモリが 16 GB より少ない：待つ"; exit 1; fi
bash "${LEDGER:?台帳の入口が要る}" show | awk -v h="$h" -v g="$g" '
  function atai(key,   s) { if (!match($0, "\"" key "\": *[0-9.]+")) return ""; s = substr($0, RSTART, RLENGTH); sub(/.*: */, "", s); return s }
  /"reserved":/ {
    sen = atai("line"); tsukatta = atai("used"); jogen = atai("limit_GB"); ima = atai("GB"); if (sen == "" || tsukatta == "" || jogen == "" || ima == "") exit
    r = $0; sub(/.*"reserved": */, "", r); nokori = 0; yoyaku = 0
    while (match(r, /\[[0-9.]+, *[0-9.]+, *[0-9.]+\]/)) {
      split(substr(r, RSTART + 1, RLENGTH - 2), a, /, */); if (a[1] - a[2] > 0) nokori += a[1] - a[2]; yoyaku += a[3]; r = substr(r, RSTART + RLENGTH)
    }
    hi = tsukatta + nokori + h; mem = (yoyaku > ima + 0 ? yoyaku : ima + 0) + g
    printf "日 %.1f／線 %s、メモリ %.1f／%s GB\n", hi, sen, mem, jogen; ok = (hi <= sen + 0 && mem <= jogen + 0)
  }
  END { exit ok ? 0 : 1 }'
