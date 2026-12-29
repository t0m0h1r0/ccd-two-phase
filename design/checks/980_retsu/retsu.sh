#!/bin/bash
# #980 走りの組を順に起こす。1 回の処理（常駐・定期の起動はしない）。
# 使い方：setsid nohup bash retsu.sh <置き場> >> <置き場>/retsu.log 2>&1 < /dev/null &
# retsu.tsv（タブ区切り・9 欄。改行で終わる行だけ読む）：名 望むj 最小の本数 1本のGB 前提 照らし 依る名 木 命令（{J}=本数）
# 照らし：木の中で流す。標準出力が <置き場>/<名>.basho.mae.txt と字まで同じで符号 0 の時だけ起こす（空なら無し）
# soto.tsv：PID j 1本のGB
# 試し用の替え：RETSU_SHU（秒）・RETSU_SHIMEKIRI（date -d の字）・RETSU_MEMINFO
set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

O=$(cd "${1:?置き場が要る}" && pwd) || exit 2
SHU=${RETSU_SHU:-60}
END=$(date -u -d "${RETSU_SHIMEKIRI:-2027-01-05 15:00 UTC}" +%s) || exit 2
MEMINFO=${RETSU_MEMINFO:-/proc/meminfo}
JMAX=6
MBMAX=$((40 * 1024))
KBMIN=$((16 * 1024 * 1024))

log() { echo "$(date -u +%FT%TZ) $*"; }
exec 9>> "$O/retsu.lock" || exit 2
flock -n 9 || { log "始めない：別の retsu が走っている"; exit 1; }

declare -A dame mita

ikite() { # PID が生きているか（ゾンビは死んだ扱い）
  local s
  [[ $1 =~ ^[1-9][0-9]*$ ]] || return 1
  s=$(cat "/proc/$1/stat" 2>/dev/null) || return 1
  s=${s##*) }
  [ "${s:0:1}" != Z ]
}
mb() { awk -v g="$1" 'BEGIN { printf "%d", g * 1024 + 0.999 }'; }
kazu() { [[ $1 =~ ^[1-9][0-9]*$ ]]; }
gbka() { [[ $1 =~ ^[0-9]+(\.[0-9]+)?$ ]] && [ "$(mb "$1")" -gt 0 ]; }
ichido() { [ -n "${mita[$1]-}" ] && return; mita[$1]=1; shift; log "$*"; }

jotai() { # 名 -> 済み／止まり／走り／未
  local n=$1 p=
  if [ ! -e "$O/$n.owari" ]; then
    if [ -e "$O/$n.pid" ]; then
      read -r p < "$O/$n.pid"
      ikite "${p:-0}" && { echo 走り; return; }
      # 生死を見る間に包みが書いた分をもう一度見る
      [ -e "$O/$n.owari" ] || { echo 止まり; return; }
    else
      [ -n "${dame[$n]-}" ] && echo 止まり || echo 未
      return
    fi
  fi
  [ "$(cat "$O/$n.owari")" = 0 ] && echo 済み || echo 止まり
}

kazoeru() { # sj・smb＝生きている組の和、ikiteru＝列の組で走っている数
  local f n s j m pid gb
  sj=0 smb=0 ikiteru=0
  for f in "$O"/*.pid; do
    n=${f##*/}; n=${n%.pid}
    [ -e "$f" ] && [ -e "$O/$n.j" ] || continue
    s=$(jotai "$n")
    if [ "$s" = 走り ]; then
      read -r j m < "$O/$n.j"
      sj=$((sj + j)); smb=$((smb + m)); ikiteru=$((ikiteru + 1))
    elif [ -e "$O/$n.owari" ]; then
      ichido "owari:$n" "終わり $n 符号=$(cat "$O/$n.owari")"
    else
      ichido "owari:$n" "終わり $n 符号=なし（止まり）"
    fi
  done
  [ -e "$O/soto.tsv" ] || return 0
  while read -r pid j gb || [ -n "${pid-}" ]; do
    if kazu "${j-}" && gbka "${gb-}" && ikite "$pid"; then
      sj=$((sj + j)); smb=$((smb + j * $(mb "$gb")))
    fi
    pid=
  done < "$O/soto.tsv"
}

zentei() { # 名 前提 木
  [ -z "$2" ] && return 0
  ( cd "$3" && timeout 600 bash -c "$2" ) > "$O/$1.basho.txt" 2>&1 < /dev/null 9>&-
}

terasu() { # 名 照らし 木 -> 外れは riyu に理由
  local mae=$O/$1.basho.mae.txt ima=$O/$1.basho.ima.txt rc
  riyu=
  [ -z "$2" ] && return 0
  ( cd "$3" && timeout 600 bash -c "$2" ) > "$ima" 2> "$O/$1.basho.ima.err" < /dev/null 9>&-
  rc=$?
  if [ $rc != 0 ]; then riyu="命令の符号 $rc"
  elif [ ! -e "$mae" ]; then riyu="mae が無い"
  elif [ ! -f "$mae" ] || [ ! -r "$mae" ] || [ ! -r "$ima" ]; then riyu="読めない"
  elif ! cmp -s "$mae" "$ima"; then riyu="mae と字が違う"
  fi
  [ -z "$riyu" ]
}
kiroku() { # 名 J 照らし 木
  {
    echo "時刻=$(date -u +%FT%TZ) J=$2"
    echo "木=$4"
    if [ -n "$3" ]; then
      echo "ima_sha256=$(sha256sum < "$O/$1.basho.ima.txt" | cut -d" " -f1)"
      echo "--- ima"
      cat "$O/$1.basho.ima.txt"
    else
      echo "照らし=無し"
    fi
  } > "$O/$1.kiroku.txt"
}
okosu() { # 名 J MB 木 命令
  local n=$1 J=$2 cmd=${5//\{J\}/$2} p
  echo "$J $((J * $3))" > "$O/$n.j" && : > "$O/$n.pid" || return 1
  setsid bash -c 'echo $$ > "$4"; cd "$1" && bash -c "$2"; echo $? > "$3.tmp"; mv "$3.tmp" "$3"' \
    tsutsumi "$4" "$cmd" "$O/$n.owari" "$O/$n.pid" >> "$O/$n.log" 2>&1 < /dev/null 9>&- &
  p=$!
  echo "$p" > "$O/$n.pid"
  log "起こす $n J=$J PID=$p"
}

mawari() { # 列を上から見る。nokori＝まだ起こしていない行の数
  local line f n want min gb zen tera irai dir cmd d s machi akiJ akiM J m kb tsumari=0
  local -a deps
  nokori=0
  [ -r "$O/retsu.tsv" ] || { nokori=1; return; }
  while IFS= read -r line; do
    [[ -z $line || $line == \#* ]] && continue
    mapfile -t -d $'\t' f < <(printf '%s' "$line")
    n=${f[0]-}
    if [ ${#f[@]} -ne 9 ] || ! [[ $n =~ ^[A-Za-z0-9_][A-Za-z0-9._-]*$ ]] || [[ $n == retsu || $n == soto ]]; then
      ichido "gyo:$line" "行の形が違う：読まない（名=${n//[^A-Za-z0-9._-]/?}）"; continue
    fi
    want=${f[1]} min=${f[2]} gb=${f[3]} zen=${f[4]} tera=${f[5]} irai=${f[6]} dir=${f[7]} cmd=${f[8]}
    [ -e "$O/$n.pid" ] || [ -e "$O/$n.owari" ] && continue
    [ -n "${dame[$n]-}" ] && continue
    if ! { kazu "$want" && kazu "$min" && gbka "$gb" && [ "$min" -le "$want" ] &&
           [ "$min" -le $JMAX ] && [ $((min * $(mb "$gb"))) -le $MBMAX ]; }; then
      ichido "gyo:$line" "行の数が違うか上限に入らない：読まない（名=$n）"; continue
    fi
    machi=0
    IFS=' ,' read -r -a deps <<< "$irai"
    for d in "${deps[@]}"; do
      s=$(jotai "$d")
      if [ "$s" = 止まり ]; then
        dame[$n]=1
        log "起こさない：依る名が止まり 名=$n 依る=$d"
        break
      fi
      [ "$s" = 済み ] || machi=1
    done
    [ -n "${dame[$n]-}" ] && continue
    nokori=$((nokori + 1))
    [ $machi = 0 ] && [ $tsumari = 0 ] || continue
    zentei "$n" "$zen" "$dir" || continue
    m=$(mb "$gb")
    akiJ=$((JMAX - sj))
    akiM=$(( (MBMAX - smb) / m ))
    J=$want
    [ "$akiJ" -lt "$J" ] && J=$akiJ
    [ "$akiM" -lt "$J" ] && J=$akiM
    kb=$(awk '/^MemAvailable:/ { print $2 }' "$MEMINFO")
    # 本数・GB・メモリが足りない時は、後の行を先に入れない
    if [ "$J" -lt "$min" ] || [ "${kb:-0}" -lt $KBMIN ]; then tsumari=1; continue; fi
    zentei "$n" "$zen" "$dir" || continue # 起こす直前にもう一度
    if ! terasu "$n" "$tera" "$dir"; then
      dame[$n]=1; nokori=$((nokori - 1))
      log "起こさない：照らし 名=$n 理由=$riyu"
      continue
    fi
    [ "$(date +%s)" -lt "$END" ] || return
    okosu "$n" "$J" "$m" "$dir" "$cmd" || { tsumari=1; continue; }
    kiroku "$n" "$J" "$tera" "$dir"
    sj=$((sj + J)); smb=$((smb + J * m)); ikiteru=$((ikiteru + 1)); nokori=$((nokori - 1))
  done < "$O/retsu.tsv"
}

log "始まり PID=$$"
kara=0
while :; do
  [ "$(date +%s)" -lt "$END" ] || { log "終わる：打ち切り（起こした物は残す）"; break; }
  kazoeru
  mawari
  # 列を書き換えている最中に当たらないよう、2 周続けて空なら終わる
  if [ "$nokori" = 0 ] && [ "$ikiteru" = 0 ]; then kara=$((kara + 1)); else kara=0; fi
  [ $kara -ge 2 ] && { log "終わる：列が片づいた"; break; }
  sleep "$SHU" 9>&-
done
