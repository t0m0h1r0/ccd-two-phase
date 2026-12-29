#!/bin/bash
# #980 走りの組を順に起こす。1 回の処理（常駐・定期の起動はしない）。
# 使い方：setsid nohup bash retsu.sh <置き場> >> <置き場>/retsu.log 2>&1 < /dev/null &
# retsu.tsv（タブ区切り・9 欄。改行で終わる行だけ読む）：名 望むj 最小の本数 1本のGB 前提 照らし 依る名 木 命令（{J}=本数）
# 照らし：木の中で流す。標準出力が <置き場>/<名>.basho.mae.txt と字まで同じで符号 0 の時だけ起こす（空なら無し）
# soto.tsv：PID j 1本のGB
# 試し用の替え：RETSU_SHU（秒）・RETSU_SHIMEKIRI（date -d の字）・RETSU_MEMINFO・RETSU_KYOU_FILE（今日の字 1 行）
# 聞き直し：符号 5 で台帳の 1 日の線の断りだけの組は、UTC の日が替わった後に 1 日 1 回起こし直す（依る行と後の行は待つ）。
# 聞き直しの時だけ、<置き場>/<名>.basho.mae2.txt（続きの字。在れば）と字まで同じでも通す。
# <置き場>/<名>.deba（1 行に 1 つ、走りのディレクトリの親の絶対の道）が要る。前の回の物は .kaime<回> へ移す。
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

KOTOWARI='台帳が断った：[A-Za-z0-9_]+: NO \(day would reach [0-9.e+]+ > [0-9.]+ core-hours\)$'
kyou() {
  local d=
  if [ -n "${RETSU_KYOU_FILE-}" ]; then read -r d 2>/dev/null < "$RETSU_KYOU_FILE"; else d=$(date -u +%F); fi
  [[ $d =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] && echo "$d"
}
hinosen() { # 名 : 出力が日の線の断りだけで、止まった走りの字が無い
  local l=$O/$1.log
  [ -f "$l" ] && [ -r "$l" ] || return 1
  grep -aqE -- "$KOTOWARI" "$l" || return 1
  ! grep -aE '台帳が断った|待ち：|始めない' "$l" | grep -aqvE -- "$KOTOWARI" || return 1
  # 1 行に断りが 2 つ以上・日の線のほかの断りの字が 1 つでも在れば、聞き直さない
  ! grep -aqE '台帳が断った.*台帳が断った|NO \(.*NO \(|meter is not running|paused today|name already reserved|memory would reach' "$l" || return 1
  # 日の線の形を全部消した後に、ほかの断り（NO (）が残れば、聞き直さない
  ! sed -E "s/${KOTOWARI%\$}//g" "$l" | grep -aq 'NO (' || return 1
  ! grep -a '止まった本 ' "$l" | sed 's/止まった本 無し//g' | grep -aq '止まった本 ' || return 1
  ! grep -aqE '外れ [1-9]| 外れ |止めた|切れた|止まらない|died|途中で止まった|INVALID' "$l"
}
fuda() { # OUT 名 : 名の記録（namae*.jsonl、名と札だけ）に済みが在り、止まったが無い
  local f ok=0
  for f in "$1"/namae*.jsonl; do
    [ -f "$f" ] && [ -r "$f" ] || continue
    grep -a '"e": "止まった"' "$f" | grep -aqF "\"$2\"" && return 1
    grep -a '"e": "済み"' "$f" | grep -aqF "\"$2\"" && ok=1
  done
  [ $ok = 1 ]
}
deba() { # 名 : .deba の下の走りが全部 deguchi.json を持つ（在るかだけ見る）
  local f=$O/$1.deba d s k=0
  [ -f "$f" ] && [ -r "$f" ] || return 1
  while IFS= read -r d || [ -n "$d" ]; do
    [[ $d == /?* ]] || return 1
    d=${d%/}
    [[ ${d##*/} =~ ^(hon|dan[0-9]+)$ ]] || return 1 # 道の打ち間違いで確かめが空にならないように
    [ -d "${d%/*}/" ] || return 1
    k=$((k + 1))
    [ -e "$d" ] || [ -L "$d" ] || continue
    [ -d "$d" ] && [ -r "$d" ] && [ -x "$d" ] || return 1
    for s in "$d"/* "$d"/.[!.]* "$d"/..?*; do
      [ -d "$s" ] || continue
      [ -e "$s/deguchi.json" ] && fuda "${d%/*}" "${s##*/}" || return 1
    done
  done < "$f"
  [ $k -gt 0 ]
}
utsusu() { # 名 断り : 前の回の物を .kaime<回> の名へ移し、聞き直しを記録
  local n=$1 k=1 x
  while [ -e "$O/$n.owari.kaime$k" ]; do k=$((k + 1)); done
  for x in owari log j kiroku.txt matsu pid; do
    [ ! -e "$O/$n.$x" ] || mv -- "$O/$n.$x" "$O/$n.$x.kaime$k" || return 1
  done
  echo "$(date -u +%FT%TZ) 回数=$k 断り=$2" >> "$O/$n.kikinaoshi"
  log "聞き直す $n 回数=$k"
}

jotai() { # 名 -> 済み／止まり／走り／未／聞直（聞き直し待ち）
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
  case $(cat "$O/$n.owari") in
    0) echo 済み ;;
    5) # .matsu が在れば判じ済み（走りの出力は、起こす直前にもう一度見る）
      if [ -z "${dame[$n]-}" ] && { [ -e "$O/$n.matsu" ] || { hinosen "$n" && deba "$n"; }; }; then
        grep -qxE '[0-9]{4}-[0-9]{2}-[0-9]{2}' "$O/$n.matsu" 2>/dev/null || { p=$(kyou) && echo "$p" > "$O/$n.matsu"; }
        echo 聞直
      else
        echo 止まり
      fi ;;
    *) echo 止まり ;;
  esac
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

kazufuse() { sed -E 's/(走りの頭（hyou・ten）：)[0-9]+( 個)/\1N\2/g' "$1"; }
kazu_no() { sed -nE 's/.*走りの頭（hyou・ten）：([0-9]+) 個.*/\1/p' "$1" | awk '{ s += $1 } END { print s + 0 }'; }
onaji() { # mae ima 聞き直しか（聞き直しは「個」の数だけ前以上を許す）
  if [ -n "$3" ]; then
    cmp -s <(kazufuse "$1") <(kazufuse "$2") && [ "$(kazu_no "$2")" -ge "$(kazu_no "$1")" ]
  else cmp -s "$1" "$2"; fi
}
terasu() { # 名 照らし 木 聞き直しか -> 外れは riyu に理由
  local mae=$O/$1.basho.mae.txt ima=$O/$1.basho.ima.txt rc
  riyu=
  [ -z "$2" ] && return 0
  ( cd "$3" && timeout 600 bash -c "$2" ) > "$ima" 2> "$O/$1.basho.ima.err" < /dev/null 9>&-
  rc=$?
  if [ $rc != 0 ]; then riyu="命令の符号 $rc"
  elif [ ! -e "$mae" ]; then riyu="mae が無い"
  elif [ ! -f "$mae" ] || [ ! -r "$mae" ] || [ ! -r "$ima" ]; then riyu="読めない"
  elif ! onaji "$mae" "$ima" "${4-}" && ! { [ -n "${4-}" ] && [ -f "$O/$1.basho.mae2.txt" ] && cmp -s "$O/$1.basho.mae2.txt" "$ima"; }; then riyu="mae と字が違う"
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
  local line f n want min gb zen tera irai dir cmd d s machi akiJ akiM J m kb tsumari=0 naoshi mae_t hi kyo kj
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
    naoshi=
    if [ -e "$O/$n.pid" ] || [ -e "$O/$n.owari" ]; then
      [ "$(jotai "$n")" = 聞直 ] || continue
      naoshi=1
      kj=$(grep -aoE -- "$KOTOWARI" "$O/$n.log" | tail -n 1)
      ichido "matsu:$n" "聞き直し待ち 名=$n 断り=$kj"
    fi
    [ -n "${dame[$n]-}" ] && continue
    if ! { kazu "$want" && kazu "$min" && gbka "$gb" && [ "$min" -le "$want" ] &&
           [ "$min" -le $JMAX ] && [ $((min * $(mb "$gb"))) -le $MBMAX ]; }; then
      ichido "gyo:$line" "行の数が違うか上限に入らない：読まない（名=$n）"
      [ -n "$naoshi" ] && { tsumari=1; nokori=$((nokori + 1)); }
      continue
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
    # 聞き直し待ちの組は、起こせるまで後の行を止める
    mae_t=$tsumari
    [ -n "$naoshi" ] && tsumari=1
    [ $machi = 0 ] && [ $mae_t = 0 ] || continue
    if [ -n "$naoshi" ]; then
      hi= kyo=$(kyou)
      read -r hi 2>/dev/null < "$O/$n.matsu"
      [[ -n $hi && $kyo > $hi ]] || continue
    fi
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
    if [ -n "$naoshi" ] && ! { hinosen "$n" && deba "$n"; }; then
      dame[$n]=1; nokori=$((nokori - 1)); tsumari=$mae_t
      log "聞き直さない：走りの出力 名=$n"
      continue
    fi
    if ! terasu "$n" "$tera" "$dir" "$naoshi"; then
      dame[$n]=1; nokori=$((nokori - 1)); tsumari=$mae_t
      log "起こさない：照らし 名=$n 理由=$riyu"
      continue
    fi
    [ "$(date +%s)" -lt "$END" ] || return
    if [ -n "$naoshi" ]; then
      utsusu "$n" "$kj" || continue
      unset "mita[owari:$n]" "mita[matsu:$n]"
    fi
    okosu "$n" "$J" "$m" "$dir" "$cmd" || { tsumari=1; continue; }
    tsumari=$mae_t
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
