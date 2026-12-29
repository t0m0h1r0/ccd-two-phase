#!/bin/bash
# jogen980.sh GB 命令 …：走り 1 本ごとの上限（RLIMIT_AS、GB）を付けて流す。dan980.Dan.run が、台帳の「--」の後に入れる。付けられなければ始めない
set -u; [[ "${1:-}" =~ ^[1-9][0-9]?$ ]] || { echo "NOT STARTED 上限の GB が無い"; exit 2; }
ulimit -v $(($1*1048576)) && [ "$(ulimit -v)" = $(($1*1048576)) ] || { echo "NOT STARTED 上限を付けられない"; exit 2; }; shift; exec "$@"
