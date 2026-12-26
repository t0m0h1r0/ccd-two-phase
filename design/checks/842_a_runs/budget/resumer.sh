#!/bin/bash
# user's order #145 8096897196: the limit stays 96 until 2026-12-28 00:00 UTC (the tool returns to 24 by itself; no "close"). What the meter pauses when a day is full goes on after 00:01 UTC of the next day.
cd @A@/budget; while [ "$(date -u +%Y%m%d)" -lt 20261229 ]; do d=$(date -u +%Y%m%d); until [ "$(date -u +%Y%m%d)" != $d ]; do sleep 60; done; sleep 90
for p in $(pgrep -x python); do case "$(readlink /proc/$p/cwd)" in @A@/kink|@A@/cstop|@A@/g7|@A@/ginrun) [ "$(awk '{print $3}' /proc/$p/stat)" = T ] && kill -CONT $p && echo "$(date -u +%H:%M) resumed $p $(tr '\0' ' ' </proc/$p/cmdline | cut -c40-180)";; esac; done; ./ledger.sh show; done
