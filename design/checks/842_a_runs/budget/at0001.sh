#!/bin/bash
# B 8098948271: the 256-sample kink set starts from 2026-12-27 00:01 UTC, inside the limit
cd @A@/budget; while [ "$(date -u +%Y%m%d%H%M)" -lt 202612270001 ]; do sleep 20; done; echo "B 8098948271, E 8098939964" > ok_kink256; date -u
