#!/bin/bash
# before any value: the table is the fixed one, and the section of the sealed values in main's docs/now.md is the one looked through on 2026-12-27 (none of the six runs is in it). Any change: stop and look again.
set -e; cd "$(dirname "${BASH_SOURCE[0]}")/../../.."; git fetch -q origin main qa/685-time-table
[ "$(git show 545fe97d9ef6a28f742be83783fb5c5f48cc7d29:design/checks/885_e_quad/TABLE.md | sha256sum | cut -d' ' -f1)" = 0a8335fb3e7439260688525887313a5f6ea2eab2c6cff41eeec4b27e77e0e5a8 ] || { echo "table differs"; exit 1; }
[ "$(git show origin/main:docs/now.md | awk '/^## /{f=0} /^## 未開封の値/{f=1} f' | sha256sum | cut -d' ' -f1)" = 378b4bb31a2e2755ed6e999cd6505eb0e402e8c7f7e6884df6085bd12b86fe78 ] || { echo "sealed list changed"; exit 1; }
echo "guard ok"
