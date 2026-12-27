#!/bin/bash
# before any value: the table is the fixed one, and the section of the sealed values in main's docs/now.md is the one looked through on 2026-12-27 (none of the six runs is in it). Any change: stop and look again (stopped once at a994578f: only the row of the viscosity jump had changed; hash renewed).
set -e; cd "$(dirname "${BASH_SOURCE[0]}")/../../.."; git fetch -q origin main qa/685-time-table
[ "$(git show 545fe97d9ef6a28f742be83783fb5c5f48cc7d29:design/checks/885_e_quad/TABLE.md | sha256sum | cut -d' ' -f1)" = 0a8335fb3e7439260688525887313a5f6ea2eab2c6cff41eeec4b27e77e0e5a8 ] || { echo "table differs"; exit 1; }
[ "$(git show origin/main:docs/now.md | awk '/^## /{f=0} /^## 未開封の値/{f=1} f' | sha256sum | cut -d' ' -f1)" = 1c00931389c760604d63f8b250e90df8526e059eea61e6a2b29b8e038f602d86 ] || { echo "sealed list changed"; exit 1; }
echo "guard ok"
