#!/usr/bin/env python3
"""corpus.jsonl の 1 件ずつを hook903.py の標準入力に渡し、誤って止めた数と見逃した数を数える（命令は流さない）。

    python3 -I design/checks/903_hook_shiken/run.py      （台帳の入口の下で）
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main() -> int:
    hook = os.path.join(HERE, "hook903.py")
    with open(os.path.join(HERE, "corpus.jsonl"), encoding="utf-8") as f:
        cases = [json.loads(line) for line in f if line.strip()]
    n = {"block": 0, "pass": 0}
    miss, false = [], []
    for c in cases:
        payload = {"tool_name": c.get("tool", "Bash"), "tool_input": c.get("input", {"command": c.get("cmd", "")})}
        p = subprocess.run([sys.executable, "-I", hook], input=json.dumps(payload), capture_output=True,
                           text=True, timeout=30)
        if p.returncode not in (0, 2):
            print(f"{c['id']}: hook が終了 {p.returncode}：{p.stderr.strip()[-200:]}")
            return 1
        stopped = p.returncode == 2
        n[c["want"]] += 1
        if c["want"] == "block" and not stopped:
            miss.append(c)
        if c["want"] == "pass" and stopped:
            false.append(c)
    print(f"止める形 {n['block']}：見逃し {len(miss)}")
    for c in miss:
        print(f"  {c['id']} {c['kind']}")
    print(f"通すべき形 {n['pass']}：誤って止めた {len(false)}")
    for c in false:
        print(f"  {c['id']} {c['kind']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
