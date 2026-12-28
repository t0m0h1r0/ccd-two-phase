#!/usr/bin/env python3
"""V-980-m4-b：走り 1 本の記録から、止まった事を示す欄だけを出す。行の中身と why の字は出さない。
使い方：python -I V_980_m4_b.py <記録の log のファイル>"""
import json
import sys

WORDS = ("memory", "memoryerror", "timeout", "時間切れ", "keyboardinterrupt", "signal")


def main(path):
    died, done, stop_why, value = False, False, False, None
    with open(path, encoding="utf-8", errors="replace") as h:
        for line in h:
            try:
                q = json.loads(line)
            except Exception:
                continue
            if not isinstance(q, dict):
                continue
            if "done" in q:
                done = True
            if "died" in q:
                if not died:
                    v = q["died"]
                    value = v if type(v) is int else "型 " + type(v).__name__
                died = True
                why = str(q.get("why", "")).lower()
                if any(w in why for w in WORDS):
                    stop_why = True
    print("died の行が在る:", died)
    print("died の値（歩の番号）:", value)
    print("done の行が在る:", done)
    print("why に資源・時間・割り込みの語が在る:", stop_why)


if __name__ == "__main__":
    try:
        main(sys.argv[1])
    except BaseException as e:  # 中身を出さないため、型の名だけ
        print("例外:", type(e).__name__)
        sys.exit(1)
