"""tools/ops/moji.sh の試験。python test_moji.py 空の置き場。道具の写しを置き場に置き、隣の ledger.sh は偽物（本物の台帳は呼ばない）。"""
import os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
T = os.path.abspath(sys.argv[1])
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T + "/ops", exist_ok=True)
shutil.copy(HERE + "/../../../tools/ops/moji.sh", T + "/ops/moji.sh")
YES = f'#!/bin/bash\necho "$1 $3 $4 $5" >> {T}/yobi\n[ "$1" = run ] && [ "$5" = -- ] || exit 9\nshift 5\nexec "$@"\n'
NO = f'#!/bin/bash\necho "$2: NO (nise)"; echo "$2: not started"; exit 1\n'
BAD, N = [], [0]


def ledger(s):
    with open(T + "/ops/ledger.sh", "w") as f:
        f.write(s)
    os.chmod(T + "/ops/ledger.sh", 0o755)


def put(p, s):
    os.makedirs(os.path.dirname(T + "/f/" + p), exist_ok=True)
    with open(T + "/f/" + p, "wb") as f:
        f.write(s.encode())
    return T + "/f/" + p


def run(*a):
    r = subprocess.run(["bash", T + "/ops/moji.sh", *a], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def row(what, ok, more=""):
    N[0] += 1
    print("ok " if ok else "BAD", f"{N[0]:2d}", what, "" if ok else more)
    ok or BAD.append(what)


ledger(YES)
a, b, c = put("d/a.md", "一行\nひみつの字\n"), put("d/b.md", "一行\nひみつの字\n"), put("d/c.md", "一行\nひみつの宇\n")
r, o = run("same", a, b); row("同じ字：符号 0", r == 0 and "同じ" in o, o)
r, o = run("same", a, c); row("一字違い：符号 3 と行の番号。中身は出さない", r == 3 and "2 行め" in o and "ひみつ" not in o, o)
q, s = put("d/q.txt", "ab\n"), put("d/s.txt", "ab xx ab\nab")
r, o = run("count", q, s); row("回数：終わりの改行は除いて数える", r == 0 and o.strip() == "3 回", o)
row("台帳を run で 1 回ずつ通した", open(T + "/yobi").read().count("run 0.001 1 --") == 3, open(T + "/yobi").read())
ledger(NO)
r, o = run("same", a, b); row("台帳が断る：流さず、断りの字と符号をそのまま返す", r == 1 and "not started" in o and "同じ" not in o, o)
ledger(YES)
bad = [put("d/k.json", "{}"), put("d/r.jsonl", "{}"), put("d/log", "x"), put("_out/x.md", "x"), put("980_dan2/x.txt", "x"), put("h/x.md", "x")]
put("h/sub/s_000.npz", "x"); bad.append(put("h/sub/y.md", "x")); bad.append(put("g/deguchi.jsonl", "x") and put("g/y.md", "x"))
os.symlink(T + "/f/g/y.md", T + "/f/d/link.md"); bad.append(T + "/f/d/link.md")
bad.remove(T + "/f/h/x.md")
got = [run("same", a, p) for p in bad]
row("字の文書でない形・走りの出力の置き場（名・中身・リンクの先）は断る", all(r == 2 and "読まない" in o for r, o in got), str([(p[len(T):], r) for p, (r, _) in zip(bad, got) if r != 2]))
row("対照：出力の無い置き場の文書は読める", run("same", T + "/f/h/x.md", T + "/f/h/x.md")[0] == 0)
r1, _ = run("sh", a, b); r2, _ = run("same", a); r3, _ = run("count", put("d/e.txt", "\n"), a); r4, _ = run("same", a, T + "/f/d/nai.md")
row("ほかの働き・引数の不足・空の字・無いファイルは断る", (r1, r2, r3, r4) == (2, 2, 2, 2), str((r1, r2, r3, r4)))
print(f"{N[0]} rows, {len(BAD)} bad")
sys.exit(bool(BAD))
