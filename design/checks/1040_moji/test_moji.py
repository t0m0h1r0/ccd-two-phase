"""tools/ops/moji.sh の試験。python test_moji.py 空の置き場。道具の写しを置き場に置き、MOJI_LEDGER で偽の ledger.sh を渡す（本物の台帳は呼ばない）。呼んだ側の環境と HOME は引き継がない。
最初の 2 行で偽物が使われる事を確かめ、外れたら残りを流さずに終わる。"""
import os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
T = os.path.abspath(sys.argv[1])
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"
os.makedirs(T + "/ops", exist_ok=True)
shutil.copy(HERE + "/../../../tools/ops/moji.sh", T + "/ops/moji.sh")
MARK = '#!/bin/bash\necho NISE-SHIRUSHI; exit 7\n'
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


os.makedirs(T + "/home")
ENV = {"PATH": "/usr/bin:/bin", "HOME": T + "/home", "LANG": "C.UTF-8", "MOJI_LEDGER": T + "/ops/ledger.sh"}


def run(*a, env=ENV):
    r = subprocess.run(["bash", T + "/ops/moji.sh", *a], capture_output=True, text=True, timeout=60, env=env)
    return r.returncode, r.stdout + r.stderr


def row(what, ok, more=""):
    N[0] += 1
    print("ok " if ok else "BAD", f"{N[0]:2d}", what, "" if ok else more)
    ok or BAD.append(what)


def yobi():
    return open(T + "/yobi").read() if os.path.exists(T + "/yobi") else ""


def stop():
    print(f"{N[0]} rows, {len(BAD)} bad（偽の台帳を確かめられないので止めた）")
    sys.exit(1)


# 偽物の確かめ 1：流す前に、写しの字を見る。台帳を呼ぶのは MOJI_LEDGER の 1 行だけ。
code = [x.strip() for x in open(T + "/ops/moji.sh", encoding="utf-8") if not x.lstrip().startswith("#")]
yobu = [x for x in code if "ledger" in x.lower() and x.startswith("exec ")]
row("台帳を呼ぶのは MOJI_LEDGER の 1 行だけ", len(yobu) == 1 and yobu[0].startswith('exec bash "$MOJI_LEDGER" run ') and not any("ledger.sh" in x for x in code), str(yobu))
BAD and stop()

a, b, c = put("d/a.md", "一行\nひみつの字\n"), put("d/b.md", "一行\nひみつの字\n"), put("d/c.md", "一行\nひみつの宇\n")
# 偽物の確かめ 2：印だけを返す偽の台帳で 1 回流し、印と符号が返る事を見る。
# 偽物の確かめ 2：印だけを返す偽の台帳で 1 回流し、印と符号が返る事を見る。
ledger(MARK)
r, o = run("same", a, b); row("偽の台帳が使われている（印と符号 7）", r == 7 and "NISE-SHIRUSHI" in o and "同じ" not in o, o)
BAD and stop()

ledger(YES)
r, o = run("same", a, b); row("同じ字：符号 0", r == 0 and "同じ" in o, o)
r, o = run("same", a, c); row("一字違い：符号 3 と行の番号。中身は出さない", r == 3 and "2 行め" in o and "ひみつ" not in o, o)
q, s = put("d/q.txt", "ab\n"), put("d/s.txt", "ab xx ab\nab")
r, o = run("count", q, s); row("回数：終わりの改行は除いて数える", r == 0 and o.strip() == "3 回", o)
row("台帳を run で 1 回ずつ通した", yobi().count("run 0.001 1 --") == 3, yobi())
r1, o1 = run("count", put("d/n.txt", "ひみつ\n"), s); r2, o2 = run("count", put("d/aa.txt", "aa\n"), put("d/aaaa.txt", "aaaa\n"))
row("回数：無ければ 0 回（符号 0）、重なりは数えない", (r1, o1.strip(), r2, o2.strip()) == (0, "0 回", 0, "2 回"), str((r1, o1, r2, o2)))

ledger(NO)
r, o = run("same", a, c); row("台帳が断る（same）：流さず、断りの字と符号をそのまま返す", r == 1 and "not started" in o and "違う" not in o, o)
r, o = run("count", q, s); row("台帳が断る（count）：流さず、断りの字と符号をそのまま返す", r == 1 and "not started" in o and " 回" not in o, o)

ledger(YES)
bad = [put("d/k.json", "{}"), put("d/r.jsonl", "{}"), put("d/log", "x"), put("_out/x.md", "x"), put("980_dan2/x.txt", "x"), put("h/x.md", "x")]
put("h/sub/s_000.npz", "x"); bad.append(put("h/sub/y.md", "x")); bad.append(put("g/deguchi.jsonl", "x") and put("g/y.md", "x"))
os.symlink(T + "/f/g/y.md", T + "/f/d/link.md"); bad.append(T + "/f/d/link.md")
bad.remove(T + "/f/h/x.md")
got = [run("same", a, p) for p in bad]
row("字の文書でない形・走りの出力の置き場（名・中身・リンクの先）は断る", all(r == 2 and "読まない" in o for r, o in got), str([(p[len(T):], r) for p, (r, _) in zip(bad, got) if r != 2]))

more = [put(p, "ひみつ") for p in ("runs/x.md", "dan1/x.md", "dan2/x.md", "dougu/x.md", "y_deta/x.md", "y_dan1/x.md")]
put("m1/z.npy", "x"); more.append(put("m1/x.md", "ひみつ"))
put("m2/namae.jsonl", "x"); more.append(put("m2/x.md", "ひみつ"))
put("m3/s.npz", "x"); more.append(put("m3/p/q/x.md", "ひみつ"))
got = [run("same", a, p) for p in more]
row("ほかの置き場の名・印（.npy、namae.jsonl、2 つ上の置き場）も断り、中身は出さない", all(r == 2 and "読まない" in o and "ひみつ" not in o for r, o in got), str([(p[len(T):], r) for p, (r, _) in zip(more, got) if r != 2]))
z = put("g/z.md", "ひみつの字\n")
got = [run("same", z, a), run("count", z, a), run("count", q, z)]
row("1 つ目の引数と count でも断り、中身は出さない", all(r == 2 and "読まない" in o and "ひみつ" not in o for r, o in got), str(got))

row("対照：出力の無い置き場の文書は読める", run("same", T + "/f/h/x.md", T + "/f/h/x.md")[0] == 0)
r1, _ = run("sh", a, b); r2, _ = run("same", a); r3, _ = run("count", put("d/e.txt", "\n"), a); r4, _ = run("same", a, T + "/f/d/nai.md")
row("ほかの働き・引数の不足・空の字・無いファイルは断る", (r1, r2, r3, r4) == (2, 2, 2, 2), str((r1, r2, r3, r4)))
mae = yobi()
got = [run(*x) for x in ((), ("same",), ("same", a), ("count", a), ("same", a, b, a), ("sh", a, b))]
row("引数の欠け・余り・ほかの働きは、使い方を出して台帳を呼ばない", all(r == 2 and "usage:" in o for r, o in got) and yobi() == mae, str(got))
ledger(YES)
mae = yobi()
nai = [{k: v for k, v in ENV.items() if k != "MOJI_LEDGER"}, {**ENV, "MOJI_LEDGER": ""}, {**ENV, "MOJI_LEDGER": T + "/ops/nai.sh"}]
got = [run("same", a, b, env=e) for e in nai]
row("台帳の入口が無い・空・ファイルでない：隣の ledger.sh を代わりに呼ばず、止まる", all(r == 2 and "台帳の入口が無い" in o and "同じ" not in o for r, o in got) and yobi() == mae, str(got))
got = [run("same", a, put(p, "ひみつ")) for p in ("d/leak-local.toml", "d/LeakList.toml")]
row("名が leak で始まる .toml は断り、中身は出さない", all(r == 2 and "読まない" in o and "ひみつ" not in o for r, o in got), str(got))
row("対照：ほかの名の .toml は読める", run("same", put("d/project.toml", "x"), T + "/f/d/project.toml")[0] == 0)
print(f"{N[0]} rows, {len(BAD)} bad")
sys.exit(bool(BAD))
