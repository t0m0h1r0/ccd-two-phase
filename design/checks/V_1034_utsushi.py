"""#1034: 直す字（正本の 4 節）を親の紙に機械で当て、対象の紙と突き合わせる。標準の部品だけ。"""
import difflib
import re
import subprocess
import sys

REPO = sys.argv[1]
PAPER = "design/checks/1034_taiiki.md"
SRC = "90a216ff5fa2cbc049757695456e8c16399b47a2:design/checks/V_1034_sabun.md"
OLD = "0f79e8bae22261031c48d0492c79133334c08f1f:" + PAPER
NEW = "2170474494c29b1e436ab0e4103d9ae754a89217:" + PAPER


def show(rev):
    return subprocess.run(["git", "-C", REPO, "show", rev], check=True,
                          capture_output=True).stdout.decode("utf-8")


def quotes(line):
    """外側の「」の中身を順に返す（入れ子を数える）。"""
    out, depth, start = [], 0, 0
    for i, c in enumerate(line):
        if c == "「":
            if depth == 0:
                start = i + 1
            depth += 1
        elif c == "」":
            depth -= 1
            if depth == 0:
                out.append(line[start:i])
    return out


src, old, new = show(SRC), show(OLD), show(NEW)
sec4 = src[src.index("\n## 4. 指摘"):src.index("\n## 5. ")]
major1 = sec4[sec4.index("### Major 1"):sec4.index("### Major 2")]
major2 = sec4[sec4.index("### Major 2"):sec4.index("### Minor")]
minor = sec4[sec4.index("### Minor"):]
block = lambda s: [l.strip()[2:] for l in s.split("\n") if l.strip().startswith("> ")]
m = {re.match(r"- \*\*(m\d)\*\*", l).group(1): quotes(l)
     for l in minor.split("\n") if l.startswith("- **m")}


def span(quote):
    """「頭…尾」を親の紙の実の字に戻す。"""
    if "…" not in quote:
        return quote
    head, tail = quote.split("…")
    if head not in old:
        head = head.removesuffix("**")  # 引用が太字を閉じるために足した **
    assert old.count(head) == 1, head
    a = old.index(head)
    return old[a:old.index(tail, a) + len(tail)]


jobs = []  # (札, 元の字, 直した字)
q1 = quotes([l for l in major1.split("\n") if l.startswith("**直す字**")][0])
assert len(block(major1)) == 1
jobs.append(("Major 1", span(q1[-1]), block(major1)[0]))
items = [l for l in major2.split("\n") if re.match(r"\d\. ", l)]
blocks = block(major2)
assert len(items) == 3 and len(blocks) == 3
for n, (l, b) in enumerate(zip(items, blocks), 1):
    jobs.append(("Major 2-%d" % n, span(quotes(l)[-1]), b))
for k in ("m1", "m2"):
    jobs.append((k, m[k][-2], m[k][-1]))
assert len(m["m3"]) == 4
jobs.append(("m3-1", m["m3"][0], m["m3"][1]))
jobs.append(("m3-2", m["m3"][2], m["m3"][3]))
jobs.append(("m4-1", m["m4"][0], m["m4"][1]))
row, add = m["m4"][2], m["m4"][3]
assert row == "**ζ の大きさ**"
rows = [l for l in old.split("\n") if row in l]
assert len(rows) == 1
jobs.append(("m4-2（行の末に足す）", rows[0], rows[0] + add))
for k in ("m5", "m6", "m7"):
    jobs.append((k, m[k][-2], m[k][-1]))
after, ins = m["m8"][0], m["m8"][1]
jobs.append(("m8（後に足す）", after, after + ins))


def place(text, pos):
    head = text[:pos].split("\n")
    sec = [l for l in head if l.startswith("## ")]
    return "%s ／ %d 行" % (sec[-1][3:] if sec else "頭", len(head))


built = old
for name, a, b in jobs:
    n_old, n_built = old.count(a), built.count(a)
    assert n_old == 1 and n_built == 1, (name, n_old, n_built)
    built = built.replace(a, b)
    print("%s | 親に元の字 %d | 対象に直した字 %d | 対象の元の字 %d | %s" % (
        name, n_old, new.count(b), new.count(a),
        place(new, new.index(b)) if b in new else "-"))

print("当てた物と対象が同じ:", built == new)
sm = difflib.SequenceMatcher(a=built.split("\n"), b=new.split("\n"), autojunk=False)
for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if tag != "equal":
        print(tag, "当てた物", (i1 + 1, i2), "対象", (j1 + 1, j2))
        for l in built.split("\n")[i1:i2]:
            print("  - " + l)
        for l in new.split("\n")[j1:j2]:
            print("  + " + l)
