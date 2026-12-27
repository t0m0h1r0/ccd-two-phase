"""885_quad_count.md の 1 節の表の値だけから、差と傾きを引く。走りの記録は開かない。最後の引数は台帳の名。"""
import math, os, subprocess, sys

REV = "8f7f050fe74145b29c84838d0d8743f3a795a39c"
SRC = "design/checks/885_quad_count.md"
here = os.path.dirname(os.path.abspath(__file__))
text = subprocess.run(["git", "-C", here, "show", f"{REV}:{SRC}"], check=True, capture_output=True, text=True).stdout

rows = {}
for line in text.splitlines():
    c = [x.strip().strip("*") for x in line.strip().strip("|").split("|")]
    if len(c) == 8 and c[0] in ("100", "1000"):
        s4, s8 = c[5].split("・")
        rows[int(c[0]), int(c[1])] = dict(R=float(c[2]), eta=float(c[3]), mq=float(c[4]), s4=float(s4),
                                          s8=float(s8), d=float(c[6].split("（")[0]))
assert sorted(rows) == [(r, n) for r in (100, 1000) for n in (24, 36, 48)]

out = [f"入力 {REV} {SRC}（値はすべて ÷h⁴。傾きは h ∝ 1/格子 と置く）", "", "[分割] 密度比 格子 4等分 8等分 8-4 表の差 表の差/4等分"]
for (r, n), v in sorted(rows.items()):
    out.append(f"{r} {n} {v['s4']:.4f} {v['s8']:.4f} {v['s8']-v['s4']:+.4f} {v['d']:.4f} {v['d']/v['s4']:.3f}")
out += ["", "[格子] 密度比 量 24 36 48 差(36-24) 差(48-36) 傾き(24→36) 傾き(36→48)"]
for r in (100, 1000):
    for k in ("R", "eta", "mq", "s4", "s8"):
        a, b, c = (rows[r, n][k] for n in (24, 36, 48))
        p = lambda x, y, m, n: 4 - math.log(y / x) / math.log(n / m)
        out.append(f"{r} {k} {a:.4f} {b:.4f} {c:.4f} {b-a:+.4f} {c-b:+.4f} {p(a,b,24,36):.2f} {p(b,c,36,48):.2f}")
out += ["", "[36→48 の増えと分割の差] 密度比 量 増え 表の差(36)+表の差(48) 和/増え 増え-和"]
for r in (100, 1000):
    s = rows[r, 36]["d"] + rows[r, 48]["d"]
    for k in ("R", "s4", "s8"):
        g = rows[r, 48][k] - rows[r, 36][k]
        out.append(f"{r} {k} {g:.4f} {s:.4f} {s/g:.2f} {g-s:+.4f}")
out += ["", "[線 .1] 密度比 格子 R 線/R"]
for (r, n), v in sorted(rows.items()):
    out.append(f"{r} {n} {v['R']:.4f} {0.1/v['R']:.2f}")
with open(os.path.join(here, "842_kyuseki_nokori.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(out) + "\n")
