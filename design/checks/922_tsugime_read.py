"""922 の模型の出力を、固定した読みの表（922_tsugime.md の 1 節）のとおりに読む。使い方：python 922_tsugime_read.py <model.out>"""
import json
import statistics
import sys

rows = [json.loads(line) for line in open(sys.argv[1], encoding="utf-8") if line.strip()]
R = {(r["N"], r["shift"], r["eps"]): r for r in rows if "N" in r}
NS, SH, EP = (24, 36, 48, 60), (0.0, 0.3, -0.3), (0.01, 0.1)
OBS1 = {24: 1.42e-11, 36: 9.5e-14}          # ①の n24・n36 の |E(T) − after(T)|


def eight(r):
    return r["s"][:-1]                        # 等間隔の 8 つ（最後の 1 つは T の継ぎ目）


def pos(r):
    return r["M"] * sum(max(x, 0.0) for x in eight(r)) / 8.0


def share(r):
    a = [abs(x) for x in eight(r)]
    return sum(max(x, 0.0) for x in eight(r)) / sum(a)


print("番1  A の T の継ぎ目 ÷ ①の値:", {n: "%.1e" % (abs(R[n, 0.0, 0.0]["s"][-1]) / OBS1[n]) for n in OBS1})
have = [n for n in NS if all((n, h, e) in R for h in SH for e in (0.0,) + EP)]
print("揃った格子:", have)
for e in EP:
    print("eps", e)
    for h in SH:
        p = {n: pos(R[n, h, e]) for n in have}
        print("  ずらし %+.1f  Σmax(s,0):" % h, {n: "%.2e" % p[n] for n in have},
              " 36/24 = %.2e" % (p[36] / p[24]) if p[24] else " 24 が 0",
              " 48/36 = %.2e" % (p[48] / p[36]) if 48 in p and p[36] else " 36 が 0（48/36 は決まらない）",
              " 正の割合:", {n: "%.2f" % share(R[n, h, e]) for n in have})
    d = {}
    for h in SH:
        m = {n: sum(abs(a - b) for a, b in zip(eight(R[n, h, e]), eight(R[n, h, 0.0]))) / 8 for n in have}
        d[h] = m
        print("  ずらし %+.1f  B−A の 1 歩の平均:" % h, {n: "%.2e" % m[n] for n in have}, " 36/24 = %.3f" % (m[36] / m[24]),
              " 48/36 = %.3f" % (m[48] / m[36]) if 48 in m else "")
    print("  番3  36/24 の真ん中の値 = %.3f" % statistics.median(d[h][36] / d[h][24] for h in SH))
