"""#1035 段 2 の 1：刻み tau, tau/2, tau/4, tau/8 の差 3 つ・比 2 つの表。

差の先頭 2 項： d_k = (tau_k/2) [ s_k G + 2^-k Q ]、Q = (3/2) tau C、q = |Q|/|G|、
cosf = G と Q の角の余弦（内積から来るノルム）。スカラーなら cosf = +1, -1。
s_k = b_{k+2} - b_{k+1}（theta の 2 進の桁）。桁を全部反転すると s が全部逆の符号になり、
(q, cosf) を (q, -cosf) にしたのと同じなので、b_1 = 0 の 8 つだけを書く。
比 r_k = |d_{k-1}|/|d_k|。q の範囲は 2 次式の根から（標本ではない）。
"""
import math

INF = math.inf


def num(s, k, c):
    """|s G + 2^-k Q|^2 / |G|^2 の q の係数（q^2, q, 1）"""
    w = 2.0 ** -k
    return (w * w, 2 * s * w * c, s * s)


def val(p, q):
    return p[0] * q * q + p[1] * q + p[2]


def ratio(s0, s1, k, c, q):
    a, b = max(val(num(s0, k, c), q), 0.0), max(val(num(s1, k + 1, c), q), 0.0)
    if b == 0:
        return INF if a > 0 else float("nan")
    return 2 * math.sqrt(a / b)


def cuts(s, c, lines):
    out = {0.0}
    for k in (0, 1):
        A, B = num(s[k], k, c), num(s[k + 1], k + 1, c)
        for L in lines:
            p = [4 * x - L * L * y for x, y in zip(A, B)]
            if abs(p[0]) < 1e-14:
                r = [] if p[1] == 0 else [-p[2] / p[1]]
            else:
                D = p[1] ** 2 - 4 * p[0] * p[2]
                if D < 0:
                    continue
                r = [(-p[1] + e * math.sqrt(D)) / (2 * p[0]) for e in (1, -1)]
            out |= {x for x in r if x > 1e-12}
    return sorted(out) + [INF]


def where(s, c, lines, ok):
    cs = cuts(s, c, lines)
    res = []
    for lo, hi in zip(cs, cs[1:]):
        mid = lo + 1 if hi == INF else 0.5 * (lo + hi)
        if ok(ratio(s[0], s[1], 0, c, mid), ratio(s[1], s[2], 1, c, mid)):
            if res and res[-1][1] == lo:
                res[-1][1] = hi
            else:
                res.append([lo, hi])
    return " ".join(f"({a:.3g},{b:.3g})" for a, b in res) or "-"


LO, HI = 2 ** 1.25, 2 ** 1.75
print("bits  s         | r(q->0)       | cosf | both>=3.3 | both>=2.83 | both in [2^1.25,2^1.75]")
for n in range(8):
    b = [(n >> (3 - i)) & 1 for i in range(4)]
    s = [b[i + 1] - b[i] for i in range(3)]
    for c in (1, 0, -1):
        lead = [ratio(s[0], s[1], 0, c, 1e-7), ratio(s[1], s[2], 1, c, 1e-7)]
        print("".join(map(str, b)), s, [f"{x:.3g}" for x in lead], c,
              "|", where(s, c, (3.3,), lambda x, y: min(x, y) >= 3.3),
              "|", where(s, c, (2.83,), lambda x, y: min(x, y) >= 2.83),
              "|", where(s, c, (LO, HI), lambda x, y: LO <= min(x, y) and max(x, y) <= HI))
