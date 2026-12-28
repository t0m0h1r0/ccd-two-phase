"""#1034 の直し：前半の替わりにも、端数に依らない定数の項 Q_j を足した時の、定理 1' の照らし。
模型・乱数の種は 1034_mokei.py と同じ（定めの部分だけを読む）。足すのは、前半で替わる歩（段の表が始めの表より後）に tau P_+ q。
Q が CREST の形の歩からどう出るかは見ない（足した物の運ばれ方だけ）。

式（流す前に固定）：E_j^+ = DPi_j E_j^- + rho_j kappa_j + [前半] Q_j + [後半] B_j、rho_j と th_j は前と同じ。
  平均 = E_D + sum (Q'_j + B'_j)/2、散り^2 = sum |G_j|^2/12 + |B'_j - Q'_j|^2/4 - G_j.(B'_j - Q'_j)/4
  J = 1・D = 0 の刻み半分の差：d/(tau/2) = Q' + s G + (2 b1 - b2)(B' - Q')、s = b2 - b1（b1 b2 ＝端数の 2 進の桁）
線（流す前に固定）：
  (a) n 〜 1.1 n の歩数を全部（|th_j - 1/2| < .05 は外す）見て、n × 差 の中央値は隣どうし 10 % 以内、最大の比は 1.3 以下（n = 800・1600・3200）。
  (b) Q を落とした式は寄らない（差の中央値が n で減らない）。
  (c) 歩数 300〜1099 の平均と散りが、散りの大きさを単位に 10 % で合う。
  (d) t = .45（替わり 1 回の後）で、4 つの桁の組のどれでも、n × 差の式からの外れ の最大が、n を 2 倍にしても 1.3 倍以下。
"""
import os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "1034_mokei.py"), encoding="utf-8").read().split("\nprint(\"g'")[0]
exec(compile(src, "1034_mokei.py", "exec"))
q = 0.6 * np.random.default_rng(10343).standard_normal(4)
Qj = [np.r_[P[j + 1] @ q, 0.0] for j in range(3)]


def formula3(tau, withQ=True):
    E, th = np.zeros(5), []
    for j in range(3):
        E = SG[j][0] @ E + SG[j][1]
        sh = aj[j] @ E
        t = (ts[j] / tau - sh) % 1
        th.append(t)
        E = DPi[j] @ E + ((t if t < 0.5 else t - 1) + sh) * kap[j] + (Bj[j] if t >= 0.5 else withQ * Qj[j])
    return SG[3][0] @ E + SG[3][1], np.array(th)


def run3(n, stop=None):
    tau, I = 1.0 / n, np.eye(4)
    Vi = [np.linalg.inv(I + tau / 2 * p @ A @ p) @ p for p in P]
    y, c = y0.copy(), 0.0
    for _ in range(n if stop is None else stop):
        s = int(np.searchsorted(cs, c))
        m = int(np.searchsorted(cs, c + tau / 2 * (k @ y)))
        ym = Vi[m] @ (y + tau / 2 * f)
        c = c + tau * (k @ ym) + tau * tau * Dc
        e = int(np.searchsorted(cs, c))
        y = P[e] @ (2 * ym - y + tau * tau * (P[m] @ Dy) + (tau * b if e > m else 0.0) + (tau * q if m > s else 0.0))
    return np.r_[y, c]


print("|Q_j|", np.round([np.linalg.norm(v) for v in Qj], 3), "|B_j|", np.round([np.linalg.norm(v) for v in Bj], 3))
print("(a)(b) n | 使った数／全部 | n×差：中央値 最大 | Q を落とした式の差の中央値")
for n in (800, 1600, 3200):
    ms, v, w = range(n, int(1.1 * n) + 1, 1 if n < 3200 else 2), [], []
    for m in ms:
        E, th = formula3(1.0 / m)
        if np.abs(th - 0.5).min() < 0.05:
            continue
        r = (run3(m) - end[:5]) * m
        v.append(m * np.linalg.norm(r - E)); w.append(np.linalg.norm(r - formula3(1.0 / m, False)[0]))
    print("  ", n, "|", len(v), len(ms), "|", f"{np.median(v):.3f} {max(v):.3f}", "|", f"{np.median(w):.2e}")

S = [DPi[j] + np.outer(kap[j], aj[j]) for j in range(3)]
prop, X = [None] * 3, SG[3][0]
for j in (2, 1, 0):
    prop[j] = X
    X = X @ S[j] @ SG[j][0]
G, Bp, Qp = ([prop[j] @ z[j] for j in range(3)] for z in (kap, Bj, Qj))
E = np.zeros(5)
for j in range(3):
    E = S[j] @ (SG[j][0] @ E + SG[j][1])
pm = SG[3][0] @ E + SG[3][1] + (sum(Bp) + sum(Qp)) / 2
ps = np.sqrt(sum(g @ g / 12 + (z - u) @ (z - u) / 4 - g @ (z - u) / 4 for g, z, u in zip(G, Bp, Qp)))
R = np.array([(run3(m) - end[:5]) * m for m in range(300, 1100)])
sd = np.sqrt(((R - R.mean(0)) ** 2).sum(1).mean())
print("(c) 平均の外れ／散り", f"{np.linalg.norm(R.mean(0) - pm) / ps:.3f}", "| 散り：数", round(float(sd), 4), "式", round(float(ps), 4))

Dy, Dc = 0 * Dy, 0.0                                    # (d)：D = 0
X = seg(1, 0.45 - ts[0])[0]
g1, b1p, q1p = X @ kap[0], X @ Bj[0], X @ Qj[0]
print("(d) n | 桁の組ごと：数、n×外れ の最大 | 式の係数の大きさ")
for n in (800, 1600, 3200):
    acc = {}
    for m in range(n, int(1.3 * n) + 1, 20):
        t = ts[0] * m % 1
        if min(abs(t - 0.25), abs(t - 0.5), abs(t - 0.75)) < 0.02:
            continue
        i, j = int(2 * t), int(4 * t) % 2
        want = q1p + (j - i) * g1 + (2 * i - j) * (b1p - q1p)
        got = (run3(m, round(0.45 * m)) - run3(2 * m, round(0.9 * m))) * 2 * m
        acc.setdefault((i, j), []).append((m * np.linalg.norm(got - want), np.linalg.norm(want)))
    print("  ", n, "|", " ".join(f"{i}{j}:{len(z)},{max(x[0] for x in z):.3f}" for (i, j), z in sorted(acc.items())),
          "|", " ".join(f"{i}{j}:{z[0][1]:.3f}" for (i, j), z in sorted(acc.items())))
