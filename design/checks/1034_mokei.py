"""#1034（T3）の小さい独立の模型。CREST の台本は読まない・呼ばない。numpy だけ。

状態 x = (y, c)、y は R^4、c は数 1 つ（界面の代わり）。表 j（0..3）は c が境 c*_1 < c*_2 < c*_3 を幾つ越えたかで決まる。
表 j の中：y' = P_j (f - A y)、c' = k.y。境で y -> P_{j+1} y。空間は 3 次元で入れ子でない。
1 歩：予測 c~ = c0 + tau/2 k.y0 の表で段、c1 = c0 + tau k.y_m、c1 の表で終わりの射影（2 y_m - y0）。
わざと足す物（CREST の Theta の代わり）：毎歩 tau^2 (P D_y, D_c)、後半で替わる歩に tau P_+ b。

式（流す前に固定。紙 1034_taiiki.md の定理 1）：
  E_j^+ = DPi_j E_j^- + rho_j kappa_j + [後半] B_j、rho_j = sigma(th_j) + a_j E_j^-、
  th_j = frac(t_j/tau - a_j E_j^-)、a_j = grad g_j / g'_-、区間の中は E' = F' E + D。
見込みと線：
  (1) 誤差/tau と E(T) の差の、n 〜 1.1 n の歩数の中の最大が、n を 2 倍にすると 1/1.6 〜 1/2.5。
      th_j が 1/2 から 20/n より近い歩数は外して数える（どちらの側かが O(tau) で決まる所）。
  (2) th_j を frac(t_j/tau) と置いた式（前の誤差を入れない）は、寄らない（差の最大が半分にならない）。
  (3) 歩数を動かした時の (誤差/tau) の平均と、平均のまわりの 2 乗平均の根が、
      E_D + sum B'_j/2 と sqrt( sum |G_j|^2/12 + |B'_j|^2/4 - G_j.B'_j/4 ) に 10 % で合う。
  (4) th_j(tau/2) = frac( 2 th_j(tau) + a_j (2 E_j^-(tau) - E_j^-(tau/2)) )：式から厳密。数で見るだけ。
"""
import numpy as np

rng = np.random.default_rng(1034)


def expm(A):
    B, E, t = A / 256, np.eye(len(A)), np.eye(len(A))
    for j in range(1, 20):
        t = t @ B / j
        E = E + t
    for _ in range(8):
        E = E @ E
    return E


def build():
    while True:
        base = np.array([0.35, -0.2, 0.3, 0.86])
        P = []
        for _ in range(4):
            v = base + 0.55 * rng.standard_normal(4)
            P.append(np.eye(4) - np.outer(v, v) / (v @ v))
        A = rng.standard_normal((4, 4))
        A = A @ A.T / 3 + 0.3 * np.eye(4)
        f, k = rng.standard_normal(4) * 1.5, rng.standard_normal(4)
        y0 = P[0] @ rng.standard_normal(4)
        L = []                                         # (y, c, 1) の線形の流れ
        for p in P:
            M = np.zeros((6, 6))
            M[:4, :4], M[:4, 5], M[4, :4] = -p @ A @ p, p @ f, k
            L.append(M)
        want, t0, z, ts, cs, pre, ok = [0.2371, 0.5133, 0.7717], 0.0, np.r_[y0, 0.0, 1.0], [], [], [], True
        for j, t in enumerate(want):                   # 境は、正しい解が want の時刻に越えるように置く
            for s in np.linspace(0, t - t0, 40):
                ok &= k @ (expm(L[j] * s) @ z)[:4] > 0.25
            z = expm(L[j] * (t - t0)) @ z
            gm, gp = k @ z[:4], k @ (P[j + 1] @ z[:4])
            ok &= gp > 0.7 * gm and np.linalg.norm(z[:4] - P[j + 1] @ z[:4]) > 0.15
            ts.append(t); cs.append(z[4]); pre.append(z.copy())
            z = np.r_[P[j + 1] @ z[:4], z[4:]]
            t0 = t
        for s in np.linspace(0, 1 - t0, 40):
            ok &= k @ (expm(L[3] * s) @ z)[:4] > 0.25
        if ok:
            return P, A, f, k, y0, L, np.array(ts), np.array(cs), pre, expm(L[3] * (1 - t0)) @ z


P, A, f, k, y0, L, ts, cs, pre, end = build()
Dy, Dc, b = 0.6 * rng.standard_normal(4), 0.4, 0.5 * rng.standard_normal(4)
F = lambda j, z: (L[j] @ z)[:5]
DPi = [np.block([[P[j + 1], np.zeros((4, 1))], [np.zeros((1, 4)), np.ones((1, 1))]]) for j in range(3)]
post = [np.r_[P[j + 1] @ pre[j][:4], pre[j][4:]] for j in range(3)]
kap = [F(j + 1, post[j]) - DPi[j] @ F(j, pre[j]) for j in range(3)]
aj = [np.r_[np.zeros(4), 1.0] / F(j, pre[j])[4] for j in range(3)]
Bj = [np.r_[P[j + 1] @ b, 0.0] for j in range(3)]


def seg(j, s):                                         # E' = F'E + D の区間の写し：(行列, 足し)
    M = np.zeros((6, 6))
    M[:5, :5] = L[j][:5, :5]
    M[:5, 5] = np.r_[P[j] @ Dy, Dc]
    X = expm(M * s)
    return X[:5, :5], X[:5, 5]


SG = [seg(j, s) for j, s in enumerate(np.diff(np.r_[0.0, ts, 1.0]))]


def formula(tau, feed=True):
    E, th, Em = np.zeros(5), [], []
    for j in range(3):
        E = SG[j][0] @ E + SG[j][1]
        sh = aj[j] @ E
        t = (ts[j] / tau - (sh if feed else 0.0)) % 1
        s = t if t < 0.5 else t - 1
        th.append(t); Em.append(E.copy())
        E = DPi[j] @ E + (s + sh) * kap[j] + (t >= 0.5) * Bj[j]
    return SG[3][0] @ E + SG[3][1], np.array(th), Em


def run(n):
    tau, I = 1.0 / n, np.eye(4)
    Vi = [np.linalg.inv(I + tau / 2 * p @ A @ p) @ p for p in P]
    y, c = y0.copy(), 0.0
    for _ in range(n):
        m = int(np.searchsorted(cs, c + tau / 2 * (k @ y)))
        ym = Vi[m] @ (y + tau / 2 * f)
        s0 = int(np.searchsorted(cs, c))
        c1 = c + tau * (k @ ym) + tau * tau * Dc
        e = int(np.searchsorted(cs, c1))
        y = P[e] @ (2 * ym - y + tau * tau * (P[m] @ Dy) + (tau * b if e > m else 0.0))
        c = c1
    return (np.r_[y, c] - end[:5]) / tau


print("g' 前", np.round([F(j, pre[j])[4] for j in range(3)], 3), "後", np.round([F(j + 1, post[j])[4] for j in range(3)], 3),
      "|kappa|", np.round([np.linalg.norm(v) for v in kap], 3), "|(1-P)y|", np.round([np.linalg.norm(pre[j][:4] - post[j][:4]) for j in range(3)], 3))
print("(1)(2) n | 使った数／外した数 | 差の最大（前の誤差を入れた式） | 同（入れない式） | |E| の平均")
for n in (400, 800, 1600, 3200):
    d1, d2, sz, out = [], [], [], 0
    for m in np.unique(np.linspace(n, 1.1 * n, 25).astype(int)):
        E, th, _ = formula(1.0 / m)
        if np.abs(th - 0.5).min() < 20.0 / n:
            out += 1
            continue
        r = run(m)
        d1.append(np.linalg.norm(r - E)); d2.append(np.linalg.norm(r - formula(1.0 / m, False)[0])); sz.append(np.linalg.norm(r))
    print(n, "|", len(d1), out, "|", f"{max(d1):.2e}", "|", f"{max(d2):.2e}", "|", f"{np.mean(sz):.3f}")

# (3) 伝播 M（跳びの線形化 S_j = DPi_j + kappa_j a_j を通す）
S = [DPi[j] + np.outer(kap[j], aj[j]) for j in range(3)]
prop = [None] * 3
Q = SG[3][0]
for j in (2, 1, 0):
    prop[j] = Q
    Q = Q @ S[j] @ SG[j][0]
G, Bp = [prop[j] @ kap[j] for j in range(3)], [prop[j] @ Bj[j] for j in range(3)]
E = np.zeros(5)
for j in range(3):
    E = S[j] @ (SG[j][0] @ E + SG[j][1])
ED = SG[3][0] @ E + SG[3][1]
R = np.array([run(m) for m in range(300, 1100)])
mean, sd = R.mean(0), np.sqrt(((R - R.mean(0)) ** 2).sum(1).mean())
pm = ED + sum(Bp) / 2
ps = np.sqrt(sum(g @ g / 12 + q @ q / 4 - g @ q / 4 for g, q in zip(G, Bp)))
print("(3) 平均：数", np.round(mean, 4), "式", np.round(pm, 4), "| 散り：数", round(float(sd), 4), "式", round(float(ps), 4))
print("    |G_j|", np.round([np.linalg.norm(g) for g in G], 3), "|B'_j|", np.round([np.linalg.norm(g) for g in Bp], 3), "|E_D|", round(float(np.linalg.norm(ED)), 3),
      "| 最悪の和", round(float(np.linalg.norm(ED) + sum(max(np.linalg.norm(g), 2 * np.linalg.norm(q - g / 2)) / 2 for g, q in zip(G, Bp))), 3), "| 数の最大", round(float(np.linalg.norm(R, axis=1).max()), 3))
print("(4) n | th(tau) | th(tau/2) | frac(2 th) | 式")
for n in (401, 777, 1003):
    _, t1, e1 = formula(1.0 / n)
    _, t2, e2 = formula(0.5 / n)
    q = [(2 * t1[j] + aj[j] @ (2 * e1[j] - e2[j])) % 1 for j in range(3)]
    print(n, np.round(t1, 3), np.round(t2, 3), np.round(2 * t1 % 1, 3), np.round(q, 3))
