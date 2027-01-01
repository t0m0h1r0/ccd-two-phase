"""#1035 段 2：小さい独立の模型 2 つ（CREST の台本は使わない）。

M1 照らし：R^4、空間 2 つ（次元 3）・3 つの列。1 歩は 1035_hiki.md 2 節の形そのもの。
   d_k/(tau_k/2) と sum_j s_k^(j) G_j の差（|G| で割る）を出す。
   見込み（流す前に固定）：n を 2 倍にすると差は約 1/2（1.7〜2.3 で「合う」）。
M2 散り：替わり J 個、theta_j は独立で一様（置き）、2 次の項 0、G_j は
   (直) 互いに直交で同じ大きさ／(揃) 同じ向きで同じ大きさ。
   語は公開の線：両方 3.3 以上「合う」、両方 2.83 以下「合わない」、ほか「読めない」。
   見込み：J = 1 で 1/4・1/4・1/2。二乗平均の比は 2、隣の差の相関は -1/2。
   (直) は J を増やすと比が 2 に寄り、(揃) は寄らない。
"""
import numpy as np


def expm(S):                                            # S は対称（環境に scipy が無いので固有値で）
    w, v = np.linalg.eigh(S)
    return (v * np.exp(w)) @ v.T


rng = np.random.default_rng(1035)


def proj(dim):
    q, _ = np.linalg.qr(rng.standard_normal((4, dim)))
    return q @ q.T


def m1(J, theta):
    A = rng.standard_normal((4, 4))
    A = A @ A.T / 4 + 0.2 * np.eye(4)
    P = [proj(3) for _ in range(J + 1)]
    L = [-p @ A @ p for p in P]
    y0 = P[0] @ np.array([1.0, -0.7, 0.4, 0.9])
    out = []
    for n in (64, 128, 256):
        tau = 1.0 / n                                   # T = 1
        idx = [(j + 1) * n // (J + 1) for j in range(J)]
        ts = [(i + th) * tau for i, th in zip(idx, theta)]
        brk = [0.0] + ts + [1.0]
        # 正しい解と G_j = DPhi(T<-t_j) kappa_j
        pre, y = [], y0
        for j in range(J + 1):
            y = expm(L[j] * (brk[j + 1] - brk[j])) @ y
            pre.append(y)
            if j < J:
                y = P[j + 1] @ y
        G = []
        for j in range(J):
            g = L[j + 1] @ P[j + 1] @ pre[j] - P[j + 1] @ L[j] @ pre[j]
            for i in range(j + 1, J + 1):
                g = expm(L[i] * (brk[i + 1] - brk[i])) @ g
                if i < J:
                    g = P[i + 1] @ g
            G.append(g)
        sp = lambda t: sum(t >= x - 1e-13 for x in ts)   # t* ちょうどは後の空間
        sol = []
        for k in range(4):
            m, h, y = n * 2 ** k, tau / 2 ** k, y0
            for i in range(m):
                a, b = sp((i + 0.5) * h), sp((i + 1) * h)
                V = np.linalg.solve(np.eye(4) - h / 2 * L[a], P[a] @ y)
                y = P[b] @ (2 * V - y)
            sol.append(y)
        g0 = max(np.linalg.norm(g) for g in G)
        row = []
        for k in range(3):
            pred = np.zeros(4)
            for th, g in zip(theta, G):
                bit = [int(np.floor((th * 2 ** (k + i)) % 1 * 2)) for i in (0, 1)]
                pred += (bit[1] - bit[0]) * g
            row.append(np.linalg.norm((sol[k] - sol[k + 1]) / (tau / 2 ** k / 2) - pred) / g0)
        e = (sol[0] - pre[-1]) / tau
        sg = sum((th if th < 0.5 else th - 1) * g for th, g in zip(theta, G))
        row.append(np.linalg.norm(e - sg) / g0)
        out.append(row)
    return np.array(out)


print("M1  J theta | 差の外れ d0 d1 d2, e0 (n = 256) | 64/128, 128/256 の比")
for J, th in [(1, [x / 32]) for x in (1, 3, 5, 7, 9, 11, 13, 15, 17, 27)] + [
        (1, [0.25]), (1, [0.5]), (1, [0.75]), (2, [5 / 32, 21 / 32]), (3, [1 / 32, 9 / 32, 27 / 32])]:
    r = m1(J, th)
    print(J, th, "|", " ".join(f"{x:.1e}" for x in r[2]), "|",
          " ".join(f"{x:.2f}" for x in r[0] / r[1]), "|", " ".join(f"{x:.2f}" for x in r[1] / r[2]))

print("M2  J 型 | 合う 合わない 読めない | r1 の 10・50・90 % 点 | 二乗平均の比 r1 r2 | 隣の相関 | 差 3 つとも 0")
n = 40000
for J in (1, 2, 3, 10, 60):
    b = rng.integers(0, 2, (n, J, 4))
    s = (b[:, :, 1:] - b[:, :, :-1]).astype(float)
    for kind in ("直", "揃"):
        q = (s ** 2).sum(1) if kind == "直" else s.sum(1) ** 2
        d = np.sqrt(q) / 2.0 ** np.arange(3)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(d[:, 1:] > 0, d[:, :-1] / d[:, 1:], np.where(d[:, :-1] > 0, np.inf, 4.0))  # 0/0 は 2 次の項だけの 4
        ok, ng = (r >= 3.3).all(1).mean(), (r <= 2.83).all(1).mean()
        rms = np.sqrt((d ** 2).mean(0))
        t = s.sum(1)
        c = (t[:, 0] * t[:, 1]).mean() / (t[:, 0] ** 2).mean()
        print(J, kind, "|", f"{ok:.3f} {ng:.3f} {1 - ok - ng:.3f}", "|",
              " ".join(f"{x:.2f}" for x in np.quantile(r[:, 0], [.1, .5, .9], method="nearest")),
              "|", f"{rms[0] / rms[1]:.2f} {rms[1] / rms[2]:.2f}", "|", f"{c:.2f}", "|", f"{(d == 0).all(1).mean():.4f}")
