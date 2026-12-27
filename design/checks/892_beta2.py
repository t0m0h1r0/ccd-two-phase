"""892_beta2.md の 5 節の照らし（1 コア・1 分以内）。

1. 道具の行と、時間の模型：`842_hanji.py`（枝 t/842-hanji、c1440da4）の 6・7 節の模型をそのまま写し（fem・step・const・tie_ab・tie_c は同じ字）、
   段の空間の並びだけを替える：A を P−1 歩、B を 1 歩（A, B の共通の空間では界面が動かない組）。
   CREST の空間（結び・M_C・K*・曲がり）は入っていない。見るのは「替わる歩がまばらなら、半次が戻るか」という仕組みだけ。
2. 切り抜きの不等式（3 節の (3.2)）：<a, b~> >= h|a|^2_{外} − C1 h|a|^2_{Z}。乱数の周期の関数で。
3. 窓の不等式（3 節の補題 S）。乱数の列で。
"""
import numpy as np

GAM, MU, RH, RL, CT = 0.1, 0.01, 1.0, 0.01, 1.8   # 190 の 1 節の値（表面張力・粘性・密度・tau/h^2）


def fem(k, tau, m=34):
    """M（質量）・A（粘性）・界面の節点の値の番号。節点は界面へ幾何の列で詰める。"""
    lay = min(np.sqrt(MU / RH * tau), 1 / k) / 4
    a = np.concatenate([[0], np.geomspace(lay, 9 / k, m)])
    y = np.concatenate([-a[:0:-1], a])
    n = len(y)
    M, A = np.zeros((2 * n, 2 * n)), np.zeros((2 * n, 2 * n))
    x, w = np.polynomial.legendre.leggauss(6)
    x, w = (x + 1) / 2, w / 2
    for i in range(n - 1):
        l = y[i + 1] - y[i]
        f = np.array([1 - 3 * x**2 + 2 * x**3, l * (x - 2 * x**2 + x**3), 3 * x**2 - 2 * x**3, l * (x**3 - x**2)])
        d = np.array([-6 * x + 6 * x**2, l * (1 - 4 * x + 3 * x**2), 6 * x - 6 * x**2, l * (3 * x**2 - 2 * x)]) / l
        e = np.array([-6 + 12 * x, l * (-4 + 6 * x), 6 - 12 * x, l * (6 * x - 2)]) / l**2
        r = RL if y[i] < 0 else RH
        q = slice(2 * i, 2 * i + 4)
        M[q, q] += r * l * ((d * w) @ d.T + k * k * (f * w) @ f.T)
        g = e + k * k * f
        A[q, q] += MU * l * ((g * w) @ g.T + 4 * k * k * (d * w) @ d.T)
    keep = np.arange(2, 2 * n - 2)
    return M[np.ix_(keep, keep)], A[np.ix_(keep, keep)], 2 * (m) - 2


def step(M, A, i0, k, tau, tie=None):
    """1 歩の行列（状態は (P, N)）と、Nbar を読む行。tie ＝段の空間を決める 1 本の式（tie @ P = 0）。"""
    n = len(M)
    S = 2 * M + tau * A
    S = S.copy()
    S[i0, i0] += tau * GAM * k**2 * tau * k**2 / 2
    R = np.zeros((n, n + 1))
    R[:, :n] = 2 * M
    R[i0, n] = tau * GAM * k**3
    if tie is not None:
        j = np.argmax(np.abs(tie))
        Z = np.delete(np.eye(n), j, axis=1)
        Z[j] = -np.delete(tie, j) / tie[j]
        Pm = Z @ np.linalg.solve(Z.T @ S @ Z, Z.T @ R)
    else:
        Pm = np.linalg.solve(S, R)
    T = np.zeros((n + 1, n + 1))
    T[:n] = 2 * Pm
    T[:n, :n] -= np.eye(n)
    T[n] = -tau * k * Pm[i0]
    T[n, n] += 1
    bar = T[n] / 2
    bar[n] += 0.5
    return T, bar


def const(h, k, ties=(None,), steps=None):
    """sup (gam sum tau h k^4 Nbar^2) / E0^2。steps ＝足す歩の数（2 の冪に丸める）。"""
    tau = CT * h * h
    M, A, i0 = fem(k, tau)
    n = len(M)
    E = np.zeros((n + 1, n + 1))
    E[:n, :n], E[n, n] = M / 2, GAM * k * k / 2
    T, G = np.eye(n + 1), np.zeros((n + 1, n + 1))
    for t in ties:
        if t is not None:
            t = t(n, i0)
        Ts, bar = step(M, A, i0, k, tau, t)
        r = bar @ T
        G += GAM * tau * h * k**4 * np.outer(r, r)
        T = Ts @ T
    L = np.linalg.cholesky(E)
    Li = np.linalg.inv(L)
    T, G = L.T @ T @ Li.T, Li @ G @ Li.T
    c, done = [], len(ties)
    while done < steps:
        G = G + T.T @ G @ T
        T = T @ T
        done *= 2
        c.append(np.linalg.eigvalsh((G + G.T) / 2)[-1])
    return c[-1], c[-2]


def tie_ab(s, al=0.5):
    """界面の値 = ±al × 3 つ隣の節点の値。1 本ずつなら界面は動くが、2 本の共通の空間では界面が動かない。"""
    def f(n, i0):
        t = np.zeros(n)
        t[i0], t[i0 + 6] = 1, -s * al
        return t
    return f


def tie_c(j):
    """界面の値に触らない 1 本（j つ隣の節点の値が、その隣と同じ）。共通の空間でも界面は動く。"""
    def f(n, i0):
        t = np.zeros(n)
        t[i0 + 2 * j], t[i0 + 2 * j + 2] = 1, -1
        return t
    return f




def flat(a, h, zones, w):
    """周期 [0,1) の等間隔の標本 a（平均 0）に、b = h a、B = 原始関数、zones の上で B を定数に、幅 w の縁でつなぐ。<a, b~> を返す。"""
    n = len(a)
    x = np.arange(n) / n
    b = h * a
    B = np.cumsum(b) / n
    om, corr = np.zeros(n), np.zeros(n)
    for lo, hi in zones:
        d = np.maximum(lo - x, x - hi)
        o = np.clip(1 - d / w, 0, 1)
        o = o * o * (3 - 2 * o)
        c = (o * B).sum() / o.sum()
        om += o
        corr += o * (B - c)
    Bt = B - corr
    bt = (np.roll(Bt, -1) - np.roll(Bt, 1)) * n / 2
    am = (np.roll(a, -1) + np.roll(a, 1)) / 2
    return (am * bt).sum() / n, om


if __name__ == "__main__":
    hs = [1 / 24, 1 / 48, 1 / 96, 1 / 192]
    A, B = tie_ab(1), tie_ab(-1)
    print("0. 道具の行（842_hanji.md の 7 節の表の 1・3 行め）：A だけ／A, B を 1 歩ごと")
    for name, ties in [("A だけ", (A, A)), ("A, B 交互（P = 2）", (A, B))]:
        print("  " + name, " ".join("%.4g" % const(h, np.pi / 1.5 / h, ties, 1 / (CT * h * h))[0] for h in hs))
    print("1. A を P−1 歩、B を 1 歩（節点の波長、時間 1 まで）の比")
    for P in (4, 8, 16, 32):
        print("  P = %2d" % P, " ".join("%.4g" % const(h, np.pi / 1.5 / h, (A,) * (P - 1) + (B,), 1 / (CT * h * h))[0] for h in hs))
    print("  P = ceil(h^-1/2)", " ".join("%.4g" % const(h, np.pi / 1.5 / h, (A,) * (int(np.ceil(h**-0.5)) - 1) + (B,), 1 / (CT * h * h))[0] for h in hs))
    print("2. 切り抜きの不等式：min over 乱数 of [<a,b~> − h|a|^2_外 + C1 h|a|^2_Z] ÷ (h|a|^2)、C1 = 6|J*|/(pi w)")
    rng = np.random.default_rng(892)
    n, worst, wneg = 4096, np.inf, 0.0
    for trial in range(400):
        kmax = int(rng.choice([8, 40, 200, 800]))
        co = rng.standard_normal(kmax) * rng.uniform(0, 1, kmax) ** 3
        ph = rng.uniform(0, 2 * np.pi, kmax)
        x = np.arange(n) / n
        a = sum(c * np.cos(2 * np.pi * (j + 1) * x + p) for j, (c, p) in enumerate(zip(co, ph)))
        L = rng.uniform(0.02, 0.2)
        lo = rng.uniform(0.2, 0.6)
        w = L * rng.uniform(0.25, 1.0)
        val, om = flat(a, 1.0, [(lo, lo + L)], w)
        Z = om > 0
        out = (a * a * (1 - om)).sum() / n
        C1 = 6 * (L + 2 * w) / (np.pi * w)
        inZ = (a * a * Z).sum() / n
        r = (val - out + C1 * inZ) / ((a * a).sum() / n)
        worst = min(worst, r)
        wneg = min(wneg, (val - out) / max(inZ, 1e-300))
    print("  最小 = %.4g（0 以上なら成る）、(<a,b~> − 外) ÷ h|a|^2_Z の最小 = %.4g（負の側へどこまで出たか）" % (worst, wneg))
    print("3. 窓の不等式：sum_{n in bad} a_n^2 <= 2 eps sum a_n^2 + 2 eps K^2 sum (a_{n+1} − a_n)^2 の、左 ÷ 右 の最大")
    worst = 0.0
    for trial in range(2000):
        K = int(rng.integers(4, 60))
        nb = int(rng.integers(1, K // 2 + 1))
        a = np.cumsum(rng.standard_normal(K) * rng.uniform(0, 1)) + rng.standard_normal() * rng.uniform(0, 3)
        bad = rng.choice(K, nb, replace=False)
        eps = nb / K
        left = (a[bad] ** 2).sum()
        right = 2 * eps * (a * a).sum() + 2 * eps * K * K * (np.diff(a) ** 2).sum()
        worst = max(worst, left / right)
    print("  最大 = %.4g（1 以下なら成る）" % worst)
