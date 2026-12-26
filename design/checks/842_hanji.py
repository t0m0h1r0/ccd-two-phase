"""842_hanji.md の 6 節の照らし（まっすぐな界面、波数 1 本）。

流れ関数 Psi(y) sin(kx)、界面のずれ N cos(kx)、dN/dt = -k Psi(0)。y の向きは 3 次の Hermite の有限要素。
1 歩は方式と同じ形：段 2M(Pm - Pn) + tau A Pm + tau gam k^2 Nbar (-k) e0 = 0（段の空間の上で）、終わりは 2Pm - Pn。
CREST の空間（結び・M_C・K*・曲がり）は入っていない。冪と、版の替わりの仕組みだけを見る。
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


if __name__ == "__main__":
    hs = [1 / 24, 1 / 48, 1 / 96, 1 / 192, 1 / 384]
    print("1. sup (gam sum tau h k^4 Nbar^2)/E0^2、時間 1 まで（括弧は半分の時間まで）")
    for name, kf in [("k = pi/(1.5h)（節点の波長）", lambda h: np.pi / 1.5 / h), ("k = 2 h^-3/4", lambda h: 2 * h**-0.75),
                     ("k = 2 h^-1/2", lambda h: 2 * h**-0.5), ("k = 2 pi", lambda h: 2 * np.pi)]:
        print(name, " ".join("%.4f(%.4f)" % const(h, kf(h), steps=1 / (CT * h * h)) for h in hs))
    print("2. 段の法線の速度に、‖e‖_{H^1/2(界面)} = h^p の止まった源。T=.25 の sum tau k^2|N| ÷ h^(p-1/2)、k = pi/(1.5h)")
    for h in hs:
        k, tau = np.pi / 1.5 / h, CT * h * h
        M, A, i0 = fem(k, tau)
        T, bar = step(M, A, i0, k, tau)
        x, s = np.zeros(len(T)), 0.0
        for _ in range(int(0.25 / tau)):
            x = T @ x
            x[-1] += tau * k**-0.5          # h^p は割ってある
            s += tau * k * k * abs(x[-1])
        print("  h=1/%d  %.4f" % (round(1 / h), s * h**0.5))
    print("3. 段の空間が 1 歩ごとに A, B, A, B と替わる時の、1 の比（節点の波長）")
    for name, ties in [("A = B（替わらない）", (tie_ab(1), tie_ab(1))), ("共通の空間で界面が動く A, B", (tie_c(1), tie_c(2))),
                       ("共通の空間で界面が動かない A, B", (tie_ab(1), tie_ab(-1)))]:
        print("  " + name, " ".join("%.3g(%.3g)" % const(h, np.pi / 1.5 / h, ties, 1 / (CT * h * h)) for h in hs[:4]))
    print("4. 2 次元の例：a=(1,0), b=(0,1), 力 (1,1)c")
    c, u, nu = 0.3, np.array([0.3, -0.3]), 1.0
    for n in range(1000):
        v = np.eye(2)[n % 2]
        em = (2 * u @ v - 2 * c * nu) / 2 * v      # 2(em - u).v + 2 c nu (1,1).v = 0
        u, nu = 2 * em - u, nu + em.sum()
    print("  1000 歩の後の nu - 1 =", nu - 1, "u =", u)
