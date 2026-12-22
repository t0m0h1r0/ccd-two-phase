#!/usr/bin/env python3
"""研究 #482 B 7956956774：R3 の参照解 2 つ（C）。A の作り（r2move など）は読まず、写さない。

(1) Taylor–Green の場で受け身に動く界面の点
    u(x, t) = U (sin kx cos ky, −cos kx sin ky) e^{−2νk²t}（密度比 1・粘性比 1・σ = 0、周期の辺 L、k = 2π/L）。
    場は時間の因子だけを持つので、点は定常の場を時間 τ = (1 − e^{−2νk²t}) / (2νk²) だけ進めた所に在る。
    対流を止めた非定常 Stokes でも、対流つき（R3-c）でも、u の式は同じ（対流の項は勾配で、圧力が受ける）。

(2) 回る円い滴（密度比・粘性比 ≠ 1）：u_θ = r w(r, t)、u_r = 0、界面は r = a のまま。
    ρ_α ∂_t w = μ_α (∂_rr w + (3/r) ∂_r w)、r = a で w と μ ∂_r w が連続。
    x = r² を変数にした Legendre の 2 要素の Galerkin（中心の正則性が自動で、条件がよい）と、一般固有値分解（時間は厳密）。
    対流が在ると圧力は dp/dr = ρ r w²（連続）。対流を止めれば圧力は定数。

    python3 design/checks/482_r3_reference.py --tools      既知の答えの行
    使う側は points(...) と Radial(...) を呼ぶ。長さ・時間の単位は呼ぶ側が決める（既定の例：h = 1、L = 48、a = 12）。
"""

from __future__ import annotations

import sys

import numpy as np
from numpy.polynomial import legendre as leg
from scipy.integrate import solve_ivp
from scipy.linalg import eigh


# ---------------------------------------------------------------- (1) 点の追跡
def tg_tau(t: float, nu: float, k: float) -> float:
    a = 2.0 * nu * k * k
    return t if a == 0 else -np.expm1(-a * t) / a


def points(x0: np.ndarray, t: float, *, nu: float, L: float, U: float = 1.0,
           rtol: float = 1e-13) -> np.ndarray:
    """初めの位置 x0（形 (n, 2)）の物質の点の、時刻 t の位置。"""
    k = 2.0 * np.pi / L
    n = len(x0)
    tau = tg_tau(t, nu, k)
    if tau == 0:
        return np.array(x0, float)

    def f(_s, z):
        x, y = z[:n], z[n:]
        return U * np.concatenate([np.sin(k * x) * np.cos(k * y), -np.cos(k * x) * np.sin(k * y)])

    z0 = np.concatenate([x0[:, 0], x0[:, 1]]).astype(float)
    s = solve_ivp(f, (0.0, tau), z0, method="DOP853", rtol=rtol, atol=rtol * L)
    if not s.success:
        raise RuntimeError(s.message)
    z = s.y[:, -1]
    return np.stack([z[:n], z[n:]], axis=1)


def circle(center, radius: float, theta: np.ndarray) -> np.ndarray:
    return np.stack([center[0] + radius * np.cos(theta), center[1] + radius * np.sin(theta)], axis=1)


def area(pts: np.ndarray) -> float:
    """等間隔の径数の閉じた曲線の面積（Fourier の微分で ½∮(x dy − y dx)）。"""
    n = len(pts)
    m = np.fft.fftfreq(n, 1.0 / n)
    if n % 2 == 0:
        m[n // 2] = 0
    d = np.fft.ifft(1j * m[:, None] * np.fft.fft(pts - pts.mean(0), axis=0), axis=0).real
    p = pts - pts.mean(0)
    return 0.5 * np.sum(p[:, 0] * d[:, 1] - p[:, 1] * d[:, 0]) * (2 * np.pi / n)


# ---------------------------------------------------------------- (2) 回る円い滴
def plateau(a: float, q2: float):
    """初めの角速度の例：w0 = exp(−((r² − a²)/q²)^4)。r = a で 1〜3 階の微分が 0（両立）、r² の滑らかな関数。"""
    return lambda r: np.exp(-(((r * r - a * a) / q2) ** 4))


class Radial:
    def __init__(self, a: float, b: float, rho, mu, w0, p: int = 48):
        """内 r<a が (rho[0], mu[0])、外 a<r<b が (rho[1], mu[1])。b の端は自然の条件（場が無視できる大きさである事）。"""
        self.a, self.b, self.p = a, b, p
        g, gw = leg.leggauss(p + 8)
        self.el = [(0.0, a, rho[0], mu[0]), (a, b, rho[1], mu[1])]
        self.n = 2 * p + 1                                   # 端の自由度を 1 つ共有（w の連続）
        M, K, F = np.zeros((self.n, self.n)), np.zeros((self.n, self.n)), np.zeros(self.n)
        for e, (lo, hi, rh, m) in enumerate(self.el):
            x0, x1 = lo * lo, hi * hi                        # x = r²。r³ dr = x dx / 2
            x = x0 + (g + 1) * (x1 - x0) / 2
            wq = gw * (x1 - x0) / 2
            V, D = self._basis(g)
            D = D * 2 / (x1 - x0)                            # d/dx
            idx = self._index(e)
            M[np.ix_(idx, idx)] += rh * (V * wq * x / 2) @ V.T
            K[np.ix_(idx, idx)] += m * (D * wq * 2 * x * x) @ D.T   # ∫μ (∂_r w)² r³ dr = 2μ ∫ x² (∂_x w)² dx
            F[idx] += rh * (V * wq * x / 2) @ w0(np.sqrt(x))
        lam, Q = eigh(K, M)                                  # Qᵀ M Q = I
        self.lam, self.Q, self.M = lam, Q, M
        self.c0 = Q.T @ F

    def _basis(self, s):
        """[−1, 1] の上：左端・右端の 1 次と、内部の (P_{j+1} − P_{j−1})。順は 左端, 内部 p−1, 右端。"""
        P = leg.legvander(s, self.p).T
        dP = np.array([leg.legval(s, leg.legder(np.eye(self.p + 1)[j])) for j in range(self.p + 1)])
        V = [(1 - s) / 2] + [(P[j + 1] - P[j - 1]) / np.sqrt(2 * (2 * j + 1)) for j in range(1, self.p)] + [(1 + s) / 2]
        D = [-0.5 * np.ones_like(s)] + [(dP[j + 1] - dP[j - 1]) / np.sqrt(2 * (2 * j + 1)) for j in range(1, self.p)] \
            + [0.5 * np.ones_like(s)]
        return np.array(V), np.array(D)

    def _index(self, e: int):
        p = self.p
        return np.arange(0, p + 1) if e == 0 else np.arange(p, 2 * p + 1)

    def w(self, r: np.ndarray, t: float) -> np.ndarray:
        """角速度 w(r, t)。r > b は 0 とする。"""
        c = self.Q @ (np.exp(-self.lam * t) * self.c0)
        r = np.atleast_1d(np.asarray(r, float))
        out = np.zeros_like(r)
        for e, (lo, hi, _, _) in enumerate(self.el):
            m = (r >= lo) & (r <= hi) if e == 0 else (r > lo) & (r <= hi)
            if m.any():
                V, _ = self._basis(2 * (r[m] ** 2 - lo * lo) / (hi * hi - lo * lo) - 1)
                out[m] = c[self._index(e)] @ V
        return out

    def velocity(self, pts: np.ndarray, center, t: float) -> np.ndarray:
        d = pts - np.asarray(center)
        w = self.w(np.hypot(d[:, 0], d[:, 1]), t)
        return np.stack([-w * d[:, 1], w * d[:, 0]], axis=1)

    def pressure(self, r: np.ndarray, t: float) -> np.ndarray:
        """対流が在る時の圧力（r = b で 0）：p(r) = −∫_r^b ρ s w² ds。"""
        g, gw = leg.leggauss(3 * self.p)
        r = np.atleast_1d(np.asarray(r, float))
        out = np.zeros_like(r)
        for i, x in enumerate(r):
            for lo, hi, rh, _ in self.el:
                l, h = max(lo, x), hi
                if h > l:
                    s = l + (g + 1) * (h - l) / 2
                    out[i] -= rh * np.sum(gw * s * self.w(s, t) ** 2) * (h - l) / 2
        return out

    def energy(self, t: float) -> float:
        """½∫ρ|u|² ＝ π ∫ρ w² r³ dr。"""
        c = self.Q @ (np.exp(-self.lam * t) * self.c0)
        return float(np.pi * c @ self.M @ c)


# ---------------------------------------------------------------- 既知の答え
def tools() -> int:
    ok = {}
    L, nu = 48.0, 0.5
    k = 2 * np.pi / L
    # T1：y = 0 の軌道は閉じた式 tan(kx/2) = tan(kx0/2) e^{kUτ}
    x0 = np.array([[3.0, 0.0], [17.0, 0.0]])
    t = 20.0
    X = points(x0, t, nu=nu, L=L)
    exact = 2 / k * np.arctan(np.tan(k * x0[:, 0] / 2) * np.exp(k * tg_tau(t, nu, k)))
    ok["T1 閉じた軌道"] = (np.max(np.abs(X[:, 0] - exact)), 1e-9)
    ok["T1 y は 0 のまま"] = (np.max(np.abs(X[:, 1])), 1e-12)
    # T2：流れ関数（定常の場の不変量）と面積
    th = 2 * np.pi * np.arange(512) / 512
    c0 = circle((24.0 + 5.3, 24.0 + 2.1), 12.0, th)
    X = points(c0, t, nu=nu, L=L)
    psi = lambda z: np.sin(k * z[:, 0]) * np.sin(k * z[:, 1])
    ok["T2 流れ関数の保存"] = (np.max(np.abs(psi(X) - psi(c0))), 1e-10)
    ok["T2 面積の保存（相対）"] = (abs(area(X) / (np.pi * 144) - 1), 1e-9)
    ok["T2 負の対照：形は変わる"] = (1e-1 / np.max(np.abs(X - c0)), 1.0)
    # R1：比 1・ガウスの初期値の閉じた式 w = (1+4νtβ)^{-2} e^{−βr²/(1+4νtβ)}
    a, b, beta = 12.0, 40.0, 1 / 36.0
    s = Radial(a, b, (1.0, 1.0), (nu, nu), lambda r: np.exp(-beta * r * r))
    r = np.linspace(0, 30, 301)
    for t in (0.0, 2.0, 20.0):
        f = 1 + 4 * nu * t * beta
        ex = np.exp(-beta * r * r / f) / f ** 2
        ok[f"R1 閉じた式 t={t:g}"] = (np.max(np.abs(s.w(r, t) - ex)), 1e-9)
    # R1p：圧力の閉じた式 p = −ρ f^{-4} e^{−2βr²/f} / (4β/f)（r = b の値は無視できる）
    f = 1 + 4 * nu * 2.0 * beta
    rr = np.linspace(0, 20, 41)
    ex = -np.exp(-2 * beta * rr * rr / f) / f ** 4 / (4 * beta / f)
    ok["R1p 圧力の閉じた式 t=2"] = (np.max(np.abs(s.pressure(rr, 2.0) - ex)), 1e-9)
    # R2：比 ≠ 1 は、次数を替えた解どうしと、界面の 2 つの連続
    args = (12.0, 30.0, (1.0, 1000.0), (1.0, 100.0), plateau(12.0, 0.8 * 144))
    s1, s2 = Radial(*args, p=56), Radial(*args, p=72)
    r = np.linspace(0, 28, 281)
    for t in (2.0, 20.0):
        ok[f"R2 次数の差 t={t:g}"] = (np.max(np.abs(s1.w(r, t) - s2.w(r, t))), 1e-8)
        d = 1e-5
        wm, w0_, wp = s2.w(np.array([a - d]), t)[0], s2.w(np.array([a]), t)[0], s2.w(np.array([a + d]), t)[0]
        jump = abs(1.0 * (w0_ - wm) / d - 100.0 * (wp - w0_) / d)
        ok[f"R2 μ∂w の連続 t={t:g}"] = (jump / (100.0 * abs(wp - wm) / d + 1e-30), 2e-2)
    print(f"記録  端の大きさ |w(24, t)|（周期の箱 L = 48 に置けるかは呼ぶ側が見る）："
          + "・".join(f"t={t:g}: {abs(s2.w(np.array([24.0]), t)[0]):.1e}" for t in (2.0, 10.0, 20.0)))
    bad = 0
    for name, (v, lim) in ok.items():
        good = v <= lim
        bad += not good
        print(f"{'合' if good else '外れ'}  {name}: {v:.3e}（線 {lim:.0e}）")
    print(f"== 道具の行：{len(ok) - bad}/{len(ok)}")
    return 1 if bad else 0


# ---------------------------------------------------------------- R3-0 の表（E 7956998412 の量）
R30 = dict(nu=1.0, L=1.0, U=12.5, R=0.25, center=(0.60, 0.55), n=1024)


def rk4(x0: np.ndarray, t: float, *, nu: float, L: float, U: float, steps: int) -> np.ndarray:
    """points の別の積分（固定刻みの古典的 RK4、時間 τ で）。照合用。"""
    k = 2.0 * np.pi / L
    h = tg_tau(t, nu, k) / steps

    def f(z):
        a, b = k * z[:, 0], k * z[:, 1]
        return U * np.stack([np.sin(a) * np.cos(b), -np.cos(a) * np.sin(b)], axis=1)

    z = np.array(x0, float)
    for _ in range(steps):
        k1 = f(z)
        k2 = f(z + 0.5 * h * k1)
        k3 = f(z + 0.5 * h * k2)
        k4 = f(z + h * k3)
        z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return z


def r30_table(path: str) -> None:
    q = R30
    k = 2 * np.pi / q["L"]
    T = 1.0 / (2 * q["nu"] * k * k)
    th = 2 * np.pi * np.arange(q["n"]) / q["n"]
    x0 = circle(q["center"], q["R"], th)
    kw = dict(nu=q["nu"], L=q["L"], U=q["U"])
    lines = ["# R3-0 の界面の参照点（B 7956956774・E 7956998412）。u = U(sin kx cos ky, -cos kx sin ky) exp(-2 nu k^2 t)",
             f"# nu={q['nu']} L={q['L']} k=2pi/L U={q['U']} R={q['R']} center={q['center']} T=1/(2 nu k^2)={T:.17g}",
             f"# n={q['n']} theta_i=2 pi i/n（初めの真の円の上の角）。列：t_over_T,i,x,y（物理の位置、周期の折り返しなし）"]
    for frac in (0.0, 0.5, 1.0):
        X = points(x0, frac * T, **kw)
        Y = rk4(x0, frac * T, steps=4000, **kw)
        Z = rk4(x0, frac * T, steps=8000, **kw)
        move = np.max(np.linalg.norm(X - x0, axis=1))
        print(f"t/T={frac}: 点の移動の最大 {move:.6f}・DOP853 と RK4(8000) の差 {np.max(np.abs(X - Z)):.1e}・"
              f"RK4 の刻み半分の差 {np.max(np.abs(Y - Z)):.1e}・面積の相対の変化 {area(X) / (np.pi * q['R'] ** 2) - 1:.1e}")
        lines += [f"{frac},{i},{x:.15f},{y:.15f}" for i, (x, y) in enumerate(X)]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


# ---------------------------------------------------------------- R3-r の参照（D 7957649195・B 7957669186）
R3R = dict(L=1.0, R=0.25, rho=(1.0, 1000.0), mu=(1.0, 100.0), q2_over_R2=0.5, tau=0.069)


def r3r_setup(p: int = 96):
    """T = tau R²/ν_内、W = 1/T（T までの回転が 1 rad）、w0 = W·plateau(R, q²)。戻り：(Radial, T, W)。"""
    q = R3R
    T = q["tau"] * q["R"] ** 2 / (q["mu"][0] / q["rho"][0])
    W = 1.0 / T
    base = plateau(q["R"], q["q2_over_R2"] * q["R"] ** 2)
    return Radial(q["R"], 2 * q["R"], q["rho"], q["mu"], lambda r: W * base(r), p=p), T, W


def r3r_table(path: str) -> None:
    q = R3R
    s, T, W = r3r_setup(96)
    s2, _, _ = r3r_setup(120)
    r = np.linspace(0.0, q["L"] / 2, 501)
    lines = ["# R3-r の参照。u_theta = r w(r,t)、u_r = 0、界面は r = R の円のまま。表面張力の跳び sigma/R は圧力の定数。",
             f"# L={q['L']} R={q['R']} rho(内,外)={q['rho']} mu={q['mu']} q2={q['q2_over_R2']} R^2 T={T:.17g} W=1/T={W:.17g}",
             "# 列：t_over_T,r,w,p（p は対流の分。r=2R で 0。表面張力の定数は含まない）"]
    for frac in (0.0, 0.25, 0.5, 1.0):
        t = frac * T
        w = s.w(r, t)
        pr = s.pressure(r, t)
        d = np.max(np.abs(w - s2.w(r, t))) / W
        print(f"t/T={frac}: 次数 96/120 の差 {d:.1e}・端 r=L/2 の |w|/W {abs(w[-1]) / W:.1e}・w(R)/W {s.w(np.array([q['R']]), t)[0] / W:.6f}・"
              f"w(0)/W {w[0] / W:.1e}・エネルギー {s.energy(t):.12e}")
        lines += [f"{frac},{a:.6f},{b:.15e},{c:.15e}" for a, b, c in zip(r, w, pr)]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--tools"]:
        sys.exit(tools())
    if len(sys.argv) == 3 and sys.argv[1] == "--r3r":
        r3r_table(sys.argv[2])
        sys.exit(0)
    if len(sys.argv) == 3 and sys.argv[1] == "--r30":
        r30_table(sys.argv[2])
        sys.exit(0)
    print(__doc__)
