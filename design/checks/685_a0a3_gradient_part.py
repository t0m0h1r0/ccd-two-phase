#!/usr/bin/env python3
"""#685（B 8030348292 の 3 節）：A0〜A3 の作った解で、終わりの射影が捨てる
勾配の分 g_n = −2τ²∇π̂/ρ の ½‖g_n‖²_ρ の先頭の係数（紙の式の確かめと数）。

設定（A 8017338393・8019680508 の 3 の表、B 8021035526 の替え 2 つ）だけを使う。
走りの値（d）は読まない。

  場：û(t, x) = U(t) + w(r) e_θ（r は動く中心から）、U(t) = (0.8 + U′t, −0.6)
  187 の 3.1 節：S = ⅛(D_t²û + ∂_tû·∇û)、ρS = ρ𝒫S + ∇π̂、g = −2τ²∇π̂/ρ

紙の答え（ω := w/r、ξ := x − c(t)）：
  S = ⅛[ −ω³ ẑ×ξ + (U′·∇)v + ω(ω + rω′)U ]
  ∇π̂/ρ = (1/16)∇[ ω²(U·ξ) ]   （密度に依らない。U′ は入らない）
  ½‖g_n‖²_ρ = τ⁴·C、C = (π|U|²/128)·∫ρ(r)[(ω² + 2rωω′)² + ω⁴] r dr

使い方：  --tools  道具の行だけ（先に、これだけで流して読む。--only=T1,T4 で行を選べる）
          （引数なし）係数の表
  流し方：ulimit -v 4000000 を付ける（いちばん大きいのは T5 の格子 2048 の FFT）。

道具の行（どれも走りの値を使わない）：
  T1  FFT の射影の、答えの分かる場（∇q ＋ 回転）
  T4  任意の ω(r) で、S の閉じた形＝定義、残りと (U′·∇)v と回る項の発散 0、法線の成分（厳密な多項式の計算）
  T4m 係数を壊すと、発散が 0 でなくなる事
  T3  半径の積分：厳密（内側は有理数、外側は 30 桁）と Gauss（点の数・区間の割り方を 2 通り）
  T2  187 の 3.1 節の展開の残りが O(τ³)（次数 ≥ 3）。T2m：S を壊すと次数 2 に落ちる
  T5  ρ = 1 の勾配の分を FFT の射影（別の族の道具）と比べる

作る途中で直した所（値の表を出す前）：
  T1 の試しの場の回転の成分の書き誤り（発散 0 でなかった）。
  T2 の判定：始めは「次数 2.7〜3.3、かつ残りが 2τ²|S| の 5 % より小さい」。性質は「残りが O(τ³)」なので
     「次数 ≥ 2.7」だけにした（外側で次数 4 の点、w′ = 0 の半径で S がほぼ 0 の点が、始めの判定では外れと出た）。
     外側の 2 点を、w′ ≠ 0 の半径に替えた。
  T3 の外側：被積分を展開した形で数にすると、(1/0.24)^48 の係数で桁落ちした。展開しない形に替えた。
  T5 の A3（U′ = 30）：S の接線の成分が界面で跳ぶので、FFT は 1/N でしか寄らない。格子 3 つの外挿にした。
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp

R = sp.Rational(1, 4)
WID = sp.Rational(24, 100)          # 外側の幅（r ≥ R + 0.24 = 0.49 で 0）
RHO_L, RHO_H = sp.Rational(1, 100), sp.Integer(1)   # 内（軽い）・外
U0 = (sp.Rational(8, 10), sp.Rational(-6, 10))
S0 = sp.Integer(4)
CASES = {            # 名：(内側のせん断の傾き s_in, 外側の傾き s_H, U′)
    "A0": (0, 0, 0),
    "A1": (0, 0, 30),
    "A2": (S0, S0 / 100, 0),
    "A3": (S0, S0 / 100, 30),
    "A3mu1": (S0 / 100, S0 / 100, 30),   # 対照：粘性比 1、内外とも傾き s/100
}
r = sp.symbols("r", positive=True)


def w_in(s_in):
    xi = r / R
    return sp.Rational(1, 10) * (xi - 2 * xi**3 + xi**5) - (s_in * R / 2) * (xi - xi**3)


def w_out(s_h):
    d = r - R
    return s_h * d * (1 - (d / WID) ** 2) ** 6


def integrand(w):
    om = sp.simplify(w / r)
    return sp.expand(((om**2 + 2 * r * om * sp.diff(om, r)) ** 2 + om**4) * r)


def outer_integrand(s_h, module):
    """外側の被積分の関数。**展開しない**（展開すると (1/0.24)^48 の係数で桁落ちする）。"""
    wf = sp.lambdify(r, w_out(s_h), module)
    dwf = sp.lambdify(r, sp.diff(w_out(s_h), r), module)

    def f(rv):
        om = wf(rv) / rv
        dom = (dwf(rv) - om) / rv
        return ((om**2 + 2 * rv * om * dom) ** 2 + om**4) * rv

    return f


def radial_integrals(name, exact=True):
    s_in, s_h, _ = CASES[name]
    f_in = integrand(w_in(s_in))
    i_l = sp.integrate(f_in, (r, 0, R))
    if s_h == 0:
        return i_l, sp.Integer(0)
    fo = outer_integrand(s_h, "mpmath")
    mp.mp.dps = 30
    i_h = mp.quad(fo, [mp.mpf(1) / 4, mp.mpf(37) / 100, mp.mpf(49) / 100])
    return i_l, i_h


def coefficient(name, usq=None):
    """C：½‖g‖²_ρ = C τ⁴。usq = |U|²（既定は t = 0 の 1）。"""
    i_l, i_h = radial_integrals(name)
    if usq is None:
        usq = U0[0] ** 2 + U0[1] ** 2
    c = sp.pi * usq / 128 * (RHO_L * i_l + RHO_H * sp.Float(str(i_h), 25))
    return i_l, i_h, sp.N(c, 15)


# ------------------------------------------------------------------ 道具の行
def tool_symbolic():
    """T4：任意の ω(r) で、S の閉じた形＝定義、残りの発散 0、(U′·∇)v と回る項の発散 0。
    微分の規則を自分で持つ（X = x − c_x(t)、Y = y − c_y(t)、ρ = r、W_k = ω の k 階の微分、U(t)）。
    最後に Y² = ρ² − X² で割った余りが 0 の多項式かを見る（厳密な有理の計算）。"""
    X, Y, rho = sp.symbols("X Y rho")
    W = sp.symbols("W0:6")
    U1, U2, a1, a2 = sp.symbols("U1 U2 a1 a2")

    def dx(f):
        return (sp.diff(f, X) + sp.diff(f, rho) * X / rho
                + sum(sp.diff(f, W[k]) * W[k + 1] * X / rho for k in range(5)))

    def dy(f):
        return (sp.diff(f, Y) + sp.diff(f, rho) * Y / rho
                + sum(sp.diff(f, W[k]) * W[k + 1] * Y / rho for k in range(5)))

    def dt(f):
        rdot = -(X * U1 + Y * U2) / rho
        return (-sp.diff(f, X) * U1 - sp.diff(f, Y) * U2 + sp.diff(f, rho) * rdot
                + sum(sp.diff(f, W[k]) * W[k + 1] * rdot for k in range(5))
                + sp.diff(f, U1) * a1 + sp.diff(f, U2) * a2)

    def along(b, f):
        return b[0] * dx(f) + b[1] * dy(f)

    def is_zero(e):
        num = sp.numer(sp.together(sp.expand(e)))
        rem = sp.Poly(sp.expand(num), Y).rem(sp.Poly(Y**2 + X**2 - rho**2, Y))
        return rem.is_zero

    U = sp.Matrix([U1, U2])
    v = W[0] * sp.Matrix([-Y, X])
    u = U + v
    Dt = lambda f: dt(f) + along(u, f)
    Dtu = u.applyfunc(Dt)
    S_def = (Dtu.applyfunc(Dt) + u.applyfunc(lambda c: along(u.applyfunc(dt), c))) / 8
    acc = sp.Matrix([a1, a2])
    t3 = v.applyfunc(lambda c: along(acc, c))               # (U′·∇)v
    t1 = -W[0] ** 3 * sp.Matrix([-Y, X])                     # −ω³ ẑ×ξ
    f2 = W[0] * (W[0] + rho * W[1])                          # ω(ω + rω′) = w w′/r
    S_closed = (t1 + t3 + f2 * U) / 8
    q = W[0] ** 2 * (U1 * X + U2 * Y) / 16                   # π̂/ρ
    gq = sp.Matrix([dx(q), dy(q)])
    rem = f2 * U / 8 - gq
    checks = {
        "S の閉じた形 − 定義（x）": S_def[0] - S_closed[0],
        "同（y）": S_def[1] - S_closed[1],
        "残り ⅛ω(ω+rω′)U − ∇(π̂/ρ) の発散": dx(rem[0]) + dy(rem[1]),
        "(U′·∇)v の発散": dx(t3[0]) + dy(t3[1]),
        "回る項 −ω³ẑ×ξ の発散": dx(t1[0]) + dy(t1[1]),
        "残りの法線の成分 − ω²(U·ξ)/(16r)": (rem[0] * X + rem[1] * Y) / rho - W[0] ** 2 * (U1 * X + U2 * Y) / (16 * rho),
        "(U′·∇)v の法線の成分 + ω(U′·t)": (t3[0] * X + t3[1] * Y) / rho + W[0] * (-a1 * Y + a2 * X) / rho,
        "D_tû − (U′ − ω² ξ)（x）": Dtu[0] - (a1 - W[0] ** 2 * X),
        "D_tû − (U′ − ω² ξ)（y）": Dtu[1] - (a2 - W[0] ** 2 * Y),
    }
    ok = True
    for k, e in checks.items():
        z = is_zero(e)
        ok &= bool(z)
        print(f"T4 記号（任意の ω）：{k} = {'0' if z else '0 でない'}")
    # 道具が 0 でない物を 0 と言わないか：係数を 1/16 → 1/8 に壊した残りの発散
    q_bad = W[0] ** 2 * (U1 * X + U2 * Y) / 8
    rem_bad = f2 * U / 8 - sp.Matrix([dx(q_bad), dy(q_bad)])
    zb = is_zero(dx(rem_bad[0]) + dy(rem_bad[1]))
    print(f"T4m 壊した係数（π̂/ρ を 2 倍）：残りの発散 = {'0（見つけない）' if zb else '0 でない（見つける）'}")
    ok &= not zb
    return ok


def fields_numeric(name):
    s_in, s_h, uacc = CASES[name]
    wi = sp.lambdify(r, w_in(s_in), "numpy")
    dwi = sp.lambdify(r, sp.diff(w_in(s_in), r), "numpy")
    wo = sp.lambdify(r, w_out(s_h), "numpy")
    dwo = sp.lambdify(r, sp.diff(w_out(s_h), r), "numpy")
    Rf, ro = float(R), float(R + WID)

    def w(rv):
        rv = np.asarray(rv, float)
        return np.where(rv < Rf, wi(rv), np.where(rv < ro, wo(rv) * np.ones_like(rv), 0.0))

    def dw(rv):
        rv = np.asarray(rv, float)
        return np.where(rv < Rf, dwi(rv), np.where(rv < ro, dwo(rv) * np.ones_like(rv), 0.0))

    return w, dw, float(uacc)


def tool_expansion(name="A3", mutant=False):
    """T2：2û(t_m, x_s) − û(t_n, x) − û(t_{n+1}, X) + 2τ²S が O(τ³) か（次数 ≥ 3。上の限りは置かない）。
    点は 187 の 3.1 節のとおり：段は û(t_n) の陰な中点で半歩、終わりは û(t_m) の陰な中点で全歩。
    mutant=True：S の ω(ω + rω′)U の項を 2 倍にした物（次数が 2 に落ちるはず＝道具が誤りを見つける）。"""
    w, dw, uacc = fields_numeric(name)
    c0 = np.array([0.5, 0.5])
    u0 = np.array([0.8, -0.6])
    acc = np.array([uacc, 0.0])

    def uex(t, p):
        c = c0 + u0 * t + 0.5 * acc * t * t
        xi = p - c
        rv = np.hypot(*xi)
        return u0 + acc * t + w(rv) / rv * np.array([-xi[1], xi[0]])

    def S(p):
        xi = p - c0
        rv = np.hypot(*xi)
        om = float(w(rv)) / rv
        dom = (float(dw(rv)) - om) / rv
        er, et = xi / rv, np.array([-xi[1], xi[0]]) / rv
        accv = (acc @ er) * float(dw(rv)) * et - (acc @ et) * om * er     # (U′·∇)v
        fac = 2.0 if mutant else 1.0
        return (-om**3 * rv * et + accv + fac * om * (om + rv * dom) * u0) / 8

    def fix(fun, p0):
        p = p0.copy()
        for _ in range(80):
            p = fun(p)
        return p

    pts = [np.array([0.5 + 0.11, 0.5 + 0.07]), np.array([0.5 - 0.05, 0.5 + 0.16]),
           np.array([0.5 + 0.20, 0.5 - 0.19]), np.array([0.5 - 0.34, 0.5 + 0.14])]
    ok = True
    tag = "T2m 壊した S" if mutant else "T2 展開"
    for p in pts:
        errs = []
        taus = (2e-3, 1e-3, 5e-4)
        for tau in taus:
            xs = fix(lambda q: p + 0.5 * tau * uex(0.0, 0.5 * (p + q)), p)
            Xe = fix(lambda q: p + tau * uex(0.5 * tau, 0.5 * (p + q)), p)
            e = 2 * uex(0.5 * tau, xs) - uex(0.0, p) - uex(tau, Xe) + 2 * tau**2 * S(p)
            errs.append(np.hypot(*e))
        sz = 2 * taus[-1] ** 2 * np.hypot(*S(p))
        rv = np.hypot(*(p - c0))
        if max(errs) < 1e-14:
            good = not mutant
            print(f"{tag}（{name}、r = {rv:.3f}）：残り {errs[0]:.1e}・{errs[1]:.1e}・{errs[2]:.1e}（丸めの内。S = 0 の点）"
                  f" → {'合う' if good else '読まない'}")
            ok &= True
            continue
        o1, o2 = np.log2(errs[0] / errs[1]), np.log2(errs[1] / errs[2])
        if mutant:
            good = 1.7 < o2 < 2.3
            print(f"{tag}（{name}、r = {rv:.3f}）：残り {errs[0]:.3e}・{errs[1]:.3e}・{errs[2]:.3e}、次数 {o1:.2f}・{o2:.2f}"
                  f" → {'見つける（次数 2）' if good else '見つけない'}")
        else:
            good = o2 >= 2.7          # 性質は「残りが O(τ³)」＝次数 ≥ 3。上の限りは置かない
            print(f"{tag}（{name}、r = {rv:.3f}）：残り {errs[0]:.3e}・{errs[1]:.3e}・{errs[2]:.3e}、次数 {o1:.2f}・{o2:.2f}、"
                  f"τ = 5e-4 で 残り ÷ 2τ²|S| = {errs[2] / sz:.1e} → {'合う' if good else '外れ'}")
        ok &= good
    return ok


def fft_projection_energy(sx, sy):
    """周期の箱、ρ = 1：S の勾配の分の ∫|∇π|²。"""
    n = sx.shape[0]
    k = 2 * np.pi * np.fft.fftfreq(n, d=1.0 / n)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    k2 = kx**2 + ky**2
    k2[0, 0] = 1.0
    fx, fy = np.fft.fft2(sx), np.fft.fft2(sy)
    dv = kx * fx + ky * fy
    gx, gy = kx * dv / k2, ky * dv / k2
    gx[0, 0] = gy[0, 0] = 0.0
    return float((np.abs(gx) ** 2 + np.abs(gy) ** 2).sum()) / n**4


def tool_fft_known():
    """T1：FFT の射影の、答えの分かる場（∇q ＋ 回転）。"""
    ok = True
    for n in (64, 96):
        g = np.arange(n) / n
        x, y = np.meshgrid(g, g, indexing="ij")
        qx = 2 * np.pi * np.cos(2 * np.pi * x) * np.cos(4 * np.pi * y)
        qy = -4 * np.pi * np.sin(2 * np.pi * x) * np.sin(4 * np.pi * y)
        # ψ = sin(2πx) sin(6πy) の回転 (∂_yψ, −∂_xψ)：発散 0
        cx = 6 * np.pi * np.sin(2 * np.pi * x) * np.cos(6 * np.pi * y)
        cy = -2 * np.pi * np.cos(2 * np.pi * x) * np.sin(6 * np.pi * y)
        e = fft_projection_energy(qx + cx, qy + cy)
        exact = (4 * np.pi**2 + 16 * np.pi**2) / 4
        good = abs(e / exact - 1) < 1e-12
        ok &= good
        print(f"T1 FFT の射影（答えの分かる場、格子 {n}）：{e:.12f}、厳密 {exact:.12f}、相対の差 {e/exact-1:.1e} → {'合う' if good else '外れ'}")
    return ok


def S_grid(name, n):
    w, dw, uacc = fields_numeric(name)
    g = (np.arange(n) + 0.5) / n
    x, y = np.meshgrid(g, g, indexing="ij")
    X, Y = x - 0.5, y - 0.5
    rv = np.hypot(X, Y)
    om = w(rv) / rv
    dom = (dw(rv) - om) / rv
    u0 = np.array([0.8, -0.6])
    # (U′·∇)v、v = ω(−Y, X)
    ax = uacc
    dvx_dx = -(dom * X / rv) * Y
    dvy_dx = (dom * X / rv) * X + om
    f = om * (om + rv * dom)
    sx = (-om**3 * (-Y) + ax * dvx_dx + f * u0[0]) / 8
    sy = (-om**3 * X + ax * dvy_dx + f * u0[1]) / 8
    return sx, sy


def tool_fft_formula():
    """T5：ρ = 1 の勾配の分 ∫|∇π̂|² を、FFT と紙の式 (π|U|²/256)(I_L + I_H) で。
    A0・A2（U′ = 0：S は連続）は格子 2 つで直に比べる。
    A3（U′ = 30：S の接線の成分が界面で跳ぶので、FFT は 1/N でしか寄らない）は格子 3 つで、
    差が 1/N で減る事（比 1.7〜2.3）と、a + b/N + c/N² の当てはめの a が紙の式の 5 % の内かを見る。
    線は、値を見る前に置いた。"""
    ok = True
    for name in ("A0", "A2"):
        i_l, i_h = radial_integrals(name)
        paper = float(sp.pi) * 1.0 / 256 * (float(i_l) + float(i_h))
        vals = [fft_projection_energy(*S_grid(name, n)) for n in (768, 1536)]
        rel = [v / paper - 1 for v in vals]
        good = abs(rel[1]) < 2e-3 and abs(rel[1]) <= abs(rel[0]) + 1e-9
        ok &= good
        print(f"T5 FFT と紙の式（{name}、ρ = 1、U′ = {CASES[name][2]}）：紙 {paper:.9e}、FFT {vals[0]:.9e}・{vals[1]:.9e}、"
              f"相対の差 {rel[0]:+.2e}・{rel[1]:+.2e} → {'合う' if good else '外れ'}")
    name = "A3"
    i_l, i_h = radial_integrals(name)
    paper = float(sp.pi) * 1.0 / 256 * (float(i_l) + float(i_h))
    ns = (512, 1024, 2048)
    vals = [fft_projection_energy(*S_grid(name, n)) for n in ns]
    d = [v - paper for v in vals]
    ratios = [d[0] / d[1], d[1] / d[2]]
    A = np.array([[1.0, 1.0 / n, 1.0 / n**2] for n in ns])
    a0 = np.linalg.solve(A, np.array(vals))[0]
    good = all(1.7 < q < 2.3 for q in ratios) and abs(a0 / paper - 1) < 0.05
    ok &= good
    print(f"T5 FFT と紙の式（A3、ρ = 1、U′ = 30、格子 {ns}）：紙 {paper:.6e}、FFT {vals[0]:.6e}・{vals[1]:.6e}・{vals[2]:.6e}、"
          f"差の比 {ratios[0]:.2f}・{ratios[1]:.2f}、当てはめの a = {a0:.6e}（紙との相対の差 {a0/paper-1:+.1e}） → {'合う' if good else '外れ'}")
    return ok


def tool_quadrature():
    """T3：半径の積分を、厳密（内側は有理数）と Gauss（点の数 2 つ、区間の割り方 2 つ）で。"""
    ok = True
    for name in ("A0", "A2"):
        s_in, s_h, _ = CASES[name]
        i_l, i_h = radial_integrals(name)
        f_in = sp.lambdify(r, integrand(w_in(s_in)), "numpy")
        row = []
        for npt, nseg in ((12, 3), (20, 7)):
            xg, wg = np.polynomial.legendre.leggauss(npt)
            edges = np.linspace(0, 0.25, nseg + 1)
            tot = 0.0
            for a, b in zip(edges[:-1], edges[1:]):
                tot += 0.5 * (b - a) * np.dot(wg, f_in(0.5 * (b - a) * xg + 0.5 * (a + b)))
            row.append(tot)
        good = all(abs(v / float(i_l) - 1) < 1e-11 for v in row)
        ok &= good
        print(f"T3 求積（{name} の内側）：厳密 {i_l} = {float(i_l):.15e}、Gauss {row[0]:.15e}・{row[1]:.15e} → {'合う' if good else '外れ'}")
        if s_h != 0:
            f_o = outer_integrand(s_h, "numpy")
            row = []
            for npt, nseg in ((16, 4), (24, 9)):
                xg, wg = np.polynomial.legendre.leggauss(npt)
                edges = np.linspace(0.25, 0.49, nseg + 1)
                tot = 0.0
                for a, b in zip(edges[:-1], edges[1:]):
                    tot += 0.5 * (b - a) * np.dot(wg, f_o(0.5 * (b - a) * xg + 0.5 * (a + b)))
                row.append(tot)
            good = all(abs(v / float(i_h) - 1) < 1e-10 for v in row)
            ok &= good
            print(f"T3 求積（{name} の外側）：mpmath 30 桁 {mp.nstr(i_h, 17)}、Gauss {row[0]:.15e}・{row[1]:.15e} → {'合う' if good else '外れ'}")
    return ok


def main():
    if "--tools" in sys.argv:
        rows = {"T1": tool_fft_known, "T4": tool_symbolic, "T3": tool_quadrature,
                "T2": lambda: tool_expansion("A3") & tool_expansion("A2") & tool_expansion("A0"),
                "T2m": lambda: tool_expansion("A2", mutant=True), "T5": tool_fft_formula}
        only = [a.split("=", 1)[1].split(",") for a in sys.argv if a.startswith("--only=")]
        names = only[0] if only else list(rows)
        res = [rows[n]() for n in names]
        print(f"道具の行：{sum(res)}/{len(res)} 組が合う")
        return 0 if all(res) else 1
    print("C：½‖g_n‖²_ρ = C·τ⁴（先頭）。|U|² は t = 0 の 1。τ = 1.8h²、h = 1/N。")
    print("| 問題 | I_L（内側の積分） | I_H（外側） | ρ_L·I_L | ρ_H·I_H | C | N = 24 | 36 | 48 | 72 |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for name in CASES:
        i_l, i_h, c = coefficient(name)
        vals = " | ".join(f"{float(c) * (1.8 / n**2) ** 4:.4e}" for n in (24, 36, 48, 72))
        print(f"| {name} | {sp.nsimplify(i_l)} = {float(i_l):.9e} | {float(i_h):.9e} | {float(RHO_L * i_l):.6e} | "
              f"{float(i_h):.6e} | {float(c):.9e} | {vals} |")
    print("U′ = 30 の時の |U(t)|²（t = τ/2・τ）÷ |U(0)|²：")
    for n in (24, 36, 48, 72):
        tau = 1.8 / n**2
        print(f"  N = {n}：τ = {tau:.6e}、t = τ/2 で {((0.8 + 30 * tau / 2) ** 2 + 0.36):.6f}、t = τ で {((0.8 + 30 * tau) ** 2 + 0.36):.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
