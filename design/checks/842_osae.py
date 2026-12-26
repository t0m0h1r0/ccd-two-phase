"""842_osae.md の 3 節の照らし（模型。今の方式の走りではない）。
A：円と Taylor-Green の流れで、K*（190 の 5 節の (ア)(イ)(ウ) の最小二乗）を作り、
   g(X)-g(X^) と、その d/ds の大きさを、曲線の誤差の荒さごとに測る。
B：まっすぐな界面と、接線の速さが場所で替わる流れ w=(u(s), -n u'(s))。
   g = -(1-P)[(alpha nu)']、alpha = u - 平均。Theta のずれを 12 点の則で箱に読む（1 次の項だけ、y=1、切れていないセルだけ）。
使い方：python 842_osae.py [tools|A|B|I|C|P|T|T0|T1]（T = T0 と T1）
"""
import sys
import numpy as np

GX, GW = np.polynomial.legendre.leggauss(12)
GX = (GX + 1) / 2
GW = GW / 2
RC = 2.356                                # 節点の間隔 ÷ h（円の半径 .25・N_c = 2N/3 の 3 pi/4）


def bs(t, d=0):
    """5 次の B スプライン（中心 0、台 [-3,3]）の d 階"""
    from math import comb, factorial
    s = 0.0
    n = 5 - d
    for j in range(7):
        z = np.maximum(t + 3 - j, 0.0)
        s = s + (-1) ** j * comb(6, j) * (z ** n if n else (t + 3 - j > 0) * 1.0)
    return s / factorial(n)


def phi(t, d=0):
    """phi~ = B + B''/60"""
    t = np.asarray(t, float)
    return np.where(abs(t) < 3, bs(t, d) + bs(t, d + 2) / 60, 0.0)


def basis(sig, nc, d=0):
    """周期の基底の行列 (点, 係数)"""
    out = np.zeros((len(sig), nc))
    k0 = np.floor(sig).astype(int)
    for j in range(-2, 4):
        out[np.arange(len(sig)), (k0 + j) % nc] += phi(sig - k0 - j, d)
    return out


def quad(nc, q=12):
    x, w = np.polynomial.legendre.leggauss(q)
    x = (x + 1) / 2
    w = w / 2
    return (np.arange(nc)[:, None] + x).ravel(), np.tile(w, nc), x


# ---------------- A：円
class Curve:
    def __init__(s, nc):
        s.nc = nc
        s.sig, s.w, s.x = quad(nc)
        s.P, s.D = basis(s.sig, nc), basis(s.sig, nc, 1)
        s.mu, s.dmu = basis(s.sig - 0.5, nc), None

    def g(s, c, flow):
        """c：複素の係数。戻り：g(点)、|X'|"""
        X, Xp = s.P @ c, s.D @ c
        n = -1j * Xp                      # (y', -x')
        w = flow(X)
        nc = s.nc
        # 未知：c'x, c'y
        A1 = (s.P * s.w[:, None]).T
        rows = np.hstack([A1 @ (s.P * n.real[:, None]), A1 @ (s.P * n.imag[:, None])])
        rhs = A1 @ (w * n.conj()).real
        r2 = np.concatenate([(s.w * Xp.real) @ s.P, (s.w * Xp.imag) @ s.P])
        b2 = s.w @ (w * Xp.conj()).real
        M = (s.mu * s.w[:, None]).T
        R = np.hstack([M @ (s.D * Xp.real[:, None]), M @ (s.D * Xp.imag[:, None])])
        R = R - np.roll(R, -1, axis=0)
        L = np.vstack([rows, r2, R])
        b = np.concatenate([rhs, [b2], np.zeros(nc)])
        z = np.linalg.lstsq(L, b, rcond=None)[0]
        v = s.P @ (z[:nc] + 1j * z[nc:])
        sp = abs(Xp)
        return ((w - v) * n.conj()).real / sp, sp

    def ds(s, f, sp):
        q = len(s.x)
        V = np.vander(s.x, q, increasing=True)
        dV = np.zeros_like(V)
        dV[:, 1:] = V[:, :-1] * np.arange(1, q)
        Dm = dV @ np.linalg.inv(V)
        return (f.reshape(s.nc, q) @ Dm.T).ravel() / sp


def tg(z):
    x, y = 2 * np.pi * z.real, 2 * np.pi * z.imag
    return np.sin(x) * np.cos(y) - 1j * np.cos(x) * np.sin(y)


def rot(z):
    return 1j * (z - (0.5473 + 0.5119j))


def runA(ncs=(16, 32, 64, 128, 256), flow=tg, name="Taylor-Green"):
    r0, z0 = 0.26, 0.5473 + 0.5119j
    print(f"A 円, 流れ {name}: |dnu/ds|_L2 = 1 に割った値  (Nc, 荒さ, |dg|, |d_s dg|, H|d_s dg|)")
    for kind in ("交互", "乱数", "滑らか(cos3)"):
        old = None
        for nc in ncs:
            C = Curve(nc)
            th = 2 * np.pi * np.arange(nc) / nc
            # 円の補間（節点の値を通す）
            v = z0 + r0 * np.exp(1j * th)
            B = basis(np.arange(nc) + 0.0, nc)
            c0 = np.linalg.solve(B, v)
            a = {"交互": (-1.0) ** np.arange(nc),
                 "乱数": np.random.default_rng(1).standard_normal(nc),
                 "滑らか(cos3)": np.cos(3 * th)}[kind]
            nu = a * np.exp(1j * th)
            g0, sp = C.g(c0, flow)
            dn = C.D @ nu / sp
            nrm = np.sqrt(np.sum(C.w * sp * abs(dn) ** 2))
            ep = 1e-6 / nrm / nc
            g1, _ = C.g(c0 + ep * nu, flow)
            g2, _ = C.g(c0 - ep * nu, flow)
            f = (g1 - g2) / (2 * ep * nrm)
            l2 = np.sqrt(np.sum(C.w * sp * f ** 2))
            h1 = np.sqrt(np.sum(C.w * sp * C.ds(f, sp) ** 2))
            H = 2 * np.pi * r0 / nc
            s = "" if old is None else f"  冪 {np.log2(l2/old[0]):+.2f} {np.log2(h1/old[1]):+.2f}"
            print(f"  {nc:4d} {kind:10s} {l2:.3e} {h1:.3e} {H*h1:.3e}{s}")
            old = (l2, h1)


# ---------------- B：まっすぐな界面、箱の読み
class Line:
    """向き (p,q)/sqrt(p^2+q^2) の、周期の箱で閉じる直線。s は弧長、長さ L。"""

    def __init__(s, N, pq, off, ubar=0.0, W=0.08, kind="乱数", sub=3):
        s.N, s.h, s.W = N, 1 / N, W
        p, q = pq
        s.L = np.hypot(p, q)
        s.t = np.array([p, q]) / s.L
        s.n = np.array([-q, p]) / s.L
        s.off = off
        s.nc = 2 * int(round(N * s.L / RC / 2))
        s.H = s.L / s.nc
        s.ubar = ubar
        nc = s.nc
        s.sig, s.w, _ = quad(nc)
        s.P, s.D = basis(s.sig, nc), basis(s.sig, nc, 1)
        s.M = (s.P * s.w[:, None]).T @ s.P
        rng = np.random.default_rng(2)
        k = np.arange(nc)
        c = {"乱数": rng.standard_normal(nc), "滑らか": np.cos(2 * np.pi * 3 * k / nc),
             "交互": (-1.0) ** k}[kind]
        s.c = c / np.sqrt(np.sum(s.w * (s.D @ c) ** 2) / s.H)     # |nu'|_{L2(ds)} = 1
        s.cells(sub)

    def alpha(s, x, d=0):
        k = 2 * np.pi / s.L
        return [np.sin(k * x), k * np.cos(k * x), -k * k * np.sin(k * x)][d]

    def cells(s, sub):
        """相 n>0 の、界面から W 以内の切れていないセル（直線の 1 周期を、平面にほどいて並べる）"""
        N, h = s.N, s.h
        R = int(np.ceil((s.L + 1) * N))
        I, K = np.meshgrid(np.arange(-R, R), np.arange(-R, R), indexing="ij")
        I, K = I.ravel(), K.ravel()
        o = s.n * s.off * h
        cx, cy = (I + .5) * h - o[0], (K + .5) * h - o[1]
        sc = cx * s.t[0] + cy * s.t[1]
        dc = cx * s.n[0] + cy * s.n[1]
        half = (abs(s.n[0]) + abs(s.n[1])) * h / 2
        base = (sc >= -1e-9) & (sc < s.L - 1e-9)
        ok = base & (dc - half >= 0) & (dc - half < s.W)
        s.I, s.K = I[ok], K[ok]
        cut = base & (abs(dc) < half)
        s.cut = set(zip(I[cut] % N, K[cut] % N))
        s.o = o
        # 点：12 点と、細かい則
        xf = ((np.arange(sub)[:, None] + GX) / sub).ravel()
        wf = np.tile(GW / sub, sub)
        s.rules = [(GX, GW), (xf, wf)]

    def gE(s, c, x, t0):
        """弧長の座標 x での g = -(1-P)[(alpha nu)'] と、その原始関数 E（節点は ubar*t0 だけ動いた所）"""
        shift = s.ubar * t0
        sq = s.sig * s.H + shift
        a, a1 = s.alpha(sq), s.alpha(sq, 1)
        f = a * (s.D @ c) / s.H + a1 * (s.P @ c)
        pc = np.linalg.solve(s.M, (s.P * s.w[:, None]).T @ f)       # P f の係数
        # E：g = -( (alpha nu)' - Pf )。Pf の原始関数は細かい則の累積でなく、phi~ の原始関数で
        sg = np.mod((x - shift) / s.H, s.nc)
        k0 = np.floor(sg).astype(int)
        nu = nup = pf = ipf = 0.0
        cum = np.concatenate([[0], np.cumsum(pc)])
        for j in range(-2, 4):
            k = (k0 + j) % s.nc
            u = sg - k0 - j
            ph = phi(u)
            nu = nu + c[k] * ph
            nup = nup + c[k] * phi(u, 1) / s.H
            pf = pf + pc[k] * ph
            ipf = ipf + pc[k] * iphi(u) * s.H
        kk = k0 - 3                                                 # 台を過ぎた基底の分
        tot = cum[-1]
        ipf = ipf + s.H * (cum[np.mod(kk, s.nc) + 1] + tot * np.floor_divide(kk, s.nc))
        al, al1 = s.alpha(x), s.alpha(x, 1)
        g = -(al * nup + al1 * nu - pf)
        E = -(al * nu - ipf)
        return g, E

    def boxes(s, c, t0=0.0):
        """箱ごとの delta（tau で割った物）"""
        N, h = s.N, s.h
        out = np.zeros((N, N))
        acc = []
        Em = None
        for xr, wr in s.rules:
            q = len(xr)
            X = (s.I[:, None] + xr) * h - s.o[0]
            Y = (s.K[:, None] + xr) * h - s.o[1]
            sc = X[:, :, None] * s.t[0] + Y[:, None, :] * s.t[1]
            d = X[:, :, None] * s.n[0] + Y[:, None, :] * s.n[1]
            g, E = s.gE(c, sc.ravel(), t0)
            g, E = g.reshape(sc.shape), E.reshape(sc.shape)
            if Em is None:
                Em = E.mean()
            E = E - Em
            z = np.clip(1 - d * d / s.W ** 2, 0, None)
            chi, chi1 = z ** 3, -6 * d / s.W ** 2 * z ** 2
            dn, dt = g * chi, -E * chi1
            ux = dn * s.n[0] + dt * s.t[0]
            uy = dn * s.n[1] + dt * s.t[1]
            f0 = np.array([phi(xr - j) for j in range(-2, 4)]) * wr
            f1 = np.array([phi(xr - j, 1) for j in range(-2, 4)]) * wr / h
            r = np.einsum("cxy,ax,by->cab", ux, f1, f0, optimize=True) \
                + np.einsum("cxy,ax,by->cab", uy, f0, f1, optimize=True)
            acc.append(r)                                           # 1 セルの面積で割った平均 = 箱の delta の分
        r = acc[0] - acc[1]
        for a in range(6):
            for b in range(6):
                np.add.at(out, ((s.I + a - 2) % N, (s.K + b - 2) % N), r[:, a, b])
        return out

    def norms(s, D):
        N = s.N
        B = np.zeros((N, N), bool)
        for i, k in s.cut:
            for a in range(-2, 4):
                for b in range(-2, 4):
                    B[(i + a) % N, (k + b) % N] = True
        return s.h * np.sqrt(np.sum(D ** 2)), np.sqrt(np.mean(D[B] ** 2)), abs(D).max()

    def dsg(s, c):
        x = s.sig * s.H
        ep = 1e-5 * s.H
        g = s.gE(c, x, 0.0)[0]
        g1 = (s.gE(c, x + ep, 0.0)[0] - s.gE(c, x - ep, 0.0)[0]) / (2 * ep)
        w = s.w * s.H
        return np.sqrt(np.sum(w * g ** 2)), np.sqrt(np.sum(w * g1 ** 2))


def iphi(u):
    """phi~ の原始関数（-3 から）"""
    from math import comb
    t = np.asarray(u, float)
    s = 0.0
    for j in range(7):
        z = np.maximum(np.minimum(t, 3.0) + 3 - j, 0.0)
        s = s + (-1) ** j * comb(6, j) * z ** 6
    return s / 720 + np.where(abs(t) < 3, bs(t, 1), 0.0) / 60


def show(rows):
    old = None
    for N, v in rows:
        s = "" if old is None else "  冪 " + " ".join(f"{np.log(a/b)/np.log(N/old[0]):+.2f}" for a, b in zip(v, old[1]))
        print(f"   {N:4d} " + " ".join(f"{a:.3e}" for a in v) + s)
        old = (N, v)


def runB(Ns=(24, 48, 96)):
    print("B まっすぐな界面（|nu'|=1、tau で割った値）：N, |g|, |d_s g|, 全, 帯, 最大")
    for pq in ((1, 0), (2, 1), (1, 1)):
        for kind in ("乱数", "交互", "滑らか"):
            for off in (0.31, 0.52, 0.77) if (kind == "乱数" and pq == (2, 1)) else (0.31,):
                print(f"  向き {pq} {kind} ずらし {off}h")
                rows = []
                for N in Ns:
                    q = Line(N, pq, off, kind=kind)
                    rows.append((N, q.dsg(q.c) + q.norms(q.boxes(q.c))))
                show(rows)


def runI(Ns=(48,)):
    """帯の内側の箱（界面から 5h〜8h）：chi を 1 に置いて（W を大きく）、h の尺度だけの形で係数が 0 かを見る"""
    print("I 内側の箱の 2 乗平均 x h ÷ |g| の 2 乗平均（chi = 1。h に依らない数）")
    for pq in ((1, 0), (2, 1), (1, 1)):
        for kind in ("乱数", "交互"):
            o = []
            for N in Ns:
                q = Line(N, pq, 0.31, W=14 / N, kind=kind, sub=2)
                q.W = 1e6
                D = q.boxes(q.c)
                I, K = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
                d = (I * q.h - q.o[0]) * q.n[0] + (K * q.h - q.o[1]) * q.n[1]
                per = 1 / q.L
                d = np.mod(d, per)
                b = (d > 5 * q.h) & (d < 8 * q.h)
                o.append(np.sqrt(np.mean(D[b] ** 2)) * q.h / (q.dsg(q.c)[0] / np.sqrt(q.L)))
            print(f"  向き {pq} {kind}:", *(f"N={N}: {a:.2e}" for N, a in zip(Ns, o)))


def runC(rcs=(2.356,), nbox=150):
    """alpha = 1、節点ごとに交互の nu（|nu'| の 2 乗平均 1）、傾き m のまっすぐな線、内側の箱（chi = 1）。
    g = -nu'（P(nu') = 0：対称）、E = -nu。箱 e の c_e = h delta_e / (tau |nu'|)"""
    print("C 箱の係数 c_e：節点の間隔/h, 傾き, 則の比べの分け, 2 乗平均, 最大")
    for rc in rcs:
        x = (np.arange(4000) + .5) / 4000 * 2
        alt = lambda t, d=0: sum((-1.0) ** np.mod(np.floor(t) + j, 2) * phi(t - np.floor(t) - j, d) for j in range(-2, 4))
        nrm = np.sqrt(np.mean(alt(x, 1) ** 2)) / rc
        for m in (.37, .5, .7, 0.0, 1.0):
            t = np.array([1, m]) / np.hypot(1, m)
            n = np.array([-t[1], t[0]])
            for sub in (2, 5):
                xf = ((np.arange(sub)[:, None] + GX) / sub).ravel()
                r = []
                off = np.random.default_rng(3).uniform(0, 2 * rc, nbox)
                for xr, wr in ((GX, GW), (xf, np.tile(GW / sub, sub))):
                    X = (np.arange(-3, 3)[:, None] + xr).ravel()     # 台 6 セル（h = 1）
                    w = np.tile(wr, 6)
                    F0, F1 = phi(X) * w, phi(X, 1) * w
                    s = X[:, None] * t[0] + X[None, :] * t[1]
                    r.append([(lambda g: n[0] * F1 @ g @ F0 + n[1] * F0 @ g @ F1)(-alt((s + o) / rc, 1) / rc / nrm)
                              for o in off])
                c = np.array(r[0]) - np.array(r[1])
                print(f"  {rc} {m} {sub}: {np.sqrt(np.mean(c**2)):.2e} {abs(c).max():.2e}")


def runP(Ns=(48, 96, 192)):
    """格子に平行な線で、界面のそばの箱が残るか（W = .2、交互の nu）"""
    print("P 格子に平行、W = .2、交互：N, |g|, |d_s g|, 全, 帯, 最大, 界面から 6h より先の箱だけの 全")
    rows = []
    for N in Ns:
        q = Line(N, (1, 0), 0.31, W=0.2, kind="交互", sub=2)
        D = q.boxes(q.c)
        y = np.arange(N) * q.h - q.o[1]
        rows.append((N, q.dsg(q.c) + q.norms(D) + (q.h * np.sqrt(np.sum(D[:, y > 6 * q.h] ** 2)),)))
    show(rows)


def runT(Ns=(24, 48), T=0.075, ubars=(0.0, 1.0)):
    """歩の和：nu を式 nu_t = -P[(alpha nu)']（節点と一緒に動く座標）で動かし、delta を時間で積んで T で割る"""
    print("T 歩の和 ÷ T（節点が動かない ubar=0／動く ubar=1）：N, 全, 帯, 最大")
    for ubar in ubars:
        for frozen in (True, False):
            rows = []
            for N in Ns:
                q = Line(N, (2, 1), 0.31, ubar=ubar, sub=2)
                m = max(16, int(np.ceil(T * max(ubar, 0.0) / (0.1 * q.h))))
                if not frozen or ubar:
                    ts = (np.arange(m) + .5) * T / m
                else:
                    ts = np.array([0.0])
                c, D, t, big = q.c.copy(), 0.0, 0.0, None
                Mi = np.linalg.inv(q.M) @ (q.P * q.w[:, None]).T
                for tk in ts:
                    if not frozen:                                   # 陰の中点
                        dt = tk - t
                        ns = max(1, int(np.ceil(dt / (0.3 * q.H))))
                        for _ in range(ns):
                            sq = q.sig * q.H + ubar * (t + dt / ns / 2)
                            G = -Mi @ (q.alpha(sq)[:, None] * q.D / q.H + q.alpha(sq, 1)[:, None] * q.P)
                            Z = np.eye(q.nc)
                            c = np.linalg.solve(Z - dt / ns / 2 * G, (Z + dt / ns / 2 * G) @ c)
                            t += dt / ns
                    D = D + q.boxes(c, tk)
                rows.append((N, q.norms(D / len(ts))))
            print(f"  ubar={ubar} nu {'止める' if frozen else '動かす'}")
            show(rows)


def tools():
    print("道具の行（答えの分かる物）")
    print(" phi~(0,1,2) - (8/15,2/9,1/90) =", phi(np.array([0., 1, 2])) - np.array([8/15, 2/9, 1/90]))
    print(" phi~'(1,2) - (-2/5,-1/20) =", phi(np.array([1., 2]), 1) - np.array([-.4, -.05]))
    print(" iphi(3) - 1 =", iphi(np.array([3.0])) - 1)
    # 剛体の回転：K* は厳密に回転、g = 0（荒い曲線でも）
    C = Curve(32)
    th = 2 * np.pi * np.arange(32) / 32
    c = 0.5473 + 0.5119j + 0.26 * np.exp(1j * th) * (1 + 1e-3 * np.random.default_rng(0).standard_normal(32))
    print(" 剛体の回転, 荒い曲線：max|g| =", abs(C.g(c, rot)[0]).max())
    print(" 一様な流れ, 荒い曲線：max|g| =", abs(C.g(c, lambda z: 0 * z + 1 + .3j)[0]).max())
    # B：E' = g、滑らかな 3 次以下なら則は厳密 -> 箱 0
    q = Line(24, (2, 1), 0.31)
    x = np.linspace(0, q.L, 400, endpoint=False) + 1e-3
    e = 1e-5
    d = (q.gE(q.c, x + e, 0)[1] - q.gE(q.c, x - e, 0)[1]) / (2 * e) - q.gE(q.c, x, 0)[0]
    print(" E' - g の最大 =", abs(d).max(), " g の最大 =", abs(q.gE(q.c, x, 0)[0]).max())
    # 細かい則の分けを替えて箱の値が動かない事
    for sub in (2, 3, 5):
        q = Line(24, (2, 1), 0.31, sub=sub)
        print(f" 細かい則 {sub} 分け：全・帯・最大 =", *(f"{a:.5e}" for a in q.norms(q.boxes(q.c))))
    # 非線形の K* と、まっすぐな界面の式の照らしは A の円が受け持つ（ここでは無い）


if __name__ == "__main__":
    a = sys.argv[1:] or ["tools", "A", "B", "I", "C", "P", "T"]
    if "tools" in a:
        tools()
    if "A" in a:
        runA()
    if "B" in a:
        runB()
    if "I" in a:
        runI()
    if "C" in a:
        runC()
    if "P" in a:
        runP()
    if "T" in a:
        runT((36, 72), ubars=(0.0,))
        runT((24, 48), ubars=(1.0,))
    if "T0" in a:
        runT((36, 72), ubars=(0.0,))
    if "T1" in a:
        runT((24, 48), ubars=(1.0,))
