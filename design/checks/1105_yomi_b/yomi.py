"""#1105 段 2 の読み（台本 B）。固定の表：design/checks/1105_hyou.md（f6d0a679）。標準の部品と numpy だけ。
使い方：python3 -I yomi.py 走りの置き場 [置き場 ...] --hyou SHA256 --daihon FILE.json [--out FILE] [--mem-gb 4]
  --hyou   走りの頭の hyou に在るはずの値（M4 の固定の表の SHA-256）
  --daihon {台本のファイル名: SHA-256}（走りの頭の sha256 の欄と比べる）
出る数は倍精度で計った物に丸めの見積もりの余裕を足した数で、証明した上界ではない。
楕円の行の η・m0・s・ξ0 と粗い形の θ は、986_kotae.md（14ee4bb2）の補題 4・定理 1。"""
import sys, os, json, math, argparse
from fractions import Fraction
import numpy as np

P = np.polynomial.polynomial
TS = np.arange(1, 41)*0.05                                     # 楕円の行の t
RHOS = np.array([1.5, 2, 2.5, 3, 4, 5, 6, 8, 12], float)       # と ϱ
NG, NGC = 12, 24               # 歩の点：切れていないセル、切れたセル
LINE = 1e-4                    # 線 V/10000


# ---------------- 基底 φ̃ = B5 + B5''/60 ----------------
def _basis():
    """F[p, a]：φ̃(ξ - (a-2)) の ξ^p の係数（ξ ∈ [0,1]）。有理数で作る。"""
    F = np.zeros((6, 6))
    for a in range(6):
        o = a - 2
        co = [Fraction(0)]*6
        for j in range(7):
            s = 3 - o - j
            if s < 0:
                continue
            sg = (-1)**j*math.comb(6, j)
            for p in range(6):
                co[p] += Fraction(sg, 120)*math.comb(5, p)*s**(5 - p)
            for p in range(4):            # B5'' = (1/6) Σ (..)_+^3
                co[p] += Fraction(sg, 6*60)*math.comb(3, p)*s**(3 - p)
        F[:, a] = [float(v) for v in co]
    return F


FB = _basis()
_GC = {}


def gauss(n):
    if n not in _GC:
        g, w = np.polynomial.legendre.leggauss(n)
        _GC[n] = ((g + 1)/2, w/2)
    return _GC[n]


class Invalid(Exception):
    pass


# ---------------- 曲線 ----------------
def seg_polys(c):
    """(Nc, 2, 6)：z(j + ξ) の x, y の昇べきの係数"""
    Nc = len(c)
    out = np.empty((Nc, 2, 6))
    for j in range(Nc):
        q = FB @ c[(j + np.arange(-2, 4)) % Nc]
        out[j, 0], out[j, 1] = q.real, q.imag
    return out


def interior_roots(co):
    r = np.roots(co[::-1])
    return sorted(float(v.real) for v in r if abs(v.imag) < 1e-7 and 0 < v.real < 1)


def bisect(co, a, b, va, vb, o):
    """単調な片 [a, b]（端の値 va, vb）で co(ξ) = o（o は配列）。端の外は端。"""
    o = np.atleast_1d(np.asarray(o, float))
    lo, hi = np.full(o.shape, float(a)), np.full(o.shape, float(b))
    up = vb > va
    for _ in range(64):
        m = 0.5*(lo + hi)
        right = (P.polyval(m, co) < o) == up
        lo, hi = np.where(right, m, lo), np.where(right, hi, m)
    x = 0.5*(lo + hi)
    s = 1.0 if up else -1.0
    x = np.where((o - va)*s <= 0, a, x)
    return np.where((o - vb)*s >= 0, b, x)


class Curve:
    """r2space.Curve と r3g.points（36〜60 行、ずらしなし）の手順"""
    def __init__(s, c, N):
        s.c, s.N, s.Nc, s.h = c, N, len(c), 1.0/N
        s.polys = seg_polys(c)
        s.mono = [[], []]                       # 座標ごと：(j, a, b, va, vb)
        for comp in (0, 1):
            for j in range(s.Nc):
                co = s.polys[j, comp]
                pts = [0.0] + interior_roots(P.polyder(co)) + [1.0]
                for a, b in zip(pts[:-1], pts[1:]):
                    va = co[0] if a == 0.0 else float(P.polyval(a, co))
                    vb = s.polys[(j + 1) % s.Nc, comp, 0] if b == 1.0 else float(P.polyval(b, co))
                    s.mono[comp].append((j, a, b, float(va), float(vb)))
        s.ext = [np.array([m[3] for m in s.mono[k]]) for k in (0, 1)]
        s.check_box()
        s.breaks()

    def check_box(s):
        for k in (0, 1):
            if s.ext[k].min() <= 0 or s.ext[k].max() >= 1:
                raise Invalid("曲線が箱の外")

    def breaks(s):
        N = s.N
        raw = [float(j) for j in range(s.Nc)]
        for comp in (0, 1):
            for j, a, b, va, vb in s.mono[comp]:
                lo, hi = min(va, vb), max(va, vb)
                for k in range(int(math.floor(lo*N)), int(math.ceil(hi*N)) + 1):
                    g = k/N
                    if lo < g < hi and 1e-13 < g < 1 - 1e-13:
                        raw.append(j + float(bisect(s.polys[j, comp], a, b, va, vb, g)[0]))
        s.sg_raw = np.sort(np.array(raw))
        sg = np.unique(s.sg_raw)
        s.sg = sg[np.r_[True, np.diff(sg) > 1e-14]]
        s.z = [s.ev(s.sg, k) for k in (0, 1)]
        s.zraw = [s.ev(s.sg_raw, k) for k in (0, 1)]
        s.cut = {}
        for a, b in zip(s.sg, np.r_[s.sg[1:], s.sg[0] + s.Nc]):
            t = (a + (b - a)*np.linspace(0, 1, 9)) % s.Nc
            key = (int(math.floor(s.ev(t[4:5], 0)[0]*N)), int(math.floor(s.ev(t[4:5], 1)[0]*N)))
            m = s.cut.get(key, (np.inf, np.inf))
            s.cut[key] = (min(m[0], np.abs(s.ev(t, 0, 1)).min()), min(m[1], np.abs(s.ev(t, 1, 1)).min()))

    def ev(s, sig, comp, d=0):
        sig = np.asarray(sig, float) % s.Nc
        j = np.floor(sig).astype(int) % s.Nc
        xi = sig - np.floor(sig)
        co = s.polys[j, comp]
        for _ in range(d):
            co = co[..., 1:]*np.arange(1, co.shape[-1])
        out = 0.0
        for p in range(co.shape[-1] - 1, -1, -1):
            out = out*xi + co[..., p]
        return out

    def horiz(s, cell, gyaku=()):
        mx, my = s.cut[cell]
        return (mx < my) != (cell in gyaku)     # True：外側 = y、内側 = x

    def covering(s, comp, o):
        """座標 comp が o を通る単調な片"""
        return [m for m in s.mono[comp] if min(m[3], m[4]) < o < max(m[3], m[4])]

    def intervals(s, cell, gyaku=(), otosu=None):
        hz = s.horiz(cell, gyaku)
        oc = 1 if hz else 0
        o0, o1 = cell[oc]*s.h, (cell[oc] + 1)*s.h
        i0, i1 = cell[1 - oc]*s.h, (cell[1 - oc] + 1)*s.h
        ob = np.r_[s.z[oc], s.ext[oc]]
        br = np.unique(np.r_[o0, ob[(ob > o0) & (ob < o1)], o1])
        if otosu is not None and otosu[0] == cell:
            br = br[np.abs(br - otosu[1]) > 1e-13]
        return hz, oc, o0, o1, i0, i1, [(a, b) for a, b in zip(br[:-1], br[1:]) if b - a >= 1e-15]

    def at(s, piece, oc, o):
        """片の上で、外側の座標が o の点：(ξ, 内側の座標)"""
        j, a, b, va, vb = piece
        xi = bisect(s.polys[j, oc], a, b, va, vb, o)
        return xi, P.polyval(xi, s.polys[j, 1 - oc])

    def phase_column(s, i):
        """列 i の切れていないセルの相を決める縦の線の交点の y"""
        xa, xb = i*s.h, (i + 1)*s.h
        t = np.array([.5, .4142, .5858, .3178, .6822, .2361, .7639])
        d = [np.abs(s.ext[0] - (xa + (xb - xa)*q)).min() for q in t]
        ok = [q for q, k in zip(t, d) if k > 1e-3*(xb - xa)]
        x = xa + (xb - xa)*(ok[0] if ok else t[int(np.argmax(d))])
        ys = []
        for j, a, b, va, vb in s.mono[0]:
            if min(va, vb) < x < max(va, vb):
                ys.append(s.at((j, a, b, va, vb), 0, x)[1][0])
        return np.sort(np.array(ys))


def area_quad(c):
    pl = seg_polys(c)
    g, w = gauss(8)
    tot = 0.0
    for j in range(len(c)):
        x, y = P.polyval(g, pl[j, 0]), P.polyval(g, pl[j, 1])
        xp, yp = P.polyval(g, P.polyder(pl[j, 0])), P.polyval(g, P.polyder(pl[j, 1]))
        tot += float(w @ (x*yp - y*xp))
    return 0.5*tot


def length(c, ng=25):
    """半分の区間ごとの Gauss ng 点の長さ（t4.Op の節点の形）"""
    pl = seg_polys(c)
    g, w = gauss(ng)
    xi, ww = np.r_[g/2, 0.5 + g/2], np.r_[w/2, w/2]
    return float(sum(ww @ np.hypot(P.polyval(xi, P.polyder(pl[j, 0])), P.polyval(xi, P.polyder(pl[j, 1]))) for j in range(len(c))))


# ---------------- 状態 ----------------
def parity_phase(ys, y):
    return "L" if (ys < y).sum() % 2 else "H"


def layout(cv):
    """節点の一覧（r2space.Space、PAD = 1）：相の点の在るセルと隣の 36 節点。順は (A, B) の辞書の順"""
    N = cv.N
    has = {p: np.zeros((N, N), bool) for p in "LH"}
    for i in range(N):
        ys = cv.phase_column(i)
        for k in range(N):
            if (i, k) not in cv.cut:
                has[parity_phase(ys, (k + 0.5)*cv.h)][i, k] = True
    for cell in cv.cut:
        has["L"][cell] = has["H"][cell] = True
    act = {}
    for p in "LH":
        m = np.zeros((N, N), bool)
        for di in range(-3, 5):          # 隣 (-1..1) と台の 6 節点 (-2..3) の和
            for dk in range(-3, 5):
                m |= np.roll(has[p], (di, dk), (0, 1))
        act[p] = m
    return act


class State:
    def __init__(s, cv, y):
        N = cv.N
        act = layout(cv)
        nL, nH = int(act["L"].sum()), int(act["H"].sum())
        if len(y) != nL + nH + 2:
            raise Invalid("y1 の長さ %d が節点の数 %d と合わない" % (len(y), nL + nH + 2))
        if not np.isfinite(y).all():
            raise Invalid("有限でない数（y1）")
        s.cv, s.act = cv, act
        s.psi = {}
        off = 0
        for p, n in (("L", nL), ("H", nH)):
            a = np.zeros((N, N))
            a[act[p]] = y[off:off + n]
            s.psi[p] = a
            off += n
        s.U = {"L": np.zeros(2), "H": np.array(y[-2:], float)}

    def nodal(s, p, cell):
        N = s.cv.N
        ix = (cell[0] + np.arange(-2, 4)) % N
        ky = (cell[1] + np.arange(-2, 4)) % N
        if not s.act[p][np.ix_(ix, ky)].all():
            raise Invalid("切れたセルの 36 節点に自由度が無い（前 2）")
        return s.psi[p][np.ix_(ix, ky)]

    def vel(s, p, cell, shift):
        """(u の係数, v の係数, ψ - c の最大の大きさ)。係数は [ξ^m, η^n]。shift：c を引くか"""
        N = s.cv.N
        ix = (cell[0] + np.arange(-2, 4)) % N
        ky = (cell[1] + np.arange(-2, 4)) % N
        q = s.psi[p][np.ix_(ix, ky)]
        c = 0.5*(q.max() + q.min()) if shift else 0.0
        C = FB @ (q - c) @ FB.T
        u = N*C[:, 1:]*np.arange(1, 6)[None, :]
        v = -N*C[1:, :]*np.arange(1, 6)[:, None]
        u[0, 0] += s.U[p][0]
        v[0, 0] += s.U[p][1]
        return u, v, float(np.abs(q - c).max())


def f_eval(uv, cell, N, x, y):
    xi, et = x*N - cell[0], y*N - cell[1]
    return P.polyval2d(xi, et, uv[0])**2 + P.polyval2d(xi, et, uv[1])**2


def G_eval(uv, cell, N, hz, i0, o, v, ng=6):
    """∫_{i0}^{v} f（内側の向き）。o, v は同じ長さの配列。v はセルの [i₀, i₁] で切る（則の側も積分の側もここを通る）"""
    v = np.clip(v, i0, i0 + 1.0/N)
    g, w = gauss(ng)
    t = i0 + (v - i0)[:, None]*g[None, :]
    oo = np.broadcast_to(o[:, None], t.shape)
    f = f_eval(uv, cell, N, t, oo) if hz else f_eval(uv, cell, N, oo, t)
    return (v - i0)*(f @ w)


# ---------------- 歩の点の和 E+ ----------------
def point_sum(st, rho):
    """歩の点を作って積んだ E+ と、相 L の重みの和"""
    cv = st.cv
    N, h = cv.N, cv.h
    g, w = gauss(NG)
    W2 = (w[:, None]*w[None, :])*h*h
    ke, areaL = 0.0, 0.0
    for i in range(N):
        ys = cv.phase_column(i)
        for k in range(N):
            if (i, k) in cv.cut:
                continue
            p = parity_phase(ys, (k + 0.5)*h)
            u, v, _ = st.vel(p, (i, k), False)
            x, y = np.meshgrid((i + g)*h, (k + g)*h, indexing="ij")
            ke += rho[p]*float((W2*f_eval((u, v), (i, k), N, x, y)).sum())
            if p == "L":
                areaL += h*h
    gc, wc = gauss(NGC)
    for cell in cv.cut:
        hz, oc, o0, o1, i0, i1, ivs = cv.intervals(cell)
        uv = {p: st.vel(p, cell, False)[:2] for p in "LH"}
        for a, b in ivs:
            o = a + (b - a)*gc
            xs = [cv.at(m, oc, o)[1] for m in cv.covering(oc, 0.5*(a + b))]
            cs = np.sort(np.array(xs).reshape(len(xs), NGC), axis=0)
            for q in range(NGC):
                col = cs[:, q]
                below = int((col <= i0).sum())
                ib = np.r_[i0, col[(col > i0) & (col < i1)], i1]
                for t, (ia, ie) in enumerate(zip(ib[:-1], ib[1:])):
                    if ie <= ia:
                        continue
                    p = "L" if (below + t) % 2 else "H"
                    inn = ia + (ie - ia)*gc
                    oo = np.full(NGC, o[q])
                    f = f_eval(uv[p], cell, N, inn, oo) if hz else f_eval(uv[p], cell, N, oo, inn)
                    wt = wc[q]*(b - a)*(ie - ia)
                    ke += rho[p]*wt*float(wc @ f)
                    if p == "L":
                        areaL += wt
    return 0.5*ke, areaL


# ---------------- M2..M4 の限り ----------------
def _sub(co, u, w):
    """co(u + w t) の t の係数。co：(n,)、u：(16,)"""
    n = len(co)
    k = np.arange(n)
    T = _comb(n)*u[:, None, None]**np.maximum(k[None, None, :] - k[None, :, None], 0)*w[:, None, None]**k[None, :, None]
    return T @ co


_CB, _BM = {}, {}


def _comb(n):
    if n not in _CB:
        _CB[n] = np.array([[float(math.comb(k, m)) for k in range(n)] for m in range(n)])
    return _CB[n]


def _bmat(n):
    """次数 n の単項式 → Bernstein の係数"""
    if n not in _BM:
        _BM[n] = np.array([[math.comb(i, k)/math.comb(n, k) if k <= i else 0.0 for k in range(n + 1)] for i in range(n + 1)])
    return _BM[n]


def _bern(a):
    return a @ _bmat(a.shape[1] - 1).T


def mk_bounds(p, r, x0, x1):
    """枝の外側 p、内側 r（昇べき）。ξ の区間 [x0, x1] を 1e-10 広げて 16 等分。戻り [M2, M3, M4]"""
    x0, x1 = x0 - 1e-10, x1 + 1e-10
    edges = np.linspace(x0, x1, 17)
    u, w = edges[:-1], np.diff(edges)
    D, N1 = P.polyder(p), P.polyder(r)
    aD, aN = np.abs(D), np.abs(N1)
    dD, adD = P.polyder(D), P.polyder(aD)
    polys, abss = [], []
    N, A = N1, aN
    for k, deg in ((1, 6), (2, 9), (3, 12)):
        N = P.polysub(P.polymul(P.polyder(N), D), (2*k - 1)*P.polymul(N, dD))
        A = P.polyadd(P.polymul(P.polyder(A), aD), (2*k - 1)*P.polymul(A, adD))
        polys.append(np.pad(N, (0, max(0, deg + 1 - len(N))))[:deg + 1])
        abss.append(np.pad(A, (0, max(0, deg + 1 - len(A))))[:deg + 1])
    bD = _bern(_sub(np.pad(D, (0, 5 - len(D))), u, w))
    bAD = _bern(_sub(np.pad(aD, (0, 5 - len(aD))), np.abs(u), w))
    same = (bD > 0).all(1) | (bD < 0).all(1)
    Q = np.abs(bD).min(1) - 1e-11*bAD.max(1)
    if not (same & (Q > 0)).all():
        return [math.inf]*3
    out = []
    for k, (N, A) in enumerate(zip(polys, abss), start=2):
        U = np.abs(_bern(_sub(N, u, w))).max(1) + 1e-11*_bern(_sub(A, np.abs(u), w)).max(1)
        out.append(float((U/Q**(2*k - 1)).max()))
    return out


def daen(p, r, x0, mid, l):
    """楕円の行（986 の補題 4）。ϱ ごとの θ（t の最小。満たす t が無ければ ∞）"""
    d = [p]
    e = [r]
    for _ in range(5):
        d.append(P.polyder(d[-1]))
        e.append(P.polyder(e[-1]))
    dp = np.array([P.polyval(x0, q) for q in d])       # p^(k)(ξ0)
    dr = np.array([P.polyval(x0, q) for q in e])
    m0 = abs(dp[1])
    if m0 == 0:
        return np.full(len(RHOS), math.inf)
    eta = sum(abs(dp[k])*TS**(k - 1)/(math.factorial(k - 1)*m0) for k in range(2, 6))
    num = sum(abs(dr[k])*TS**(k - 1)/math.factorial(k - 1) for k in range(1, 6))
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.maximum(num/((1 - eta)*m0), 1.0)
    need = (RHOS + 1/RHOS)*l/4 + abs(dp[0] - mid)
    ok = (eta < 1)[:, None] & (((1 - eta)*m0*TS)[:, None] >= need[None, :])      # (t, ϱ)
    s = np.where(eta < 1, s, 1.0)
    a = 2 + s[:, None]*(RHOS - 1/RHOS)[None, :]
    r2 = 0.5*(a + np.sqrt(a*a - 4))
    th = 8*RHOS**-40.0*r2**11/(1 - 1/RHOS)
    return np.where(ok, th, math.inf).min(0)


def rows(M, l, h):
    """m = 1, 2, 3 の行の (β, E)"""
    M2, M3, M4 = M
    out = [(l**3*M2/(4*h*h), 0.0), (l**4*M3/(96*h*h), l**3*M3/192), (l**5*M4/(1536*h*h), l**4*M4/3072)]
    return [(b, E) if (E <= h/10 and math.isfinite(b)) else (math.inf, 0.0) for b, E in out]


def bern55(u, v):
    out = []
    for a in (u, v):
        z = np.zeros((6, 6))
        z[:a.shape[0], :a.shape[1]] = a
        M = _bmat(5)
        out.append(M @ z @ M.T)
    return float(np.hypot(*out).max())


def T5(x):
    return 16*x**5 - 20*x**3 + 5*x


# ---------------- 1 つの状態 ----------------
def cell_read(st, cell, rho, n_int=50, gyaku=(), otosu=None, bounds=True, check_simple=True):
    cv = st.cv
    N, h = cv.N, cv.h
    hz, oc, o0, o1, i0, i1, ivs = cv.intervals(cell, gyaku, otosu)
    vel = {p: st.vel(p, cell, True) for p in "LH"}
    uv = {p: vel[p][:2] for p in "LH"}
    g24, w24 = gauss(NGC)
    gi, wi = gauss(n_int)
    delta, J, sum_beta, E_used, wide = 0.0, 0, 0.0, 0.0, False
    used = {"m1": 0, "m2": 0, "m3": 0, "daen": 0, "clip": 0}
    branches, maxM, th_daen = [], [0.0, 0.0, 0.0], np.zeros(len(RHOS))
    for a, b in ivs:
        mid, l = 0.5*(a + b), b - a
        pcs = cv.covering(oc, mid)
        mids = [float(cv.at(m, oc, mid)[1][0]) for m in pcs]
        order = sorted(range(len(pcs)), key=lambda t: mids[t])
        pcs, mids = [pcs[t] for t in order], np.array([mids[t] for t in order])
        below = int((mids <= i0).sum())
        inner = [(m, x) for m, x in zip(pcs, mids) if i0 < x < i1]
        J = max(J, sum(1 for x in mids if i0 - 1e-12 <= x <= i1 + 1e-12))
        o = a + l*g24
        vals = [cv.at(m, oc, np.r_[a, o, b]) for m, _ in inner]
        if check_simple and otosu is None:
            for (_, lo), (_, hi) in zip(vals[:-1], vals[1:]):
                if (lo > hi + 1e-12).any():
                    raise Invalid("I の中で枝の内側の座標の順が替わる（前 1）")
        beta_I = 0.0
        for t, ((m, _), (xi_all, r_all)) in enumerate(zip(inner, vals)):
            j = m[0]
            pc, rc = cv.polys[j, oc], cv.polys[j, 1 - oc]
            xa, xb = sorted((float(xi_all[0]), float(xi_all[-1])))
            xs = xa + (xb - xa)*gi
            os_, rs = P.polyval(xs, pc), P.polyval(xs, rc)
            dp = np.abs(P.polyval(xs, P.polyder(pc)))
            below_p = "L" if (below + t) % 2 else "H"
            above_p = "H" if below_p == "L" else "L"
            for p, sign in ((below_p, 1.0), (above_p, -1.0)):
                S = l*float(w24 @ G_eval(uv[p], cell, N, hz, i0, o, r_all[1:-1]))
                I = (xb - xa)*float(wi @ (G_eval(uv[p], cell, N, hz, i0, os_, rs)*dp))
                delta += 0.5*rho[p]*sign*(S - I)
            branches.append((a, b, j, xa, xb, pc, rc))
            if bounds:
                Ms = mk_bounds(pc, rc, xa, xb)
                rw = rows(Ms, l, h)
                x0 = float(cv.at(m, oc, mid)[0][0])
                td = daen(pc, rc, x0, mid, l)
                th_daen = np.maximum(th_daen, td)
                maxM = [max(u_, v_) for u_, v_ in zip(maxM, Ms)]
                bs = [x[0] for x in rw] + [l/h*float(td.min())]
                best = int(np.argmin(bs))
                beta_I += bs[best]
                if math.isfinite(bs[best]):
                    used["daen" if best == 3 else "m%d" % (best + 1)] += 1
                    if best in (1, 2):
                        wide = True
                        E_used = max(E_used, rw[best][1])
        if bounds and inner:
            if beta_I > l/h:
                beta_I = l/h
                used["clip"] += 1
            sum_beta += beta_I
    Sa = Sb = 0.0
    for p in "LH":
        u, v, mx = vel[p]
        Ba = math.sqrt(2)*N*(37/32)*mx + float(np.hypot(*st.U[p]))
        Sa += 0.5*rho[p]*h*h*Ba**2
        Sb += 0.5*rho[p]*h*h*min(Ba, bern55(u, v))**2
    # 粗い形（986 の定理 1）：θ は |I| = h の行の最小
    thr = [(h*maxM[0]/4, 0.0), (h**2*maxM[1]/96, h**3*maxM[1]/192), (h**3*maxM[2]/1536, h**4*maxM[2]/3072)]
    thr = [(v, E) if (E <= h/10 and math.isfinite(v)) else (math.inf, 0.0) for v, E in thr] + [(float(th_daen.min()), 0.0)]
    ib = int(np.argmin([v for v, _ in thr]))
    theta = thr[ib][0]
    Sc = Sb*(T5(1 + 2*thr[ib][1]/h)**2 if ib in (1, 2) and math.isfinite(theta) else 1.0)
    if wide:
        Sb *= T5(1 + 2*E_used/h)**2
    n_T = 2
    ob = np.r_[cv.zraw[oc], cv.ext[oc]]
    n_T += int(((ob >= o0 - 1e-12) & (ob <= o1 + 1e-12)).sum())
    return dict(cell=cell, delta=delta, J=J, n=n_T, S=Sb, Sc=Sc, Sa=Sa, beta=sum_beta, theta=theta, used=used, branches=branches)


def read_state(c, y, N, rho, **kw):
    """1 つの状態。戻り：D（1.01 を掛ける前の D直 と後の D）、E+、セルごとの数、INVALID の訳の一覧"""
    cv = Curve(np.asarray(c, complex), N)
    st = State(cv, np.asarray(y, float))
    cells = [cell_read(st, cell, rho, **kw) for cell in sorted(cv.cut)]
    sg = cv.sg
    speed = max(float(np.hypot(cv.ev(sg_, 0, 1), cv.ev(sg_, 1, 1)).max()) for sg_ in (sg, np.arange(0, cv.Nc, 1/64)))
    e0 = 1e-14*max(1.0, speed)
    eps_sute = sum(7*q["n"]*e0*q["S"]/cv.h for q in cells)
    eps_maru = 1e-10*sum(q["J"]*q["Sa"] for q in cells)
    D_raw = sum(abs(q["delta"]) for q in cells) + eps_sute + eps_maru
    bad = []
    if kw.get("bounds", True):
        for q in cells:
            if not abs(q["delta"]) <= q["S"]*q["beta"] + 1e-10*q["J"]*q["Sa"]:
                bad.append("4 節の照らしに反する（セル %s）" % (q["cell"],))
    E, areaL = point_sum(st, rho)
    kagiri = sum(q["S"]*q["beta"] for q in cells) + eps_sute
    arai = sum((min(1.0, q["J"]*q["theta"]) if q["J"] else 0.0)*q["Sc"] for q in cells) + eps_sute
    if not np.isfinite([D_raw, E, kagiri, arai] + [q["delta"] for q in cells]).all():
        bad.append("有限でない数")
    return dict(st=st, cells=cells, eps_sute=eps_sute, eps_maru=eps_maru, D_raw=D_raw, D=1.01*D_raw, E=E, areaL=areaL, kagiri=kagiri, arai=arai, bad=bad)


# ---------------- 外からの照らし（Green）。I・向き・極値の手順を呼ばない ----------------
def green(st, rho):
    cv = st.cv
    N, h, Nc = cv.N, cv.h, cv.Nc
    br = [float(j) for j in range(Nc)]
    ylines = {k: [] for k in range(N + 1)}
    for j in range(Nc):
        for comp in (0, 1):
            co = cv.polys[j, comp]
            vals = P.polyval(np.linspace(0, 1, 65), co)
            for k in range(int(math.floor(vals.min()*N)) - 1, int(math.ceil(vals.max()*N)) + 2):
                q = co.copy()
                q[0] -= k/N
                for x in interior_roots(q):
                    d = P.polyval(x, P.polyder(q))
                    if d != 0:
                        x -= P.polyval(x, q)/d
                    br.append(j + float(x))
                    if comp == 1 and 0 <= k <= N:
                        ylines[k].append(float(P.polyval(x, cv.polys[j, 0])))
    br = np.unique(np.array(br))
    br = br[np.r_[True, np.diff(br) > 1e-14]]
    pieces = {}
    for a, b in zip(br, np.r_[br[1:], br[0] + Nc]):
        m = 0.5*(a + b)
        key = (int(math.floor(cv.ev(m, 0)*N)), int(math.floor(cv.ev(m, 1)*N)))
        pieces.setdefault(key, []).append((a, b))
    ylines = {k: np.sort(np.array(v)) for k, v in ylines.items()}
    g6, w6 = gauss(6)
    g50, w50 = gauss(50)
    tot = 0.0
    mids = []                          # 行 k の中心を通る水平の線と曲線の交点の x
    for k in range(N):
        xs = []
        for j in range(Nc):
            q = cv.polys[j, 1].copy()
            q[0] -= (k + 0.5)*h
            r = np.roots(q[::-1])
            xs += [P.polyval(v.real, cv.polys[j, 0]) for v in r if abs(v.imag) < 1e-7 and 0 <= v.real < 1]
        mids.append(np.array(xs))
    for i in range(N):
        for k in range(N):
            cell = (i, k)
            x0, y0, y1 = i*h, k*h, (k + 1)*h
            if cell not in pieces:
                xs = mids[k]
                p ="L" if sum(1 for x in xs if x < (i + 0.5)*h) % 2 else "H"
                u, v, _ = st.vel(p, cell, True)
                x, y = np.meshgrid(x0 + h*g6, y0 + h*g6, indexing="ij")
                tot += rho[p]*h*h*float(w6 @ f_eval((u, v), cell, N, x, y) @ w6)
                continue
            uv = {p: st.vel(p, cell, True)[:2] for p in "LH"}

            def F(p, x, y):
                t = y0 + (y - y0)[:, None]*g6[None, :]
                return (y - y0)*(f_eval(uv[p], cell, N, np.broadcast_to(x[:, None], t.shape), t) @ w6)
            part = {"L": 0.0, "H": 0.0}
            for a, b in pieces[cell]:
                s = a + (b - a)*g50
                x, y, dx = cv.ev(s, 0), cv.ev(s, 1), cv.ev(s, 0, 1)
                for p, sign in (("L", -1.0), ("H", 1.0)):
                    part[p] += sign*(b - a)*float(w50 @ (F(p, x, y)*dx))
            top = ylines[k + 1]
            ends = np.r_[x0, top[(top > x0) & (top < x0 + h)], x0 + h]
            for a, b in zip(ends[:-1], ends[1:]):
                p = "L" if (top < 0.5*(a + b)).sum() % 2 else "H"
                x = a + (b - a)*g6
                part[p] += (b - a)*float(w6 @ F(p, x, np.full(6, y1)))
            tot += rho["L"]*part["L"] + rho["H"]*part["H"]
    return 0.5*tot


def green_check(res, rho, V):
    """|(E+ - H^G) - Σδ| と許し"""
    HG = green(res["st"], rho)
    diff = abs((res["E"] - HG) - sum(q["delta"] for q in res["cells"]))
    return diff, res["eps_sute"] + res["eps_maru"] + 1e-10*V, HG


# ---------------- 1 本の走り ----------------
def load_log(d):
    head, recs, end, died = None, {}, None, False
    with open(os.path.join(d, "log")) as f:
        for line in f:
            try:
                q = json.loads(line)
            except ValueError:
                break
            if "head" in q:
                head = q["head"]
            if "rec" in q:
                recs[q["rec"]["k"]] = q["rec"]
            if "died" in q:
                died = True
            if q.get("done") is True:
                end = q
    return head, recs, end, died


def read_run(d, hyou, daihon, tasu=None):
    """tasu（試しだけ）：{k: (セルの番号, 足す量)}。照らしの後、判りの D にだけ効く"""
    name = os.path.basename(os.path.normpath(d))
    out = dict(name=name, note=["診断。M4 と項目 11 の合格の支えに数えない", "倍精度で計った差に、丸めの見積もりの余裕を足した数で、証明した上界ではない", "元の #986 の通しと最終は未"])
    if name.split("_")[2:3] == ["24"]:
        out["note"].append("事後")
    if not os.path.isfile(os.path.join(d, "log")):
        return dict(out, status="流していない")
    try:
        head, recs, end, died = load_log(d)
        if died or end is None:
            return dict(out, status="止まった")
        if head is None:
            raise Invalid("頭が無い")
        if head.get("ten") != 256:
            raise Invalid("頭の ten が 256 でない")
        if head.get("hyou") != hyou:
            raise Invalid("頭の hyou が合わない")
        files = head.get("sha256", {})
        if not daihon or any(files.get(k) != v for k, v in daihon.items()):
            raise Invalid("台本の SHA-256 が合わない")
        N, M, gam = head["N"], head["M"], head["SGM"]
        if name.split("_")[2] != str(N) or head["Nc"] != 2*N//3:
            raise Invalid("頭の格子が合わない")
        rho = dict(L=head["rL"], H=head["rH"])
        V = None
        D, Dk, kg, ar = [], [], [], []
        per = dict(S=[], S_clip=[], J=0, n=0, used={})
        for k in range(M + 1):
            try:
                with np.load(os.path.join(d, "s_%03d.npz" % k), allow_pickle=False) as q:
                    c, y = q["c1"], q["y1"]
            except Exception as e:
                raise Invalid("歩 %d の状態が欠ける・読めない（%s）" % (k, type(e).__name__))
            if len(c) != head["Nc"] or not np.isfinite(c).all():
                raise Invalid("歩 %d の曲線の係数" % k)
            if k and recs.get(k, {}).get("bad_w") != 0:
                raise Invalid("歩 %d の bad_w が 0 でない（または記録が無い）" % k)
            res = read_state(c, y, N, rho)
            if res["bad"]:
                raise Invalid("歩 %d：%s" % (k, res["bad"][0]))
            if k == 0:
                L0, A = length(c), area_quad(c)
                V = res["E"] + gam*(L0 - 2*math.sqrt(math.pi*A))
                if not (math.isfinite(V) and V > 0):
                    raise Invalid("V が正の数でない")
                if not abs(res["E"] - recs[1]["E_step"]["before"]) <= 1e-9*V:
                    raise Invalid("6 節の E+ の照らし（始め）")
                out["L0_minus_record"] = L0 - recs[1].get("kn", {}).get("L0", math.nan)
            if k == M and not abs(res["E"] - end["E_next"][0]) <= 1e-9*V:
                raise Invalid("6 節の E+ の照らし（終わり）")
            if k in (0, M):
                diff, tol, _ = green_check(res, rho, V)
                out["green_%s" % ("start" if k == 0 else "end")] = [diff, tol]
                if not diff <= tol:
                    raise Invalid("歩 %d：外からの照らし（Green）に反する" % k)
            x = res["D"]
            if tasu and k in tasu:
                t, add = tasu[k]
                dl = res["cells"][t]["delta"]
                x += 1.01*(abs(dl + add) - abs(dl))
            D.append(x)
            kg.append(res["kagiri"])
            ar.append(res["arai"])
            per["S"].append(sum(q["S"] for q in res["cells"])/V)
            per["S_clip"].append(sum(q["S"] for q in res["cells"] if q["beta"] >= 1 - 1e-12)/V)
            per["J"] = max([per["J"]] + [q["J"] for q in res["cells"]])
            per["n"] = max([per["n"]] + [q["n"] for q in res["cells"]])
            for q in res["cells"]:
                for key, v in q["used"].items():
                    per["used"][key] = per["used"].get(key, 0) + v
        word = lambda x: "差は線の内" if D[0] + x <= LINE*V else "言えない"
        kmax = 1 + int(np.argmax(D[1:]))
        out.update(status="読めた", V=V, M=M, word_end=word(D[M]), word_all=word(D[kmax]), k_max=kmax,
                   D0_V=D[0]/V, DM_V=D[M]/V, Dmax_V=D[kmax]/V, D_V=[x/V for x in D],
                   kagiri_fine=[kg[0]/V, kg[M]/V, max(kg[1:])/V], kagiri_coarse=[ar[0]/V, ar[M]/V, max(ar[1:])/V],
                   S_V=[per["S"][0], per["S"][M], max(per["S"])], S_beta1_V=[per["S_clip"][0], per["S_clip"][M], max(per["S_clip"])],
                   max_J=per["J"], max_n=per["n"], used_rows=per["used"])
        return out
    except Invalid as e:
        return dict(out, status="INVALID", why=str(e))
    except (KeyError, ValueError, IndexError, OSError) as e:
        return dict(out, status="INVALID", why="読めない：%s %s" % (type(e).__name__, str(e)[:200]))


def set_mem(gb):
    import resource
    hard = resource.getrlimit(resource.RLIMIT_AS)[1]
    n = int(gb*2**30)
    if hard != resource.RLIM_INFINITY:
        n = min(n, hard)
    resource.setrlimit(resource.RLIMIT_AS, (n, hard))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--hyou", required=True)
    ap.add_argument("--daihon", required=True)
    ap.add_argument("--out")
    ap.add_argument("--mem-gb", type=float, default=4.0)
    a = ap.parse_args(argv)
    set_mem(a.mem_gb)
    with open(a.daihon) as f:
        daihon = json.load(f)
    f = open(a.out, "x") if a.out else sys.stdout
    for d in a.dirs:
        print(json.dumps(read_run(d, a.hyou, daihon), ensure_ascii=False), file=f, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
