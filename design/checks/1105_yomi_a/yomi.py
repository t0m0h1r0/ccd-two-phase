"""#1105 段 2（書き手 A）：固定の表（f6d0a679 の design/checks/1105_hyou.md）の読み。標準の部品と numpy だけ。
    python3 -I yomi.py RUNDIR --hyou SHA256 --daihon FILE.json --out OUT.json
RUNDIR：log と s_NNN.npz (c1, y1) の在る走り 1 本の置き場。FILE.json：{台本のファイル名: sha256}（走りの頭と照らす）。
区間演算は使わない。出る数は倍精度で計った差と丸めの見積もりの余裕で、証明した上界ではない。"""
import argparse, json, math, os, sys
import numpy as np
from numpy.polynomial import polynomial as P_

SEN = 1e-4          # 線 V/10000
NTEN = 256
ROWS = ("m1", "m2", "m3", "daen")
TS = np.arange(1, 41)*0.05
RHOS = np.array([1.5, 2, 2.5, 3, 4, 5, 6, 8, 12], float)
G = {}


def gauss(n):
    if n not in G:
        x, w = np.polynomial.legendre.leggauss(n)
        G[n] = ((x + 1)/2, w/2)
    return G[n]


# ---------------- 基底（a14.py の節点の値・1 階・2 階の 5 次 Hermite） ----------------
def _basis():
    val = {0: 8/15, 1: 2/9, 2: 1/90}
    d1 = {-2: -1/20, -1: -2/5, 0: 0.0, 1: 2/5, 2: 1/20}       # 引数は i - j（基底 i、節点 j）
    d2 = {0: -9/10, 1: 4/15, 2: 11/60}
    jet = lambda i, j: (val.get(abs(i - j), 0.0), d1.get(i - j, 0.0), d2.get(abs(i - j), 0.0))
    W = np.array([[jet(i, e)[r] for i in range(-2, 4)] for e in (0, 1) for r in range(3)])
    H = np.zeros((6, 6))
    for row, (e, r) in enumerate((e, r) for e in (0, 1) for r in range(3)):
        for p in range(r, 6):
            H[row, p] = math.perm(p, r)*float(e)**(p - r)
    return np.linalg.solve(H, W)


F = _basis()        # F[p, a]：xi^p の係数、節点 a - 2
BERN5 = np.array([[math.comb(i, p)/math.comb(5, p) if p <= i else 0.0 for p in range(6)] for i in range(6)])


def bisect(q, lo, hi, val):
    """q（昇べき）が単調な [lo, hi] で q = val の根（1 点）"""
    def h(x):
        y = 0.0
        for c in reversed(q):
            y = y*x + c
        return y
    a, b = float(lo), float(hi)
    s = h(a) - val > 0
    for _ in range(200):
        m = 0.5*(a + b)
        if (h(m) - val > 0) == s:
            if m == a:
                break
            a = m
        else:
            if m == b:
                break
            b = m
        if b - a < 1e-17:
            break
    return 0.5*(a + b)


def bisect_vec(q, lo, hi, vals):
    vals = np.asarray(vals, float)
    up = P_.polyval(hi, q) > P_.polyval(lo, q)
    a, b = np.full(vals.shape, float(lo)), np.full(vals.shape, float(hi))
    for _ in range(64):
        m = 0.5*(a + b)
        low = (P_.polyval(m, q) < vals) == up
        a, b = np.where(low, m, a), np.where(low, b, m)
    return 0.5*(a + b)


class Curve:
    """curve.py・cut.py の曲線の作り（単調な片、交点）。z = x + i y、反時計回り、内が相 L。"""

    def __init__(s, c, N):
        s.c, s.N, s.Nc = c, N, len(c)
        s.polys = [F @ c[(j + np.arange(-2, 4)) % s.Nc] for j in range(s.Nc)]
        s.co = [(tuple(map(float, p.real)), tuple(map(float, p.imag))) for p in s.polys]
        s.mono = {}
        for d in (0, 1):
            out = []
            for j in range(s.Nc):
                q = np.array(s.co[j][d])
                dr = np.roots(P_.polyder(q)[::-1])
                ex = sorted(r.real for r in dr if abs(r.imag) < 1e-7 and 0 < r.real < 1)
                pts = [0.0] + ex + [1.0]
                for a, b in zip(pts[:-1], pts[1:]):
                    va = float(P_.polyval(a, q))
                    vb = s.co[(j + 1) % s.Nc][d][0] if b == 1.0 else float(P_.polyval(b, q))
                    if a == 0.0:
                        va = s.co[j][d][0]
                    out.append((j, a, b, va, vb))
            s.mono[d] = out
        s.ext = {d: np.array([m[3] for m in s.mono[d]]) for d in (0, 1)}

    def z(s, sig, der=0):
        sig = np.asarray(sig, float)
        j = np.floor(sig).astype(int)
        xi = sig - j
        out = np.empty(sig.shape, complex)
        for jj in np.unique(j):
            m = j == jj
            p = s.polys[jj % s.Nc]
            out[m] = P_.polyval(xi[m], P_.polyder(p, der) if der else p)
        return out

    def cross(s, d, v0):
        """座標 d = v0 の直線と曲線の交点の、もう一方の座標（並べた）"""
        out, v0, L = [], float(v0), s.mono[d]
        for k, (j, a, b, va, vb) in enumerate(L):
            o = s.co[j][1 - d]
            if v0 == va and va != vb:
                if (L[k - 1][3] - v0)*(vb - v0) < 0:
                    out.append(float(P_.polyval(a, o)))
            elif (va < v0 < vb) or (vb < v0 < va):
                out.append(float(P_.polyval(bisect(s.co[j][d], a, b, v0), o)))
        return np.sort(np.array(out))

    def ycross_in(s, xa, xb):
        e = s.ext[0]
        t = np.array([.5, .4142, .5858, .3178, .6822, .2361, .7639])
        dist = [np.abs(e - (xa + (xb - xa)*q)).min() for q in t]
        ok = [q for q, k in zip(t, dist) if k > 1e-3*(xb - xa)]
        return s.cross(0, xa + (xb - xa)*(ok[0] if ok else t[int(np.argmax(dist))]))

    def grid_cuts(s):
        """cut.py の crossings（節点の一覧の作り直し用）"""
        N, out = s.N, []
        for j in range(s.Nc):
            for d in (0, 1):
                comp = s.polys[j].real if d == 0 else s.polys[j].imag
                dr = np.roots(np.polyder(comp[::-1]))
                ex = sorted(r.real for r in dr if abs(r.imag) < 1e-7 and 0 < r.real < 1)
                pts = [0.0] + ex + [1.0]
                for a, b in zip(pts[:-1], pts[1:]):
                    va, vb = np.polyval(comp[::-1], a), np.polyval(comp[::-1], b)
                    lo, hi = min(va, vb), max(va, vb)
                    for k in range(int(math.floor(lo*N)) - 1, int(math.ceil(hi*N)) + 2):
                        g = k/N
                        if lo < g < hi and abs(g - va) > 1e-15 and abs(g - vb) > 1e-15:
                            out.append(j + bisect(s.co[j][d], a, b, g))
                        elif abs(g - va) <= 1e-15 and a == 0.0:
                            out.append(float(j))
        return np.array(sorted(out))

    def area(s):
        g, w = gauss(8)
        sig = (np.arange(s.Nc)[:, None] + g[None, :]).ravel()
        return 0.5*float(np.tile(w, s.Nc) @ np.imag(np.conj(s.z(sig))*s.z(sig, 1)))


def layout(cv):
    """y1 の番号：r2space.cell_points（PAD = 1）の相ごとのセル → 節点の一覧"""
    N, h = cv.N, 1.0/cv.N
    zc = cv.z(cv.grid_cuts() % cv.Nc)
    br = np.unique(np.concatenate([cv.grid_cuts(), np.arange(cv.Nc, dtype=float)]))
    br = np.append(br, br[0] + cv.Nc)
    mins = {}
    for a, b in zip(br[:-1], br[1:]):
        if b - a < 1e-15:
            continue
        zm = cv.z(np.array([(0.5*(a + b)) % cv.Nc]))[0]
        cell = (int(math.floor(zm.real*N)), int(math.floor(zm.imag*N)))
        zp = cv.z((a + (b - a)*np.linspace(0, 1, 21)) % cv.Nc, 1)
        m0 = mins.get(cell, (np.inf, np.inf))
        mins[cell] = (min(m0[0], np.abs(zp.real).min()), min(m0[1], np.abs(zp.imag).min()))
    cells = {"L": set(), "H": set()}
    col = {}
    for i in range(N):
        for k in range(N):
            if (i, k) in mins:
                continue
            if i not in col:
                col[i] = cv.ycross_in(i*h, (i + 1)*h)
            cells["L" if (col[i] < (k + 0.5)*h).sum() % 2 else "H"].add((i, k))
    g16, _ = gauss(16)
    ball = {0: np.concatenate([zc.real, cv.ext[0]]), 1: np.concatenate([zc.imag, cv.ext[1]])}
    for (i, k), (mx, my) in mins.items():
        horiz = mx < my
        d = 1 if horiz else 0
        o0, o1, i0, i1 = (k*h, (k + 1)*h, i*h, (i + 1)*h) if horiz else (i*h, (i + 1)*h, k*h, (k + 1)*h)
        pts = sorted(set([o0, o1] + [float(v) for v in ball[d] if o0 < v < o1]))
        found = set()
        for a, b in zip(pts[:-1], pts[1:]):
            if b - a < 1e-16 or len(found) == 2:
                continue
            for q in g16:
                cs = cv.cross(d, a + (b - a)*q)
                below = int((cs <= i0).sum())
                ib = [i0] + [v for v in cs if i0 < v < i1] + [i1]
                for t, (ia, ie) in enumerate(zip(ib[:-1], ib[1:])):
                    if ie - ia > 0:
                        found.add("L" if (below + t) % 2 else "H")
        for ph in found:
            cells[ph].add((i, k))
    lut, off, n0, nn = {}, {}, 0, {}
    for ph in ("L", "H"):
        act = set()
        for (ci, ck) in cells[ph]:
            for p in (-1, 0, 1):
                for q in (-1, 0, 1):
                    for a in range(6):
                        for b in range(6):
                            act.add(((ci + p + a - 2) % N, (ck + q + b - 2) % N))
        lut[ph] = -np.ones((N, N), int)
        for j, nd in enumerate(sorted(act)):
            lut[ph][nd] = j
        off[ph], nn[ph] = n0, len(act)
        n0 += len(act) + (2 if ph == "H" else 0)
    return dict(lut=lut, off=off, n=nn, ndof=n0)


class Field:
    """相ごと・セルごとの速度の多項式（局所座標 xi, eta の係数 [p, q]）"""

    def __init__(s, y, lay, N):
        s.y, s.lay, s.N, s.memo = y, lay, N, {}

    def cell(s, ph, i, k):
        key = (ph, i, k)
        if key not in s.memo:
            N, a = s.N, np.arange(6)
            j = s.lay["lut"][ph][np.ix_((i + a - 2) % N, (k + a - 2) % N)]
            if (j < 0).any():
                raise Invalid("セルの 36 節点に自由度が無い（%s %d %d）" % (ph, i, k))
            psi = s.y[s.lay["off"][ph] + j]
            c = 0.5*(psi.max() + psi.min())
            Q = F @ (psi - c) @ F.T
            U, V = np.zeros((6, 6)), np.zeros((6, 6))
            U[:, :5] = N*Q[:, 1:]*np.arange(1, 6)[None, :]
            V[:5, :] = -N*Q[1:, :]*np.arange(1, 6)[:, None]
            const = (float(s.y[-2]), float(s.y[-1])) if ph == "H" else (0.0, 0.0)
            U[0, 0] += const[0]
            V[0, 0] += const[1]
            s.memo[key] = (U, V, float(np.abs(psi - c).max()), const)
        return s.memo[key]

    def speed2(s, ph, i, k, x, y):
        U, V = s.cell(ph, i, k)[:2]
        x, y = np.broadcast_arrays(x, y)
        xi, et = x*s.N - i, y*s.N - k
        return P_.polyval2d(xi, et, U)**2 + P_.polyval2d(xi, et, V)**2

    def sup(s, ph, i, k):
        U, V, mx, const = s.cell(ph, i, k)
        a = math.sqrt(2)*s.N*(37/32)*mx + math.hypot(*const)
        b = float(np.sqrt((BERN5 @ U @ BERN5.T)**2 + (BERN5 @ V @ BERN5.T)**2).max())
        return a, min(a, b), b


class Invalid(Exception):
    pass


# ---------------- 歩の点（r3g.points の手順、ずらしなし） ----------------
def step_cuts(cv):
    N, h = cv.N, 1.0/cv.N
    g = np.unique(np.concatenate([(np.arange(N)*h) % 1.0]))
    g = g[g > 1e-13]
    xb = np.r_[0.0, g[g < 1 - 1e-13], 1.0]
    sg = [float(j) for j in range(cv.Nc)]
    for d in (0, 1):
        for j, a, b, va, vb in cv.mono[d]:
            lo, hi = min(va, vb), max(va, vb)
            sg += [j + bisect(cv.co[j][d], a, b, v) for v in xb[(xb > lo) & (xb < hi)]]
    raw = np.sort(np.array(sg))
    u = raw[np.r_[True, np.diff(raw) > 1e-14]]
    zr = cv.z(raw)
    mins = {}
    for a, b in zip(u, np.r_[u[1:], u[0] + cv.Nc]):
        t = (a + (b - a)*np.linspace(0, 1, 9)) % cv.Nc
        z, p = cv.z(t), cv.z(t, 1)
        key = (int(np.searchsorted(xb, z[4].real) - 1), int(np.searchsorted(xb, z[4].imag) - 1))
        m = mins.get(key, (np.inf, np.inf))
        mins[key] = (min(m[0], np.abs(p.real).min()), min(m[1], np.abs(p.imag).min()))
    zu = cv.z(u)
    ob = {0: np.r_[zu.real, cv.ext[0]], 1: np.r_[zu.imag, cv.ext[1]]}
    obraw = {0: np.r_[zr.real, cv.ext[0]], 1: np.r_[zr.imag, cv.ext[1]]}
    return dict(cut={k: bool(mx < my) for k, (mx, my) in mins.items()}, ob=ob, obraw=obraw)


def cell_box(cell, horiz, h):
    """(外側の座標の番号, o0, o1, i0, i1)"""
    i, k = cell
    return (1, k*h, (k + 1)*h, i*h, (i + 1)*h) if horiz else (0, i*h, (i + 1)*h, k*h, (k + 1)*h)


def breaks(cuts, d, o0, o1, drop=None):
    ob = cuts["ob"][d]
    inner = ob[(ob > o0) & (ob < o1)]
    if drop is not None:
        inner = inner[np.abs(inner - drop) > 1e-12]
    br = np.unique(np.r_[o0, inner, o1])
    return [(float(a), float(b)) for a, b in zip(br[:-1], br[1:]) if b - a >= 1e-15]


def energy_points(cv, fld, cuts, rho, U=(0.0, 0.0)):
    """E+ = 1/2 sum rho w |u|^2（切れていないセル 12x12、切れたセル 24x24）。面積も返す。"""
    N, h = cv.N, 1.0/cv.N
    g12, w12 = gauss(12)
    g24, w24 = gauss(24)
    e, area, col = 0.0, {"L": 0.0, "H": 0.0}, {}
    for i in range(N):
        for k in range(N):
            if (i, k) in cuts["cut"]:
                continue
            if i not in col:
                col[i] = cv.ycross_in(i*h, (i + 1)*h)
            ph = "L" if (col[i] < (k + 0.5)*h).sum() % 2 else "H"
            W = h*h*np.outer(w12, w12)
            f = fld.speed2(ph, i, k, (i + g12[:, None])*h, (k + g12[None, :])*h)
            e += 0.5*rho[ph]*float((W*f).sum())
            area[ph] += h*h
    for cell, horiz in cuts["cut"].items():
        d, o0, o1, i0, i1 = cell_box(cell, horiz, h)
        for a, b in breaks(cuts, d, o0, o1):
            for q, ww in zip(g24, w24):
                o = a + (b - a)*q
                cs = cv.cross(d, o)
                below = int((cs <= i0).sum())
                ib = [i0] + [float(v) for v in cs if i0 < v < i1] + [i1]
                for t, (ia, ie) in enumerate(zip(ib[:-1], ib[1:])):
                    if ie <= ia:
                        continue
                    ph = "L" if (below + t) % 2 else "H"
                    inn = ia + (ie - ia)*g24
                    wt = ww*(b - a)*(ie - ia)*w24
                    xy = (inn, o) if horiz else (o, inn)
                    e += 0.5*rho[ph]*float(wt @ fld.speed2(ph, *cell, *xy))
                    area[ph] += float(wt.sum())
    return e, area


# ---------------- 限り（表の 3 節） ----------------
def bern_tables(n, memo={}):
    if n not in memo:
        C = np.array([[math.comb(p, q) for p in range(n)] for q in range(n)], float)
        E = np.array([[max(p - q, 0) for p in range(n)] for q in range(n)])
        B = np.array([[math.comb(i, q)/math.comb(n - 1, q) if q <= i else 0.0 for q in range(n)] for i in range(n)])
        memo[n] = (C, E, B)
    return memo[n]


def bern(c, a, w):
    """多項式 c（昇べき）の、区間 [a[s], a[s]+w] の Bernstein の係数（形 [区間, 係数]）"""
    n = len(c)
    C, E, B = bern_tables(n)
    t = ((C*a[:, None, None]**E) @ c)*w**np.arange(n)
    return t @ B.T


def fit(c, n):
    """長さを名目の次数 + 1 にそろえる"""
    out = np.zeros(n)
    out[:min(n, len(c))] = c[:n]
    return out


def M_bounds(p, r, lo, hi):
    """M_2, M_3, M_4（16 等分、係数の余裕 1e-11 A）"""
    D, Da = P_.polyder(p), np.abs(P_.polyder(p))
    N, A = P_.polyder(r), np.abs(P_.polyder(r))
    Ns = {}
    for k in (1, 2, 3):
        t1 = P_.polymul(P_.polyder(N), D)
        t2 = (2*k - 1)*P_.polymul(N, P_.polyder(D))
        a1 = P_.polymul(P_.polyder(A), Da)
        a2 = (2*k - 1)*P_.polymul(A, P_.polyder(Da))
        N, A = P_.polysub(t1, t2), P_.polyadd(a1, a2)
        Ns[k + 1] = (fit(N, {1: 7, 2: 10, 3: 13}[k]), A)
    lo, hi = lo - 1e-10, hi + 1e-10
    w = (hi - lo)/16
    a = lo + np.arange(16)*w
    bd = bern(D, a, w)
    Q = np.abs(bd).min(axis=1) - 1e-11*bern(Da, np.abs(a), w).max(axis=1)
    ok = ((bd > 0).all(axis=1) | (bd < 0).all(axis=1)) & (Q > 0)
    if not ok.all():
        return {2: math.inf, 3: math.inf, 4: math.inf}
    M = {}
    for k in (2, 3, 4):
        N, A = Ns[k]
        U = np.abs(bern(N, a, w)).max(axis=1) + 1e-11*bern(A, np.abs(a), w).max(axis=1)
        M[k] = float((U/Q**(2*k - 1)).max())
    return M


def daen(p, r, xi0, mid, ell):
    """楕円の行の θ（補題 4。t と ϱ の全部の組の最小）。満たす組が無ければ inf"""
    dp = [abs(float(P_.polyval(xi0, P_.polyder(p, k)))) for k in range(1, 6)]
    dr = [abs(float(P_.polyval(xi0, P_.polyder(r, k)))) for k in range(1, 6)]
    m0 = dp[0]
    if not m0 > 0:
        return math.inf
    eta = sum(dp[k - 1]*TS**(k - 1)/math.factorial(k - 1) for k in range(2, 6))/m0
    rs = sum(dr[k - 1]*TS**(k - 1)/math.factorial(k - 1) for k in range(1, 6))
    off = abs(float(P_.polyval(xi0, p)) - mid)
    best = math.inf
    for t, e, q in zip(TS, eta, rs):
        if not e < 1:
            continue
        s = max(1.0, q/((1 - e)*m0))
        ok = RHOS[(1 - e)*m0*t >= (RHOS + 1/RHOS)*ell/4 + off]
        if not len(ok):
            continue
        u = 2 + s*(ok - 1/ok)
        r2 = (u + np.sqrt(u*u - 4))/2
        with np.errstate(over="ignore"):
            v = 8*ok**-40.0*r2**11/(1 - 1/ok)
        best = min(best, float(v.min()))
    return best


def rows_beta(M, th_daen, ell, h):
    """4 行の (β, E)。ell = h と置くと θ の行になる"""
    out = {}
    for name, val, E in (("m1", ell**3*M[2]/(4*h*h), 0.0),
                         ("m2", ell**4*M[3]/(96*h*h), ell**3*M[3]/192),
                         ("m3", ell**5*M[4]/(1536*h*h), ell**4*M[4]/3072),
                         ("daen", (ell/h)*th_daen, 0.0)):
        out[name] = (val, E) if E <= h/10 else (math.inf, E)
    return out


T5 = lambda x: 16*x**5 - 20*x**3 + 5*x


# ---------------- じかの読み（表の 4 節） ----------------
def cell_read(cv, fld, cuts, rho, cell, horiz, n_exact=50, drop=None, kagiri=True, keep=False):
    N, h = cv.N, 1.0/cv.N
    d, o0, o1, i0, i1 = cell_box(cell, horiz, h)
    g6, w6 = gauss(6)
    g24, w24 = gauss(24)
    ge, we = gauss(n_exact)

    def Gfun(ph, o, v):
        inn = i0 + (v - i0)[:, None]*g6[None, :]
        oo = o[:, None]
        xy = (inn, oo) if horiz else (oo, inn)
        return (v - i0)*(fld.speed2(ph, *cell, *xy) @ w6)

    delta, J, sumbeta = 0.0, 0, 0.0
    theta = {k: 0.0 for k in ROWS}
    Eth = {k: 0.0 for k in ROWS}
    used, Emax, detail = {k: 0 for k in ROWS}, 0.0, []
    for a, b in breaks(cuts, d, o0, o1, drop):
        om, ell = 0.5*(a + b), b - a
        span = []
        for j, x0, x1, va, vb in cv.mono[d]:
            if min(va, vb) < om < max(va, vb):
                p, r = np.array(cv.co[j][d]), np.array(cv.co[j][1 - d])
                xm = bisect(cv.co[j][d], x0, x1, om)
                span.append((float(P_.polyval(xm, r)), j, x0, x1, xm, p, r))
        span.sort(key=lambda s: s[0])
        o = a + ell*g24
        ends = np.r_[a, o, b]
        vals = []
        nb, beta_I = 0, 0.0
        for t, (mid, j, x0, x1, xm, p, r) in enumerate(span):
            xe = bisect_vec(p, x0, x1, ends)
            v = P_.polyval(xe, r)
            vals.append(v)
            inside = i0 - 1e-12 <= mid <= i1 + 1e-12
            nb += inside
            # セルの外の枝は clip で一定になり R = 0。drop（試し）の時だけ、中点が外の枝も数える
            if inside or (drop is not None and ((v > i0) & (v < i1)).any()):
                lo, hi = sorted((float(xe[0]), float(xe[-1])))
                xi = lo + (hi - lo)*ge
                dp = np.abs(P_.polyval(xi, P_.polyder(p)))
                sign_L = 1.0 if t % 2 else -1.0
                clipv = np.clip(v[1:-1], i0, i1)
                xo, xr = P_.polyval(xi, p), np.clip(P_.polyval(xi, r), i0, i1)
                for ph, sg in (("L", sign_L), ("H", -sign_L)):
                    R = ell*float(w24 @ Gfun(ph, o, clipv)) - (hi - lo)*float(we @ (Gfun(ph, xo, xr)*dp))
                    delta += 0.5*rho[ph]*sg*R
            if inside and kagiri:
                lo, hi = sorted((float(xe[0]), float(xe[-1])))
                M = M_bounds(p, r, lo, hi)
                thd = daen(p, r, xm, om, ell)
                rows = rows_beta(M, thd, ell, h)
                name = min(ROWS, key=lambda n: rows[n][0])
                if math.isfinite(rows[name][0]):
                    used[name] += 1
                    Emax = max(Emax, rows[name][1])
                beta_I += rows[name][0]
                for n, (val, E) in rows_beta(M, thd, h, h).items():
                    theta[n] = max(theta[n], val)
                    Eth[n] = max(Eth[n], E)
                if keep:
                    detail.append(dict(a=a, b=b, ell=ell, lo=lo, hi=hi, p=p, r=r, j=j, M=M, rows=rows))
        # 【前 1】：枝の内側の座標の順
        if vals:
            V = np.array(vals)
            step = np.diff(V, axis=0)
            # 両端は、2 本の枝が極値で出会う所で根が 1e-8 ほどずれるので、許しを 1e-7 にする
            if drop is None and ((step[:, 1:-1] < -1e-12).any() or (step[:, [0, -1]] < -1e-7).any()):
                raise Invalid("I の上で枝の順が替わる（曲線が単純でない） %s" % (cell,))
        J = max(J, nb)
        sumbeta += min(ell/h, beta_I)

    ob = cuts["obraw"][d]
    n_T = int(((ob >= o0 - 1e-12) & (ob <= o1 + 1e-12)).sum()) + 2
    sup = {ph: fld.sup(ph, *cell) for ph in ("L", "H")}
    S = {n: 0.5*sum(rho[ph]*h*h*sup[ph][m]**2 for ph in sup) for n, m in (("a", 0), ("min", 1), ("i", 2))}
    widen = T5(1 + 2*Emax/h)**2 if Emax > 0 else 1.0
    name = min(ROWS, key=lambda n: theta[n])
    th = min(1.0, theta[name])
    Eco = Eth[name] if theta[name] < 1 else 0.0
    wco = max(widen, T5(1 + 2*Eco/h)**2 if Eco > 0 else 1.0)
    return dict(delta=delta, J=J, n=n_T, sumbeta=sumbeta, S=S["min"]*widen, S_nowiden=S["min"], S_a=S["a"], S_i=S["i"],
                arai=min(1.0, J*th)*S["min"]*wco, theta=th, used=used, detail=detail)


def read_state(c, y, N, rho, bump=None, n_exact=50, force_dir=None, drop=None, kagiri=True, keep=False):
    """1 つの状態の D。bump：{セル: δ に足す数}（試しだけ）。force_dir・drop：試しだけ。"""
    cv = Curve(np.asarray(c, complex), N)
    lay = layout(cv)
    y = np.asarray(y, float)
    if y.ndim != 1 or len(y) != lay["ndof"]:
        raise Invalid("y1 の長さ %s が、節点の一覧の数 %d と合わない" % (y.shape, lay["ndof"]))
    if not (np.isfinite(y).all() and np.isfinite(cv.c).all()):
        raise Invalid("状態に有限でない数")
    xs = np.concatenate([cv.ext[0], cv.ext[1]])
    if not (xs.min() > 0 and xs.max() < 1):
        raise Invalid("曲線が箱の外")
    fld = Field(y, lay, N)
    cuts = step_cuts(cv)
    if force_dir:
        cuts["cut"].update(force_dir)
    cells = {}
    for cell, horiz in sorted(cuts["cut"].items()):
        for ph in ("L", "H"):
            fld.cell(ph, *cell)
        q = cell_read(cv, fld, cuts, rho, cell, horiz, n_exact, drop[1] if drop and drop[0] == cell else None, kagiri, keep)
        if kagiri and drop is None and not abs(q["delta"]) <= q["S"]*q["sumbeta"] + 1e-10*q["J"]*q["S_a"]:
            raise Invalid("照らし |δ_T| ≤ S_T Σβ に反する %s" % (cell,))
        cells[cell] = q
    g64 = np.linspace(0, 1, 65)
    speed = max(float(np.abs(P_.polyval(g64, P_.polyder(p))).max()) for p in cv.polys)
    e0 = 1e-14*max(1.0, speed)
    eps_sute = sum(7*q["n"]*e0*q["S"]*N for q in cells.values())
    eps_maru = 1e-10*sum(q["J"]*q["S_a"] for q in cells.values())
    for cell, v in (bump or {}).items():
        q = cells[cell]
        q["delta"] += math.copysign(v, q["delta"])
    absd = sum(abs(q["delta"]) for q in cells.values())
    out = dict(D=1.01*(absd + eps_sute + eps_maru), sum_delta=sum(q["delta"] for q in cells.values()),
               eps_sute=eps_sute, eps_maru=eps_maru, cells=cells, cv=cv, fld=fld, cuts=cuts,
               sumS=sum(q["S"] for q in cells.values()),
               sumS_beta1=sum(q["S"] for q in cells.values() if q["sumbeta"] >= 1 - 1e-12),
               maxJ=max(q["J"] for q in cells.values()), maxn=max(q["n"] for q in cells.values()),
               used={k: sum(q["used"][k] for q in cells.values()) for k in ROWS})
    if kagiri:
        out["D_hoso"] = sum(q["S"]*q["sumbeta"] for q in cells.values()) + eps_sute
        out["D_arai"] = sum(q["arai"] for q in cells.values()) + eps_sute
    for k in ("D", "sum_delta", "sumS"):
        if not math.isfinite(out[k]):
            raise Invalid("有限でない数（%s）" % k)
    return out


# ---------------- 外からの照らし（Green）。I・向き・極値の手順を呼ばない ----------------
def green_H(cv, fld, rho):
    N, h = cv.N, 1.0/cv.N
    lines = np.arange(1, N)*h

    def roots01(q, val):
        c = np.array(q, float)
        c[0] -= val
        big = np.flatnonzero(np.abs(c) > 1e-14*np.abs(c).max())    # 直線の区間の、丸めだけの高い次数を落とす
        if not len(big):
            return []
        c = c[:big[-1] + 1]
        out = []
        dc = P_.polyder(c)
        for r in np.roots(c[::-1]):
            if abs(r.imag) > 1e-7:
                continue
            t = float(r.real)
            for _ in range(3):
                s = float(P_.polyval(t, dc))
                if s == 0:
                    break
                step = float(P_.polyval(t, c))/s
                if abs(step) > 1e-6:
                    break
                t -= step
            if -1e-13 <= t <= 1 + 1e-13:
                out.append(min(1.0, max(0.0, t)))
        return out

    pieces = {}
    for j in range(cv.Nc):
        pts = [0.0, 1.0]
        for d in (0, 1):
            q = np.array(cv.co[j][d])
            reach = np.abs(q[1:]).sum() + 1e-12
            for v in lines[(lines > q[0] - reach) & (lines < q[0] + reach)]:
                pts += roots01(q, v)
        pts = sorted(pts)
        for a, b in zip(pts[:-1], pts[1:]):
            if b - a < 1e-14:
                continue
            x, y = (float(P_.polyval(0.5*(a + b), np.array(cv.co[j][d]))) for d in (0, 1))
            pieces.setdefault((int(math.floor(x*N)), int(math.floor(y*N))), []).append((j, a, b))

    def ycrossings(x):
        out = []
        for j in range(cv.Nc):
            out += [float(P_.polyval(t, np.array(cv.co[j][1]))) for t in roots01(cv.co[j][0], x) if t < 1 - 1e-13]
        return out

    def xcrossings(y):
        out = []
        for j in range(cv.Nc):
            out += [float(P_.polyval(t, np.array(cv.co[j][0]))) for t in roots01(cv.co[j][1], y) if t < 1 - 1e-13]
        return out

    g50, w50 = gauss(50)
    g6, w6 = gauss(6)
    g12, w12 = gauss(12)
    orient = 1.0 if cv.area() > 0 else -1.0
    H = 0.0
    for i in range(N):
        column = ycrossings((i + 0.5137)*h)
        for k in range(N):
            if (i, k) in pieces:
                continue
            below = sum(v < (k + 0.5)*h for v in column)
            ph = "L" if below % 2 else "H"
            f = fld.speed2(ph, i, k, (i + g12[:, None])*h, (k + g12[None, :])*h)
            H += 0.5*rho[ph]*h*h*float(w12 @ f @ w12)
    for (i, k), lst in pieces.items():
        x0, x1, y0, y1 = i*h, (i + 1)*h, k*h, (k + 1)*h
        top = sorted([x0, x1] + [v for v in xcrossings(y1) if x0 < v < x1])
        for ph in ("L", "H"):
            tot, sg = 0.0, (-orient if ph == "L" else orient)
            for j, a, b in lst:
                t = a + (b - a)*g50
                p, r = np.array(cv.co[j][0]), np.array(cv.co[j][1])
                x, y = P_.polyval(t, p), P_.polyval(t, r)
                inn = y0 + (y - y0)[:, None]*g6[None, :]
                Fv = (y - y0)*(fld.speed2(ph, i, k, x[:, None], inn) @ w6)
                tot += sg*(b - a)*float(w50 @ (Fv*P_.polyval(t, P_.polyder(p))))
            for a, b in zip(top[:-1], top[1:]):
                if b - a < 1e-14:
                    continue
                below = sum(v < y1 for v in ycrossings(a + 0.4871*(b - a)))
                if ("L" if below % 2 else "H") != ph:
                    continue
                x = a + (b - a)*g6
                inn = y0 + h*g6[None, :]
                Fv = h*(fld.speed2(ph, i, k, x[:, None], inn) @ w6)
                tot += (b - a)*float(w6 @ Fv)
            H += 0.5*rho[ph]*tot
    return H


def green_check(q, rho, V):
    E, area = energy_points(q["cv"], q["fld"], q["cuts"], rho)
    H = green_H(q["cv"], q["fld"], rho)
    res = abs((E - H) - q["sum_delta"])
    tol = q["eps_sute"] + q["eps_maru"] + 1e-10*V
    return dict(E=E, H=H, res=res, tol=tol, ok=bool(res <= tol), area=area)


def L_disc(cv):
    """離散の長さ（t4.Op：半区間ごとの Gauss 25 点）。走りの値は記録の kn.L0 を使う。これは照らしに並べるだけ"""
    g, w = gauss(25)
    sig = (np.arange(2*cv.Nc)[:, None]/2 + g[None, :]/2).ravel()
    return float(np.tile(w/2, 2*cv.Nc) @ np.abs(cv.z(sig, 1)))


def judge(D0, Dk, V):
    return "差は線の内" if D0 + Dk <= V*SEN else "言えない"


def load_log(run):
    head, recs, done, died = None, [], None, False
    with open(os.path.join(run, "log")) as fh:
        for line in fh:
            q = json.loads(line)
            head = q.get("head", head)
            if "rec" in q:
                if q["rec"]["k"] != len(recs):
                    raise Invalid("記録の歩が抜けている")
                recs.append(q["rec"])
            if "done" in q:
                done = q
            died = died or "died" in q
    return head, recs, done, died


def read_run(run, hyou, daihon, bump=None, green=True, progress=False):
    """bump：{歩: {セル: 数}}（試しだけ）"""
    if not os.path.exists(os.path.join(run, "log")):
        return dict(status="流していない")
    try:
        head, recs, done, died = load_log(run)
        if died or done is None:
            return dict(status="止まった")
        N, M = int(head["N"]), int(head["M"])
        rho = dict(L=float(head["rL"]), H=float(head["rH"]))
        if head["ten"] != NTEN:
            raise Invalid("頭の ten が 256 でない")
        if head["hyou"] != hyou:
            raise Invalid("頭の hyou が合わない")
        bad = [f for f, h in daihon.items() if head["sha256"].get(f) != h]
        if not daihon or bad:
            raise Invalid("台本の sha256 が合わない：%s" % (bad or "一覧が空"))
        if len(recs) != M + 1:
            raise Invalid("記録の歩の数が M + 1 でない")
        if any(r["bad_w"] != 0 for r in recs[1:]):
            raise Invalid("bad_w が 0 でない")
        missing = [k for k in range(M + 1) if not os.path.exists("%s/s_%03d.npz" % (run, k))]
        if missing:
            raise Invalid("状態が欠けている：歩 %s" % missing[:5])
        V, E0, L0, steps, grn = None, None, None, [], {}
        for k in range(M + 1):
            try:
                with np.load("%s/s_%03d.npz" % (run, k), allow_pickle=False) as z:
                    c, y = z["c1"], z["y1"]
            except Exception as e:
                raise Invalid("状態が読めない：歩 %d（%s）" % (k, type(e).__name__))
            q = read_state(c, y, N, rho, bump=(bump or {}).get(k))
            if k == 0:
                E0, _ = energy_points(q["cv"], q["fld"], q["cuts"], rho)
                L0 = float(recs[1]["kn"]["L0"])
                A = float(recs[0]["area"])
                V = E0 + float(head["SGM"])*(L0 - 2*math.sqrt(math.pi*A))
                if not (math.isfinite(V) and V > 0):
                    raise Invalid("V が正の有限の数でない")
                if not abs(E0 - recs[1]["E_step"]["before"]) <= 1e-9*V:
                    raise Invalid("E+_0 が歩 1 の E_step.before と合わない")
            if k in (0, M):
                if k == M:
                    EM, _ = energy_points(q["cv"], q["fld"], q["cuts"], rho)
                    if not abs(EM - done["E_next"][0]) <= 1e-9*V:
                        raise Invalid("E+_M が E_next と合わない")
                if green:
                    g = green_check(q, rho, V)
                    g.pop("area")
                    grn[k] = g
                    if not g["ok"]:
                        raise Invalid("外からの照らし（Green）に反する：歩 %d" % k)
            steps.append(dict(k=k, D=q["D"] / V, D_hoso=q["D_hoso"]/V, D_arai=q["D_arai"]/V, sumS=q["sumS"]/V,
                              sumS_beta1=q["sumS_beta1"]/V, maxJ=q["maxJ"], maxn=q["maxn"], used=q["used"],
                              eps_maru=q["eps_maru"]/V, D_raw=q["D"]))
            if progress:
                print("step %d/%d" % (k, M), file=sys.stderr, flush=True)
    except Invalid as e:
        return dict(status="INVALID", why=str(e))
    except Exception as e:
        return dict(status="INVALID", why="読めない・台本の外れ：%s: %s" % (type(e).__name__, str(e)[:200]))
    D0, DM = steps[0]["D_raw"], steps[M]["D_raw"]
    top = max(steps, key=lambda s: s["D_raw"])
    return dict(status="読めた", name=head.get("name"), N=N, M=M, jigo=(N == 24), V=V, E0=E0, L0=L0,
                L0_own25=L_disc(Curve(np.load("%s/s_000.npz" % run)["c1"], N)),
                word_end=judge(D0, DM, V), word_all=judge(D0, top["D_raw"], V), k_max=top["k"],
                D0_V=steps[0]["D"], DM_V=steps[M]["D"], maxD_V=top["D"],
                kagiri={n: dict(D0_V=steps[0][n], DM_V=steps[M][n], maxD_V=max(s[n] for s in steps)) for n in ("D_hoso", "D_arai")},
                sumS_V=dict(D0=steps[0]["sumS"], DM=steps[M]["sumS"], max=max(s["sumS"] for s in steps)),
                sumS_beta1_V=max(s["sumS_beta1"] for s in steps), maxJ=max(s["maxJ"] for s in steps),
                maxn=max(s["maxn"] for s in steps), used={k: sum(s["used"][k] for s in steps) for k in ROWS},
                green=grn, steps=steps,
                note="診断。M4 と項目 11 の合格の支えに数えない。倍精度で計った差に丸めの見積もりの余裕を足した数で、証明した上界ではない。"
                     "元の #986 の通しと最終は未。" + ("事後。" if N == 24 else ""))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--hyou", required=True)
    ap.add_argument("--daihon", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    with open(a.daihon) as fh:
        daihon = json.load(fh)
    res = read_run(a.run, a.hyou, daihon, progress=True)
    with open(a.out, "w") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=float)
    print(res["status"], res.get("why", ""), res.get("word_end", ""), res.get("word_all", ""))
    return 0 if res["status"] == "読めた" else 2


if __name__ == "__main__":
    sys.exit(main())
