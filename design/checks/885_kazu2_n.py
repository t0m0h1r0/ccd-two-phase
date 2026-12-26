"""(N) の 2 本目：界面の点の間隔の条件を、丸めまで含めて箱で覆う（式は 885_kazu2.md の 1 節）。

丸めの扱い
 - 三角関数・打ち消しの在る式は、mpmath の区間演算 iv（外向きの丸め）で 1 変数の表にする。
 - 表の後は「0 以上の数の足し・掛け・割り・根」だけ。1 回の相対誤差は 2^-53 以下なので、
   続けて 10^6 回までなら真の値は (1+1e-9) 倍の内。PAD で上へ押す。numpy は四則・根・最大だけに使う。
 - 箱の端は床・天井の側へ EPS だけ広げる（引き算で出る端の丸めを覆う）。
使い方： python 885_kazu2_n.py [--known] [--fine F] [--out FILE]
"""
import sys, json, os, time
from math import comb, factorial, pi, floor, ceil, sqrt
from fractions import Fraction as F
import numpy as np
from mpmath import iv, mp
iv.prec = 60
PAD = 1 + 1e-9
EPS = 1e-9
DBG = False
LINE_T, LINE_I = 0.55, 0.10          # 値の前に固定した線
Q = [F(162863, 75600), F(-70799, 100800), F(34847, 252000), F(-19727, 1512000)]


def I(x):
    return iv.mpf(x.numerator) / x.denominator if isinstance(x, F) else iv.mpf(x)


class J:
    """2 階までの jet（区間）"""
    def __init__(s, v, d=0, e=0):
        s.v, s.d, s.e = v, iv.mpf(d), iv.mpf(e)

    def __add__(s, o):
        o = o if isinstance(o, J) else J(I(o))
        return J(s.v + o.v, s.d + o.d, s.e + o.e)
    __radd__ = __add__

    def __mul__(s, o):
        if not isinstance(o, J):
            o = I(o) if not hasattr(o, 'a') else o
            return J(s.v * o, s.d * o, s.e * o)
        return J(s.v * o.v, s.d * o.v + s.v * o.d, s.e * o.v + 2 * s.d * o.d + s.v * o.e)
    __rmul__ = __mul__

    def p(s, n):
        r = s
        for _ in range(n - 1):
            r = r * s
        return r

    def inv(s):
        i = 1 / s.v
        return J(i, -s.d * i * i, 2 * s.d * s.d * i ** 3 - s.e * i * i)


def jsin(z, k):   # sin(kz), cos(kz)
    k = I(k); S, C = iv.sin(k * z), iv.cos(k * z)
    return J(S, k * C, -k * k * S), J(C, -k * S, -k * k * C)


def fun(z):
    """z（区間）での q^, phi^, q^phi^-1, 64 sin^6(z/2), 192 sin^5 cos の jet"""
    qj = J(I(Q[0]))
    for k in (1, 2, 3):
        qj = qj + jsin(z, k)[1] * (2 * Q[k])
    S, C = jsin(z, F(1, 2))
    zj = J(z, 1, 0)
    if z.b <= 1.01:
        u = (zj * F(1, 2)).p(2); t = J(iv.mpf(1)); sc = J(iv.mpf(1))
        for k in range(1, 11):
            t = t * u; sc = sc + t * F((-1) ** k, factorial(2 * k + 1))
        R = iv.mpf([-1e-18, 1e-18])  # |z|<=1.01：k>=11 の項とその 2 階までの微分の和 < 1e-18
        sc = sc + J(R, R, R)
    else:
        sc = S * (zj * F(1, 2)).inv()
    ph = sc.p(6) * (J(iv.mpf(1)) + zj * zj * F(-1, 60))
    s5 = S.p(5)
    return qj, ph, qj * ph + F(-1), s5 * S * 64, s5 * C * 192


def mag(x):
    return float(max(abs(mp.mpf(x.a)), abs(mp.mpf(x.b)))) * (1 + 1e-15)


class Table:
    """セル [i/H,(i+1)/H] ごとの |f| の上界と、範囲の最大"""
    def __init__(s, arr, H, per=False):
        s.per = per; s.H, s.n = H, len(arr); s.l = [np.asarray(arr)]
        k = 1
        while 2 * k <= s.n:
            a = s.l[-1]; s.l.append(np.maximum(a[:-k], a[k:])); k *= 2

    def __call__(s, lo, hi):
        if s.per:                                          # 周期 2 pi：[0, 2 pi) から始まる範囲へずらす
            sh = 2 * pi * np.floor(lo / (2 * pi)); lo = np.maximum(lo - sh, 0); hi = np.minimum(hi - sh, lo + 2 * pi)
        i = np.floor((np.maximum(lo, 0) - EPS) * s.H).astype(int).clip(0)
        j = np.floor((hi + EPS) * s.H).astype(int)
        if j.max() >= s.n:
            raise ValueError('table range %g' % hi.max())
        k = np.frexp((j - i + 1).astype(float))[1] - 1
        out = np.zeros(i.shape)
        for q in np.unique(k):
            m = k == q; a = s.l[q]
            out[m] = np.maximum(a[i[m]], a[j[m] - 2 ** int(q) + 1])
        return out


def tables(H):
    """q^・sin の分は周期 2 pi（表は 4 pi まで）、phi^ は 24 まで、q^phi^-1 は 4.3 まで"""
    Z = dict(q0=12.7, q1=12.7, s6=12.7, s5=12.7, p0=24, p1=24, h0=4.3, h1=4.3)
    n = int(24 * H); T = {k: np.zeros(int(v * H)) for k, v in Z.items()}
    w = iv.mpf(1) / (2 * H)
    for i in range(n):
        cell = iv.mpf([i, i + 1]) / H; c = fun(cell); m = fun(iv.mpf(2 * i + 1) / (2 * H))
        for f, a, b in zip((0, 1, 2, 3, 4), ('q0', 'p0', 'h0', 's6', 's5'), ('q1', 'p1', 'h1', None, None)):
            if i >= len(T[a]):
                continue
            T[a][i] = mag(iv.mpf(mag(m[f].v)) + w * mag(c[f].d))
            if b:
                T[b][i] = mag(iv.mpf(mag(m[f].d)) + w * mag(c[f].e))
    return {k: Table(v, H, k[0] in 'qs') for k, v in T.items()}


def basis_tables(H):
    """|phi~|, |phi~'| の表 on [0,3]。phi~ = B5 + (B3 の 2 階差分)/60 を区分 5 次の有理数の係数で"""
    def pw(n, sh, k):         # B_n(x-sh) の、区間 [k,k+1] での係数（x の冪）
        c = [F(0)] * 6
        for i in range(n + 2):
            t0 = F(i) - F(n + 1, 2) + sh
            if t0 <= k:
                for e in range(n + 1):
                    c[e] += F((-1) ** i * comb(n + 1, i) * comb(n, e), factorial(n)) * (-t0) ** (n - e)
        return c
    a0, a1 = [], []
    for k in range(3):
        c = [x + (y + z - 2 * u) / 60 for x, y, z, u in zip(pw(5, 0, k), pw(3, -1, k), pw(3, 1, k), pw(3, 0, k))]
        ev = lambda c, x: sum((I(v) * x ** e for e, v in enumerate(c)), iv.mpf(0))
        d = [e * c[e] for e in range(1, 6)]; dd = [e * d[e] for e in range(1, 5)]
        w = iv.mpf(1) / (2 * H)
        for i in range(H):
            cell = k + iv.mpf([i, i + 1]) / H; m = k + iv.mpf(2 * i + 1) / (2 * H)
            a0.append(mag(iv.mpf(mag(ev(c, m))) + w * mag(ev(d, cell))))
            a1.append(mag(iv.mpf(mag(ev(d, m))) + w * mag(ev(dd, cell))))
    z = [0.0] * (12 * H)
    return Table(a0 + z, H), Table(a1 + z, H)


# ---- 区間（下・上の numpy の組）。端は EPS で広げる ----
def absrange(lo, hi):
    l = np.where((lo <= 0) & (hi >= 0), 0, np.minimum(abs(lo), abs(hi)))
    return l, np.maximum(abs(lo), abs(hi))


def mul(a, b):
    p = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return np.minimum.reduce(p) - EPS, np.maximum.reduce(p) + EPS


def trig(t0, t1):  # [0, pi/4] の内で単調
    c = iv.cos(iv.mpf([t0, t1])); s = iv.sin(iv.mpf([t0, t1]))
    return (float(c.a) - 1e-15, min(1., float(c.b) + 1e-15)), (max(0., float(s.a) - 1e-15), float(s.b) + 1e-15)


class Spec:
    """組 kappa の箱と、重み w_l の上界（l = -LM..LM-1）"""
    def __init__(s, nk, LM):
        e = np.concatenate([np.linspace(0, 2.4, nk // 2 + 1), np.linspace(2.4, 2.98, nk // 3 + 1)[1:], np.linspace(2.98, pi, nk // 6 + 1)[1:]]); e[-1] = pi + 1e-12
        s.k = (e[:-1], e[1:]); s.ell = np.arange(-LM, LM); s.LM = LM
        k0, k1 = s.k[0][:, None], s.k[1][:, None]
        lo, hi = absrange(k0 + 2 * pi * s.ell - EPS, k1 + 2 * pi * s.ell + EPS)
        s.abs = (lo, hi); s.w = {}
        for nm, p in (('a', 5), ('b', 6)):
            lo_ = np.where(s.ell == 0, 1, lo)
            rho = (k1 / lo_) ** p * np.maximum(abs(1 - lo ** 2 / 60), abs(1 - hi ** 2 / 60)) / (1 - k1 ** 2 / 60)
            j = list(s.ell).index(-1)                      # l=-1 の比の下界（kappa について単調に増える）
            rl = ((k0[:, 0] / hi[:, j]) ** p * (1 - hi[:, j] ** 2 / 60) / (1 - k0[:, 0] ** 2 / 60)) * (1 - 1e-9)
            nrm = np.sqrt(1 + rl ** 2)[:, None]
            rho[:, s.ell == 0] = 1
            s.w[nm] = rho / nrm * (1 + 1e-9)
        s.dk = (e[1:] - e[:-1])


def sup_tail(LM):
    """|l| の外の重みの l^1 の和の上界（a, b）。kappa_l >= 2 pi LM - (l<0 の側は pi)"""
    k0 = 2 * pi * LM; k = [k0, k0 + pi]       # l>=LM：kappa+2 pi l>=2 pi LM。l<=-LM-1：>= 2 pi(LM+1)-pi
    c = 1 / (60 * (1 - pi ** 2 / 60))
    a = sum(pi ** 5 * c * (x ** -3 + x ** -2 / (4 * pi)) for x in k)
    b = sum(pi ** 6 * c * (x ** -4 + x ** -3 / (6 * pi)) for x in k)
    return a * PAD, b * PAD


def tie(T, B, sp, th, R, tail):
    """theta の箱 th、r の箱の列 R=(r0,r1)。結びの分の上界（r ごと）"""
    c, s = trig(*th); r0, r1 = (x[:, None, None] for x in R)
    xi = (sp.abs[0][None] / r1 * (1 - 1e-12), sp.abs[1][None] / r0 * (1 + 1e-12))
    z1, z2 = mul((s[0], s[1]), xi), mul((c[0], c[1]), xi)
    qa, qb, da, db = T['q0'](*z1), T['q0'](*z2), T['q1'](*z1), T['q1'](*z2)
    Sl, Sh = c[0] + s[0] - 1e-12, c[1] + s[1] + 1e-12
    res = {}; N0 = None
    hi = (3 - 2 * Sl * s[0]) / c[0] + EPS                    # 台の窓（節点の足から）
    lo = max((2 * Sl * c[0] - 3) / s[0] if s[0] > 1e-6 else -1e9, (-3 - 3 * Sh * s[1]) / c[0]) - EPS     # 2Sc<=2.42<3 なので分子は負
    W = hi - lo
    for ty in ('x1', 'y1', 'x2', 'y2'):
        z, n = (z1, c) if ty[0] == 'x' else (z2, s)
        # delta の範囲
        d0, d1 = (0, n[1]) if ty[1] == '1' else (c[0], min(Sh, 2 * n[1]))
        if d1 < d0:
            continue
        D = (2 * Sl + d0 - EPS, min(2 * Sh + d1, 3 * Sh) + EPS)
        Ph = phinorm(B, c, s, D)
        A = qa * qb * T['s6'](*z)
        Ae = (c[1] * da * qb + s[1] * qa * db) * T['s6'](*z) + n[1] * qa * qb * T['s5'](*z)
        if ty == 'x1':
            L, cnt = 1 / c[1] - s[1], (W + s[1]) * c[1]
        else:
            L, cnt = 1 / s[1] - c[1], (W + c[1]) * s[1]
        L -= EPS; K = floor(cnt + EPS) + 1
        assert L > 0
        rep = ((3, 1),) if ty[1] == '1' else ((3, 1), (4, 6))   # 2 歩：t(j)+6t(j+e)
        G = 0
        for kk, mult in rep:
            Dm = max(abs(kk * n[0] - D[1]), abs(kk * n[1] - D[0])) + EPS

            def smp(w, M):                                 # tail = |l| の外の分（f' の上界。f はその r/k 倍以下）
                tl = tail[0] if w is sp.w['a'] else tail[1]
                a = np.sqrt((w[None] ** 2 * M ** 2).sum(2).max(1) + (tl / 40) ** 2)
                b = np.sqrt((w[None] ** 2 * (M * xi[1]) ** 2).sum(2).max(1) + tl ** 2)
                return np.sqrt(a * a / L + a * b)
            G = G + mult * np.sqrt(smp(sp.w['a'], A) ** 2 + (Dm * smp(sp.w['b'], A) + smp(sp.w['b'], Ae)) ** 2)
        res[ty] = Ph * sqrt(K) * G * PAD
        if ty == 'y1' and th[0] == 0:                       # theta = 0 ちょうどの 3 つの替わり用
            f = ((sp.w['a'][None] * A).sum(2) + tail[2]) ** 2 + ((sp.w['b'][None] * (Dm * A + Ae)).sum(2) + tail[3]) ** 2
            N0 = 3 * Ph * np.sqrt((f * sp.dk[None]).sum(1) / (pi * R[0])) * PAD
    return res, N0


def tail_tie(T, sp, r0, r1):
    """|l|>LM の項：M<=Qm^2*64(…)、w<=C k^-3・k^-4。2 乗和で足す量の上界。k/r >= 40 なので f の分は f' の分の 1/40"""
    Qm, Qd = T['q0'].l[0].max(), T['q1'].l[0].max()
    A, Ae = 64 * Qm ** 2, 128 * Qm * Qd + 192 * Qm ** 2
    k = 2 * pi * sp.LM; c = 1 / (60 * (1 - pi ** 2 / 60))
    fa = pi ** 5 * c * A / r0 * sqrt(2 * (k ** -4 + k ** -3 / (6 * pi)))        # w*M*xi（xi = k/r）
    fb = pi ** 6 * c * (4.3 * A + Ae) / r0 * sqrt(2 * (k ** -6 + k ** -5 / (10 * pi)))
    assert k / r1 >= 40
    sa, sb = sup_tail(sp.LM)
    return fa * PAD, fb * PAD, sa * A * PAD, sb * (4.3 * A + Ae) * PAD


def phinorm(B, c, s, D, n=2400, nd=4):
    """sup_{D の箱} (||phi||^2+||d_n phi||^2)^{1/2}（Gamma の上）。sigma は [-9, 9]（台は 3√2+… の内）"""
    e = np.linspace(-9, 9, n + 1); sg = (e[:-1], e[1:]); best = 0
    ds = np.linspace(D[0], D[1], nd + 1)
    for a, b in zip(ds[:-1], ds[1:]):
        t1 = mul((a, b), c); t2 = mul(sg, s); X = absrange(t1[0] - t2[1] - EPS, t1[1] - t2[0] + EPS)
        t1 = mul((a, b), s); t2 = mul(sg, c); Y = absrange(t1[0] + t2[0] - EPS, t1[1] + t2[1] + EPS)
        g = lambda t, X: np.where(X[0] >= 3, 0, t(np.minimum(X[0], 13), np.minimum(X[1], 13)))
        x0, x1, y0, y1 = g(B[0], X), g(B[1], X), g(B[0], Y), g(B[1], Y)
        best = max(best, ((x0 * y0) ** 2 + (c[1] * x1 * y0 + s[1] * x0 * y1) ** 2).sum() * (18 / n))
    return sqrt(best) * PAD


def interp(T, sp, th, R, K, M=10, Mm=5):
    c, s = trig(*th); r0, r1 = (x[:, None, None] for x in R)
    Qm, Qd = T['q0'].l[0].max(), T['q1'].l[0].max()

    def pfun(nm, lo, hi):          # |phi^|・|phi^'|。|w|>=20 は式で：1.0667 w^-4・3.8 w^-4
        lo, hi = absrange(lo, hi); C = 1.0667 if nm == 'p0' else 3.8
        far = lo >= 20
        return np.where(far, C * np.maximum(lo, 20.) ** -4, T[nm](np.where(far, 0, lo), np.where(far, 0, hi)))
    tot = 0
    for grp in ('main', 'minor'):
        sel = np.isin(sp.ell, (-1, 0)); sel = sel if grp == 'main' else ~sel
        ell = sp.ell[sel]; k0, k1 = sp.k[0][:, None] + 2 * pi * ell - EPS, sp.k[1][:, None] + 2 * pi * ell + EPS
        p = [k0[None] / r0, k0[None] / r1, k1[None] / r0, k1[None] / r1]
        xi = (np.minimum.reduce(p) - EPS, np.maximum.reduce(p) + EPS)
        ms = (-s[1], -s[0]); Z = [mul(xi, ms), mul(xi, c)]
        wa, wb = sp.w['a'][:, sel][None], sp.w['b'][:, sel][None]
        rng = M if grp == 'main' else Mm
        acc = np.zeros((len(R[0]), len(sp.k[0]), 37, 37)) if grp == 'minor' else None
        g = []; far_ = 0
        for z in Z:
            az = absrange(*z); q0, q1 = T['q0'](*az), T['q1'](*az)
            if grp == 'main':
                cen = np.zeros(len(ell), int)
            else:
                cen = -np.round((z[0] + z[1]).mean(axis=(0, 1)) / (4 * pi)).astype(int)
            far_ = max(far_, abs(z[0] + 2 * pi * cen).max(), abs(z[1] + 2 * pi * cen).max())
            assert abs(cen).max() + rng <= 18
            d = []
            for m in range(-rng, rng + 1):
                mm = cen + m; lo, hi = z[0] + 2 * pi * mm - EPS, z[1] + 2 * pi * mm + EPS
                a0, a1 = pfun('p0', lo, hi), pfun('p1', lo, hi)
                g0, g1 = q0 * a0, q1 * a0 + q0 * a1
                if grp == 'main' and m == 0:
                    h0, h1 = T['h0'](*az), T['h1'](*az); g0, g1 = 1 + h0, h1
                    d.append((mm, g0, g1, h0))
                else:
                    d.append((mm, g0, g1, None))
            g.append(d)
        for m1, a, da, ha in g[0]:
            for m2, b, db, hb in g[1]:
                N = 2 * pi * np.maximum.reduce([abs(m1 * u + m2 * v) for u in c for v in s]) + EPS
                H = a * b if ha is None or hb is None else ha + hb + ha * hb
                He = c[1] * da * b + s[1] * a * db
                f = wa ** 2 * H ** 2 * (1 + N ** 2) + wb ** 2 * (He ** 2 + (H + N * He) ** 2)
                if grp == 'main':
                    tot = tot + np.sqrt(f.sum(2).max(1))
                else:                                      # 同じ m どうしは、違う l でも直交：2 乗で足す
                    for q in range(len(ell)):
                        acc[:, :, m1[q] + 18, m2[q] + 18] += f[:, :, q]
        if grp == 'minor':
            tot = tot + np.sqrt(acc.max(1)).sum((1, 2)) \
                + sqrt((sp.w['a'][:, sel] ** 2 + sp.w['b'][:, sel] ** 2).sum(1).max())      # 引く恒等の分
        # m の外：片方の軸が外（|w|>=w0）。|N|<=|w1|+|w2|、w=z+2 pi m
        w0 = 2 * pi * (rng + 1) - far_ - EPS
        assert w0 > 16
        S3, S4 = (2 * (w0 ** -p_ + w0 ** (1 - p_) / (2 * pi * (p_ - 1))) for p_ in (3, 4))
        t0, t1 = 1.0667 * Qm, 3.8 * Qm + 1.0667 * Qd
        G0, W0, G1, W1 = K['p0'] * Qm, K['wp0'] * Qm, K['p1'] * Qm + K['p0'] * Qd, K['wp1'] * Qm + K['wp0'] * Qd
        oa = 2 * (t0 * S4 * G0 + t0 * S3 * G0 + t0 * S4 * W0)
        ob = 2 * (t1 * S4 * G0 + t0 * S4 * G1 + t1 * S3 * G0 + t1 * S4 * W0 + t0 * S3 * G1 + t0 * S4 * W1 + t0 * S4 * G0)
        mt = float(sp.w['a'][:, sel].max(0).sum() * oa + sp.w['b'][:, sel].max(0).sum() * ob) * PAD
        if DBG:
            print('   ', grp, np.max(tot), 'mtail', mt)
        tot = tot + mt
    ta, tb = sup_tail(sp.LM)
    Ca = G0 ** 2 + 2 * G0 * W0 + 1
    Cb = 2 * (G0 * G1 + W1 * G0 + W0 * G1) + G0 ** 2 + 1
    if DBG:
        print('    ltail', ta * Ca, tb * Cb, 'Qm Qd', Qm, Qd)
    return (tot + ta * Ca + tb * Cb) * PAD


def const(T, r0=2.34):
    """長さ 2 pi/r0 以下の区間 I（l を 1 つ止めた時の z の動く範囲）について、
    Σ_m sup_{I+2 pi m}|phi^|（と phi^'、|w| つき）の、I の置き方の最大"""
    n = 64; e = np.arange(0, 2 * pi + 1 / n, 1 / n); L = 2 * pi / r0 + .01 + 1 / n; out = {}; assert 6 * pi - L > 14.7
    for k in ('p0', 'p1'):
        C = 1.0667 if k == 'p0' else 3.8; a = b = 0
        for m in range(-3, 3):
            lo, hi = absrange(e + 2 * pi * m - EPS, e + 2 * pi * m + L + EPS); v = T[k](lo, hi); a = a + v; b = b + v * hi
        far = [2 * pi * j for j in range(3, 4000)]          # 外は |w|>=6 pi-L>14.7（3.2(1+2/14.7)+2.14/14.7<3.8）
        out[k] = (float(a.max()) + 2 * C * sum((x - L) ** -4 for x in far) + 1e-9) * PAD
        out['w' + k] = (float(b.max()) + 2 * C * sum((x - L) ** -3 for x in far) + 2 * C / (2 * pi) / (2 * (2 * pi * 3998) ** 2)) * PAD
    return out


def grids(fine):
    th = [0, .002, .004, .006, .008, .01, .014, .018, .022, .03, .038, .046, .054, .062, .07, .08, .09, .1, .11, .12, .13, .14, .15, .16, .17, .18, .2]
    th = th + list(np.arange(.22, .78, .02)) + [pi / 4 + 1e-12]
    r = np.concatenate([np.arange(2.346, 2.40, .004), np.arange(2.40, 2.60, .02), np.arange(2.60, 3.06, .04), [3.066]])
    if fine > 1:
        th = np.unique(np.concatenate([np.linspace(a, b, fine + 1) for a, b in zip(th[:-1], th[1:])]))
        r = np.unique(np.concatenate([np.linspace(a, b, fine + 1) for a, b in zip(r[:-1], r[1:])]))
    return list(th), r


def main(fine=1, out=None, rr=None, nk=64, LM=60, H=128):
    t0 = time.time(); T = tables(H); B = basis_tables(128)
    r_ = rr or grids(1)[1]; K = const(T, min(r_) - 1e-3); print('const', {k: round(float(v), 4) for k, v in K.items()}, 't=%.1f' % (time.time() - t0), flush=True)
    sp, sq = Spec(nk, LM), Spec(nk, 15); th, r = grids(fine)
    if rr:
        r = np.array(rr)
    R = (r[:-1] - 1e-12, r[1:] + 1e-12); rows = []; done = {}
    sig = [len(r), float(r[0]), float(r[-1]), nk, LM, H]       # 途中から続ける時、同じ分けの行だけを使う
    if out and os.path.exists(out):
        done = {tuple(d['th']): d for d in map(json.loads, open(out)) if d['sig'] == sig}
    f = open(out, 'a') if out else None
    for a, b in zip(th[:-1], th[1:]):
        key = (float(a), float(b))
        if key in done:
            rows.append(done[key]); continue
        tl = tail_tie(T, sp, R[0][0], R[1][-1]); res, N0 = tie(T, B, sp, key, R, tl)
        ti = sum(res.values())
        d = dict(sig=sig, th=key, tie=ti.tolist(), typ={k: float(v.max()) for k, v in res.items()}, tail=list(tl))
        if N0 is not None:
            d['axis3'] = N0.tolist()
        d['int'] = interp(T, sq, key, R, K).tolist(); rows.append(d)
        if f:
            f.write(json.dumps(d) + '\n'); f.flush()
    mt = max(max(d['tie']) for d in rows); ax = max(max(d.get('axis3', [0])) for d in rows); mi = max(max(d['int']) for d in rows)
    s = max(max(np.add(np.maximum(d['tie'], d.get('axis3', np.zeros(len(d['tie'])))), d['int'])) for d in rows)
    print('boxes %d x %d kappa %d l %d' % (len(th) - 1, len(r) - 1, nk, 2 * LM))
    for d in rows[::max(1, len(rows) // 14)]:
        print('  th [%.3f,%.3f] tie %.4f int %.4f' % (*d['th'], max(d['tie']), max(d['int'])), {k: round(v, 4) for k, v in d['typ'].items()}, )
    print('RESULT tie(oblique) %.4f tie(axis,3) %.4f interp %.4f sum %.4f' % (mt, ax, mi, s))
    ok = max(mt, ax) <= LINE_T and mi <= LINE_I and s < 0.7071
    print('LINE tie<=%.2f interp<=%.2f sum<0.7071:' % (LINE_T, LINE_I), 'OK' if ok else 'NG(破れる)', 't=%.1f' % (time.time() - t0))
    return ok, mt, ax, mi, s


if __name__ == '__main__':
    a = sys.argv
    g = lambda k, d, t: t(a[a.index(k) + 1]) if k in a else d
    ok = main(fine=g('--fine', 1, int), out=g('--out', None, str), nk=g('--nk', 64, int),
         rr=[float(x) for x in g('--r', '', str).split(',')] if '--r' in a else None)[0]
    sys.exit(0 if ok else 1)
