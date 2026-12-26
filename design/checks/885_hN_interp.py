"""V-885-hN: (N) の補間の分の上界。全部の波・全部の向き・間隔の比 [2.346, 3.066] を箱で覆う（自分の道。導出は 885_hN.md の 2 節）。"""
import importlib.util
import os
import sys
import numpy as np
sys.dont_write_bytecode = True
_s = importlib.util.spec_from_file_location('tie', os.path.join(os.path.dirname(os.path.abspath(__file__)), '885_hN_tie.py'))
tie = importlib.util.module_from_spec(_s)
_s.loader.exec_module(tie)
ph, om, dom, Sup, weights = tie.ph, tie.om, tie.dom, tie.Sup, tie.weights
pi = np.pi


def dph(z):
    s = np.sinc(z / (2 * pi))
    zz = np.where(abs(z) < 1e-3, 1e-3, z)
    ds = np.where(abs(z) < 1e-3, -z / 12, np.cos(zz / 2) / zz - 2 * np.sin(zz / 2) / zz ** 2)
    return 6 * s ** 5 * ds * (1 - z * z / 60) - s ** 6 * z / 30


JM, KM = 12, 14
ZM = (2 * pi * JM + pi) / 2.346 + .01
TAB = {}


def tab(kind, k):                           # kind 0: q_k, 1: q_k'（k = 0 は 1 - q_0 と、その微分）
    if (kind, k) not in TAB:
        if kind == 0:
            f = (lambda z: 1 - om(z) * ph(z)) if k == 0 else (lambda z: om(z) * ph(z + 2 * pi * k))
        else:
            f = lambda z: dom(z) * ph(z + 2 * pi * k) + om(z) * dph(z + 2 * pi * k)
        TAB[kind, k] = Sup(f, 5.5 if tie.GA == 0 else 7.5, ZM, d=1e-4 if k == 0 else 1e-3)
    return TAB[kind, k]


PA = Sup(lambda z: om(z) * tie.s6(z), tie.LIPS[2], 2 * pi)
PD = Sup(lambda z: om(z) * tie.ds6(z) + dom(z) * tie.s6(z), tie.LIPS[3], 2 * pi)


def look(k, lo, hi):
    """|q_k|・|q_k'| の上限。|k| >= 1 では、積の形 q_k = (omega s6)(z) * h(z + 2pi k)、|h| <= Z^-6 + Z^-4/60 の上界との小さい方"""
    v = tab(0, k)(lo, hi), tab(1, k)(lo, hi)
    if k == 0:
        return v
    a, b = lo + 2 * pi * k, hi + 2 * pi * k
    Z = np.where(a * b <= 0, .5, np.maximum(np.minimum(abs(a), abs(b)), .5))
    w = np.floor(lo / (2 * pi)) * 2 * pi
    A, B = lo - w, hi - w
    f = B > 2 * pi
    A, B = np.where(f, 0, A), np.where(f, 2 * pi, B)
    s, d = PA(A, B), PD(A, B)
    h, dh = Z ** -6. + Z ** -4. / 60, 6 * Z ** -7. + Z ** -5. / 15
    return np.minimum(v[0], s * h), np.minimum(v[1], d * h + s * dh)


def entries(P, R, T, js, Ks):
    """箱の配列 P x R x T、波 js、別名 Ks ごとの (Saa, Sbb, Sab)。返り：{K: 3 つ組}（形 P,R,T）"""
    (p0, p1), (ra, rb), (t0, t1) = P, R, T
    c0, c1, s0, s1 = [x[:, None, None] for x in (np.cos(p1), np.cos(p0), np.sin(p0), np.sin(p1))]
    out = {K: [0, 0, 0] for K in Ks}
    for j in js:
        a, b = t0 + 2 * pi * j, t1 + 2 * pi * j
        sg = 1 if j >= 0 else -1
        lo, hi = np.minimum(abs(a), abs(b)), np.maximum(abs(a), abs(b))
        lo, hi = lo[None, None] / rb[None, :, None], hi[None, None] / ra[None, :, None]
        wa, wb = [np.sqrt(W[d][0][j + JM])[None, None] for d in ('a', 'b')]
        X, Y = (lo * s0, hi * s1), (lo * c0, hi * c1)       # zx = -xi sin, zy = +xi cos
        cx, cy = {}, {}
        for kx, ky in Ks:
            for c, Z, k in ((cx, X, -sg * kx), (cy, Y, sg * ky)):
                kk = kx if c is cx else ky
                if kk not in c:
                    c[kk] = look(k, *Z)
        for K in Ks:
            kx, ky = K
            (qx, dx), (qy, dy) = cx[kx], cy[ky]
            if K == (0, 0):
                g = qx + qy + qx * qy
                # d/dn(1 - q0q0) = -c E'(|zx|)(1 - E(zy)) + s E'(|zy|)(1 - E(zx))：|z| <= ZS では E' >= 0・0 <= E <= 1 なので、差は大きい方以下
                dg = np.where(np.maximum(X[1], Y[1]) <= ZS, np.maximum(c1 * dx, s1 * dy), c1 * dx * (1 + qy) + s1 * dy * (1 + qx))
                ka = 0.
            else:
                qx = 1 + qx if kx == 0 else qx
                qy = 1 + qy if ky == 0 else qy
                g = qx * qy
                dg = c1 * dx * qy + s1 * qx * dy
                ka = 2 * pi * np.maximum(abs(kx * c1 + ky * s1), np.maximum(abs(kx * c0 + ky * s0), np.maximum(abs(kx * c1 + ky * s0), abs(kx * c0 + ky * s1))))
            a11, a12, a21, a22 = g, dg, ka * g, g + ka * dg
            o = out[K]
            o[0] = o[0] + wa ** 2 * (a11 ** 2 + a21 ** 2)
            o[1] = o[1] + wb ** 2 * (a12 ** 2 + a22 ** 2)
            o[2] = o[2] + wa * wb * (a11 * a12 + a21 * a22)
    return out


def top(o):
    a, b, c = o
    return np.sqrt((a + b) / 2 + np.sqrt((a - b) ** 2 / 4 + c ** 2))


ZS = 2.0
_z = np.linspace(1e-2, ZS, 20001)             # 0 の近くは E = c z^6 + ...、c > 0（下の assert の始めの点の値）
_E, _dE = 1 - om(_z) * ph(_z), -(dom(_z) * ph(_z) + om(_z) * dph(_z))
assert _dE[_z > .1].min() > 0 and _dE.min() > -1e-11 and _E.min() > -1e-13 and _E.max() < 1


def split(x):
    return x[:-1], x[1:]


def rep(a, m):
    for ax, k in enumerate(m):
        a = np.repeat(a, k, axis=ax)
    return a


# ---- 覆い：粗い箱 (24, 8, 40)、細かい箱はその (8, 4, 5) 分割
CP, CR, CT, F = 24, 8, 40, (8, 4, 5)
ph_f, r_f, t_f = np.linspace(0, pi / 4, CP * F[0] + 1), np.geomspace(2.346, 3.066, CR * F[1] + 1), np.linspace(0, pi, CT * F[2] + 1)


def setW(t):
    w4, w5 = weights(4, t[:-1], t[1:], JM), weights(5, t[:-1], t[1:], JM)
    return {'a': [np.maximum(w4[i], w5[i]).reshape((2 * JM + 1, -1) if i == 0 else -1) for i in range(3)], 'b': [w5[0].reshape(2 * JM + 1, -1)]}


near = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]
W = setW(t_f[::F[2]])
Pc, Rc, Tc = split(ph_f[::F[0]]), split(r_f[::F[1]]), split(t_f[::F[2]])
high = entries(Pc, Rc, Tc, [j for j in range(-JM, JM + 1) if abs(j) > 2], near)
far = 0
FK = [(a, b) for a in range(-KM, KM + 1) for b in range(-KM, KM + 1) if (a, b) not in near and (min(abs(a), abs(b)) <= 6)]
fo = entries(Pc, Rc, Tc, range(-JM, JM + 1), FK)
for K in FK:
    far = far + top(fo[K]).max(2)
# 尾：|j| > JM（全部の K）と、残りの K。1 変数の和 S0, S1, T0, T1 で抑える
z = np.linspace(-pi, pi, 4001)[None]
k = np.arange(-400, 401)[:, None]
Z = z + 2 * pi * k
q, dq = abs(om(z) * ph(Z)), abs(dom(z) * ph(Z) + om(z) * dph(Z))
S0, S1, T0, T1 = [1.02 * x.sum(0).max() for x in (q, dq, abs(Z) * q, abs(Z) * dq)]
Btot = 2 * S0 ** 2 + 2 * 2 ** .5 * S0 * S1 + 2 ** .5 * T0 * S0 + (T1 * S0 + T0 * S1) * 2
jj = np.arange(JM + 1, 100000)
gz = (64 / 60 * 1.02) / (2 * pi * jj - pi) ** 3
den = np.sqrt(np.maximum((ph(np.linspace(1e-3, pi, 400)) * np.linspace(1e-3, pi, 400)) ** 2, 0))
tail_j = 2 * gz.sum() * (np.sin(np.linspace(1e-3, pi, 400) / 2) ** 6 / den).max() * (Btot + 2)


def rest(zm, kk):                           # |zeta| <= zm で、どちらかの番号が kk を超える K の和の上界
    m = abs(z[0]) <= zm
    o = abs(k[:, 0]) > kk
    s0, s1, t0, t1 = [1.05 * x[o][:, m].sum(0).max() for x in (q, dq, abs(Z) * q, abs(Z) * dq)]
    return 2 * (4 * s0 * S0 + 3 * (s0 * S1 + S0 * s1) + 2 * (t0 * S0 + T0 * s0) + 2 * (t1 * S0 + T1 * s0 + t0 * S1 + T0 * s1))


# 残りの K は (i) どちらかの番号 > 14、(ii) 両方の番号 > 6。j = 0, -1 では |zeta| <= pi/r、ほかの波は周期で折る（|zeta|/2pi <= 5.4）
ws = np.sqrt(W['a'][0]) + np.sqrt(W['b'][0])
hij = [i for i in range(2 * JM + 1) if i not in (JM, JM - 1)]
Wh, zl = ws[hij].sum(0).max(), pi / 2.346 + .01


def both(zm, kk):                           # 両方の番号が kk 以上の K の和の上界（||A_K|| の 5 つの成分の積は、大きい方の和の 2 乗の 12 倍以下）
    m = abs(z[0]) <= zm
    return 12 * max(1.05 * (x * (abs(k) >= kk)).sum(0)[m].max() for x in (q, dq, abs(Z) * q, abs(Z) * dq)) ** 2


far_k = 3 * (rest(zl, KM) + both(zl, 7)) + Wh * (rest(4, KM - 6) + both(4, 2))
W = setW(t_f)
res = np.zeros((CP * F[0], CR * F[1]))
one = {}
for ip in range(CP):
    i = slice(ip * F[0], (ip + 1) * F[0])
    lo = entries((ph_f[:-1][i], ph_f[1:][i]), split(r_f), split(t_f), range(-2, 3), near)
    for K in near:
        h = [rep(high[K][m][ip:ip + 1], F) for m in range(3)]
        v = top([lo[K][m] + h[m] for m in range(3)]).max(2)
        res[i] += v
        one[K] = max(one.get(K, 0), v.max())
res_all = res + rep(far, F[:2]) + tail_j + far_k
print('S0 S1 T0 T1', S0, S1, T0, T1, ' 尾 j', tail_j, ' 残りの K（重みを掛けた後）', far_k)
print('K ごとの最大', {K: round(v, 4) for K, v in one.items()}, ' ほかの K の和', round(far.max(), 4))
for a, b in ((2.346, 2.356), (2.356, 2.406), (2.406, 3.066), (2.346, 3.066)):
    m = (r_f[1:] > a) & (r_f[:-1] < b)
    v = res_all[:, m]
    u = np.unravel_index(v.argmax(), v.shape)
    print('r', a, b, '補間の分の上界', round(v.max(), 4), '向きの箱', round(ph_f[u[0]], 3), ' 向きが 0 の箱', round(v[0].max(), 4))
np.save(sys.argv[1], np.array([ph_f[:-1], res_all.max(1)])) if len(sys.argv) > 1 else None
