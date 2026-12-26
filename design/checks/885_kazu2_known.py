"""885_kazu2_n.py の、答えの分かる例（倍精度。式を使わず、190 の 4 節の字のとおりに節点・ブロックを数え上げて組む）。
 1 波 1 つ：延ばしの汎関数の値が、式 A・A_eta と合い、表の上界の内。
 2 波 1 つ：準補間を Gamma の上で直に計算した物と、折り返しの和が合う。
 3 有限の窓（a・b とも M 個の基底）で、誤りの作用素のノルムを固有値で直に出す：いつも箱の上界の下。間隔を狭めると 0.7071 を超える。
 4 わざと狭い間隔 r で、箱の台本が「破れる」と出す。
"""
import importlib.util, os, sys
import numpy as np
from math import pi, floor, ceil
sp_ = importlib.util.spec_from_file_location('n', os.path.join(os.path.dirname(os.path.abspath(__file__)), '885_kazu2_n.py'))
n = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(n)
QF = np.array([float(n.Q[abs(k)]) for k in range(-3, 4)])


def herm(x):
    """phi~・phi~'・phi~''：190 の 2 節の節点の値から、セルごとの 5 次の Hermite（B スプラインを使わない）"""
    V = {0: (8 / 15, 0, -9 / 10), 1: (2 / 9, -2 / 5, 4 / 15), 2: (1 / 90, -1 / 20, 11 / 60), 3: (0, 0, 0)}
    x = np.asarray(x, float); s = np.sign(x) + (x == 0); y = abs(x); out = [np.zeros_like(y) for _ in range(3)]
    for k in range(3):
        a, b = V[k], V[k + 1]
        c = [a[0], a[1], a[2] / 2]
        M = np.array([[1, 1, 1], [3, 4, 5], [6, 12, 20]], float)
        rh = [b[0] - sum(c), b[1] - c[1] - 2 * c[2], b[2] - 2 * c[2]]
        c = np.array(c + list(np.linalg.solve(M, rh))); m = (y >= k) & (y < k + 1); t = y[m] - k
        for d in range(3):
            out[d][m] = np.polyval(c[::-1], t); c = c[1:] * np.arange(1, len(c))
    return out[0], out[1] * s, out[2]


LAM = (1, 63, 321, 1023)
EXT = {d: np.array([np.prod([(-d - m) / (k - m) for m in range(6) if m != k]) for k in range(6)]) for d in range(4)}


def build(th, r, off, lab, M=30, pref='y', ua=.5, ub=0.):
    """誤りの行列（列：a の M 個・b の M 個、行：Gamma の標本の値と法線の微分）とデータの Gram"""
    c, s = np.cos(th), np.sin(th); nn = np.array([c, s]); t = np.array([-s, c])
    Ls = r * (M + 6) / 2 + 12; ds = .05; sg = np.arange(-Ls - 8, Ls + 8, ds)
    # 節点：|d|<=9、|s|<=Ls+12
    R = int(Ls + 24); jj = np.array([(i, k) for i in range(-R, R + 1) for k in range(-R, R + 1)])
    d = jj @ nn + off; sj = jj @ t; m = (d > -4.6) & (d < 14) & (abs(sj) < Ls + 14); jj, d, sj = jj[m], d[m], sj[m]
    idx = {tuple(p): q for q, p in enumerate(jj)}
    # 係数 = Q(a+b d)
    kn = np.arange(M) - (M - 1) / 2
    C = np.zeros((len(jj), 2 * M))
    for i, qi in enumerate(QF):
        for k, qk in enumerate(QF):
            p = jj + np.array([i - 3, k - 3]); S = (p @ t)[:, None]; D = (p @ nn + off)[:, None]
            C[:, :M] += qi * qk * herm(S / r - kn - ua)[1]; C[:, M:] += qi * qk * herm(S / r - kn - ub)[0] * D
    # セルの札：全部の角が中なら中。線に乗る角は lab(角)
    def corner(p):
        v = p @ nn + off
        return v > 1e-9 or (abs(v) <= 1e-9 and lab(p))
    memo = {}

    def cellin(p):
        if p not in memo:
            memo[p] = all(corner(np.array(p) + e) for e in ((0, 0), (1, 0), (0, 1), (1, 1)))
        return memo[p]

    def inner(p):
        v = p[0] * c + p[1] * s + off
        if v > 0:
            return True
        return any(cellin((p[0] + i, p[1] + k)) for i in range(-3, 3) for k in range(-3, 3))
    im = {}
    fin = lambda p: im.setdefault(p, inner(p)) if p not in im else im[p]
    T = np.zeros((len(jj), 2 * M)); used = {}
    for q, p in enumerate(map(tuple, jj)):
        if d[q] > 0 or abs(sj[q]) > Ls + 6 or fin(p):
            continue
        if d[q] + 3 * (c + s) <= 1e-9:
            continue
        best = None
        for lx in range(-8, 4):
            for ly in range(-8, 4):
                dx, dy = max(lx, 0, -lx - 5), max(ly, 0, -ly - 5)
                if max(dx, dy) > 3:
                    continue
                key = (LAM[dx] * LAM[dy], dx + dy) + ((lx, ly) if pref == 'y' else (ly, lx))
                if best is not None and key >= best[0]:
                    continue
                if all(fin((p[0] + lx + i, p[1] + ly + k)) for i in range(6) for k in range(6)):
                    best = (key, lx, ly, dx, dy)
        key, lx, ly, dx, dy = best; v = -C[q].copy()
        ex = EXT[dx] if lx > 0 else EXT[dx][::-1] if dx else np.eye(6)[-lx]
        ey = EXT[dy] if ly > 0 else EXT[dy][::-1] if dy else np.eye(6)[-ly]
        for i in range(6):
            for k in range(6):
                if ex[i] * ey[k]:
                    v += ex[i] * ey[k] * C[idx[(p[0] + lx + i, p[1] + ly + k)]]
        T[q] = v; used[(dx, dy)] = used.get((dx, dy), 0) + 1
    C2 = C + T
    X = -off * nn + sg[:, None] * t; val = np.zeros((len(sg), 2 * M)); der = val.copy()
    for q, p in enumerate(jj):
        if abs(d[q]) > 4.5:
            continue
        a = X - p; m = (abs(a) < 3).all(1)
        if m.any():
            f, g = herm(a[m, 0]), herm(a[m, 1])
            val[m] += np.outer(f[0] * g[0], C2[q]); der[m] += np.outer(c * f[1] * g[0] + s * f[0] * g[1], C2[q])
    A0, B0 = herm(sg[:, None] / r - kn - ua)[1], herm(sg[:, None] / r - kn - ub)[0]
    val[:, :M] -= A0; der[:, M:] -= B0
    E = np.vstack([val, der]); G = np.zeros((2 * M, 2 * M)); G[:M, :M] = A0.T @ A0; G[M:, M:] = B0.T @ B0
    return E * ds ** .5, G * ds, used


def eps(*a, **k):
    E, G, used = build(*a, **k); L = np.linalg.inv(np.linalg.cholesky(G + 1e-13 * np.trace(G) / len(G) * np.eye(len(G))))
    return np.sqrt(np.linalg.eigvalsh(L @ (E.T @ E) @ L.T)[-1]), used


if __name__ == '__main__':
    bad = 0
    T, B = n.tables(64), n.basis_tables(64); K = n.const(T, 1.56)
    qh = lambda z: sum(QF[k + 3] * np.cos(k * z) for k in range(-3, 4)); dqh = lambda z: -sum(k * QF[k + 3] * np.sin(k * z) for k in range(-3, 4))
    rng = np.random.default_rng(1)
    for _ in range(6):                                   # 1
        th, xi, de = rng.uniform(0, pi / 4), rng.uniform(.3, 3), rng.uniform(0, .5); c, s = np.cos(th), np.sin(th); D = 2 * (c + s) + de
        dirc = lambda p, k: np.exp(1j * xi * (-s * p[0] + c * p[1])) * ((c * p[0] + s * p[1] - D) if k else 1)
        Qc = lambda p, k: sum(QF[i] * QF[j] * dirc((p[0] + i - 3, p[1] + j - 3), k) for i in range(7) for j in range(7))
        for ax, (z, nz) in enumerate(((-s * xi, c), (c * xi, s))):
            e = lambda m: (m, 0) if ax == 0 else (0, m)
            v = [sum(EXT[1][m] * Qc(e(m + 1), k) for m in range(6)) - Qc((0, 0), k) for k in (0, 1)]
            z1, z2 = -s * xi, c * xi; A = qh(z1) * qh(z2) * 64 * np.sin(z / 2) ** 6
            Ae = (c * dqh(z1) * qh(z2) + s * qh(z1) * dqh(z2)) * 64 * np.sin(z / 2) ** 6 + nz * qh(z1) * qh(z2) * 192 * np.sin(z / 2) ** 5 * np.cos(z / 2)
            ex = (A * np.exp(3j * z), ((3 * nz - D) * A - 1j * Ae) * np.exp(3j * z))
            t = lambda f, z: float(T[f](np.array([abs(z)]), np.array([abs(z)]))[0])
            up = t('q0', z1) * t('q0', z2) * t('s6', z)
            ok = abs(v[0] - ex[0]) < 1e-9 * (1 + abs(A)) and abs(v[1] - ex[1]) < 1e-8 * (1 + abs(v[1])) and abs(A) <= up <= abs(A) * 1.25 + 1e-3
            bad += not ok
    print('1 波 1 つ・延ばし：', 'OK' if not bad else 'NG')
    ph = lambda z: np.sinc(z / 2 / pi) ** 6 * (1 - z * z / 60); b2 = 0
    for _ in range(4):                                   # 2
        th, xi = rng.uniform(0, pi / 4), rng.uniform(.3, 2.5); c, s = np.cos(th), np.sin(th); z1, z2 = -s * xi, c * xi; x = rng.uniform(-1, 1) * np.array([-s, c]) + rng.uniform(0, 1, 2)
        d = 0
        for i in range(-4, 6):
            for k in range(-4, 6):
                d += qh(z1) * qh(z2) * np.exp(1j * (z1 * i + z2 * k)) * herm(x[0] - i)[0] * herm(x[1] - k)[0]
        f = sum(qh(z1) * qh(z2) * ph(z1 + 2 * pi * i) * ph(z2 + 2 * pi * k) * np.exp(1j * ((z1 + 2 * pi * i) * x[0] + (z2 + 2 * pi * k) * x[1])) for i in range(-40, 41) for k in range(-40, 41))
        b2 += not abs(d - f) < 3e-4
    print('2 波 1 つ・準補間：', 'OK' if not b2 else 'NG'); bad += b2
    n0 = n.Spec(64, 60); n1 = n.Spec(64, 15)

    def upper(th, r):
        R = (np.array([r - 1e-9]), np.array([r + 1e-9])); k = (max(0, th - 1e-6), th + 1e-6); tl = n.tail_tie(T, n0, r, r)
        res, N0 = n.tie(T, B, n0, k, R, tl); ti = float(sum(res.values())[0])
        return max(ti, float(N0[0]) if N0 is not None and th == 0 else 0) + float(n.interp(T, n1, k, R, K)[0])
    runs = lambda a, b: (lambda p: a <= p[1] < b)
    print('3 有限の窓の直の値 <= 箱の上界')
    cases = [(0., 2.35, 0., runs(0, 99)), (0., 2.35, 0., runs(-4, 4)), (0., 2.35, 0., runs(-1, 1)), (0., 3.066, 0., runs(0, 99)), (0., 2.35, .4, None),
             (pi / 4, 2.35, 0., lambda p: p[0] % 2 == 0), (pi / 4, 2.35, 0., lambda p: p[0] > 0), (pi / 4, 2.7, .3, None),
             (np.arctan(1 / 5), 2.35, 0., lambda p: True), (np.arctan(1 / 2), 2.35, 0., lambda p: p[1] % 3 == 0), (.1, 2.35, .13, None), (.35, 2.35, .7, None)]
    for th, r, off, lab in cases:
        v = 0
        for pr in 'xy':
            for ua in (0., .25, .5, .75):
                e, used = eps(th, r, off, lab or (lambda p: True), pref=pr, ua=ua, ub=ua + .5, M=16); v = max(v, e)
        u = upper(th, r); ok = v <= u; bad += not ok
        print('   th %.3f r %.3f off %.2f  直 %.4f  上界 %.4f %s  型 %s' % (th, r, off, v, u, 'OK' if ok else 'NG', used), flush=True)
    for r in (1.9, 1.7, 1.57):
        v = max(eps(0., r, 0., runs(a, b), ua=ua, ub=ua + .5, M=16)[0] for a, b in ((0, 99), (-4, 4)) for ua in (0., .5))
        print('   狭い間隔 r=%.2f：直 %.3f（0.7071 を%s）、上界 %.3f' % (r, v, '超える' if v > .7071 else '超えない', upper(0., r)))
    ok, *v = n.main(rr=[1.9, 1.91], nk=64, H=64); bad += ok
    print('4 r=1.90 の箱：', '破れる、と出た（予定どおり）' if not ok else 'NG')
    print('ALL', 'OK' if not bad else 'NG %d' % bad)
