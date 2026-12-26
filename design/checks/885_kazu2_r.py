"""(R) 界面が 45° の時の下限の 2 本目：丸めまで含めた箱の計算（式は 885_kazu2.md の 2 節）。
 有理数で厳密：phi~ の区分多項式、行 J の積率、余分な式の Laurent 多項式と (w-1) での割り算。
 区間（mpmath iv、外向き）：波 xi の箱ごとの S・S0・H の下界・上界。その後の (kappa, r) の箱は、倍精度に許し 1e-9。
使い方： python 885_kazu2_r.py [--types bc|abc] [--step 0.01]
"""
import sys, time
from fractions import Fraction as F
from math import comb, factorial, pi, sqrt, floor
import numpy as np
from mpmath import iv, mp
iv.prec = 80
LINE_M, LINE_RHO, LINE_S0 = 0.164, 0.8747, 0.3391          # 187 の 3 節の字。値の前に固定
RLO, RHI = 2.346, 3.066
TOL = 1e-9
EXT = {d: [int(np.prod([F(-d - m, k - m) for m in range(6) if m != k])) for k in range(6)] for d in (1, 2, 3)}


# ---- phi~ の区分多項式（セル [k,k+1] ごとの x の冪の係数、k=-3..2） ----
def phi_pieces():
    def B(n, sh, k):
        c = [F(0)] * 6
        for i in range(n + 2):
            t0 = F(i) - F(n + 1, 2) + sh
            if t0 <= k:
                for e in range(n + 1):
                    c[e] += F((-1) ** i * comb(n + 1, i) * comb(n, e), factorial(n)) * (-t0) ** (n - e)
        return c
    return {k: [x + (y + z - 2 * u) / 60 for x, y, z, u in zip(B(5, 0, k), B(3, -1, k), B(3, 1, k), B(3, 0, k))] for k in range(-3, 3)}


def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def comp(p, a, s):          # p(a + s t)
    r = [F(0)]
    for c in reversed(p):
        r = pmul(r, [a, F(s)]); r[0] += c
    return r


NM = 34


def moments():
    """行 J = -5..5：∫phi_J tau^{2k}、∫(phi~'(X)phi~(Y)+phi~(X)phi~'(Y)) tau^{2k}（X=-J/2-tau, Y=-J/2+tau）と、絶対値の積分の上界"""
    P = phi_pieces(); D = {k: [e * c[e] for e in range(1, 6)] for k, c in P.items()}; out = {}
    for J in range(-5, 6):
        a = F(-J, 2); mv, mw = [F(0)] * NM, [F(0)] * NM; lv = lw = F(0)
        for i in range(-6, 6):
            t0, t1 = F(i, 2), F(i + 1, 2); tm = (t0 + t1) / 2; kx, ky = floor(a - tm), floor(a + tm)
            if not (-3 <= kx <= 2 and -3 <= ky <= 2):
                continue
            px, py, dx, dy = comp(P[kx], a, -1), comp(P[ky], a, 1), comp(D[kx], a, -1), comp(D[ky], a, 1)
            v = pmul(px, py); w = [x + y for x, y in zip(pmul(dx, py), pmul(px, dy))]
            for q, arr in ((v, mv), (w, mw)):
                for k in range(NM):
                    arr[k] += sum(c * (t1 ** (e + 2 * k + 1) - t0 ** (e + 2 * k + 1)) / (e + 2 * k + 1) for e, c in enumerate(q) if c)
            for q, z in ((v, 0), (w, 1)):
                n2 = sum(c * (t1 ** (e + 1) - t0 ** (e + 1)) / (e + 1) for e, c in enumerate(pmul(q, q)) if c)
                lv, lw = (lv + n2, lw) if z == 0 else (lv, lw + n2)
        out[J] = (mv, mw, sqrt(lv * (6 - abs(J))) * (1 + 1e-9), sqrt(lw * (6 - abs(J))) * (1 + 1e-9))   # ∫|f| <= (台の長さ ∫f^2)^{1/2}
    return out


# ---- 余分な式：J=-3..5 の自由な係数への、w=e^{i eta/2} の Laurent 多項式 {J: {power: coef}} ----
def addv(v, J, p, c):
    v.setdefault(J, {}); v[J][p] = v[J].get(p, F(0)) + c


def ext_y(J0, d):
    v = {}
    for k, c in enumerate(EXT[d]):
        addv(v, J0 + d + k, d + k, F(c))
    return v


def ext_x(J0, d):           # 行の延ばし。J=-4 に落ちる節点は、列の 1 歩で置き換える
    v = {}
    for k, c in enumerate(EXT[d]):
        J = J0 + d + k
        if J >= -3:
            addv(v, J, -(d + k), F(c))
        else:
            assert J == -4
            for JJ, q in ext_y(-4, 1).items():
                for p, cc in q.items():
                    addv(v, JJ, p - (d + k), cc * c)
    return v


def sub(a, b):
    r = {J: dict(q) for J, q in a.items()}
    for J, q in b.items():
        for p, c in q.items():
            addv(r, J, p, -c)
    return r


def dep(rows):
    """行の間の一次の関係（有理数）。無ければ None"""
    m = len(rows); A = [list(r) + [F(int(i == j)) for j in range(m)] for i, r in enumerate(rows)]; n = len(rows[0]); top = 0
    for c in range(n):
        p = next((i for i in range(top, m) if A[i][c]), None)
        if p is None:
            continue
        A[top], A[p] = A[p], A[top]
        for i in range(top + 1, m):
            f = A[i][c] / A[top][c]; A[i] = [x - f * y for x, y in zip(A[i], A[top])]
        top += 1
        if top == m:
            return None
    return A[top][n:]


def saturate(vs):
    """(w-1) で割れる結合を割り続ける。w≠1 で張る空間は替わらない"""
    n = 0
    while True:
        rel = dep([[sum(v.get(J, {}).values(), F(0)) for J in range(-3, 6)] for v in vs])
        if rel is None:
            return vs, n
        i = max(j for j, a in enumerate(rel) if a); new = {}
        for a, v in zip(rel, vs):
            for J, q in v.items():
                for p, c in q.items():
                    addv(new, J, p, a * c / rel[i])
        for J, q in new.items():                          # 割り算
            ps = [p for p, c in q.items() if c]
            if not ps:
                new[J] = {}; continue
            lo, hi = min(ps), max(ps); r = {}; carry = F(0)
            for p in range(hi, lo, -1):
                carry += q.get(p, F(0)); r[p - 1] = carry
            assert carry + q.get(lo, F(0)) == 0
            new[J] = r
        vs[i] = new; n += 1


def I(x):
    return iv.mpf(x.numerator) / x.denominator if isinstance(x, F) else iv.mpf(x)


def up(x): return float(mp.mpf(x.b)) + 1e-15
def lo(x): return float(mp.mpf(x.a)) - 1e-15


class Poly:
    """w の Laurent 多項式を eta の箱 c±h で。Taylor 5 次＋余り"""
    def __init__(s, q):
        s.q = [(p, I(c)) for p, c in q.items() if c]; s.ab = [(abs(p) / 2, abs(float(c)) * (1 + 1e-12)) for p, c in q.items() if c]

    def taylor(s, W, h):
        """中心での Taylor 係数 [(re, im)]*K と、余りの大きさ"""
        t = []
        for k in range(K_):
            a, b = iv.mpf(0), iv.mpf(0)
            for p, c in s.q:
                x = c * (iv.mpf(p) / 2) ** k; C, S = W[p]
                C, S = ((C, S), (-S, C), (-C, -S), (S, -C))[k % 4]   # i^k w^p
                a += x * C; b += x * S
            t.append((a / factorial(k), b / factorial(k)))
        return t, sum(c * (a * h) ** K_ for a, c in s.ab) / factorial(K_) * (1 + 1e-9) + 1e-30


K_ = 6


def assemble(terms, h):
    """Σ m·(Taylor) を、箱の偏差 [-h,h] の冪で足す。terms=[(m（複素の倍精度）, (t, rem))]"""
    re, im = iv.mpf(0), iv.mpf(0); R = 0
    for k in range(K_):
        a, b = iv.mpf(0), iv.mpf(0)
        for (mr, mi, ma), (t, rem) in terms:
            x, y = t[k]; a += mr * x - mi * y; b += mr * y + mi * x
        hk = h ** k * (1 + 1e-12); H = iv.mpf([-hk if k % 2 else 0, hk]) if k else iv.mpf(1)
        re += H * a; im += H * b
    R = sum(m[2] * tr[1] for m, tr in terms) * (1 + 1e-9); R = iv.mpf([-R, R])
    return re + R, im + R


def table(types='abc', step=0.01, emax=3.115):
    """eta = √2 xi の箱ごとに：S(下界 aa, bb・上界 |ab|)、S0（同）、H の上界、P の数"""
    M = moments(); r2 = iv.sqrt(iv.mpf(2))
    G = dict(a=lambda: sub(ext_x(-4, 1), ext_y(-4, 1)), b=lambda: sub(ext_x(-5, 1), ext_y(-5, 2)), c=lambda: sub(ext_x(-6, 2), ext_y(-6, 3)))
    vs, nd = saturate([G[t]() for t in types]); Tp = [[Poly(v.get(J, {})) for J in range(-3, 6)] for v in vs]
    Y1, Y2 = ext_y(-4, 1), ext_y(-5, 2); Yp = [(Poly(Y1.get(J, {})), Poly(Y2.get(J, {}))) for J in range(-3, 6)]
    print('余分な式', types, '：(w-1) での割り算 %d 回' % nd)
    IM = {J: [[I(x) for x in m[:2][i]] for i in (0, 1)] for J, m in M.items()}
    n = int(np.ceil(emax / step)); out = []
    for b in range(n):
        c, h = (b + .5) * step, step / 2 * (1 + 1e-12)
        ci = iv.mpf(c); H = iv.mpf([-h, h]); box = iv.mpf([c - h - 1e-15, c + h + 1e-15])
        W = {p: (iv.cos(p * ci / 2), iv.sin(p * ci / 2)) for p in range(-16, 17)}
        B = {}
        for J in range(-5, 6):
            r = []
            for i in (0, 1):
                v = iv.mpf(0); d = iv.mpf(0); t = iv.mpf(1); td = iv.mpf(1)   # Σ(-1)^k eta^{2k}/(2k)! M
                e2, b2 = ci * ci, box * box; tb = box
                for k in range(NM):
                    v += t * IM[J][i][k]
                    t = -t * e2 / ((2 * k + 1) * (2 * k + 2))
                    if k + 1 < NM:                        # 導関数の k+1 番の項：(-1)^{k+1} eta^{2k+1}/(2k+1)!
                        d += -tb * IM[J][i][k + 1]; tb = -tb * b2 / ((2 * k + 2) * (2 * k + 3))
                rem = float(M[J][2 + i]) * (3 * (c + h)) ** (2 * NM - 1) * 3 / factorial(2 * NM - 1) * 1.01
                R = iv.mpf([-rem, rem]); v = v + R + H * (d + R)
                r.append(v * r2 if i == 0 else v)
            B[J] = r
        one = (iv.mpf(1), iv.mpf(0), 1.0); Y = [tuple(assemble([(one, q.taylor(W, h))], h) for q in aq) for aq in Yp]
        V = []                                            # 9 行 × (a, b) × (re, im)
        for j, J in enumerate(range(-3, 6)):
            V.append([(B[J][i] + Y[j][0][0] * B[-4][i] + Y[j][1][0] * B[-5][i], Y[j][0][1] * B[-4][i] + Y[j][1][1] * B[-5][i]) for i in (0, 1)])
        T = [[p.taylor(W, h) for p in row] for row in Tp]        # m × 9
        Tc = np.array([[complex(float(mp.mpf(x.mid)), float(mp.mpf(y.mid))) for x, y in (t[0][0] for t in row)] for row in T])
        Mi = np.linalg.inv(np.linalg.cholesky(Tc.conj() @ Tc.T))   # 近い正規直交化。区間では、できた物の Gram を測り直す
        U = []
        for r in range(len(Tp)):
            row = []
            for j in range(9):
                ms = [np.conj(Mi[r, q]) for q in range(len(Tp))]
                row.append(assemble([((iv.mpf(float(m.real)), iv.mpf(float(m.imag)), abs(m) * (1 + 1e-12)), T[q][j]) for q, m in enumerate(ms)], h))
            U.append(row)
        dot = lambda f, g: (sum((x[0] * y[0] + x[1] * y[1] for x, y in zip(f, g)), iv.mpf(0)), sum((x[0] * y[1] - x[1] * y[0] for x, y in zip(f, g)), iv.mpf(0)))
        ab = lambda z: iv.sqrt(sq(z[0]) + sq(z[1])); e = iv.mpf(0)
        for r in range(len(U)):
            for q in range(len(U)):
                g = dot(U[r], U[q]); e += sq(g[0] - (1 if r == q else 0)) + sq(g[1])
        e = iv.mpf(up(iv.sqrt(e))); assert up(e) < .5, (c, up(e))
        Va, Vb = [v[0] for v in V], [v[1] for v in V]
        s0 = [dot(Va, Va)[0], dot(Vb, Vb)[0], dot(Va, Vb)]
        Ya, Yb = [dot(u, Va) for u in U], [dot(u, Vb) for u in U]
        na, nb = (sum((sq(z[0]) + sq(z[1]) for z in y), iv.mpf(0)) for y in (Ya, Yb))
        cr = dot(Ya, Yb); f = e / (1 - e)
        Haa, Hbb = na * (1 + f), nb * (1 + f)             # 上界に使う（G^-1 <= 1/(1-e)）
        slack = iv.mpf(up(iv.sqrt(na * nb) * f))
        off = (s0[2][0] - cr[0], s0[2][1] - cr[1])
        S = (lo((s0[0] - Haa) / r2), lo((s0[1] - Hbb) / r2), up((ab(off) + slack) / r2))
        S0 = (lo(s0[0] / r2), lo(s0[1] / r2), up(ab(s0[2]) / r2))
        q2 = iv.mpf(LINE_RHO) ** 2; orho = (q2 * s0[2][0] - cr[0], q2 * s0[2][1] - cr[1])
        Rh = (lo((q2 * s0[0] - Haa) / r2), lo((q2 * s0[1] - Hbb) / r2), up((ab(orho) + slack) / r2))
        out.append((c - h, c + h) + S + S0 + Rh)
    return np.array(out), M


def sq(x):
    a, b = mp.mpf(x.a), mp.mpf(x.b); y = x * x
    return iv.mpf([0, y.b]) if a <= 0 <= b else y


def eig2(p, t, q):
    return ((p + t) - np.sqrt((p - t) ** 2 + 4 * q * q)) / 2


def far_norm(M, e0=3.1, e1=6.5, st=.02):
    """eta in [e0, e1] の箱ごとの、1 つの波についての ||A*|| の上界（a, b）。中心の値＋偏差×∫|tau f|"""
    r2 = iv.sqrt(iv.mpf(2)); out = []; IM = {J: [[I(x) for x in m[:2][i]] for i in (0, 1)] for J, m in M.items()}
    for b in range(int(np.ceil((e1 - e0) / st))):
        c = e0 + (b + .5) * st; e2 = iv.mpf(c) ** 2; f = {}
        for J in range(-5, 6):
            f[J] = []
            for i in (0, 1):
                v = iv.mpf(0); t = iv.mpf(1); sup = (3 - abs(J) / 2) * float(M[J][2 + i])
                for k in range(NM):
                    v += t * IM[J][i][k]; t = -t * e2 / ((2 * k + 1) * (2 * k + 2))
                rem = float(M[J][2 + i]) * (3 * c) ** (2 * NM) / factorial(2 * NM) * 1.01
                f[J].append((max(abs(lo(v)), abs(up(v))) + rem + st / 2 * sup * 1.01) * (sqrt(2) if i == 0 else 1) * (1 + TOL))
        out.append([sqrt(sum((f[J][i] + (abs(EXT[1][J + 3]) * f[-4][i] + abs(EXT[2][J + 3]) * f[-5][i] if J <= 2 else 0)) ** 2 for J in range(-3, 6)) / sqrt(2)) for i in (0, 1)])
    return e0, st, np.array(out)


def combine(tab, M, rs=None):
    """(kappa, r) の箱。主な 2 つ（l=0,-1。|xi|<π/√2 の内だけ）を 2 次形式で、残りを大きさで引く"""
    st = (tab[-1][0] - tab[0][0]) / (len(tab) - 1); top = len(tab) * st - 1e-6; f0, fs, fn = far_norm(M)
    L1 = lambda J, i: M[J][2 + i] * (sqrt(2) if i == 0 else 1) * (1 + TOL)
    CB = [sqrt(sum((L1(J, i) + (abs(EXT[1][J + 3]) * L1(-4, i) + abs(EXT[2][J + 3]) * L1(-5, i) if J <= 2 else 0)) ** 2 for J in range(-3, 6)) / sqrt(2)) for i in (0, 1)]

    def cb(e, i):                                          # 波の箱 eta=e での ||A*|| の上界
        return fn[int((e[0] - f0) / fs):int((e[1] - f0) / fs) + 1, i].max() if e[0] > f0 and e[1] < f0 + fs * len(fn) - 1e-6 else CB[i]
    kap = np.concatenate([np.arange(0, 2.6, .05), np.arange(2.6, 3.0, .02), np.arange(3.0, 3.14, .002), [pi + 1e-12]])
    rs = np.array(rs) if rs is not None else np.concatenate([[2.346, 2.347, 2.348, 2.35, 2.354, 2.36, 2.37, 2.38], np.arange(2.4, 3.04, .04), [RHI]])
    X = sqrt(CB[0] ** 2 + CB[1] ** 2)
    res = dict(M=[9, None], S0=[9, None], R=[9, None]); loss = 0
    for r0, r1 in zip(rs[:-1], rs[1:]):
        eta = lambda a, b: (sqrt(2) * a / r1 - 1e-9, sqrt(2) * b / r0 + 1e-9); cl = [{}, {}]; low = dict(M=[9, 0], S0=[9, 0], R=[9, 0])
        for k0, k1 in zip(kap[:-1], kap[1:]):
            d0 = (1 - k0 ** 2 / 60, 1 - k1 ** 2 / 60); w = {}; e1 = eta(2 * pi - k1, 2 * pi - k0); use = e1[1] < min(top, pi - 1e-6)
            for i, (nm, p) in enumerate((('a', 5), ('b', 6))):
                q0, q1 = 2 * pi - k1, 2 * pi - k0
                rl, rh = (k0 / q1) ** p * (1 - q1 ** 2 / 60) / d0[0], (k1 / q0) ** p * (1 - q0 ** 2 / 60) / d0[1]
                rest = 0; put = lambda l, x: cl[i].__setitem__(l, max(cl[i].get(l, 0), x))
                for l in list(range(1, 60)) + list(range(-60, -1)):
                    a0, a1 = (k0 + 2 * pi * l, k1 + 2 * pi * l) if l > 0 else (-k1 - 2 * pi * l, -k0 - 2 * pi * l)
                    x = (k1 / a0) ** p * max(abs(1 - a0 ** 2 / 60), abs(1 - a1 ** 2 / 60)) / d0[1]; rest += x; put(l, x * cb(eta(a0, a1), i))
                x = 2 * k1 ** p / (60 * d0[1]) * (2 * pi * 58) ** (3 - p) / (2 * pi * (p - 3)); rest += x; put('far', x * CB[i])   # l の外（積分で）
                w[nm] = (1 / (1 + rh ** 2 + rest ** 2), 1 / (1 + rl ** 2), rl ** 2 / (1 + rl ** 2 + rest ** 2), rh ** 2 / (1 + rh ** 2))
                if not use:                                # l=-1 も残りの側へ（折り返しが在り得る）
                    put(-1, rh * cb(e1, i))
            e0 = eta(k0, k1)
            for nm, col in (('M', 2), ('S0', 5), ('R', 8)):
                acc = np.zeros(3)
                for o, e in ((0, e0),) + (((2, e1),) if use else ()):
                    i, j = max(0, int(e[0] / st)), int(e[1] / st); sl = tab[i:j + 1, col:col + 3]
                    p, t, q = sl[:, 0].min(), sl[:, 1].min(), sl[:, 2].max()
                    acc += [w['a'][o + (0 if p > 0 else 1)] * p, w['b'][o + (0 if t > 0 else 1)] * t, sqrt(w['a'][o + 1] * w['b'][o + 1]) * q]
                v = eig2(*acc) - 1e-9
                if v < low[nm][0]:
                    low[nm] = [v, round(float(k0), 4)]
        # 組 kappa どうしは残りの波を通して混ざるので、主の下限（kappa の最小）から、残りの l ごとの最大の和を引く
        ps = sqrt(sum(sum(c.values()) ** 2 for c in cl)); loss = max(loss, ps)
        # R：||P x||<=√(ρ²X²-v)+ps、||x||>=X-ps なので v>=2ρ(1+ρ)X·ps なら余弦 <= ρ
        for nm, (v, k) in low.items():
            val = v - 2 * LINE_RHO * (1 + LINE_RHO) * X * ps if nm == 'R' else sqrt(max(v, 0)) - ps
            if val < res[nm][0]:
                res[nm] = [float(val), (k, float(r0), ps)]
    return res, loss, CB


if __name__ == '__main__':
    a = sys.argv; ty = a[a.index('--types') + 1] if '--types' in a else 'abc'; st = float(a[a.index('--step') + 1]) if '--step' in a else .02
    t0 = time.time(); tab, M = table(ty, st); print('表 %d 箱 t=%.1f' % (len(tab), time.time() - t0), flush=True)
    if '--show' in a:
        for r in tab[::max(1, len(tab) // 12)]:
            print('  xi %.3f  下限 %.4f  s0 %.4f' % (r[0] / sqrt(2), sqrt(max(0, eig2(*r[2:5]))), sqrt(max(0, eig2(*r[5:8])))))
    res, loss, CB = combine(tab, M)
    print('一番小さい所（kappa, r, 残りの大きさ）：', {k: v[1] for k, v in res.items()}, '||A*||<=(%.3f, %.3f)' % tuple(CB))
    ok = (res['M'][0] >= LINE_M, res['R'][0] >= 0, res['S0'][0] >= LINE_S0)
    print('RESULT 型 %s 角度つきの下限 >= %.4f（線 %.3f）%s ／ 余弦 <= %.4f の余り %.4f %s ／ s0 >= %.4f（線 %.4f）%s  t=%.1f' % (
        ty, res['M'][0], LINE_M, 'OK' if ok[0] else 'NG', LINE_RHO, res['R'][0], 'OK' if ok[1] else 'NG', res['S0'][0], LINE_S0, 'OK' if ok[2] else 'NG', time.time() - t0))
