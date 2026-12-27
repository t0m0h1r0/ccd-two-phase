"""V-885-ori ①：(N)。結び＋補間の和を、折り返しの組ごとに上から抑える。式は 885_ori.md の 2 節。
全部の量は「絶対値の上」で、箱（法線の角 al・波 kappa・間隔 r）の中の最大を、1 変数の表の区間の最大で囲む。"""
import importlib
import os
import sys

import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("885_ori_lib")
phi, phihat = L.phi, L.phihat
R0, R1 = 2.346, 3.066
QC = (1.0, 4 / 15, 3 / 50, 19727 / 1512000)          # 1/phihat を 6 次まで合わせる 7 点の核：sum QC_j (2-2cos)^j
K1, DK = 60.0, 0.01                                   # 波の表の端と幅
NK = int(round(K1 / DK))
UP = 1 + 1e-9                                         # 丸めの足し（相対）
PI2 = 2 * np.pi
CAP = 40.0


# ---------- 1 変数の表：|f| の区間の最大 ----------
class Tab:
    """偶または奇の f の |f| を、|x| の格子（幅 g）の箱ごとに |f_c| + |f'_c| g/2 + M2 g^2/8 で上から持つ。"""

    def __init__(self, f, df, M2, top, g=1e-3):
        n = int(np.ceil(top / g)) + 2
        x = (np.arange(n) + .5) * g
        v = (abs(f(x)) + abs(df(x)) * g / 2 + M2 * g * g / 8) * UP + 1e-13
        self.g, self.n, self.t = g, n, [v]
        while 2 ** len(self.t) <= n:
            h = 2 ** (len(self.t) - 1)
            self.t.append(np.maximum(self.t[-1][:-h], self.t[-1][h:]))

    def __call__(self, a, b):
        """|f| の [a, b]（符号つき）での上。"""
        lo = np.where((a <= 0) & (b >= 0), 0.0, np.minimum(abs(a), abs(b)))
        hi = np.maximum(abs(a), abs(b))
        i = np.maximum((lo / self.g - 1e-6).astype(int), 0)
        j = (hi / self.g + 1e-6).astype(int)
        assert j.max() < self.n
        lv = np.floor(np.log2(j - i + 1)).astype(int)
        out = np.empty(i.shape)
        for q in np.unique(lv):
            m = lv == q
            out[m] = np.maximum(self.t[q][i[m]], self.t[q][j[m] - 2 ** q + 1])
        return out


def y_(x):
    return 2 - 2 * np.cos(x)


def q0(x):
    y = y_(x)
    return QC[0] + y * (QC[1] + y * (QC[2] + y * QC[3]))


def q1(x):
    y = y_(x)
    return (QC[1] + y * (2 * QC[2] + 3 * y * QC[3])) * 2 * np.sin(x)


def q2(x, e=1e-5):
    return (q1(x + e) - q1(x - e)) / (2 * e)


def ph1(x):
    """phihat の 1 階（x > 0）。小さい x は級数でなく積分で。"""
    out = np.empty_like(x)
    s = x < 1.0
    gx, gw = np.polynomial.legendre.leggauss(12)
    u = np.concatenate([(k + .5) + gx / 2 for k in range(-3, 3)])
    w = np.tile(gw / 2, 6) * phi(u)
    out[s] = -np.sin(np.outer(x[s], u)) @ (w * u)
    X = x[~s]
    S, C = 2 * np.sin(X / 2), np.cos(X / 2)
    g = 1 - X * X / 60
    out[~s] = 6 * S ** 5 * C * X ** -6 * g - 6 * S ** 6 * X ** -7 * g - S ** 6 * X ** -5 / 30
    return out


def ph2(x, e=1e-4):
    return (ph1(x + e) - ph1(np.maximum(x - e, 1e-9))) / (e + np.minimum(x, e))


QB = [3 ** n * q0(np.pi) for n in range(4)]           # Bernstein：次数 3 の三角多項式の n 階 <= 3^n max|q|
MOM = [1.0, .62, .54, .62]                            # ∫|x|^n phi の上（n = 0..3。下の selfcheck で見る）
TOP = K1 + PI2 * 14 + 2
TQ0 = Tab(q0, q1, QB[2], K1 + 2)
TQ1 = Tab(q1, q2, QB[3], K1 + 2)
TF0 = Tab(phihat, ph1, MOM[2], TOP)
TF1 = Tab(ph1, ph2, MOM[3], TOP)
_M2P = QB[2] + 2 * QB[1] * MOM[1] + QB[0] * MOM[2]
_M3P = QB[3] + 3 * QB[2] * MOM[1] + 3 * QB[1] * MOM[2] + QB[0] * MOM[3]
P1 = lambda x: q1(x) * phihat(x) + q0(x) * ph1(x)
P2 = lambda x, e=1e-4: (P1(x + e) - P1(np.maximum(x - e, 1e-9))) / (e + np.minimum(x, e))
TU0 = Tab(lambda x: 1 - q0(x) * phihat(x), P1, _M2P, K1 + 2, 2e-4)      # |1 - q phihat|
TU1 = Tab(P1, P2, _M3P, K1 + 2, 2e-4)
TS = Tab(lambda x: 2 * np.sin(x / 2), lambda x: np.cos(x / 2), .5, K1 + 2)          # |2 sin(x/2)|
TE = Tab(lambda x: np.sqrt(37 + 12 * np.cos(x)), lambda x: -6 * np.sin(x) / np.sqrt(37 + 12 * np.cos(x)), 9., K1 + 2)


# ---------- 波の重み V：スプラインの空間を、間隔・位相に依らない波の重みで覆う ----------
def tw(k):
    k = abs(k)
    return np.minimum(CAP, np.maximum(1, (k / 1.3) ** 4)) * np.maximum(1, k / 8) ** 2


def Vup(der, nr=72, J=32):
    """箱 kappa in [j DK, (j+1) DK]、r in [R0, R1] での V = w_0 sum_j w_j t_j/t_0 の上（w は同じ theta の組、j は正負の両方）。"""
    p = 5 if der else 6
    a = np.arange(NK) * DK
    b = a + DK
    out = np.zeros(NK)
    for rr in range(nr):
        ra, rb = R0 + (R1 - R0) * rr / nr, R0 + (R1 - R0) * (rr + 1) / nr
        x0, x1 = a * ra, b * rb
        k0 = np.round((x0 + x1) / 2 / PI2)
        th0, th1 = x0 - PI2 * k0, x1 - PI2 * k0
        thi = np.maximum(abs(th0), abs(th1))
        tlo = np.where((th0 <= 0) & (th1 >= 0), 0, np.minimum(abs(th0), abs(th1)))
        lo, hi = {}, {}
        for j in range(-J, J + 1):
            if j == 0:
                lo[j] = hi[j] = 1.0
                continue
            A, B = th0 + PI2 * j, th1 + PI2 * j
            m, M = np.minimum(abs(A), abs(B)), np.maximum(abs(A), abs(B))
            gm, gM = 1 - m * m / 60, 1 - M * M / 60
            hi[j] = (thi / m) ** p * np.maximum(abs(gm), abs(gM)) / (1 - thi ** 2 / 60)
            lo[j] = (tlo / M) ** p * np.where(gm * gM > 0, np.minimum(abs(gm), abs(gM)), 0) / (1 - tlo ** 2 / 60)
        slo = sum(lo[j] ** 2 for j in lo)
        W = {j: hi[j] / np.sqrt(slo - lo[j] ** 2 + hi[j] ** 2) for j in hi}
        tot = sum(W[j] * tw(np.maximum(abs(th0 + PI2 * j), abs(th1 + PI2 * j)) / ra) for j in W)
        w0 = np.zeros(NK)
        for j in W:
            w0 = np.where(k0 == j, W[j], w0)
        assert k0.max() <= J
        out = np.maximum(out, w0 * tot / tw(a))
    return out * UP + 1e-16


def high_part():
    """|kappa| > K1 の分：(sum w^2)^(1/2) と (sum kappa^2 w^2)^(1/2) の上（値・法線の微分のデータ）。"""
    res = []
    for p in (5, 6):
        e0 = e1 = 0.0
        # |xi| > K1*R0。theta <= pi、rho_k <= (pi/|xi|)^p (1 + xi^2/60)/(1 - pi^2/60)
        x = K1 * R0 + PI2 * np.arange(0, 200000)
        rho = (np.pi / x) ** p * (1 + x * x / 60) / (1 - np.pi ** 2 / 60)
        e0 = 2 * (rho ** 2).sum() * 1.001
        e1 = 2 * ((x / R0 + PI2 / R0) ** 2 * rho ** 2).sum() * 1.001
        res.append((np.sqrt(e0), np.sqrt(e1)))
    return res


# ---------- 補間 ----------
def interp(c0, c1, s0, s1, sVa, sVb, M=13):
    """sum_m sup_kappa ||A_m(kappa) V^(1/2)||、kappa >= 0（負の側は (kappa, m) -> (-kappa, -m) の共役で、m を正負とも足す事で入る）。"""
    ka = np.arange(NK) * DK
    kb = ka + DK
    x0, x1 = -kb * s1, -ka * s0                       # z1 = -kappa sin(al)
    w0, w1 = ka * c0, kb * c1                         # z2 = kappa cos(al)
    Qa, Qad, Qb, Qbd = TQ0(x0, x1), TQ1(x0, x1), TQ0(w0, w1), TQ1(w0, w1)
    ms = np.arange(-M, M + 1)
    f1 = [(TF0(x0 + PI2 * m, x1 + PI2 * m), TF1(x0 + PI2 * m, x1 + PI2 * m)) for m in ms]
    f2 = [(TF0(w0 + PI2 * m, w1 + PI2 * m), TF1(w0 + PI2 * m, w1 + PI2 * m)) for m in ms]
    A1 = np.array([Qa * f[0] for f in f1]); D1 = np.array([Qad * f[0] + Qa * f[1] for f in f1])
    A2 = np.array([Qb * f[0] for f in f2]); D2 = np.array([Qbd * f[0] + Qb * f[1] for f in f2])
    tot, top = 0.0, []
    for i, m1 in enumerate(ms):
        mu = PI2 * np.maximum(abs(m1 * c0 + ms * s0), np.maximum(abs(m1 * c1 + ms * s1), np.maximum(abs(m1 * c0 + ms * s1), abs(m1 * c1 + ms * s0))))[:, None]
        h = A1[i] * A2
        hp = c1 * D1[i] * A2 + s1 * A1[i] * D2
        v = np.sqrt((h ** 2 * (1 + mu ** 2)) * sVa ** 2 + (hp ** 2 + (h + mu * hp) ** 2) * sVb ** 2).max(1)
        if m1 == 0:
            u1, u2, d1, d2 = TU0(x0, x1), TU0(w0, w1), TU1(x0, x1), TU1(w0, w1)
            e = u1 + u2 + u1 * u2
            hq = c1 * d1 * (1 + u2) + s1 * d2 * (1 + u1)
            v[M] = np.sqrt(e ** 2 * sVa ** 2 + (e ** 2 + hq ** 2) * sVb ** 2).max()
        tot += v.sum()
        top.append(v.max())
    # |m|_inf > M の残り：|X| >= 2 pi |m| - kappa、|mu| = |X.nu| <= |X1| + |X2|。帯ごとに和
    rest = 0.0
    G = lambda X: 1.0 * (64 / X ** 6 + 64 / 60 / X ** 4)                      # |phihat| の上
    Gd = lambda X: G(X) * (6 / X + 3.0) + 2.2 / X ** 5                        # |phihat'| の上（6 cos/(2 sin) の代わりに sigma^5 <= 32 で 6*32 = 3*64）
    for lo, hi in ((0, 1.6), (1.6, 2.4), (2.4, 5), (5, 12), (12, 24), (24, 40), (40, K1)):
        j = slice(int(lo / DK), int(hi / DK))
        sv = max(sVa[j].max(), sVb[j].max())
        qa = (Qa[j] + Qad[j]).max() * (Qb[j] + Qbd[j]).max()
        X = PI2 * np.arange(M + 1, 4000) - hi
        far = 2 * ((1 + X) * (G(X) + Gd(X))).sum() + 1e-9
        near = 12.0                                                            # sum_m2 sup (1+|X2|)(|phihat|+|phihat'|) の上（selfcheck）
        rest += 2 * 4 * sv * qa * far * (near + far + (hi - lo))
    return tot, rest, max(top)


# ---------- 結び：x の向きの延ばし（1 行に 1 節点）。y の向きは角 pi/2 - al ----------
def mu2(al0, al1, side, nu=600):
    """外の節点の跡 ∫(phi^2 + (d_n phi)^2) の上。side = 0：e >= 0、1：e >= max(c, s)（e <= s なら y の向きの距離 1 が在る）。角は鏡で [pi/4, pi/2] へ。"""
    flip = al1 <= np.pi / 4 + 1e-12
    a0, a1 = (np.pi / 2 - al1, np.pi / 2 - al0) if flip else (al0, al1)
    s0, s1, c0, c1 = np.sin(a0), np.sin(a1), max(np.cos(a1), 0), np.cos(a0)
    e = 0.0 if side == 0 else s0
    u = np.linspace(-3, 3, nu + 1)
    ul, uh = u[:-1], u[1:]
    v = 2 + np.where(uh <= 2, (e + c0 * (2 - uh)) / s1, (e - c1 * (uh - 2)) / np.where(e > c1 * (uh - 2), s1, s0))
    fu = np.maximum(phi(ul), phi(uh)) + 1e-4 * 0 + (abs(ul + uh) < 1e-9) * 1e-3
    du = np.maximum(abs(phi(ul, 1)), abs(phi(uh, 1))) + .91 * (uh - ul)         # |phi''| <= .91（最大 .9024）
    du = np.minimum(du, .45) * (fu > 0)
    fv, dv = phi(v), abs(phi(v, 1))
    dv = np.where(v < 1, .45, dv) * (v < 3)
    return ((fu * fv) ** 2 + (c1 * du * fv + s1 * fu * dv) ** 2).sum() * (6 / nu) / s0 * UP


def sieve(g, idl):
    """間隔が 1/idl 以上の点 s_j での sum_j |F(s_j)|^2 の、sum |fhat|^2/V に対する上：∫g/2pi + Var(g) idl/2。
    g は箱ごとの上の段（正負の両方の波。片側の和を 2 倍）。段の各区間を、変換の台が (-1/idl, 1/idl) の
    Beurling–Selberg の上の関数（積分 = 長さ + 2 pi idl）で覆うと、違う点どうしの積が 0 になり、対角だけが残る。"""
    I = 2 * g.sum() * DK
    var = 2 * (abs(np.diff(g)).sum() + g[-1])
    return (I / PI2 + var * idl / 2) * UP


def tie_x(al0, al1, Va, Vb, HP, drop_negative=False):
    """x の向きの延ばし（距離 1・2）の ||R|| ||G|| の上。"""
    s0, s1, c0, c1 = np.sin(al0), np.sin(al1), max(np.cos(al1), 0), np.cos(al0)
    ka = np.arange(NK) * DK
    kb = ka + DK
    Q1, Q1d, Q2, Q2d = TQ0(ka * s0, kb * s1), TQ1(ka * s0, kb * s1), TQ0(ka * c0, kb * c1), TQ1(ka * c0, kb * c1)
    S, E6 = TS(ka * s0, kb * s1), TE(ka * s0, kb * s1)
    # 台が Γ の上で重なる行の差 k：k < 6、k < (c+s)/s（角の弦の長さ）、k < 7c/s（|dp| >= k s/c - 1 < 6）
    cl = min(6.0, 7 * c1 / s0 if s0 > 0 else 6.0, (c1 + s0) / s0 if s0 > 0 else 6.0)
    num = 2 * (int(np.ceil(cl - 1e-12)) - 1) + 1
    csum = max(np.cos(a) + np.sin(a) for a in (al0, al1, min(max(np.pi / 4, al0), al1)))
    out = []
    for dist in (1, 2):
        if dist == 2 and 2 * c1 < s0:                  # e <= 2c と e >= s が両立しない：距離 2 は無い
            out.append((0.0, 0, 0, 0))
            continue
        E = S ** 6 if dist == 1 else S ** 6 * E6
        dE = 6 * S ** 5 if dist == 1 else 6 * S ** 5 * E6 + 6 * S ** 6
        tau = Q1 * E * Q2
        tp = c1 * (Q1d * E + Q1 * dE) * Q2 + s1 * Q1 * E * Q2d
        d = 2 * csum + (.5 if dist == 1 else 1.5) * c1
        idl = 1 / (1 / c1 - s1) if c1 > 0 else 0       # 1/(節点の s の間隔の下)：s_q = q/c - (s/c) d、d の幅 <= c
        G = np.sqrt(sieve(Va * tau ** 2 + Vb * (tau * d + tp) ** 2, idl)) + c1 / 2 * np.sqrt(sieve(Vb * tau ** 2, idl))
        l1 = q0(np.pi) ** 2 * 64 * (1 if dist == 1 else 7)
        (a0, a1), (b0, b1) = HP
        far = l1 * (np.sqrt(a0 ** 2 * idl + a0 * a1) + (d + c1 + 9) * np.sqrt(b0 ** 2 * idl + b0 * b1))
        out.append((np.sqrt(mu2(al0, al1, dist - 1) * num) * (G + far), G, far, num))
    return out


def axis(Va, Vb, HP):
    """格子に平行な線：線の上の行（d = -2）の節点だけが、線に沿う延ばし（距離 1）を持ち得る。中外の替わり 3 回までで 3 節点まで。"""
    ka = np.arange(NK) * DK
    tau = TQ0(ka, ka + DK) * TS(ka, ka + DK) ** 6 * 1.0
    N0 = ((Va + 4 * Vb) * tau ** 2).sum() * DK * 2 / PI2
    (a0, a1), (b0, b1) = HP
    far = q0(np.pi) * 64 * (np.sqrt(a0 * a1) + 2 * np.sqrt(b0 * b1))
    R = np.sqrt(1 / 90 ** 2 + 1 / 20 ** 2)
    full = np.sqrt(((Va + 4 * Vb) * tau ** 2).max())
    return R * np.sqrt(3) * (np.sqrt(N0) + far), R * (full + 2 * far)


def selfcheck():
    x = np.linspace(-3, 3, 600001); y = phi(x)
    assert y.min() >= -1e-15
    for n in range(4):
        assert np.trapezoid(abs(x) ** n * y, x) < MOM[n] + 1e-6, n
    assert abs(phi(x, 1)).max() < .45 and abs(phi(x, 2)).max() <= .91
    i = np.linspace(.9, 3, 9999); assert np.all(np.diff(abs(phi(i, 1))) <= 1e-12) and np.all(np.diff(phi(i)) <= 1e-12)
    z = np.linspace(.01, 59, 5001)
    assert np.all(abs(ph1(z) - (phihat(z + 1e-5) - phihat(z - 1e-5)) / 2e-5) < 1e-8)
    m = np.arange(-20, 21)
    best = 0
    for o in np.linspace(0, PI2, 200):
        X = o + PI2 * m
        lo = abs(X) + 1.0
        best = max(best, ((1 + abs(X)) * (TF0(X, X) + TF1(X, X))).sum())
    print("near の和 %.2f（<= 4 で、12 は動きの分の余り）" % best)
    assert best < 4


def main(nb=80, part=None):
    selfcheck()
    Va, Vb = Vup(1), Vup(0)
    HP = high_part()
    print("V の最大 %.4f %.4f、|kappa| > %g の分 %s" % (Va.max(), Vb.max(), K1, HP))
    sVa, sVb = np.sqrt(Va), np.sqrt(Vb)
    # 補間の、|kappa| > K1 の分：||R|| <= 2、核の l1 = q(pi)^2、節点は単位の長さに 24 個まで
    (a0, a1), (b0, b1) = HP
    ih = 2 * q0(np.pi) ** 2 * np.sqrt(24) * (np.sqrt(a0 ** 2 + 2 * a0 * a1) + 8.5 * np.sqrt(b0 ** 2 + 2 * b0 * b1)) + a0 + b0
    print("補間の |kappa| > K1 の分 %.5f" % ih)
    al = np.pi / 4 + np.pi / 4 * np.arange(nb + 1) / nb
    al[-1] = np.pi / 2
    worst = (0,)
    for i in range(nb):
        if part and i % part[1] != part[0]:
            continue
        A, B = al[i], al[i + 1]
        c0, c1, s0, s1 = max(np.cos(B), 0), np.cos(A), np.sin(A), np.sin(B)
        I, rest, top = interp(c0, c1, s0, s1, sVa, sVb)
        X = tie_x(A, B, Va, Vb, HP)
        Y = tie_x(np.pi / 2 - B, np.pi / 2 - A, Va, Vb, HP)
        T = sum(v[0] for v in X + Y)
        tot = I + rest + ih + T
        if tot > worst[0]:
            worst = (tot, A, B, I + rest + ih, T)
        if i % (nb // 20) == nb // 20 - 1 or i == 0:
            print("al [%.4f, %.4f] 補間 %.4f (残り %.5f) 結び x1 %.4f x2 %.4f y1 %.4f y2 %.4f 和 %.4f   (G %.2f far %.3f 数 %d)" % (
                A, B, I + rest + ih, rest, X[0][0], X[1][0], Y[0][0], Y[1][0], tot, *X[0][1:]), flush=True)
    print("斜めの線の和の最大 %.4f 箱 [%.4f, %.4f] 補間 %.4f 結び %.4f" % worst)
    ax3, axf = axis(Va, Vb, HP)
    print("格子に平行：結び（3 節点まで）%.4f、（1 行の全部。延ばしの向き 1 つ）%.4f" % (ax3, axf))
    I, rest, _ = interp(0.0, 0.0, 1.0, 1.0, sVa, sVb)
    print("格子に平行：補間 %.4f、和 %.4f" % (I + rest + ih, I + rest + ih + ax3))
    print("線 1/sqrt2 = 0.7071。余り：斜め %.4f、平行 %.4f" % (np.sqrt(.5) - worst[0], np.sqrt(.5) - (I + rest + ih + ax3)))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 80)
