"""V-885-ori ②：45° の (R)。格子の波（周期 sqrt2 の線に沿う並進）ごとの小さい行列。式は 885_ori.md の 3 節。"""
import importlib
import os
import sys
from math import comb
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("885_ori_lib")
phi = L.phi
gx, gw = np.polynomial.legendre.leggauss(30)
S2 = np.sqrt(2)
NRM = 2 ** -0.25      # 線に沿う節点の間隔は sqrt2：l2 の和 = (1/sqrt2) ∫（単位の波 1 本あたり）
R0, R1 = 2.346, 3.066
F6 = [(-1) ** j * comb(6, j) for j in range(7)]
G7 = np.convolve(F6, [1, 6])


def pts(D):
    hi = 3 - abs(D) / 2
    kn = np.arange(-hi, hi + .5, 1.0)
    u = np.concatenate([(k + .5) + gx / 2 for k in kn[:-1]])
    w = np.tile(gw / 2, len(kn) - 1)
    f = phi(u - D / 2) * phi(u + D / 2) * S2 * w
    h = (phi(u - D / 2, 1) * phi(u + D / 2) - phi(u - D / 2) * phi(u + D / 2, 1)) * w
    return u, f, h


P = {D: pts(D) for D in range(-5, 6)}


def FH(D, om):
    u, f, h = P[D]
    c = np.cos(S2 * np.outer(om, u))
    return np.stack([c @ f, c @ h], 1) * NRM


def Vm(om, mode):
    """行 D = -3..5、列（値・法線の微分）。mode = 'sym'：列の延ばしと行の延ばしの平均（T を法として同じ）、'col'：列の延ばし。"""
    om = np.atleast_1d(om).astype(float)
    fi = om / S2
    out = np.stack([FH(D, om) for D in range(-3, 6)], 1).astype(complex if mode == "col" else float)
    e = (lambda k: np.cos(k * fi)) if mode == "sym" else (lambda k: np.exp(1j * k * fi))
    for D, E, k0 in ((-4, L.E1, 1), (-5, L.E2, 2)):
        F = FH(D, om)
        for i, c in enumerate(E):
            k = k0 + i
            out[:, k + D + 3, :] += c * e(k)[:, None] * F
    return out


def lipV():
    """||dV/dkappa||（Frobenius）の上界。"""
    A = np.zeros((9, 2))
    b0 = {}
    b1 = {}
    for D in P:
        u, f, h = P[D]
        b0[D] = 1.05 * NRM * np.array([abs(f).sum(), abs(h).sum()])
        b1[D] = 1.05 * NRM * np.array([(abs(S2 * u) * abs(f)).sum(), (abs(S2 * u) * abs(h)).sum()])
    for D in range(-3, 6):
        A[D + 3] += b1[D]
    for D, E, k0 in ((-4, L.E1, 1), (-5, L.E2, 2)):
        for i, c in enumerate(E):
            k = k0 + i
            A[k + D + 3] += abs(c) * (b1[D] + k / S2 * b0[D])
    return np.linalg.norm(A)


def Tm(om):
    """余分な式の行の空間の基底（実）：a = t f(X..)、b~ = (b - 7a)/(1 - cos phi)。U_j - j = -(1-cos) * fej。"""
    fi = np.atleast_1d(om) / S2
    n = len(fi)
    out = np.zeros((n, 9, 2))
    U, W = {}, {}
    for j in range(1, 8):
        U[j] = sum(np.cos((j - 1 - 2 * l) * fi) for l in range(j))
        W[j] = -sum((q - abs(p)) * np.cos(p * fi) for l in range(j) for q in [abs(j - 1 - 2 * l)] for p in range(-q + 1, q))
        W[j] = W[j] + np.zeros(n)
    for j in range(1, 7):
        out[:, j - 1, 0] += F6[j] * U[j] / 60
        out[:, j - 1, 1] -= 7 * F6[j] * W[j]
    for j in range(2, 8):
        out[:, j - 2, 1] += G7[j] * W[j]
    # t^1 の項：b は j >= 2 からしか無い（G7[1] = 0）。a の t^2 の係数は F6[1] U_1、U_1 = 1、W_1 = 0
    return out


def lipT():
    A = np.zeros((9, 2))
    for j in range(1, 8):
        ns = [abs(j - 1 - 2 * l) for l in range(j)]
        dU = sum(ns) / S2
        dW = sum((q - abs(p)) * abs(p) for q in ns for p in range(-q + 1, q)) / S2
        if j < 7:
            A[j - 1, 0] += abs(F6[j]) * dU / 60
            A[j - 1, 1] += 7 * abs(F6[j]) * dW
        if j > 1:
            A[j - 2, 1] += abs(G7[j]) * dW
    return np.linalg.norm(A, axis=0)


def sv2(A):
    """n×9×2 の 2 つの特異値（大, 小）。2×2 の Gram から。"""
    a = (abs(A[:, :, 0]) ** 2).sum(1); d = (abs(A[:, :, 1]) ** 2).sum(1)
    b = (A[:, :, 0].conj() * A[:, :, 1]).sum(1)
    q = np.sqrt((a - d) ** 2 / 4 + abs(b) ** 2)
    return np.sqrt((a + d) / 2 + q), np.sqrt(np.maximum((a + d) / 2 - q, 0))


def table(n=60000):
    """kappa in [0, pi/sqrt2] の箱ごとの 下 sigma・s0・上 smax・rho。"""
    K0 = np.pi / S2
    dl = K0 / n
    mid = (np.arange(n) + .5) * dl
    LV, LT = lipV(), lipT()
    res = []
    for q in range(0, n, 5000):
        om = mid[q:q + 5000]
        Q, Rr = np.linalg.qr(Tm(om))
        # T の列を LT で尺度して、射影の動き <= ||dT D|| / sigma_min(T D)
        D = 1 / LT
        smin = sv2(Tm(om) * D)[1]
        dP = np.sqrt(2) * (dl / 2) / smin
        r = []
        for mode in ("sym", "col"):
            V = Vm(om, mode)
            S, s = sv2(V)
            p = V - Q @ (np.swapaxes(Q, 1, 2) @ V)
            sg = sv2(p)[1]
            eV = LV * dl / 2 + 1e-10
            r.append((sg - eV - S * dP - 1e-10, s - eV, S + eV, dP))
        V = Vm(om, "col")
        a, b = V[:, :, 0], V[:, :, 1]
        # rho：range(V) と range(T) の最大の余弦。||Q* V (V*V)^(-1/2)||
        u1 = a / np.linalg.norm(a, axis=1)[:, None]
        b2 = b - u1 * (u1.conj() * b).sum(1)[:, None]
        u2 = b2 / np.linalg.norm(b2, axis=1)[:, None]
        C = np.swapaxes(Q, 1, 2) @ np.stack([u1, u2], 2)
        rho = np.linalg.norm(C, 2, axis=(1, 2)) + dP + (LV * dl / 2 + 1e-10) / r[1][1] + 1e-10
        res.append(np.stack([r[0][0], r[1][1], r[1][2], rho]))
    return np.concatenate(res, 1), dl, (LV, LT)


def sparse(v, fn):
    """区間の min/max の表（2 冪）。"""
    t = [v]
    while 2 ** len(t) <= len(v):
        h = 2 ** (len(t) - 1)
        t.append(fn(t[-1][:-h], t[-1][h:]))
    return t


def query(t, fn, i, j):
    lv = np.floor(np.log2(j - i + 1)).astype(int)
    out = np.empty(i.shape)
    for q in np.unique(lv):
        m = lv == q
        out[m] = fn(t[q][i[m]], t[q][j[m] - 2 ** q + 1])
    return out


def Sbig(n=40000, top=20.0):
    """kappa in [pi/sqrt2, top] での ||V|| の上（箱）。その外は全体の上 S_all。"""
    dl = (top - np.pi / S2) / n
    om = np.pi / S2 + (np.arange(n) + .5) * dl
    S = np.concatenate([sv2(Vm(om[q:q + 5000], "col"))[0] for q in range(0, n, 5000)]) + lipV() * dl / 2 + 1e-10
    return S, dl


def main(nt=1500, nr=180):
    tab, dl, lips = table()
    n = tab.shape[1]
    K0 = np.pi / S2
    print("Lipschitz V %.3f  T %s、箱の数 %d" % (lips[0], lips[1], n))
    tm = [sparse(tab[0], np.minimum), sparse(tab[1], np.minimum), sparse(tab[2], np.maximum), sparse(tab[3], np.maximum)]
    SB, dS = Sbig()
    Smax = tab[2].max()
    tb = np.linspace(0, np.pi, nt + 1)
    rb = np.linspace(R0, R1, nr + 1)
    t0, r0 = np.meshgrid(tb[:-1], rb[:-1], indexing="ij")
    t1, r1 = np.meshgrid(tb[1:], rb[1:], indexing="ij")
    sg2 = np.zeros_like(t0); s02 = np.zeros_like(t0); num = np.zeros_like(t0); den0 = np.zeros_like(t0)
    # 尾：|kappa| > K0。格子の波へ折り返す組 m != 0（kappa = eta + sqrt2 pi m、m は正負の両方）。
    # m の帯ごとに sup_theta (sum_k w_k^2 S^2)^(1/2) を取り、m で足す
    band = {}
    for k in range(-12, 13):
        wl0, wh0 = L.w2box(tb[:-1], tb[1:], k, 0)
        wl1, wh1 = L.w2box(tb[:-1], tb[1:], k, 1)
        lo = np.minimum(wl0, wl1)[:, None]; hi = np.maximum(wh0, wh1)[:, None]
        a, b = t0 + 2 * np.pi * k, t1 + 2 * np.pi * k
        x0 = np.minimum(abs(a), abs(b)); x1 = np.maximum(abs(a), abs(b))
        k0, k1 = x0 / r1, x1 / r0                       # |kappa| の幅
        inside = k1 < K0
        some = k0 < K0
        i = np.clip((k0 / dl).astype(int) - 1, 0, n - 1); j = np.clip((k1 / dl).astype(int) + 1, 0, n - 1)
        q = [query(tm[c], fn, i, j) for c, fn in ((0, np.minimum), (1, np.minimum), (2, np.maximum), (3, np.maximum))]
        sg2 += np.where(inside, lo * np.maximum(q[0], 0) ** 2, 0)
        s02 += np.where(inside, lo * np.maximum(q[1], 0) ** 2, 0)
        if k == 0:
            rho0, den0 = q[3], lo * np.maximum(q[1], 0) ** 2
        else:                                           # rho_k^2 <= 1 で上から（主の波だけ rho を使う）
            num += np.where(some, hi * q[2] ** 2 * np.minimum(q[3], 1) ** 2, 0)
        sgn = np.sign(k) if k else 0
        if k:
            i = np.clip(((k0 - K0) / dS).astype(int) - 1, 0, len(SB) - 1)
            Sk = np.where(k1 > 19.9, Smax, np.maximum.accumulate(SB[::-1])[::-1][i])   # 右からの最大（単調にした上）
            for m in range(1, 40):
                hit = (k1 >= (2 * m - 1) * K0) & (k0 <= (2 * m + 1) * K0)
                if hit.any():
                    band.setdefault((sgn, m), np.zeros_like(t0))
                    band[(sgn, m)] += np.where(hit, hi * Sk ** 2, 0)
    tail = sum(np.sqrt(v.max()) for v in band.values())
    # |k| > 12：|kappa| > 23。重み <= (1/11.5)^5*(1.2*(1+xi^2/60)) の和
    rest = sum(2 * (np.pi / (2 * np.pi * k - np.pi)) ** 5 * 1.2 * (1 + (2 * np.pi * k + np.pi) ** 2 / 60) for k in range(13, 4000)) * Smax
    tail += rest * 1.01 + 1e-6
    print("尾（格子の波の折り返し）の上 %.5f（帯 m = ±1：%s）" % (tail, {k: round(float(np.sqrt(v.max())), 5) for k, v in band.items() if k[1] == 1}))
    for name, v in (("角度つきの下限", sg2), ("s0（跡の行だけ）", s02)):
        z = np.sqrt(v)
        i = np.unravel_index(np.argmin(z), z.shape)
        print("%s >= %.4f - %.4f = %.4f   箱 theta [%.4f, %.4f], r [%.4f, %.4f]" % (name, z[i], tail, z[i] - tail, t0[i], t1[i], r0[i], r1[i]))
    r2 = np.sqrt((rho0 ** 2 * den0 + num) / (den0 + num))          # 主の波の外は大きい側へ
    r2 = np.where(rho0 ** 2 * num <= num, r2, 1)
    dd = np.sqrt(den0)
    rho = (r2 * np.sqrt(den0 + num) + tail) / (np.sqrt(den0 + num) - tail)
    i = np.unravel_index(np.argmax(rho), rho.shape)
    print("rho1 <= %.4f   箱 theta [%.4f, %.4f], r [%.4f, %.4f]" % (rho[i], t0[i], t1[i], r0[i], r1[i]))


if __name__ == "__main__":
    main()
