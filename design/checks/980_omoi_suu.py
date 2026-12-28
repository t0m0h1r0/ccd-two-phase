"""#980 中が重い滴の直した波：紙の式の、小さい数の確かめ（固有の形、chi の模型、直しの場の作り）。
模型の決めは 980_omoi_kotae.md の C3。走りの記録は読まない。"""
import sys
import numpy as np
from math import comb as _comb


def comb(n, k):
    return 1. if k == 0 else float(_comb(int(n), int(k)))


def iv(n, z):
    """I_n(z) 整数の次数、複素の引数（冪の和。|z| <~ 12 で使う）"""
    n = abs(int(n)); z = np.asarray(z, complex); t = np.ones_like(z)
    for j in range(1, n + 1): t = t * z / 2 / j
    o = t.copy(); w = z * z / 4
    for j in range(1, 80):
        t = t * w / (j * (j + n)); o = o + t
    return o


_t = np.arange(0, 12, .05); _w = np.full(_t.size, .05); _w[0] = .025


def kv(n, z):
    """K_n(z) = int_0^inf exp(-z cosh t) cosh(nt) dt（台形。|arg z| < 1.2 で丸めの桁）"""
    n = abs(int(n)); z = np.asarray(z, complex); sh = z.shape; z = z.reshape(-1, 1)
    e = -z * np.cosh(_t); a = np.exp(e + n * _t) + np.exp(e - n * _t)
    return (.5 * (a @ _w)).reshape(sh)

np.set_printoptions(precision=4, linewidth=150)
R, MU, GA = .26, .01, .1
TT = .375


def lattice(q, L=24, Nrad=None):
    """S_j（調和）と T_l（ヘルムホルツ）。l = 0,4,..,L"""
    Nrad = Nrad or int(np.ceil(40 / q.real)) + 2
    n = np.arange(-Nrad, Nrad + 1)
    a, b = np.meshgrid(n, n)
    w = (a + 1j * b).ravel()
    w = w[(abs(w) > 0) & (abs(w) <= Nrad)]
    r2 = np.round(abs(w)**2).astype(int)
    ur, inv = np.unique(r2, return_inverse=True)
    T, S = {}, {}
    for l in range(0, L + 1, 4):
        ang = np.bincount(inv, ((w / abs(w))**l).real)
        T[l] = np.sum(kv(l, q * np.sqrt(ur)) * ang)
    # S_j：S4 は知られた値、ほかは和
    ww = w[abs(w) <= 60] if Nrad >= 60 else None
    n = np.arange(-60, 61); a, b = np.meshgrid(n, n); ww = (a + 1j * b).ravel(); ww = ww[abs(ww) > 0]
    for j in range(4, 2 * L + 1, 4):
        S[j] = np.sum(ww**(-float(j)) if False else 1 / ww**j).real
    S[4] = 3.1512120021538975
    return S, T, Nrad


class Eig:
    """固有の形。ms の山だけ。mean='a'|'b'、box=False なら像なし"""
    def __init__(s, rhoL, rhoH, M=15, mean='a', box=True):
        s.rL, s.rH, s.mean, s.box = rhoL, rhoH, mean, box
        s.ms = sorted([m for m in range(-M, M + 1) if (m - 3) % 4 == 0], key=abs) if box else [3]
        s.M = M

    def setup(s, sig):
        s.s = sig
        s.qL = np.sqrt(s.rL * sig / MU + 0j); s.qH = np.sqrt(s.rH * sig / MU + 0j)
        if s.qH.real < 0: s.qH = -s.qH
        if s.qL.real < 0: s.qL = -s.qL
        if s.box: s.S, s.T, s.Nrad = lattice(s.qH, 2 * s.M + 2 if (2*s.M+2) % 4 == 0 else 2 * s.M + 4)

    # 動径の関数とその微分 d=0..3（角の成分ごと）
    def rad(s, kind, m, r, d):
        """kind: 'p' r^|m|, 'I' I_m(qL r)/I_m(qL R), 'n' (r/R)^-|m|, 'K','J'=I(qH r)"""
        k = abs(m); r = np.asarray(r, complex)
        if kind == 'p' or kind == 'n':
            e = k if kind == 'p' else -k
            c = 1.
            for i in range(d): c *= e - i
            return c * r**(e - d) / R**e
        if kind == 'I':
            q = s.qL; nrm = iv(k, q * R)
            f = lambda nu: iv(nu, q * r) / nrm
            sg = 1
        elif kind == 'J':
            q = s.qH; f = lambda nu: iv(nu, q * r); sg = 1
        else:
            q = s.qH; f = lambda nu: kv(nu, q * r); sg = -1
        out = 0
        for i in range(d + 1): out = out + comb(d, i) * f(k - d + 2 * i)
        return (sg * q / 2)**d * out

    def outer(s, m0, typ, r, d):
        """外の基（元の山 m0）の、角の成分ごとの動径の関数 {m: 値}"""
        k0 = abs(m0); out = {}
        r = np.asarray(r, complex)
        def add(m, v): out[m] = out.get(m, 0) + v
        if typ in ('h', 'k'):
            add(m0, s.rad('n', m0, r, d))
            if s.box:
                for n in range(0, s.M + 1):
                    if (n + k0) % 4: continue
                    c = (-1)**k0 * comb(n + k0 - 1, n) * s.S.get(n + k0, 0.) * R**k0 * R**n
                    m = -n if m0 > 0 else n
                    if m in s.ms: add(m, c * s.rad('p', m, r, d))
                if m0 == -1:
                    add(-1, (-1 if s.mean == 'a' else 1) * np.pi * R * R * s.rad('p', -1, r, d))
        if typ == 'k':   # そろえた差 (K_m/K_m(qR) - r^-m)/(qR)^2 （周期）
            nK = kv(k0, s.qH * R); o2 = {}
            o2[m0] = s.rad('K', m0, r, d) / nK
            if s.box:
                for m in s.ms:
                    o2[m] = o2.get(m, 0) + (-1)**k0 * s.T[abs(m0 - m)] * s.rad('J', m, r, d) / nK
            out = {m: (o2.get(m, 0) - out.get(m, 0)) / (s.qH * R)**2 for m in set(o2) | set(out)}
        return out

    def pres_h(s, m0, r, d):
        """外の調和の基の、圧力 /( rhoH s )"""
        res = {}
        full = s.outer(m0, 'h', r, d)
        for m, v in full.items(): res[m] = v
        k0 = abs(m0); r = np.asarray(r, complex)
        out = {}
        # 正則（m0<0 の元）: p=-i, 共役: +i
        sg = -1j if m0 < 0 else 1j
        for m, v in full.items():
            out[m] = sg * v
        if m0 == -1 and s.box:   # -+pi zbar の分は共役の側
            c = (-1 if s.mean == 'a' else 1) * np.pi * R * R * s.rad('p', -1, r, d)
            out[-1] = out[-1] - sg * c + (1j) * c
        return out

    def solve(s, sig):
        """zeta_3 = 1 として解き、m=3 の法線の応力の残りを返す"""
        s.setup(sig); ms = s.ms; N = len(ms); ix = {m: i for i, m in enumerate(ms)}
        nu = 5 * N; A = np.zeros((nu, nu), complex); b = np.zeros(nu, complex)
        # 未知：a_m, b_m, c_m, d_m, zeta_m
        for i, m in enumerate(ms):
            for d in range(3):
                A[5 * i + d, i] = -s.rad('p', m, R, d); A[5 * i + d, N + i] = -s.rad('I', m, R, d)
            for typ, off in (('h', 2 * N), ('k', 3 * N)):
                for d in range(3):
                    for mm, v in s.outer(m, typ, R, d).items(): A[5 * ix[mm] + d, off + i] += v
            # 乗る条件 R s zeta = i m psi
            A[5 * i + 3, 4 * N + i] = R * sig
            A[5 * i + 3, i] = -1j * m * s.rad('p', m, R, 0); A[5 * i + 3, N + i] = -1j * m * s.rad('I', m, R, 0)
            # 法線：pL - pH - gamma(m^2-1) zeta/R^2 = 0
            sg = np.sign(m)
            A[5 * i + 4, i] += -s.rL * sig * 1j * sg * s.rad('p', m, R, 0)
            A[5 * i + 4, 4 * N + i] = -GA * (m * m - 1) / R**2
            ph = s.pres_h(m, R, 0)
            for mm, v in ph.items():
                A[5 * ix[mm] + 4, 2 * N + i] -= s.rH * sig * v
                # 差の基は -調和/(qR)^2 を含む
                A[5 * ix[mm] + 4, 3 * N + i] += s.rH * sig * v / (s.qH * R)**2
        i3 = ix[3]; row = 5 * i3 + 4
        rows = [k for k in range(nu) if k != row]; cols = [k for k in range(nu) if k != 4 * N + i3]
        As = A[np.ix_(rows, cols)]; rhs = -A[rows, 4 * N + i3]
        sc = np.linalg.norm(As, axis=1); As = As / sc[:, None]; rhs = rhs / sc
        cs = np.linalg.norm(As, axis=0)
        x = np.linalg.solve(As / cs, rhs) / cs
        s.cond = np.linalg.cond(As / cs)
        X = np.zeros(nu, complex); X[cols] = x; X[4 * N + i3] = 1
        s.X = X; s.N = N; s.ix = ix
        return A[row] @ X

    def find(s, s0=-3 + 11j):
        z0, z1 = s0, s0 * 1.02; f0, f1 = s.solve(z0), s.solve(z1)
        for it in range(40):
            z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
            z0, f0 = z1, f1; z1 = z2; f1 = s.solve(z1)
            if abs(z1 - z0) < 1e-13 * abs(z1): break
        s.res = abs(f1); s.it = it
        return z1

    def psi(s, side, r, d):
        """{m: psi_m^(d)(r)}"""
        out = {m: 0 for m in s.ms}; N = s.N
        for i, m in enumerate(s.ms):
            if side == 'L': out[m] = out[m] + s.X[i] * s.rad('p', m, r, d) + s.X[N + i] * s.rad('I', m, r, d)
            else:
                for typ, off in (('h', 2 * N), ('k', 3 * N)):
                    for mm, v in s.outer(m, typ, r, d).items(): out[mm] = out[mm] + s.X[off + i] * v
        return out

    def pr(s, side, r, d):
        out = {m: 0 for m in s.ms}; N = s.N
        for i, m in enumerate(s.ms):
            if side == 'L': out[m] = out[m] - 1j * np.sign(m) * s.rL * s.s * s.X[i] * s.rad('p', m, r, d)
            else:
                for mm, v in s.pres_h(m, r, d).items():
                    out[mm] = out[mm] + s.rH * s.s * v * (s.X[2 * N + i] - s.X[3 * N + i] / (s.qH * R)**2)
        return out


def report(name, e):
    z = e.find(); ze = {m: e.X[4 * e.N + i] for m, i in e.ix.items()}
    print(f"[{name}] s={z:.8f} 反復{e.it} 残り{e.res:.1e} 条件数{e.cond:.1e} 1/|qL|={1/abs(e.qL):.4f} 1/|qH|={1/abs(e.qH):.4f} "
          f"Re qL={e.qL.real:.3f} Re qH={e.qH.real:.3f}")
    print("   c_m(絶対値):", " ".join(f"{m}:{abs(ze[m]):.2e}" for m in e.ms if m != 3))
    return z


def main_eig():
    es = {}
    for nm, a in (("重い中 箱なし", dict(rhoL=1., rhoH=1e-3, box=False)),
                  ("重い中 (a) M=11", dict(rhoL=1., rhoH=1e-3, M=11)),
                  ("重い中 (a) M=15", dict(rhoL=1., rhoH=1e-3, M=15)),
                  ("重い中 (a) M=23", dict(rhoL=1., rhoH=1e-3, M=23)),
                  ("重い中 (b) M=15", dict(rhoL=1., rhoH=1e-3, M=15, mean='b')),
                  ("軽い中 (a) M=15", dict(rhoL=1e-3, rhoH=1., M=15))):
        es[nm] = e = Eig(**a); report(nm, e)
    # O3 の確かめ：(a) で G = -(rL-rH) pi R^2 X_c''  （線形、複素の形）
    for nm in ("重い中 (a) M=15", "軽い中 (a) M=15"):
        e = es[nm]; i = e.ix[-1]; N = e.N
        c = e.X[2 * N + i] - e.X[3 * N + i] / (e.qH * R)**2
        # p の一様な勾配の分：h=R(zeta_W - pi zbar)、p=rH s c R(-i zeta_W - i pi zbar) -> 永年の分 -2 pi i zbar
        gz = e.rH * e.s * c * R * (-2j * np.pi)          # p ~ gz*zbar
        z1 = e.X[4 * N + i]                              # zeta = z1 e^{-i th}
        # X_c·(x) に当たる量：zeta=z1 e^{-ith} -> 図心の式 D=z1（zbar の係数として）
        print(f"   O3 {nm}: G/(-(rL-rH)piR^2 s^2 zeta_-1) = {gz / (-(e.rL - e.rH) * np.pi * R**2 * e.s**2 * z1):.6f}")
    return es


if __name__ == '__main__' and sys.argv[1] == 'eig':
    main_eig()
