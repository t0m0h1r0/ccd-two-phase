"""#980 chi の模型（eps^2 の項だけ、円の上、角の成分ごと）と、箱での直しの場（甲）の作りの確かめ。
決めは 980_omoi_kotae.md の C3・B2。"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib
S = importlib.import_module('980_omoi_suu')
R, MU, GA, TT = S.R, S.MU, S.GA, S.TT
NT = 64
th = 2 * np.pi * np.arange(NT) / NT
mm = np.fft.fftfreq(NT, 1 / NT).round().astype(int)
FF = lambda f: np.fft.fft(f, axis=-1) / NT


class Field:
    """向き TH0 の、複素の場（eps=1、e^{-i pi/4+st} を掛ける前）"""
    def __init__(s, e, th0=.2):
        s.e, s.th0 = e, th0

    def _sum(s, co, th, odd):
        o = 0
        for m, v in co.items():
            v = np.asarray(v) * R
            ph = np.exp(1j * m * th) * np.exp(-3j * s.th0); pm = np.exp(-1j * m * th) * np.exp(3j * s.th0)
            o = o + .5 * (v * ph + (-1 if odd else 1) * v * pm)
        return o

    def psi(s, side, r, th, d): return s._sum(s.e.psi(side, r, d), th, 1)
    def psith(s, side, r, th, d): return s._sum({m: 1j * m * np.asarray(v) for m, v in s.e.psi(side, r, d).items()}, th, 0)
    def pr(s, side, r, th, d): return s._sum(s.e.pr(side, r, d), th, 0)
    def zeta(s, th, d=0):
        N = s.e.N
        return s._sum({m: (1j * m)**d * s.e.X[4 * N + i] for m, i in s.e.ix.items()}, th, d % 2)


def model(rhoL, rhoH, opts, mean='a', th0=.2, nL=260, nH=140, box=True, verbose=True):
    e = S.Eig(rhoL, rhoH, M=11, mean=mean, box=box); sig = e.find(); F = Field(e, th0)
    g = np.linspace(0, 1, nL + 1); rL = R * (1 - (1 - g)**1.7) ; rL[0] = 0
    g = np.linspace(0, 1, nH + 1); rH = R + (1 / np.sqrt(np.pi) - R) * g**1.7
    rn = np.r_[rL, rH[1:]]; rc = .5 * (rn[1:] + rn[:-1]); dr = np.diff(rn); inL = rc < R
    rho = np.where(inL, rhoL, rhoH); ne = rc.size
    T = th[None, :]; rcL, rcH = rc[inL][:, None], rc[~inL][:, None]
    # 1 次の場（複素）
    ur = np.vstack([F.psith('L', rcL, T, 0), F.psith('H', rcH, T, 0)]) / rc[:, None]
    ut = -np.vstack([F.psi('L', rcL, T, 1), F.psi('H', rcH, T, 1)])
    psithth = lambda sd, r: F._sum({m: -m * m * np.asarray(v) for m, v in e.psi(sd, r, 0).items()}, T, 1)
    lap = lambda sd, r: F.psi(sd, r, T, 2) + F.psi(sd, r, T, 1) / r + psithth(sd, r) / r**2
    om = -np.vstack([lap('L', rcL), lap('H', rcH)])
    z, z1, z2 = F.zeta(th), F.zeta(th, 1), F.zeta(th, 2)
    Rr = np.array(R)
    psr = F.psi('L', Rr, th, 1); jj = F.psi('H', Rr, th, 3) - F.psi('L', Rr, th, 3)
    dpr = F.pr('L', Rr, th, 1) - F.pr('H', Rr, th, 1)
    urR, utR = F.psith('L', Rr, th, 0) / R, -psr
    # 2 次の積：時間の形 2 つ  q = Re(q2 E^2) + q0 |E|^2
    q2 = lambda a, b: .5 * a * b
    q0 = lambda a, b: .5 * (a * np.conj(b)).real
    res = {}
    # 時間：E = e^{-i pi/4 + s t}
    t = np.linspace(0, TT, 301); E = np.exp(-1j * np.pi / 4 + sig * t)
    c3 = np.array([(E**2).real, -(E**2).imag, abs(E)**2]); c2 = np.array([E.real, -E.imag])

    def K(m):   # 双対の行列
        k = m * m; A = np.zeros((ne + 1, ne + 1))
        for i in range(ne):
            a = 2 * np.pi * rho[i] * rc[i] * dr[i]
            A[i:i + 2, i:i + 2] += a * (np.array([[1, -1], [-1, 1]]) / dr[i]**2 + k / rc[i]**2 * .25)
        return A
    Ks = {}

    def gram(fr, ft, load):
        """fr,ft: (nb,ne,NT) 実の場、load: (nb,NT)。双対のグラム行列"""
        nb = load.shape[0]; G = np.zeros((nb, nb))
        fr, ft, lo = FF(fr), FF(ft), FF(load)
        for im, m in enumerate(mm):
            if abs(m) > 14: continue
            if m == 0:   # v_th だけ
                w = 2 * np.pi * rc * dr / rho
                a = ft[:, :, im]; G += ((a * w) @ a.conj().T).real; continue
            if abs(m) not in Ks:
                Ks[abs(m)] = np.linalg.inv(K(m)[1:, 1:])
            l = np.zeros((nb, ne + 1), complex); a = 2 * np.pi * rc * dr
            p1 = a * fr[:, :, im] * (-1j * m) / rc * .5; p2 = a * ft[:, :, im] / dr
            l[:, :-1] += p1 + p2; l[:, 1:] += p1 - p2
            l[:, nL] += 2 * np.pi * R * lo[:, im] * (-1j * m) / R
            l = l[:, 1:]
            G += (l @ Ks[abs(m)] @ l.conj().T).real
        return G
    nz = np.zeros((3, ne, NT))
    tri = lambda a2, a0: np.array([a2.real, a2.imag, a0])
    # 分母
    fg = -GA * (z + z2) / R**2
    Gg = gram(np.zeros((2, ne, NT)), np.zeros((2, ne, NT)), np.array([fg.real, fg.imag]))
    den = np.sqrt(np.einsum('it,ij,jt->t', c2, Gg, c2)); Dm = den.max()
    # 対流（回す形）
    fr0 = tri(-q2(om, ut), -q0(om, ut)) * rho[:, None]; ft0 = tri(q2(om, ur), q0(om, ur)) * rho[:, None]
    F0 = tri(1.5 * GA / R**3 * (q2(z, z) + q2(z1, z1) + 2 * q2(z, z2)) - q2(z, dpr) + .5 * (rhoL - rhoH) * (q2(urR, urR) + q2(utR, utR)),
             1.5 * GA / R**3 * (q0(z, z) + q0(z1, z1) + 2 * q0(z, z2)) - q0(z, dpr) + .5 * (rhoL - rhoH) * (q0(urR, urR) + q0(utR, utR)))
    V2, V0, J2, J0 = q2(z, psr), q0(z, psr), q2(z, jj), q0(z, jj)
    for op in opts:
        fw = []
        for (V, J, sg) in ((V2, J2, 2 * sig), (V0, J0, 2 * sig.real)):
            Vm, Jm = FF(V), FF(J); wr = np.zeros((ne, NT), complex); wt = wr.copy(); PJ = np.zeros(NT, complex)
            # fw_r, fw_t : 体積力の角の成分
            for im, m in enumerate(mm):
                k = abs(m)
                if k > 14 or m % 2: continue
                v, j, s1 = Vm[im], Jm[im], np.sign(m); x = rc / R
                if k:
                    B = j * R**2 / (8 * k) + (k - 1) * v / 2; D = j * R**2 / (8 * k) - (k + 1) * v / 2
                else: B, D = j * R**2 / 4, j * R**2 / 2
                xH = x[~inL]; xL = x[inL]
                W = np.zeros(ne, complex); W1 = W.copy(); Q = W.copy(); Q1 = W.copy()   # w, w', 残すΔw とその微分
                def monL(c, p):
                    W[inL] += c * xL**p; W1[inL] += c * p * xL**(p - 1.) / R if p else 0
                lw = dict(kou=1, otsu=0, hei=1, nokosu=1)[op]
                if op in ('kou', 'nokosu'):
                    monL(-v - B, k); monL(B, k + 2)
                    if k: PJ[im] += 1j * s1 * 4 * MU / R**2 * (k + 1) * B
                    dH, ddH = None, None
                elif op == 'otsu':   # d=0：外は w_r=0、中は 3 項
                    # 外：D から  k v + 2D = 0
                    D = -k * v / 2 if k else 0
                    ddh = (-v * k * (k + 1) + D * (2 - 4 * k)) / R**2 if k else 0
                    ddl = ddh + j
                    M3 = np.array([[1, 1, 1], [k, k + 2, k + 4], [k * (k - 1), (k + 2) * (k + 1), (k + 4) * (k + 3)]], float)
                    a = np.linalg.solve(M3, np.array([-v, 0, ddl * R**2]))
                    for c, p in zip(a, (k, k + 2, k + 4)): monL(c, p)
                    if k: PJ[im] += 1j * s1 * 4 * MU / R**2 * (k + 1) * a[1]
                    cq = a[2] * ((k + 4)**2 - k * k) / R**2; Q[inL] = cq * xL**(k + 2); Q1[inL] = cq * (k + 2) * xL**(k + 1.) / R
                elif op == 'hei':
                    q = np.sqrt(rhoL * sg / MU + 0j)
                    f = lambda r: S.iv(k, q * r) / S.iv(k, q * R)
                    f1 = lambda r: q * .5 * (S.iv(k - 1, q * r) + S.iv(k + 1, q * r)) / S.iv(k, q * R)
                    b1 = f1(np.array(R)) * R; b2 = (q * R)**2 + k * k - b1       # x^2 f'' = (q^2x^2+k^2) f - x f'
                    # 未知 a,b（中）、D（外、-v x^-k + D(..)）
                    if k:
                        A = np.array([[1, 1, 0], [k, b1, -2], [k * (k - 1), b2, -(2 - 4 * k)]], complex)
                        rr = np.array([-v, k * v, -v * k * (k + 1) + j * R**2])
                    else:
                        A = np.array([[1, 1, 0], [0, b1, -1], [0, b2, 1]], complex); rr = np.array([-v, 0, j * R**2])
                    a, b, D = np.linalg.solve(A, rr)
                    # 力は全部圧力へ：中は残り 0。P_L = -i s1 rhoL sg a x^k
                    W[inL] = 0; W1[inL] = 0
                    if k: PJ[im] += -1j * s1 * rhoL * sg * a
                # 外
                if op != 'nokosu':
                    if k:
                        W[~inL] = -v * xH**-k + D * (xH**(2. - k) - xH**-k)
                        W1[~inL] = (v * k * xH**(-k - 1.) + D * ((2 - k) * xH**(1. - k) + k * xH**(-k - 1.))) / R
                        PJ[im] -= 1j * s1 * 4 * MU / R**2 * (k - 1) * D
                    else: W[~inL] = -v + D * np.log(xH); W1[~inL] = D / rc[~inL]
                else:        # 外は 5 次のつなぎ [R, R+.2]、粘性の項を残す
                    de = .2; d1 = (-k * v + 2 * B) / R; d2 = (-v * k * (k - 1) + B * (4 * k + 2)) / R**2 - j
                    # u = (r-R)/de : p(u) = sum a_i u^i, p(1)=p'(1)=p''(1)=0
                    a0, a1, a2 = -v, d1 * de, d2 * de**2 / 2
                    M3 = np.array([[1, 1, 1], [3, 4, 5], [6, 12, 20]], float)
                    a345 = np.linalg.solve(M3, -np.array([a0 + a1 + a2, a1 + 2 * a2, 2 * a2]))
                    P = np.polynomial.Polynomial(np.r_[a0, a1, a2, a345]); u = (rc[~inL] - R) / de; ins = u < 1; rr_ = rc[~inL]
                    p0, p1, p2, p3 = [np.where(ins, P.deriv(i)(u) if i else P(u), 0) / de**i for i in range(4)]
                    W[~inL] = p0; W1[~inL] = p1
                    Q[~inL] = p2 + p1 / rr_ - k * k * p0 / rr_**2
                    Q1[~inL] = p3 + p2 / rr_ - p1 / rr_**2 - k * k * p1 / rr_**2 + 2 * k * k * p0 / rr_**3
                wr[:, im] = rho * sg * 1j * m * W / rc - MU * 1j * m * Q / rc
                wt[:, im] = -rho * sg * W1 + MU * Q1
            back = lambda a: np.fft.ifft(a, axis=-1) * NT
            fw.append((back(wr), back(wt), back(PJ)))
        fr = fr0 + tri(fw[0][0], fw[1][0].real); ft = ft0 + tri(fw[0][1], fw[1][1].real)
        lo = F0 - tri(fw[0][2], fw[1][2].real)
        hv = inL if rhoL > rhoH else ~inL
        parts = {'和': (fr, ft, lo), '重い相の体積力': (fr * hv[:, None], ft * hv[:, None], 0 * lo),
                 '軽い相の体積力': (fr * ~hv[:, None], ft * ~hv[:, None], 0 * lo), '荷重': (0 * fr, 0 * ft, lo)}
        out = {}
        for nm, a in parts.items():
            G = gram(*a); n = np.sqrt(np.maximum(np.einsum('it,ij,jt->t', c3, G, c3), 0)); out[nm] = (n.max(), t[n.argmax()])
        res[op] = out
        print(f"   {op:7s} chi/eps: " + "  ".join(f"{k} {v[0]/Dm:.2f}(t={v[1]:.3f})" for k, v in out.items()))
    # 一様な力 G を、平均を縛らない空間で見た時（eps の 1 次。割合は eps に依らない）
    if box:
        z1c = e.X[4 * e.N + e.ix[-1]]
        g = abs((rhoL - rhoH) * np.pi * R**2 * sig**2 * z1c * R)
        tot = rhoL * np.pi * R**2 + rhoH * (1 - np.pi * R**2)
        if mean == 'a': print(f"   (a) の場を平均を縛らない空間で: chi に足す下限 約 {g / np.sqrt(tot) / Dm:.4f}（eps に依らない、向き平均なしの上の値）")
    print(f"   分母の最大/eps = {Dm:.3f} (t={t[den.argmax()]:.3f}), |A|最大 {abs(E.real).max():.3f}, s={sig:.5f}, 外の縁 {rn[-1]:.3f}")
    return res


def hako(eps, M, t=0.05, N=96, th0=.2, mean='a'):
    """甲を、変わった界面の上で、周期の基で解く"""
    e = S.Eig(1., 1e-3, M=19, mean=mean); sig = e.find(); F = Field(e, th0)
    th = 2 * np.pi * (np.arange(N) + .3) / N; E = np.exp(-1j * np.pi / 4 + sig * t) * eps
    z = (F.zeta(th) * E).real; zt = (F.zeta(th) * E * sig).real
    r = np.sqrt(R * R + 2 * R * z); rt = R * zt / r
    psi = lambda sd, r, d, k=0: (F.psi(sd, r, th, d) * E * sig**k).real
    e0, e0t = psi('L', np.full(N, R), 0), psi('L', np.full(N, R), 0, 1)
    b = lambda k: [psi(sd, r, d, k) for sd in 'LH' for d in range(4)]
    P, Pt = b(0), b(1)     # P[0..3]=L d, P[4..7]=H d
    rhs = np.r_[e0 - P[0], e0 - P[4], -(P[5] - P[1]) * R, -(P[6] - P[2]) * R**2]
    rhst = np.r_[e0t - Pt[0] - rt * P[1], e0t - Pt[4] - rt * P[5], -(Pt[5] - Pt[1] + rt * (P[6] - P[2])) * R, -(Pt[6] - Pt[2] + rt * (P[7] - P[3])) * R**2]
    inn, out = basis_in(r, th, M), basis_out(r, th, M, mean)
    def mat(d0):
        i, o = [np.array([f[d + d0] for f in inn]).T for d in range(3)], [np.array([f[d + d0] for f in out]).T for d in range(3)]
        Z = np.zeros
        return np.vstack([np.hstack([i[0], Z(o[0].shape)]), np.hstack([Z(i[0].shape), o[0]]), np.hstack([-i[1], o[1]]) * R, np.hstack([-i[2], o[2]]) * R**2])
    A, A1 = mat(0), mat(1) * np.tile(rt, 4)[:, None]
    sc = np.linalg.norm(A, axis=0); u, sv, vt = np.linalg.svd(A / sc, full_matrices=False)
    sol = lambda b: (vt.T @ ((u.T @ b) / sv)) / sc
    c = sol(rhs); ct = sol(rhst - A1 @ c)
    r0 = abs(A @ c - rhs).max() / abs(rhs).max(); r1 = abs(A @ ct - (rhst - A1 @ c)).max() / abs(rhst).max()
    nin = len(inn)
    print(f"   eps={eps} M={M} {mean}: 未知 {A.shape[1]} 階数の条件 {sv[0]/sv[-1]:.1e} 界面の残り(割合) {r0:.1e} 時間微分の残り {r1:.1e} "
          f"力の基/1次の式の係数 {abs((c*sc)[-2:]).max()/abs(c*sc).max():.1e}")
    return c


def basis_in(r, th, M):
    o = [[np.ones_like(r)] + [0 * r] * 3, [(r / R)**2, 2 * r / R**2, 0 * r + 2 / R**2, 0 * r]]
    for k in range(1, M + 1):
        for f in (np.cos, np.sin):
            for p in (k, k + 2):
                l = []; c = 1.
                for d in range(4): l.append(c * r**float(p - d) / R**p * f(k * th) if c else 0 * r); c *= p - d
                o.append(l)
    return o


def cotd(K):
    """C^{(j)} = pi^{j+1} * poly_j(cot)"""
    p = [np.polynomial.Polynomial([0, 1])]; q = -np.polynomial.Polynomial([1, 0, 1])
    for j in range(K): p.append(p[-1].deriv() * q)
    return p


def Cd(j, z, pol):
    w = np.exp(2j * np.pi * z)
    # 遠い列は冪で（桁落ちを避ける）、近い列は cot の多項式
    far = abs(z.imag) > .55
    o = np.zeros_like(z)
    s = np.sign(z.imag); qe = np.where(far, np.where(s > 0, w, 1 / np.where(w == 0, 1, w)), 0)
    if j == 0: o = o + np.where(far, -1j * np.pi * s, 0)
    for n in range(1, 40): o = o + np.where(far, -2j * np.pi * s * qe**n * (2j * np.pi * n * s)**j, 0)
    c = 1 / np.tan(np.pi * np.where(far, .3, z))
    return np.where(far, o, np.pi**(j + 1) * pol[j](c))


def basis_out(r, th, M, mean, NN=5):
    """外の周期の重調和の基：[値, r の 1〜3 階微分]"""
    pol = cotd(M + 5); z = r * np.exp(1j * th); y = z.imag; e1 = np.exp(1j * th); sn = np.sin(th)
    rows = range(-NN, NN + 1)
    def Hrow(j):   # sum_n C^{(j)}(z-in)
        return sum(Cd(j, z - 1j * n, pol) for n in rows)
    Hs = [Hrow(j) for j in range(M + 4)]
    Ys = [sum((y - n) * (Cd(j, z - 1j * n, pol) + (1j * np.pi * np.sign(-n) if j == 0 and n else 0)) for n in rows) for j in range(M + 4)]
    ana = lambda j: [Hs[j + d] * e1**d for d in range(4)]
    yan = lambda j: [Ys[j]] + [d * sn * e1**(d - 1) * (Hs[j + d - 1]) + e1**d * Ys[j + d] for d in range(1, 4)]
    zero = np.zeros_like(r); one = zero + 1
    o = [[one, zero, zero, zero]]
    # H_1 = S + 2 pi i y
    H1 = ana(0); H1[0] = H1[0] + 2j * np.pi * y; H1[1] = H1[1] + 2j * np.pi * sn
    # B_1 = sum (y-n) T + i pi (y^2 - |y|)；n=0 の列の |y| は打ち消す
    # Hs[0] は対称の和（sgn は打ち消す）ので 1 階目の Hs[0] の sgn の分：sum_{n!=0} i pi sgn(-n)=0
    B1 = yan(0); q = 1j * np.pi
    B1 = [B1[0] + q * y**2, B1[1] + 2 * q * y * sn, B1[2] + 2 * q * sn**2, B1[3]]
    def add(f, k):
        nrm = R**k / max(1., float(np.prod(np.arange(1, k)))) ; o.append([a.real * nrm for a in f]); o.append([a.imag * nrm for a in f])
    add(H1, 1)
    for k in range(2, M + 1): add(ana(k - 1), k)
    for k in range(1, M): add(B1 if k == 1 else yan(k - 1), k)
    # G1 と B_0：L_n = ln|2 sin pi(z-in)| - pi|y-n|（n=0 の列は |y| を戻す）
    L = [np.log(abs(2 * np.sin(np.pi * (z - 1j * n)))) - (np.pi * abs(y - n) if n else 0) for n in rows]
    sg = [np.sign(-n) for n in rows]
    La = lambda j: [Cd(j, z - 1j * n, pol) + (1j * np.pi * s if j == 0 else 0) for n, s in zip(rows, sg)]
    # d/dr ln|2 sin| = Re(e1 C)、d/dr|y-n| = sg sn ； Re(e1 * i pi sg)= -pi sg sn  合う
    D = [La(0), La(1), La(2)]
    Ld = [L] + [[(e1**(d + 1) * a).real for a in D[d]] for d in range(3)]
    s_ = lambda l: sum(l)
    o.append([(s_(Ld[0]) - np.pi * y**2) / 6, (s_(Ld[1]) - 2 * np.pi * y * sn) / 6, (s_(Ld[2]) - 2 * np.pi * sn**2) / 6, s_(Ld[3]) / 6])
    if mean == 'a':
        def b0(z, y, sn, e1):
            Lx = [np.log(abs(2 * np.sin(np.pi * (z - 1j * n)))) - (np.pi * abs(y - n) if n else 0) for n in rows]
            Dx = [[Cd(j, z - 1j * n, pol) + (1j * np.pi * s if j == 0 else 0) for n, s in zip(rows, sg)] for j in range(3)]
            l = [Lx] + [[(e1**(d + 1) * a).real for a in Dx[d]] for d in range(3)]
            Y = [sum((y - n) * a for n, a in zip(rows, q)) for q in l]; q = [sum(a) for a in l]
            p = np.pi
            return [Y[0] + p * (-2 / 3 * y**3 - y / 3), Y[1] + sn * q[0] + p * sn * (-2 * y**2 - 1 / 3),
                    Y[2] + 2 * sn * q[1] - 4 * p * y * sn**2, Y[3] + 3 * sn * q[2] - 4 * p * sn**3]
        o.append(b0(z, y, sn, e1)); o.append(b0(-1j * z, (-1j * z).imag, (-1j * e1).imag, -1j * e1))
    else:
        o.append([r * np.cos(th), np.cos(th), zero, zero]); o.append([r * sn, sn, zero, zero])
    return o


def basis_check(M=6):
    """周期（値と勾配）と、Δ²=0、動径の微分を差分で"""
    rng = np.random.default_rng(1); x = -.5 + .4 * rng.random(12); yy = -.5 + .4 * rng.random(12)
    ev = lambda x, y, d=0: np.array([f[d] for f in basis_out(np.hypot(x, y), np.arctan2(y, x), M, 'a')])
    a = ev(x, yy); sc = abs(a).max(1)[:, None]
    print("   周期の差(割合) x:%.1e y:%.1e" % ((abs(ev(x + 1, yy) - a) / sc).max(), (abs(ev(x, yy + 1) - a) / sc).max()))
    r, th = np.hypot(x, yy), np.arctan2(yy, x); h = 1e-4
    f = lambda r, d: np.array([g[d] for g in basis_out(r, th, M, 'a')])
    print("   動径の微分(差分との差):", " ".join("%.1e" % (abs((f(r + h, d) - f(r - h, d)) / 2 / h - f(r, d + 1)) / (abs(f(r, d + 1)).max(1)[:, None] + 1)).max() for d in range(3)))
    h = .02; st = {(0, 0): 20, (1, 0): -8, (-1, 0): -8, (0, 1): -8, (0, -1): -8, (1, 1): 2, (1, -1): 2, (-1, 1): 2, (-1, -1): 2, (2, 0): 1, (-2, 0): 1, (0, 2): 1, (0, -2): 1}
    for h in (.02, .01):
        b = sum(c * ev(x + i * h, yy + j * h) for (i, j), c in st.items()) / h**4
        print(f"   Δ²(差分 h={h}, h^2 で減れば 0): {(abs(b) / sc).max():.2e}")


if __name__ == '__main__':
    w = sys.argv[1]
    if w == 'chi':
        print("[重い中 (a)]"); model(1., 1e-3, ('kou', 'otsu', 'hei', 'nokosu'))
        print("[重い中 (b)]"); model(1., 1e-3, ('kou', 'hei'), mean='b')
        print("[重い中 (a) 細かい]"); model(1., 1e-3, ('kou', 'hei'), nL=390, nH=210)
        print("[軽い中 (a)：同じ模型。参考]"); model(1e-3, 1., ('kou',))
    if w == 'hako':
        basis_check()
        for M in (8, 12, 16, 20): hako(.02, M)
        hako(.02, 16, mean='b'); hako(.005, 12)
