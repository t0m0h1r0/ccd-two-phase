"""直した波（982_tameshi.md 05ca2607 の 2 節の 1〜5）：答えがちょうど成り立つ、3 つ山の表面の波。粘性が両相で同じ時だけ。
固有の形は start145.Mode（線形、箱の周期）。界面 rho^2 = R^2 + 2 R zeta。流れ関数 psi_p = psie_p + w_p。w は、界面の上で psi = psie(R)（流れに乗る条件）・psi_r・psi_rr が両相でそろう事で決める。
w の作り（8137401806 の 3 の直し。前の版は w_L が半径の 2 次の多項式 × つなぎの関数で、軽い相の mu lap w が chi のほぼ全部だった）：滴の中は重調和（Delta^2 w_L = 0。mu lap w がちょうど勾配になり、圧力へ入る。つなぎの関数は無い）、外は (R/r)^m と、幅 1/sou の層 × つなぎの関数。
速度は psi_y, -psi_x。体積力 f = rho (u.grad)u + rho w_t - mu lap w + grad(直しの圧力)（固有の形は線形の式をちょうど満たす）。界面の荷重 J = (t_L - t_H + gamma kappa n) ds（r3o2.jump と同じ向き。J = -phi n ds）。
psie の値そのものは要らない：要る b = psie(R) - psie_H(rho) と g = psie_H - psie_L は、R から rho までの u_theta の積分（psi_r = -u_theta）。"""
import math, numpy as np, start145 as S1
from numpy.polynomial import chebyshev as C
class Step9:
    """0 から 1 へ上がる多項式。両端で p 階までの微分が 0。値と 1〜3 階の微分"""
    def __init__(s, p): s.p = p; s.B = math.factorial(p)**2/math.factorial(2*p + 1); s.c = np.polynomial.Polynomial([0.]*p + [(-1)**j*math.comb(p, j)/s.B for j in range(p + 1)]).integ()
    def __call__(s, x):
        p = s.p; i = (x > 0) & (x < 1); x = np.clip(x, 0., 1.); y = 1 - x; lo = x <= .5; f = np.where(lo, s.c(np.minimum(x, .5)), 1 - s.c(np.minimum(y, .5))); g = (x*y)**(p - 2)/s.B; d = 1 - 2*x; return [f] + [np.where(i, v, 0.) for v in (g*(x*y)**2, g*p*x*y*d, g*(p*(p - 1)*d*d - 2*p*x*y))]
class Nami:
    NT, NC, K, KF = 256, 36, 60, 40
    def __init__(s, n, R, eps, rL, rH, mu, gam, sou, soto, kai, ctr):
        assert sou > 0 and R < soto[0] and soto[1] <= .5 and kai >= 9 and R == S1.R; s.R, s.eps, s.rho, s.mu, s.g, s.ctr, s.sou, s.soto, s.st = R, eps, dict(L=rL, H=rH), mu, gam, np.asarray(ctr), sou, soto, Step9(int(kai)); s.m = S1.Mode(rL=rL, rH=rH, mL=mu, mH=mu, g=gam, Rr=R); assert s.m.residual < 1e-10; s.s = s.m.s; s.memo = {p: (np.empty(0, complex), np.empty((7, 0), complex)) for p in "LH"}; s.band = 1.5/n + .015
        s.th = 2*np.pi*np.arange(s.NT)/s.NT; x = np.cos(np.pi*(np.arange(s.NC) + .5)/s.NC); V = np.linalg.inv(C.chebvander(x, s.NC - 1)); s.cf = {}; s.cu = {}
        for p in "LH":
            A = s.direct(p, (R + s.band*x)[:, None]*np.exp(1j*s.th)); F = np.fft.fft(A, axis=2)/s.NT; k = np.r_[s.NT - s.KF:s.NT, 0:s.KF + 1]; s.cf[p] = np.einsum("ij,ajk->aik", V, F[:, :, k]); s.cu[p] = V @ (A[2]*np.cos(s.th) - A[1]*np.sin(s.th))
    # ---- 固有の形（複素の振幅、xi_3 = 1）：phi, u, v, ux, uy, vx, vy
    def direct(s, p, z):
        z = np.asarray(z, complex); q = z.ravel(); o = np.empty((7, len(q)), complex); c3, s3 = math.cos(3*S1.TH0), math.sin(3*S1.TH0)
        for i in range(0, len(q), 4000): a, b = s.m.field(p, q[i:i + 4000]), s.m.field(p, q[i:i + 4000]/1j); b = np.array([b[0], -b[2], b[1], b[6], -b[5], -b[4], b[3]]); o[:, i:i + 4000] = c3*a - s3*b
        return o.reshape(7, *z.shape)
    def fast(s, p, z):
        """界面の帯の点：角度のフーリエと半径のチェビシェフ"""
        r = np.abs(z); o = np.empty((7, len(z)), complex); n = 2*s.KF + 1; F = s.cf[p].transpose(1, 0, 2).reshape(s.NC, 7*n); Fr, Fi = F.real.copy(), F.imag.copy()
        for i in range(0, len(z), 4000):
            q = z[i:i + 4000]/r[i:i + 4000]; T = C.chebvander((r[i:i + 4000] - s.R)/s.band, s.NC - 1); E = np.ones((len(q), n), complex); E[:, s.KF + 1:] = np.cumprod(np.repeat(q[:, None], s.KF, 1), 1); E[:, :s.KF] = E[:, :s.KF:-1].conj(); A = (T @ Fr + 1j*(T @ Fi)).reshape(len(q), 7, n); o[:, i:i + 4000] = (A @ E[:, :, None])[:, :, 0].T
        return o
    def mode(s, p, z):
        """帯の中は fast、外は direct を点ごとに 1 度だけ（切れていないセルの点は毎歩同じ）"""
        o = np.empty((7, len(z)), complex); m = np.abs(np.abs(z) - s.R) < s.band*.999; o[:, m] = s.fast(p, z[m]) if m.any() else 0
        if (~m).any():
            q = z[~m]; k, v = s.memo[p]; i = np.minimum(np.searchsorted(k, q), max(len(k) - 1, 0)); new = np.unique(q[k[i] != q] if len(k) else q)
            if len(new): k, v = np.r_[k, new], np.concatenate([v, s.direct(p, new)], 1); j = np.argsort(k); k, v = k[j], v[:, j]; s.memo[p] = k, v
            o[:, ~m] = v[:, np.searchsorted(k, q)]
        return o
    def a(s, t): return s.eps*s.R*np.exp(1j*S1.PHI + s.s*t)
    def zeta(s, th, t, d=0):
        """界面の線形のずれ（d = 0）か、その時間微分（1）"""
        g = lambda q: sum(e*np.cos(m*q) for m, e in zip(s.m.MS, s.m.eta)); return (s.a(t)*s.s**d*(math.cos(3*S1.TH0)*g(th) - math.sin(3*S1.TH0)*g(th - np.pi/2))).real
    def rho_(s, th, t): return np.sqrt(s.R**2 + 2*s.R*s.zeta(th, t))
    def curve(s, t, n=1024): th = 2*np.pi*np.arange(n)/n; return complex(*s.ctr) + s.rho_(th, t)*np.exp(1j*th)
    def answer(s, t, n=1024): th = 2*np.pi*np.arange(n)/n; return float((s.rho_(th, t)*np.cos(3*(th - S1.TH0))).mean()*2/(s.R*s.eps))      # a_答（V_982.md の M6 の字）
    def base(s, p, r):
        """界面の上の、直しの場の複素の基底の r 微分（0〜3 階）：[階, 種, 点, 山の数]。L は psi = Im(sum)、H は Re(sum)"""
        m = np.arange(s.K + 1); e = np.exp(1j*np.outer(s.th, m)); r = r[:, None]; o = np.zeros((4, 2, len(r), s.K + 1), complex); fall = lambda n, d: np.prod([n - i for i in range(d)], axis=0) if d else 1. + 0*n
        if p == "L": q = r/s.R; f = lambda n, d: fall(n, d)*q**np.maximum(n - d, 0)/s.R**d; F = [[f(m, d), f(m + 2, d) - f(m, d)] for d in range(4)]
        else: f = lambda d: fall(-m, d)*(s.R/r)**m/r**d; g = np.exp(-s.sou*(r - s.R)); F = [[f(d), g*sum(math.comb(d, j)*(-s.sou)**j*f(d - j) for j in range(d + 1))] for d in range(4)]
        for d in range(4):
            for k in (0, 1): o[d, k] = F[d][k]*e
        return o
    def coef(s, t):
        """直しの場の係数（複素、[種, 山の数]）と、その時間微分。界面の上の 4 つの条件（psi_H、psi_L の値、psi_r と psi_rr の跳び）を最小二乗で解く"""
        if getattr(s, "_t", None) == t: return s._q
        a, ad = s.a(t), s.a(t)*s.s; rr = s.rho_(s.th, t); e = rr - s.R; et = s.zeta(s.th, t, 1)*s.R/rr; x = e/s.band; assert np.abs(x).max() < .9; h = s.band; V, Vt = (a*s.cu["H"]).real, (ad*s.cu["H"]).real; U, Ut = (a*(s.cu["H"] - s.cu["L"])).real, (ad*(s.cu["H"] - s.cu["L"])).real
        ev = lambda c, d=0: C.chebval(x, C.chebder(c, d) if d else c, tensor=False)/h**d
        def it(c): q = C.chebint(c, lbnd=0); return h*C.chebval(x, q, tensor=False)
        b, bt = it(V), it(Vt) + ev(V)*et; g, gt = -it(U), -it(Ut) - ev(U)*et; g1, g1t = -ev(U), -ev(Ut) - ev(U, 1)*et; g2, g2t = -ev(U, 1), -(ev(Ut, 1) + ev(U, 2)*et)
        BL, BH = s.base("L", rr), s.base("H", rr); q = lambda B, im: np.concatenate([np.concatenate([v.imag, v.real] if im else [v.real, -v.imag], 1) for v in B], 1); n = 4*(s.K + 1); R = s.R
        def mat(d): L, H = [q(BL[d + i], 1) for i in range(3)], [q(BH[d + i], 0) for i in range(3)]; O = 0*H[0]; return np.block([[O, H[0]], [L[0], O], [R*L[1], -R*H[1]], [R*R*L[2], -R*R*H[2]]])
        A = mat(0); on = np.abs(A).max(0) > 0; Q, T = np.linalg.qr(A[:, on]); y, yt = np.zeros(2*n), np.zeros(2*n); d, dt = np.r_[b, b + g, R*g1, R*R*g2], np.r_[bt, bt + gt, R*g1t, R*R*g2t]; y[on] = np.linalg.solve(T, Q.T @ d); s.nokori = float(np.abs(A @ y - d).max()/np.abs(d).max()); dt = dt - (mat(1) @ y)*np.tile(et, 4); yt[on] = np.linalg.solve(T, Q.T @ dt); s.nokori_t = float(np.abs(A @ yt - dt).max()/np.abs(dt).max())
        c = lambda v: (v.reshape(2, 2, 2, -1)[:, :, 0] + 1j*v.reshape(2, 2, 2, -1)[:, :, 1]); u, v = c(y), c(yt); u[1, 0, 0] = v[1, 0, 0] = 0.; s._t = t; s._q = dict(L=(u[0], v[0]), H=(u[1], v[1])); return s._q      # 外の定数（速さ 0）は落とす
    def part(s, p, z, t):
        """直しの分 w：u, v, ux, uy, vx, vy, lap u, lap v, u_t, v_t, 圧力。L は mu lap w = grad(圧力) がちょうど成り立つので、lap の欄は 0 にして圧力へ入れる"""
        o = np.zeros((11, len(z)))
        for i in range(0, len(z), 20000): o[:, i:i + 20000] = (s.partL if p == "L" else s.partH)(z[i:i + 20000], *s.coef(t)[p])
        return o
    def partL(s, z, c, ct):
        """psi = Im sum {a (z/R)^m + b (|z|^2/R^2 - 1)(z/R)^m}：滴の中の全部で滑らか、Delta^2 psi = 0"""
        R, K = s.R, s.K; m = np.arange(K + 1); P = np.ones((len(z), K + 1), complex); P[:, 1:] = np.cumprod(np.repeat((z/R)[:, None], K, 1), 1)
        def d(v, k): w = np.zeros(K + 1, complex); w[:K + 1 - k] = v[k:]*np.prod([m[k:] - i for i in range(k)], axis=0)/R**k if k else v; return w
        X = P @ np.stack([d(c[0] - c[1], 1), d(c[0] - c[1], 2), d(c[1], 0), d(c[1], 1), d(c[1], 2), 4*(m + 1)*c[1]/R**2, d(ct[0] - ct[1], 1), d(ct[1], 0), d(ct[1], 1)], 1); b = z.conj()/R**2
        g = lambda G1, H, H1: (G1 + b*(H + z*H1), z*H/R**2); a, e = g(X[:, 0], X[:, 2], X[:, 3]); at, et = g(X[:, 6], X[:, 7], X[:, 8]); zz, zb = X[:, 1] + b*(2*X[:, 3] + z*X[:, 4]), (X[:, 2] + z*X[:, 3])/R**2; xx, yy, xy = (zz + 2*zb).imag, (2*zb - zz).imag, zz.real; O = 0*xx
        return np.array([(a - e).real, -(a + e).imag, xy, yy, -xx, -xy, O, O, (at - et).real, -(at + et).imag, s.mu*X[:, 5].real])
    def partH(s, z, c, ct):
        """psi = chi_H(r) Re sum {a + b e^{-sou (r - R)}} (R/r)^m e^{i m th}：chi_H は界面の近くで 1、箱の縁で 0"""
        r, th = np.abs(z), np.angle(z); o = np.zeros((11, len(z))); lo, hi = s.soto; k = r < hi
        if not k.any(): return o
        r, th, z = r[k], th[k], z[k]; K = s.K; m = np.arange(K + 1); P = np.ones((len(z), K + 1), complex); P[:, 1:] = np.cumprod(np.repeat((s.R/z.conj())[:, None], K, 1), 1); x = s.st((r - lo)/(hi - lo)); x = [1 - x[0]] + [-x[d]/(hi - lo)**d for d in (1, 2, 3)]; g = np.exp(-s.sou*(r - s.R)); X = [x, [g*sum(math.comb(d, j)*(-s.sou)**j*x[d - j] for j in range(d + 1)) for d in range(4)]]
        fall = [np.prod([-m - i for i in range(d)], axis=0) if d else 1. + 0*m for d in range(4)]; W, Wt = np.zeros((4, 4, len(r))), np.zeros((2, 2, len(r)))
        def add(W, c, n):
            ix = [(d, j) for d in range(n) for j in range(n - d)]
            for q in (0, 1):
                S = dict(zip(ix, (P @ np.stack([c[q]*fall[d]*(1j*m)**j for d, j in ix], 1)).T.real))
                for i, j in ix: W[i, j] += sum(math.comb(i, d)*X[q][i - d]*S[d, j]/r**d for d in range(i + 1))
        add(W, c, 4); add(Wt, ct, 2)
        c, si = np.cos(th), np.sin(th); xy = lambda a, b: (a*c - b*si, a*si + b*c); o[0, k], o[1, k] = xy(W[0, 1]/r, -W[1, 0]); o[8, k], o[9, k] = xy(Wt[0, 1]/r, -Wt[1, 0])
        g = [[W[1, 1]/r - W[0, 1]/r**2, (W[0, 2]/r + W[1, 0])/r], [-W[2, 0], (-W[1, 1] + W[0, 1]/r)/r]]; a = [[c*g[0][j] - si*g[1][j] for j in (0, 1)], [si*g[0][j] + c*g[1][j] for j in (0, 1)]]; o[2, k], o[3, k], o[4, k], o[5, k] = a[0][0]*c - a[0][1]*si, a[0][0]*si + a[0][1]*c, a[1][0]*c - a[1][1]*si, a[1][0]*si + a[1][1]*c
        o[6, k], o[7, k] = xy((W[2, 1] + W[1, 1]/r + W[0, 3]/r**2)/r, -(W[3, 0] + W[2, 0]/r - W[1, 0]/r**2 + W[1, 2]/r**2 - 2*W[0, 2]/r**3)); return o
    def rel(s, x, y): return ((np.asarray(x) - s.ctr[0] + .5) % 1 - .5) + 1j*((np.asarray(y) - s.ctr[1] + .5) % 1 - .5)
    def full(s, p, x, y, t):
        """p, u, v, ux, uy, vx, vy（答えの全部）と、体積力 f"""
        z = s.rel(x, y); e = (s.a(t)*s.mode(p, z)); w = s.part(p, z, t); pr = (-s.rho[p]*s.s*e[0]).real + (s.g/s.R if p == "L" else 0.) + w[10]; F = e[1:].real + w[:6]; u, v, ux, uy, vx, vy = F; return np.vstack([pr, F]), (s.rho[p]*(u*ux + v*uy + w[8]) - s.mu*w[6], s.rho[p]*(u*vx + v*vy + w[9]) - s.mu*w[7])
    def velocity(s, p, x, y, t=0.): return s.full(p, x, y, t)[0][1:3]
    def jump(s, x, y, nx, ny, kp, t):
        """(t_L - t_H + gamma kappa n) ds。nx, ny は n ds"""
        o = []
        for p in "LH": q = s.full(p, x, y, t)[0]; o.append((-q[0]*nx + s.mu*(2*q[3]*nx + (q[4] + q[5])*ny), -q[0]*ny + s.mu*((q[4] + q[5])*nx + 2*q[6]*ny)))
        return o[0][0] - o[1][0] + s.g*kp*nx, o[0][1] - o[1][1] + s.g*kp*ny
    def load(s, D, Pm, t, which="LHj"):
        """体積力（L・H：相ごと）と界面の荷重（j）の汎関数。k：表面張力の復元の力 gamma (kappa - 平均) n"""
        S = Pm["S"]; m = np.zeros(S.ndof)
        for p in "LH":      # r3g.own_load と同じ和を、要る相だけ
            if p in which: x, y, w = S.pts[p]; u, v, cols = S.evalv(p, x, y); f = s.full(p, x, y, t)[1]; m += np.bincount(cols.ravel(), ((u*f[0][:, None] + v*f[1][:, None])*w[:, None]).ravel(), S.ndof)
        if "j" in which or "k" in which:
            x, y, nx, ny, kp = D.exact_quad(s.curve(t)); ds = np.hypot(nx, ny); j = s.jump(x, y, nx, ny, kp, t) if "j" in which else (s.g*(kp - kp @ ds/ds.sum())*nx, s.g*(kp - kp @ ds/ds.sum())*ny)
            for p, wt in (("L", D.WL), ("H", D.WHH)): u, v, cols, bad = D.G.ev(S, p, x, y); np.add.at(m, cols, wt*(u*j[0][:, None] + v*j[1][:, None]))
        return m
