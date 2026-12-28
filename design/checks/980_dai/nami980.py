"""直した波（982_tameshi.md 05ca2607 の 2 節の 1〜5）：答えがちょうど成り立つ、3 つ山の表面の波。粘性が両相で同じ時だけ。
固有の形は start145.Mode（線形、箱の周期）。界面 rho^2 = R^2 + 2 R zeta。流れ関数 psi_H = psie_H + chi_H b、psi_L = psie_L + chi_L {b + g(rho) + g_r(rho)(r - rho) + g_rr(rho)(r - rho)^2/2}、b = psie(R) - psie_H(rho)、g = psie_H - psie_L。
速度は psi_y, -psi_x。体積力 f = rho (u.grad)u + rho w_t - mu lap w（w = 直しの分。固有の形は線形の式をちょうど満たす）。界面の荷重 J = (t_L - t_H + gamma kappa n) ds（r3o2.jump と同じ向き。J = -phi n ds）。
psie の値そのものは要らない：b と g は、R から rho までの u_theta の積分（psi_r = -u_theta）。"""
import math, numpy as np, start145 as S1
from numpy.polynomial import chebyshev as C
class Step9:
    """0 から 1 へ上がる多項式。両端で p 階までの微分が 0。値と 1〜3 階の微分"""
    def __init__(s, p): s.p = p; s.B = math.factorial(p)**2/math.factorial(2*p + 1); s.c = np.polynomial.Polynomial([0.]*p + [(-1)**j*math.comb(p, j)/s.B for j in range(p + 1)]).integ()
    def __call__(s, x):
        p = s.p; i = (x > 0) & (x < 1); x = np.clip(x, 0., 1.); y = 1 - x; lo = x <= .5; f = np.where(lo, s.c(np.minimum(x, .5)), 1 - s.c(np.minimum(y, .5))); g = (x*y)**(p - 2)/s.B; d = 1 - 2*x; return [f] + [np.where(i, v, 0.) for v in (g*(x*y)**2, g*p*x*y*d, g*(p*(p - 1)*d*d - 2*p*x*y))]
class Nami:
    NT, NC, K = 256, 36, 60
    def __init__(s, n, R, eps, rL, rH, mu, gam, nai, soto, kai, ctr):
        assert nai[0] > 0 and nai[1] < R < soto[0] and soto[1] <= .5 and kai >= 9 and R == S1.R; s.R, s.eps, s.rho, s.mu, s.g, s.ctr, s.nai, s.soto, s.st = R, eps, dict(L=rL, H=rH), mu, gam, np.asarray(ctr), nai, soto, Step9(int(kai)); s.m = S1.Mode(rL=rL, rH=rH, mL=mu, mH=mu, g=gam, Rr=R); assert s.m.residual < 1e-10; s.s = s.m.s; s.memo = {p: (np.empty(0, complex), np.empty((7, 0), complex)) for p in "LH"}; s.band = 1.5/n + .015
        s.th = 2*np.pi*np.arange(s.NT)/s.NT; x = np.cos(np.pi*(np.arange(s.NC) + .5)/s.NC); V = np.linalg.inv(C.chebvander(x, s.NC - 1)); s.cf = {}; s.cu = {}
        for p in "LH":
            A = s.direct(p, (R + s.band*x)[:, None]*np.exp(1j*s.th)); F = np.fft.fft(A, axis=2)/s.NT; k = np.r_[0:s.K + 1, s.NT - s.K:s.NT]; s.kk = np.r_[0:s.K + 1, -s.K:0]; s.cf[p] = np.einsum("ij,ajk->aik", V, F[:, :, k]); s.cu[p] = V @ (A[2]*np.cos(s.th) - A[1]*np.sin(s.th))
    # ---- 固有の形（複素の振幅、xi_3 = 1）：phi, u, v, ux, uy, vx, vy
    def direct(s, p, z):
        z = np.asarray(z, complex); q = z.ravel(); o = np.empty((7, len(q)), complex); c3, s3 = math.cos(3*S1.TH0), math.sin(3*S1.TH0)
        for i in range(0, len(q), 4000): a, b = s.m.field(p, q[i:i + 4000]), s.m.field(p, q[i:i + 4000]/1j); b = np.array([b[0], -b[2], b[1], b[6], -b[5], -b[4], b[3]]); o[:, i:i + 4000] = c3*a - s3*b
        return o.reshape(7, *z.shape)
    def fast(s, p, z):
        """界面の帯の点：角度のフーリエと半径のチェビシェフ"""
        r, t = np.abs(z), np.angle(z); o = np.empty((7, len(z)), complex)
        for i in range(0, len(z), 4000): T = C.chebvander((r[i:i + 4000] - s.R)/s.band, s.NC - 1); E = np.exp(1j*np.outer(t[i:i + 4000], s.kk)); o[:, i:i + 4000] = np.einsum("pj,ajk,pk->ap", T, s.cf[p], E, optimize=True)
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
    def coef(s, t):
        """直しの係数の角度のフーリエ（q0, q1, q2：y = r - R の冪）と、その時間微分"""
        if getattr(s, "_t", None) == t: return s._q
        a, ad = s.a(t), s.a(t)*s.s; e = s.rho_(s.th, t) - s.R; et = s.zeta(s.th, t, 1)*s.R/(s.R + e); x = e/s.band; assert np.abs(x).max() < .9; h = s.band; V, Vt = (a*s.cu["H"]).real, (ad*s.cu["H"]).real; U, Ut = (a*(s.cu["H"] - s.cu["L"])).real, (ad*(s.cu["H"] - s.cu["L"])).real
        ev = lambda c, d=0: C.chebval(x, C.chebder(c, d) if d else c, tensor=False)/h**d
        def it(c): q = C.chebint(c, lbnd=0); return h*C.chebval(x, q, tensor=False)
        b, bt = it(V), it(Vt) + ev(V)*et; g, gt = -it(U), -it(Ut) - ev(U)*et; g1, g1t = -ev(U), -ev(Ut) - ev(U, 1)*et; g2, g2t = -ev(U, 1)/2, -(ev(Ut, 1) + ev(U, 2)*et)/2; c0, c0t = b + g, bt + gt
        L = [c0 - g1*e + g2*e*e, g1 - 2*g2*e, g2]; Lt = [c0t - g1t*e - g1*et + g2t*e*e + 2*g2*e*et, g1t - 2*g2t*e - 2*g2*et, g2t]; f = lambda v: np.fft.rfft(np.array(v), axis=1)[:, :s.K + 1]/s.NT*np.r_[1., 2*np.ones(s.K)]; s._t = t; s._q = dict(H=(f([b]), f([bt])), L=(f(L), f(Lt))); return s._q
    def part(s, p, z, t):
        """直しの分 w：u, v, ux, uy, vx, vy, lap u, lap v, u_t, v_t"""
        r, th = np.abs(z), np.angle(z); o = np.zeros((10, len(z))); A, B = (s.nai if p == "L" else s.soto); m = r > A if p == "L" else r < B; r, th = r[m], th[m]
        if not m.any(): return o
        x = s.st((r - A)/(B - A)); X = [v/(B - A)**j for j, v in enumerate(x)]; X = X if p == "L" else [1 - X[0], -X[1], -X[2], -X[3]]; y = r - s.R; q, qt = s.coef(t)[p]; n = np.arange(s.K + 1); E = np.exp(1j*np.outer(th, n)); W, Wt = np.zeros((4, 4, len(r))), np.zeros((2, 2, len(r)))
        for k in range(len(q)):
            P = [y**k, k*y**max(k - 1, 0), k*(k - 1)*y**max(k - 2, 0), 0*y]; H = [sum(math.comb(d, j)*X[j]*P[d - j] for j in range(d + 1)) for d in range(4)]; Q = [(E @ ((1j*n)**d*q[k])).real for d in range(4)]; Qt = [(E @ ((1j*n)**d*qt[k])).real for d in range(2)]
            for i in range(4):
                for j in range(4 - i): W[i, j] += H[i]*Q[j]
            for i, j in ((1, 0), (0, 1)): Wt[i, j] += H[i]*Qt[j]
        c, si = np.cos(th), np.sin(th); xy = lambda a, b: (a*c - b*si, a*si + b*c); o[0, m], o[1, m] = xy(W[0, 1]/r, -W[1, 0]); o[8, m], o[9, m] = xy(Wt[0, 1]/r, -Wt[1, 0])
        g = [[W[1, 1]/r - W[0, 1]/r**2, (W[0, 2]/r + W[1, 0])/r], [-W[2, 0], (-W[1, 1] + W[0, 1]/r)/r]]; a = [[c*g[0][j] - si*g[1][j] for j in (0, 1)], [si*g[0][j] + c*g[1][j] for j in (0, 1)]]; o[2, m], o[3, m], o[4, m], o[5, m] = a[0][0]*c - a[0][1]*si, a[0][0]*si + a[0][1]*c, a[1][0]*c - a[1][1]*si, a[1][0]*si + a[1][1]*c
        o[6, m], o[7, m] = xy((W[2, 1] + W[1, 1]/r + W[0, 3]/r**2)/r, -(W[3, 0] + W[2, 0]/r - W[1, 0]/r**2 + W[1, 2]/r**2 - 2*W[0, 2]/r**3)); return o
    def rel(s, x, y): return ((np.asarray(x) - s.ctr[0] + .5) % 1 - .5) + 1j*((np.asarray(y) - s.ctr[1] + .5) % 1 - .5)
    def full(s, p, x, y, t):
        """p, u, v, ux, uy, vx, vy（答えの全部）と、体積力 f"""
        z = s.rel(x, y); e = (s.a(t)*s.mode(p, z)); w = s.part(p, z, t); pr = (-s.rho[p]*s.s*e[0]).real + (s.g/s.R if p == "L" else 0.); F = e[1:].real + w[:6]; u, v, ux, uy, vx, vy = F; return np.vstack([pr, F]), (s.rho[p]*(u*ux + v*uy + w[8]) - s.mu*w[6], s.rho[p]*(u*vx + v*vy + w[9]) - s.mu*w[7])
    def velocity(s, p, x, y, t=0.): return s.full(p, x, y, t)[0][1:3]
    def jump(s, x, y, nx, ny, kp, t):
        """(t_L - t_H + gamma kappa n) ds。nx, ny は n ds"""
        o = []
        for p in "LH": q = s.full(p, x, y, t)[0]; o.append((-q[0]*nx + s.mu*(2*q[3]*nx + (q[4] + q[5])*ny), -q[0]*ny + s.mu*((q[4] + q[5])*nx + 2*q[6]*ny)))
        return o[0][0] - o[1][0] + s.g*kp*nx, o[0][1] - o[1][1] + s.g*kp*ny
    def load(s, D, Pm, t, which="fj"):
        """体積力（f）と界面の荷重（j）の汎関数。k：表面張力の復元の力 gamma (kappa - 平均) n"""
        S = Pm["S"]; m = np.zeros(S.ndof)
        if "f" in which: m += D.G.own_load(S, lambda p, x, y: s.full(p, x, y, t)[1])
        if "j" in which or "k" in which:
            x, y, nx, ny, kp = D.exact_quad(s.curve(t)); ds = np.hypot(nx, ny); j = s.jump(x, y, nx, ny, kp, t) if "j" in which else (s.g*(kp - kp @ ds/ds.sum())*nx, s.g*(kp - kp @ ds/ds.sum())*ny)
            for p, wt in (("L", D.WL), ("H", D.WHH)): u, v, cols, bad = D.G.ev(S, p, x, y); np.add.at(m, cols, wt*(u*j[0][:, None] + v*j[1][:, None]))
        return m
