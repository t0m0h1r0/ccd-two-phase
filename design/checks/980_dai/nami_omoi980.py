"""直した波の、中が重い滴の分（8137401806 の 3、8143668941 の決め 4 の「別の紙」）と、波に一様な流れを足した物（B）。中が軽い滴の分（nami980.py）は替えない：同じ問いの式・同じ chi の数え方（load・chi980.py）を引き継ぐ。
同じ所：界面 rho^2 = R^2 + 2 R zeta、psi = psie + w、w は界面の上の 4 つの条件（psi_H = psi_L = psie(R)、psi_r・psi_rr がそろう）で決める。粘性は両相で同じ時だけ。
違う所：
1. 固有の形 ModeO：滴の中（重い相）は kL R が約 9 で、start145.Mode の冪級数 11 項では足りない → I_m そのもの。外（軽い相）は |kH| が約 1 で、像 25 個の和では足りない → 遠い像を Graf の加法定理で足す。
2. 直しの場：軽い相が外（箱の周期の領域）にあり、つなぎの関数を使うと、そこの mu lap w が 1/sqrt(rho) 倍で数わる。そこで外の w を、箱で周期の重調和（つなぎの関数なし）にする。中は nami980.partL のまま（重調和）。どちらの相も mu lap w がちょうど勾配で、圧力へ入る。
  psi = Im{A(z) + conj(z) B(z)}、G = u - i v = A' + conj(z) B' - conj(B)、mu lap w = grad(4 mu Re B')。L_n = 格子の和 (z - w)^-n、zeta = L_1（zeta(z + w) = zeta(z) + pi conj(w)）。
  種（係数は複素、a_n・b_n）：A = a_n L_n（n >= 1）、B = b_n L_n（n >= 1）と A' = -zeta B'/pi - (n/pi) b_n L_{n+2}（n = 1 は + pi conj(b_1) z も）、一様な流れ、渦 1 つ G = i (zeta - pi conj(z))。どれも G が箱で周期。
  psi の値は定数を除いて、界面に沿った微分をフーリエで積んで出す。"""
import math, numpy as np, start145 as S1, nami980 as NA
from numpy.polynomial import chebyshev as C
from scipy.special import kv, kve, ive
S0 = -1.8 + 11.6j      # 根を探し始める所：滴だけの式 w^2 = 24 gamma/(rho R^3)、減り 12 nu/R^2（m = 3）
NEAR9 = [a + 1j*b for a in range(-1, 2) for b in range(-1, 2)]; GF9 = {k: S1.GS.get(k, 0.) - sum(w**-k for w in NEAR9 if w).real for k in range(4, 79, 4)}
class ModeO(S1.Mode):
    FAR = 30
    def at(s, sv):
        super().at(sv); a = np.arange(1, 71); w = (a[:, None] + 1j*np.arange(0, 71)[None]).ravel(); w = w[np.maximum(w.real, w.imag) > 2]; r, t = np.abs(w), np.angle(w); s.A = {j: 4*np.sum(kv(j, s.kH*r)*np.cos(j*t)) for j in range(0, max(s.MS) + 3 + s.FAR, 4)}      # 遠い像の和 sum K_j(k|w|) e^{i j arg w}（4 回の対称で j は 4 の倍数だけ）
    def basis(s, ph, z):
        z = np.asarray(z, complex); q = s.MS; n = len(q); r = np.abs(z); e = np.where(r > 0, z/np.where(r > 0, r, 1.), 1.); top = max(q) + 2
        if ph == "L":
            o = [_an(lambda j: z**max(j, 0)/s.R**m, m) for m in q]; k = np.sqrt(s.kL2 + 0j); g = np.exp(np.abs((k*r).real) - abs((k*s.R).real)); F = {}
            for j in range(top + 1): v = ive(j, k*r)*g; F[j] = v*e**j; F[-j] = v*e.conj()**j
            N0 = {m: ive(m, k*s.R) for m in q}; sg = 1.
        else:
            f = {j: S1.lat(j, z) for j in range(1, top + 1)}; o = []
            for m in q: a, d, dd = f[m]*s.R**m, -m*f[m + 1]*s.R**m, m*(m + 1)*f[m + 2]*s.R**m; a, d = (a - np.pi*z*s.R, d - np.pi*s.R) if m == 1 else (a, d); o.append(_an3(a, d, dd))
            k = s.kH; F = {j: 0. for j in range(-top, top + 1)}
            for w in S1.NEAR:
                x = z - w; p = np.abs(x); y = x/p; a = k*p; g = np.exp(k*(s.R - p)); K = [kve(0, a)*g, kve(1, a)*g]; [K.append(K[j - 1] + 2*j/a*K[j]) for j in range(1, top)]
                for j in range(top + 1): F[j] = F[j] + K[j]*y**j; F[-j] = F[-j] + K[j]*y.conj()**j if j else F[0]
            I = {j: iv_(j, k*r) for j in range(s.FAR + 1)}; h = np.exp(k*s.R)
            for m in range(-top, top + 1): F[m] = F[m] + h*(-1)**m*sum(s.A[abs(m - j)]*I[abs(j)]*(e**j if j >= 0 else e.conj()**-j) for j in range(-s.FAR, s.FAR + 1) if (m - j) % 4 == 0)
            N0 = {m: kve(m, k*s.R) for m in q}; sg = -1.
        for m in q: f = lambda u: (F[m + u] - F[-m + u])/2j/N0[m]; dp, dm, pp, mm, la = sg*k*f(1), sg*k*f(-1), k*k*f(2), k*k*f(-2), k*k*f(0); fx, fy = (dp + dm)/2, (dp - dm)/2j; xx, yy, xy = (pp + mm + 2*la)/4, (2*la - pp - mm)/4, (pp - mm)/4j; o.append([0*fx, fy, -fx, xy, yy, -xx, -xy])
        return np.array(o).transpose(1, 2, 0)
def iv_(j, x): return ive(j, x)*np.exp(np.abs(x.real))
def _an3(f, d, dd): return [f.real, d.real, -d.imag, dd.real, -dd.imag, -dd.imag, -dd.real]
def _an(p, m): return _an3(p(m), m*p(m - 1), m*(m - 1)*p(m - 2))
class NamiO(NA.Nami):
    """中が重い滴の直した波。引き継ぐ物：direct・fast・mode・a・zeta・rho_・curve・answer・base("L")・partL・full・jump・load"""
    def __init__(s, n, R, eps, rL, rH, mu, gam, ctr):
        assert R == S1.R and rL > rH; s.R, s.eps, s.rho, s.mu, s.g, s.ctr = R, eps, dict(L=rL, H=rH), mu, gam, np.array(ctr, float); s.m = ModeO(sv=S0, rL=rL, rH=rH, mL=mu, mH=mu, g=gam, Rr=R); assert s.m.residual < 1e-10, s.m.residual; s.s = s.m.s; s.memo = {p: (np.empty(0, complex), np.empty((7, 0), complex)) for p in "LH"}; s.band = 1.5/n + .015
        s.th = 2*np.pi*np.arange(s.NT)/s.NT; x = np.cos(np.pi*(np.arange(s.NC) + .5)/s.NC); V = np.linalg.inv(C.chebvander(x, s.NC - 1)); s.cf, s.cu = {}, {}
        for p in "LH": A = s.direct(p, (R + s.band*x)[:, None]*np.exp(1j*s.th)); F = np.fft.fft(A, axis=2)/s.NT; k = np.r_[s.NT - s.KF:s.NT, 0:s.KF + 1]; s.cf[p] = np.einsum("ij,ajk->aik", V, F[:, :, k]); s.cu[p] = V @ (A[2]*np.cos(s.th) - A[1]*np.sin(s.th))
        n = np.arange(1, s.K + 5)[:, None]; j = np.arange(36)[None]; s.reg = np.array([[(-1)**a*math.comb(a + b - 1, b)*GF9.get(a + b, 0.)*R**a for b in range(36)] for a in range(1, s.K + 5)])      # L^_n = R^n L_n の、近い像 9 つを除いた分（z の冪の係数）
    def L(s, z, M):
        """sum_n R^n L_n(z) M[n - 1]：近い像 9 つは冪、ほかは z の多項式。M は [n, 欄]（複素）"""
        big = np.abs(M).max(1); n = int(np.nonzero(big > 1e-19*big.max())[0][-1]) + 1 if big.max() else 1; M = M[:n]; Mr, Mi = M.real.copy(), M.imag.copy(); c = s.reg[:n].T @ M; o = np.zeros((len(z), M.shape[1]), complex)
        for a in c[::-1]: o = o*z[:, None] + a
        for w in NEAR9:
            q = s.R/(z - w); P = np.cumprod(np.repeat(q[:, None], n, 1), 1)
            o += P @ Mr + 1j*(P @ Mi) if np.iscomplexobj(M) else P @ Mr
        return o
    def hoka(s, z, a, b, rot, uni, three=False):
        """外の種の和（欄ごと）：G, G_z, G_zb, B'、three なら G_zz, B'' も。a, b：[n, 欄]（n = 1..K）、rot：実、uni：複素"""
        K, R, q = s.K, s.R, a.shape[1]; n = np.arange(1, K + 1)[:, None]; pi = np.pi
        def up(v, k): o = np.zeros((K + 4, q), complex); o[k:k + K] = v; return o      # L^_{n + k} の係数
        T = [up(b, 0)/R, up(-n*b, 1)/R**2, up(n*(n + 1)*b, 2)/R**3, up(-n*a, 1)/R + up(-n*b, 2)/pi/R**3, up(n*(n + 1)*a, 2)/R**2 + up(n*(n + 2)*b, 3)/pi/R**4] + ([up(-n*(n + 1)*(n + 2)*b, 3)/R**4, up(-n*(n + 1)*(n + 2)*a, 3)/R**3 - up(n*(n + 2)*(n + 3)*b, 4)/pi/R**5] if three else []); W = np.zeros((K + 4, 3), complex); W[0, 0], W[1, 1], W[2, 2] = 1/R, 1/R**2, -2/R**3
        X = s.L(z, np.concatenate(T + [W], 1)); ze, wp, wq = (X[:, [-3 + i]] for i in range(3)); X = [X[:, i*q:(i + 1)*q] for i in range(len(T))]; B, B1, B2, A1, A2 = X[:5]; zb = z.conj()[:, None]; z = z[:, None]; b1 = b[0].conj()[None]
        A1 = A1 - ze*B1/pi + pi*b1*z + 1j*rot*ze + uni; A2 = A2 + (wp*B1 - ze*B2)/pi + pi*b1 - 1j*rot*wp; o = [A1 + zb*B1 - B.conj() - 1j*pi*rot*zb, A2 + zb*B2, B1 - B1.conj() - 1j*pi*rot, B1]
        if three: B3, A3 = X[5:7]; o += [A3 + (wq*B1 + 2*wp*B2 - ze*B3)/pi - 1j*rot*wq + zb*B3, B2]
        return o
    def coef(s, t):
        if getattr(s, "_t", None) == t: return s._q
        a, ad = s.a(t), s.a(t)*s.s; rr = s.rho_(s.th, t); e = rr - s.R; et = s.zeta(s.th, t, 1)*s.R/rr; x = e/s.band; assert np.abs(x).max() < .9; h = s.band; V, Vt = (a*s.cu["H"]).real, (ad*s.cu["H"]).real; U, Ut = (a*(s.cu["H"] - s.cu["L"])).real, (ad*(s.cu["H"] - s.cu["L"])).real
        ev = lambda c, d=0: C.chebval(x, C.chebder(c, d) if d else c, tensor=False)/h**d
        def it(c): q = C.chebint(c, lbnd=0); return h*C.chebval(x, q, tensor=False)
        b, bt = it(V), it(Vt) + ev(V)*et; g, gt = -it(U), -it(Ut) - ev(U)*et; g1, g1t = -ev(U), -ev(Ut) - ev(U, 1)*et; g2, g2t = -ev(U, 1), -(ev(Ut, 1) + ev(U, 2)*et)      # ここまで nami980.coef と同じ
        K, R = s.K, s.R; BL = s.base("L", rr); q = lambda B: np.concatenate([np.concatenate([v.imag, v.real], 1) for v in B], 1); L = [q(BL[d]) for d in range(4)]; m = 4*K + 3; I = np.eye(K); O = np.zeros((K, K)); O3 = np.zeros((K, 3))
        F = s.hoka(rr*np.exp(1j*s.th), np.concatenate([I, 1j*I, O, O, O3], 1), np.concatenate([O, O, I, 1j*I, O3], 1), np.r_[np.zeros(4*K), 1., 0., 0.], np.r_[np.zeros(4*K + 1), 1., 1j], True); ei = np.exp(1j*s.th)[:, None]; k = np.fft.fftfreq(s.NT, 1/s.NT); k[s.NT//2] = 0; rt = np.fft.ifft(1j*k*np.fft.fft(rr)).real
        H1, H2, H3 = (F[0]*ei).imag, (F[1]*ei**2 + F[2]).imag, (F[4]*ei**3 + 2*F[5]*ei - F[5].conj()/ei).imag; f = np.fft.fft(rr[:, None]*(F[0]*ei).real + rt[:, None]*H1, axis=0); kk = np.where(k == 0, 1, k)[:, None]; H0 = np.fft.ifft(np.where(k[:, None] == 0, 0, f/(1j*kk)), axis=0).real; me = lambda v: v - v.mean(0)
        Z = np.zeros((s.NT, m)); ZL = np.zeros((s.NT, L[0].shape[1])); A = np.block([[ZL, H0], [L[0], Z], [R*L[1], -R*H1], [R*R*L[2], -R*R*H2]]); sc = np.abs(A).max(0); on = sc > 0; Q, T = np.linalg.qr(A[:, on]/sc[on]); y, yt = np.zeros(A.shape[1]), np.zeros(A.shape[1])
        d = np.r_[me(b), b + g, R*g1, R*R*g2]; y[on] = np.linalg.solve(T, Q.T @ d)/sc[on]; s.nokori = float(np.abs(A @ y - d).max()/np.abs(d).max()); yL, yH = y[:ZL.shape[1]], y[ZL.shape[1]:]
        dt = np.r_[me(bt) - me((H1 @ yH)*et), bt + gt - (L[1] @ yL)*et, R*g1t - R*(L[2] @ yL - H2 @ yH)*et, R*R*g2t - R*R*(L[3] @ yL - H3 @ yH)*et]; yt[on] = np.linalg.solve(T, Q.T @ dt)/sc[on]; s.nokori_t = float(np.abs(A @ yt - dt).max()/np.abs(dt).max())
        def c(v): u, w = v[:ZL.shape[1]].reshape(2, 2, -1), v[ZL.shape[1]:]; return u[:, 0] + 1j*u[:, 1], (w[:K] + 1j*w[K:2*K], w[2*K:3*K] + 1j*w[3*K:4*K], w[4*K], w[4*K + 1] + 1j*w[4*K + 2])
        (u, w), (ut, wt) = c(y), c(yt); s._t = t; s._q = dict(L=(u, ut), H=(w, wt)); return s._q
    def partH(s, z, c, ct):
        q = [np.stack([c[i], ct[i]], -1) for i in range(4)]; G, Gz, Gb, B1 = s.hoka(z, q[0], q[1], q[2], q[3]); X, Y = (Gz + Gb)[:, 0], (1j*(Gz - Gb))[:, 0]; O = np.zeros(len(z)); return np.array([G[:, 0].real, -G[:, 0].imag, X.real, Y.real, -X.imag, -Y.imag, O, O, G[:, 1].real, -G[:, 1].imag, 4*s.mu*B1[:, 0].real])
class Hyou:
    """固有の形の表：角度のフーリエ × 半径のチェビシェフを、相の全部の点で（B は点が毎歩動くので、点ごとの覚えが効かない）"""
    def __init__(s, w):
        s.t = {}
        for p, lo, hi, nc, kf in (("L", 0., w.R + w.band, 44, 28), ("H", w.R - w.band, .7072, 64, 72)):
            nt = 256; x = np.cos(np.pi*(np.arange(nc) + .5)/nc); V = np.linalg.inv(C.chebvander(x, nc - 1)); A = w.direct(p, (lo + (hi - lo)*(x + 1)/2)[:, None]*np.exp(2j*np.pi*np.arange(nt)/nt)); F = np.fft.fft(A, axis=2)/nt; F = np.einsum("ij,ajk->aik", V, F[:, :, np.r_[nt - kf:nt, 0:kf + 1]]).transpose(1, 0, 2).reshape(nc, -1); s.t[p] = lo, hi, nc, kf, F.real.copy(), F.imag.copy()
    def __call__(s, p, z):
        lo, hi, nc, kf, Fr, Fi = s.t[p]; o = np.empty((7, len(z)), complex); n = 2*kf + 1
        for i in range(0, len(z), 4000):
            q = z[i:i + 4000]; r = np.abs(q); q = np.where(r > 0, q/np.where(r > 0, r, 1.), 1.); T = C.chebvander(2*(r - lo)/(hi - lo) - 1, nc - 1); E = np.ones((len(q), n), complex); E[:, kf + 1:] = np.cumprod(np.repeat(q[:, None], kf, 1), 1); E[:, :kf] = E[:, :kf:-1].conj(); A = (T @ Fr + 1j*(T @ Fi)).reshape(len(q), 7, n); o[:, i:i + 4000] = (A @ E[:, :, None])[:, :, 0].T
        return o
class Nagare:
    """B：直した波 w（中が軽い滴は nami980.Nami、重い滴は NamiO）に一様な流れ U を足した物。答えは u = U + w(x - U t, t)。(U + w).grad と時間微分の U の分は打ち消すので、体積力も荷重も、中心を U t だけ動かして読んだ w の物と同じ。cells：home でずらしたセルの数（run980.CELLS そのもの）"""
    def __init__(s, w, U, n, cells): s.w, s.U, s.n, s.cells, s.c0 = w, np.array(U, float), n, cells, np.array(w.ctr, float); w.ctr = s.c0.copy(); w.mode = Hyou(w)
    def __getattr__(s, k):
        if k == "w": raise AttributeError(k)
        return getattr(s.w, k)
    def at(s, t): s.w.ctr[:] = s.c0 + s.U*t - np.asarray(s.cells)/s.n; return s.w
    def curve(s, t, n=1024): return s.at(t).curve(t, n)
    def full(s, p, x, y, t): F, f = s.at(t).full(p, x, y, t); F = F.copy(); F[1] += s.U[0]; F[2] += s.U[1]; return F, f
    def velocity(s, p, x, y, t=0.): return s.full(p, x, y, t)[0][1:3]
    def load(s, D, Pm, t, which="LHj"): return s.at(t).load(D, Pm, t, which)
