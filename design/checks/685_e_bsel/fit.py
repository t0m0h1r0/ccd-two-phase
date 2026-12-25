"""#685(b) selection: fit errors only (no time stepping).  env as ta/run.sh (N, NC, NTH, RHO).  usage: fit.py tools | fit.py run CAND[,CAND..] OUT"""
import os, sys, json, math, time, numpy as np
ARGS = sys.argv[1:]; sys.argv = sys.argv[:1]
import fastA, r3t as T, t4
from curve import evalz
sys.path.append(os.environ['TAE']); import read_colT as C
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; K = D.K
CAND = dict(C0=(1., .26, .075), C1=(1., .26, .0375), C2=(.5, .26, .075), C3=(.5, .26, .0375), C4=(1., .32, .075))
def setup(cand, sh):
    A, R, TE = CAND[cand]; M = {24: 24, 36: 54, 48: 96, 60: 150}[N]; ctr = np.array([.5473, .5119]) + sh/N
    D.A = A; D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = ctr; D.T = TE; D.TAU = TE/M; D.setup(); assert D.A == A
    return ctr[0] + 1j*ctr[1] + R*np.exp(2j*np.pi*np.arange(1024)/1024), TE
def resample(z, m=1024):                                   # equal arc length samples of the closed curve given by Fourier interpolation
    F = np.fft.fft(z); n = len(z); G_ = np.zeros(8192, complex); G_[:n//2] = F[:n//2]; G_[-n//2:] = F[-n//2:]; w = np.fft.ifft(G_)*8192/n
    s = np.r_[0, np.cumsum(np.abs(np.diff(np.r_[w, w[:1]])))]; q = s[-1]*np.arange(m)/m; w1 = np.r_[w, w[:1]]; return np.interp(q, s, w1.real) + 1j*np.interp(q, s, w1.imag)
def fit_curve(z): return np.linalg.lstsq(C.basis(NC*np.arange(len(z))/len(z), NC).astype(complex), z, rcond=None)[0]
def project(c, tg_fun):
    P = RM.space(c); S, Z = P["S"], P["Z"]; q = G.Pts(c, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(tg_fun(P, p, q.p[p][0], q.p[p][1])) for p in q.p}
    y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); return P, y
def errs(P, y, t):
    S = P["S"]; o = {}
    for p in "LH": x, z, w = S.pts[p]; u, v, _ = T3.vel(S, p, y, x, z); a, b = D.uref(x, z, t); o[p] = float(np.sqrt(w @ ((u - a)**2 + (v - b)**2))); o["rel" + p] = o[p]/float(np.sqrt(w @ (a*a + b*b)))
    D.STAGE["t"] = t; T.gradm(P, y); o["g2"] = T.GR["L"] + T.GR["H"]; return o
def one(cand, sh):
    z0, TE = setup(cand, sh); g2 = []; out = {}; chk = dict(Wk=0., vmin=1e9, ratio=[1e9, 0.], reach=1e9, box=1e9)
    for k in range(7):
        t = k*TE/6; w = D.trace(z0, 0., t) if k else z0; z = resample(w); c = fit_curve(z); r = np.abs(evalz(c, np.arange(0, NC, 1/64), 1))*N
        chk["ratio"] = [min(chk["ratio"][0], float(r.min())), max(chk["ratio"][1], float(r.max()))]
        P, y = project(c, lambda P, p, x, zz: D.uref(x, zz, t)); e = errs(P, y, t); g2.append(e["g2"])
        if k in (2, 4, 6):
            d, _ = C.dsnu(c, z); j = k//2; out[j] = dict(uL=e["L"], uH=e["H"], dnu=d, grad=math.sqrt(sum((g2[i] + g2[i+1])/2*TE/6 for i in range(k))))
    return dict(q=out, ratio=chk["ratio"])
if __name__ == "__main__":
    t0 = time.time()
    if ARGS[0] == "tools":
        z0, TE = setup("C0", 0.); rg = np.random.default_rng(1); c = fit_curve(resample(z0)) + 1e-3*(rg.standard_normal(NC) + 1j*rg.standard_normal(NC))
        s = NC*np.arange(1024)/1024; zz = evalz(c, s); print("T1 curve element recovered: max diff %.1e | basis vs evalz %.1e" % (np.abs(fit_curve(zz) - c).max(), np.abs(C.basis(s, NC) @ c - zz).max()))
        c = fit_curve(resample(z0)); P, y = project(c, lambda P, p, x, zz: D.uref(x, zz, 0.))
        P2, y2 = project(c, lambda P_, p, x, zz: T3.vel(P["S"], p, y, x, zz)[:2])
        num = den = 0.
        for p in "LH": x, z, w = P2["S"].pts[p]; u, v, _ = T3.vel(P2["S"], p, y2, x, z); a, b, _ = T3.vel(P["S"], p, y, x, z); num += w @ ((u - a)**2 + (v - b)**2); den += w @ (a*a + b*b)
        print("T2 space element recovered: rel diff %.1e" % math.sqrt(num/den), "| %.0fs" % (time.time() - t0))
    else:
        res = {}
        for cand in ARGS[1].split(","):
            for sh in (0., .3, -.3):
                t = time.time(); res["%s %g" % (cand, sh)] = one(cand, sh); json.dump(res, open(ARGS[2], "w")); print(cand, sh, "%.0fs" % (time.time() - t), flush=True)
