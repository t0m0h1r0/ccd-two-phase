"""C's independent reader for the time-order table (commit 071d7b01): tread.py RUN12 RUN24 RUN48 RUN96 | tread.py --fake.
Run inside crest/step after `source env.sh theoremA 48; export M=96`: python <this file> RUN12 RUN24 RUN48 RUN96 (or --fake).
Uses only the saved states s_KKK.npz (c1, y1) and the library's space/evaluation. Velocity: L2 difference per phase on the M=96 run's quadrature points at that time,
coarse fields read with the same-phase cell polynomials; weight on points that leave the coefficient set must be 0. Interface: sqrt(gamma) ||d_s nu||, nu = normal distance between the two curves."""
import sys, numpy as np
import fastA, r3t as T
from curve import evalz
import r2space as R2
RM, G, D = T.RM, T.G, T.D
N, NC, GAM = D.N, D.NC, D.SGM
MS = [12, 24, 48, 96]; TS = [("T/3", 1, 3), ("2T/3", 2, 3), ("T", 1, 1)]
def field(S, ph, y, x, yy):
    i, k, _, _ = R2.local(x, yy, N, 1); lut = S.lut[ph]; ok = np.ones(len(x), bool)
    for a in range(6):
        for b in range(6): ok &= lut[(i + a - 2) % N, (k + b - 2) % N] >= 0
    u = np.zeros(len(x)); v = np.zeros(len(x))
    bu, bv, cols = S.evalv(ph, x[ok], yy[ok]); u[ok] = (bu*y[cols]).sum(1); v[ok] = (bv*y[cols]).sum(1)
    return u, v, ok
def curve_diff(ca, cb):
    s = np.arange(0, NC, 1/64); zb, db = evalz(cb, s), evalz(cb, s, 1); n = -1j*db/np.abs(db); t = s.copy(); nu = np.zeros(len(s))
    for it in range(30):
        F = evalz(ca, t) - zb - nu*n; da = evalz(ca, t, 1); det = -da.real*n.imag + da.imag*n.real
        dt = (-F.real*(-n.imag) - (-F.imag)*(-n.real))/det; dn = (da.real*(-F.imag) - da.imag*(-F.real))/det; t += dt; nu += dn
        if max(np.abs(dt).max(), np.abs(dn).max()) < 1e-14: break
    res = np.abs(evalz(ca, t) - zb - nu*n).max(); assert res < 1e-12, "normal intersection did not converge: %.1e" % res; m = len(s); f = 1j*2*np.pi*np.fft.fftfreq(m, NC/m); dnu = np.fft.ifft(f*np.fft.fft(nu)).real
    return float(np.sqrt(GAM*np.sum(dnu**2/np.abs(db))*(NC/m))), float(res), float(np.abs(nu).max())
def read(states):
    out = {}
    for nm, p, q in TS:
        sp = {M: RM.space(states[M](M*p//q)[0]) for M in MS}; st = {M: states[M](M*p//q) for M in MS}; fine = sp[96]["S"]
        for ph in ("L", "H"):
            x, yy, w = fine.pts[ph]; val = {}
            for M in MS:
                u, v, ok = field(sp[M]["S"], ph, st[M][1], x, yy); lost = float(w[~ok].sum())
                if lost != 0: print("UNREADABLE: weight outside the coefficient set", nm, ph, M, lost)
                val[M] = (u, v)
            out[(ph, nm)] = [float(np.sqrt(w @ ((val[a][0] - val[b][0])**2 + (val[a][1] - val[b][1])**2))) for a, b in ((12, 24), (24, 48), (48, 96))]
        cd = [curve_diff(st[a][0], st[b][0]) for a, b in ((12, 24), (24, 48), (48, 96))]
        out[("curve", nm)] = [c[0] for c in cd]; print("curve newton residual max", max(c[1] for c in cd), "max|nu|", [c[2] for c in cd], flush=True)
    return out
def report(out):
    both_low = []; all_hi = True
    for k, (d1, d2, d3) in out.items():
        r1, r2 = d1/d2, d2/d3; all_hi &= r1 >= 3.3 and r2 >= 3.3
        if r1 <= 2.83 and r2 <= 2.83: both_low.append((k, "not decreasing" if d3 >= d2 else ""))
        print("%-6s %-5s d1 %.4e d2 %.4e d3 %.4e  r1 %.3f r2 %.3f" % (k[0], k[1], d1, d2, d3, r1, r2))
    print("table section 4 (gates of section 3 not checked here):", "agrees with 2nd order" if all_hi else ("does not agree " + str(both_low)) if both_low else "unreadable")
def real(dirs):
    return {M: (lambda d: (lambda k: (lambda z: (z["c1"], z["y1"]))(np.load("%s/s_%03d.npz" % (d, k)))))(d) for M, d in zip(MS, dirs)}
def fake(amp_v, amp_c, flip=False):
    import scipy.sparse as sps, scipy.sparse.linalg as spl
    R = .26; ctr = np.array([.5473, .5119]); K = 2*np.pi
    A = np.stack([G.pphi(np.arange(NC) - m, NC) for m in range(NC)], 1); th = 2*np.pi*np.arange(NC)/NC
    tau2 = {M: (.075/M)**2 for M in MS}
    def make(M):
        def get(k):
            eps = amp_c*tau2[M]; z = ctr[0] + 1j*ctr[1] + R*(1 + eps*np.cos(3*th))*np.exp(1j*th); c = np.linalg.solve(A, z)
            S = RM.space(c)["S"]; y = np.zeros(S.ndof)
            for ph in ("L", "H"):
                x, yy, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, yy)
                tx = np.sin(K*x)*np.cos(K*yy) + amp_v*tau2[M]*np.sin(2*K*x)*np.cos(2*K*yy); ty = -np.cos(K*x)*np.sin(K*yy) - amp_v*tau2[M]*np.cos(2*K*x)*np.sin(2*K*yy)
                sw = np.sqrt(w); rows = np.repeat(np.arange(len(x)), 38)
                Bu = sps.csr_matrix(((u*sw[:, None]).ravel(), (rows, cols.ravel())), (len(x), S.ndof)); Bv = sps.csr_matrix(((v*sw[:, None]).ravel(), (rows, cols.ravel())), (len(x), S.ndof))
                B = sps.vstack([Bu, Bv]).tocsc(); used = np.flatnonzero(np.asarray(abs(B).sum(0)).ravel() > 0); Bm = B[:, used]; rhs = np.r_[tx*sw, ty*sw]
                H = (Bm.T @ Bm).tocsc(); d = 1/np.sqrt(H.diagonal() + 1e-300); Hs = sps.diags(d) @ H @ sps.diags(d) + 1e-11*sps.identity(len(used)); lu = spl.splu(Hs.tocsc()); g = Bm.T @ rhs; sol = d*lu.solve(d*g)
                for it in range(4): sol += d*lu.solve(d*(Bm.T @ (rhs - Bm @ sol)))
                print("  fake fit M", M, ph, "rel residual %.1e" % (np.linalg.norm(Bm @ sol - rhs)/np.linalg.norm(rhs))); y[used] += sol
            return c, y
        cache = {}
        return lambda k: cache.setdefault("s", get(0))
    states = {M: make(M) for M in MS}
    out = read(states)
    # known answer: differences of tau^2 times the norm of the added field (on the fine points) and of the curve mode
    S = RM.space(states[96](0)[0])["S"]
    for ph in ("L", "H"):
        x, yy, w = S.pts[ph]; nw = float(np.sqrt(w @ ((np.sin(2*K*x)*np.cos(2*K*yy))**2 + (np.cos(2*K*x)*np.sin(2*K*yy))**2)))
        print("known", ph, ["%.4e" % (amp_v*(tau2[a] - tau2[b])*nw) for a, b in ((12, 24), (24, 48), (48, 96))])
    print("known curve", ["%.4e" % np.sqrt(GAM*9*(amp_c*(tau2[a] - tau2[b]))**2*np.pi*R) for a, b in ((12, 24), (24, 48), (48, 96))])
    report(out)
if __name__ == "__main__":
    if sys.argv[1] == "--fake": fake(100.0, 20.0)
    else: report(read(real(sys.argv[1:5])))
