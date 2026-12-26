"""E: the mass action of the stage (gram @ stage field) summed directly in long double (basis from the exact rationals of a14), against the original and the fast values."""
import sys, os, numpy as np, scipy.linalg as sl
STEP = os.environ["STEPDIR"]; L = np.longdouble; assert np.finfo(L).eps < 2e-19
ns = {}; exec(open(STEP + "/a14.py").read().split("L = sp.Ma")[0], ns)
F = np.array([[L(int(ns["F"][p, a].p))/L(int(ns["F"][p, a].q)) for a in range(6)] for p in range(6)])
def S1(xi, d):
    P = np.zeros((len(xi), 6), L)
    for p in range(d, 6):
        c = 1
        for m in range(p - d + 1, p + 1): c *= m
        P[:, p] = c*xi**(p - d)
    return P @ F
def ref(z, N):
    r = np.zeros(int(z["ndof"]), L); y = z["yms"].astype(L); off = z["off"]
    for k_, p in enumerate("LH"):
        lut = z["lut" + p]; o = int(off[k_]); rho = L(z["rho"][k_]); Xa, Za, wa = z["X" + p], z["Z" + p], z["w" + p]
        for s in range(0, len(wa), 50000):
            X, Y, w = Xa[s:s + 50000].astype(L)*N, Za[s:s + 50000].astype(L)*N, wa[s:s + 50000].astype(L); i = np.floor(X).astype(int); j = np.floor(Y).astype(int); xi, et = X - i, Y - j
            Sx0, Sx1, Sy0, Sy1 = S1(xi, 0), S1(xi, 1)*N, S1(et, 0), S1(et, 1)*N
            U = (Sx0[:, :, None]*Sy1[:, None, :]).reshape(len(w), 36); V = -(Sx1[:, :, None]*Sy0[:, None, :]).reshape(len(w), 36)
            a = (i[:, None] + np.arange(6) - 2) % N; b = (j[:, None] + np.arange(6) - 2) % N; node = lut[a[:, :, None], b[:, None, :]].reshape(len(w), 36); miss = node < 0; U[miss] = 0; V[miss] = 0; cols = np.where(miss, 0, node) + o
            u = (U*y[cols]).sum(1); v = (V*y[cols]).sum(1)
            if p == "H": c = o + int(z["nH"]); u = u + y[c]; v = v + y[c + 1]; r[c] += rho*(w*u).sum(); r[c + 1] += rho*(w*v).sum()
            np.add.at(r, cols.ravel(), (rho*w[:, None]*(U*u[:, None] + V*v[:, None])).ravel())
    return r
N = 48; o, f, t = np.load("p48o.npz"), np.load("p48f.npz"), np.load("p48t.npz"); Z, M = o["Zm"], o["Mrm"]; H = sl.cho_factor(Z.T @ M @ Z); ZL = Z.astype(L)
def dual(rl):
    v = np.array(ZL.T @ rl, float); return float(np.sqrt(max(v @ sl.cho_solve(H, v), 0)))
line = .1*.01*(.075/96)/N**4; ro, rf = ref(o, N), ref(f, N)
print("N = 48, line %.2e" % line)
print("original - direct %.3e | fast - direct %.3e (each on its own points) | direct at the two point sets %.3e" % (dual(o["q1b"].astype(L) - ro), dual(f["q1b"].astype(L) - rf), dual(ro - rf)))
print("roundoff scale of the original: 2 threads %.3e | fast - original %.3e" % (dual((t["q1b"] - o["q1b"]).astype(L)), dual((f["q1b"] - o["q1b"]).astype(L))))
print("one step: the state difference moves the sum over all boxes by %.2e of (total mass x unit speed); ||dy1||_rho %.2e" % (float(o["dS"]), float(o["dy1"])))
