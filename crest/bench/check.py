"""L0 of the cluster (C's line: new <= max(old, 1e-13)): every variant against a reference in 80-bit arithmetic written from the definition (sum over the 36 + 2 functions), on every STRIDE-th point (default 200).
rows: velocity at the points (relative to max |w|), carried points (absolute, box 1), matrix and load over the same points (entry differences relative to the largest entry); controls: phi~ sums to 1, symmetry, and a deliberately wrong table must be seen."""
import sys, json, numpy as np; import kernels as K, importlib
LD = np.longdouble; d, F, sp, pt, y0, ym, PH = K.d, K.F, K.sp, K.pt, K.y0, K.ym, K.PH; h2 = LD(K.tau)/2; FL = np.array([[LD(int(round(v*120)))/LD(120) if abs(v*120 - round(v*120)) < 1e-9 else LD(v) for v in r] for r in F]); print("F*120 integer:", bool(np.abs(F*120 - np.round(F*120)).max() < 1e-9), "sum phi~ - 1:", float(np.abs(FL.sum(1) - np.array([1, 0, 0, 0, 0, 0])).max()))
def rows(s, x, z):
    lut, off, nc, nd = s; N = len(lut); X, Z = x*LD(N), z*LD(N); i, k = np.floor(X).astype(int), np.floor(Z).astype(int); P = lambda t: t[:, None]**np.arange(6); D = lambda t: np.c_[np.zeros(len(t), LD), t[:, None]**np.arange(5)*np.arange(1, 6)]; a0, a1, b0, b1 = P(X - i) @ FL, D(X - i) @ FL*N, P(Z - k) @ FL, D(Z - k) @ FL*N; n = len(x); U, V = np.zeros((n, nd), LD), np.zeros((n, nd), LD); r = np.arange(n); nn = int(lut.max()) + 1
    for a in range(6):
        for b in range(6): j = lut[(i + a - 2) % N, (k + b - 2) % N]; m = j >= 0; U[r[m], off + j[m]] += (a0[:, a]*b1[:, b])[m]; V[r[m], off + j[m]] -= (a1[:, a]*b0[:, b])[m]
    if nc: U[:, off + nn] = 1; V[:, off + nn + 1] = 1
    return U, V
import os; ST = int(os.environ.get('STRIDE', 200)); REF = {}
def mul(U, g, V): a, b = np.flatnonzero((U != 0).any(0)), np.flatnonzero((V != 0).any(0)); o = np.zeros((U.shape[1], V.shape[1]), LD); o[np.ix_(a, b)] = (U[:, a].T*g) @ V[:, b]; return o
for v in sys.argv[4].split(","):
    M, r, MR, rr = np.zeros((K.nm, K.nm)), np.zeros(K.nm), np.zeros((K.nm, K.nm), LD), np.zeros(K.nm, LD); e = {}; Kn = None if v == "orig" else importlib.import_module("crest_proto." + {"np": "k_numpy", "nb": "k_numba", "rs": "k_rust"}[v]); T3 = G = None
    if v == "orig": import r3r_d as T3, r3g as G, scipy.sparse as sps
    for p in PH:
        x, z, w, rho = pt[p]; x, z, w = [np.ascontiguousarray(q[::ST]) for q in (x, z, w)]; A, B = sp[p, "0"], sp[p, "m"]; X, Z = x.astype(LD), z.astype(LD)
        if p not in REF:
            for _ in range(60):
                U, V = rows(A, (x + X)/2, (z + Z)/2); Xn, Zn = x + h2*(U @ y0.astype(LD)), z + h2*(V @ y0.astype(LD)); c = max(abs(Xn - X).max(), abs(Zn - Z).max()); X, Z = Xn, Zn
                if c < 1e-19: break
            U, V = rows(A, x.astype(LD), z.astype(LD)); ur, vr = U @ y0.astype(LD), V @ y0.astype(LD); Xd, Zd = X.astype(float), Z.astype(float); U, V = rows(B, Xd.astype(LD), Zd.astype(LD)); g = rho*w.astype(LD); REF[p] = X, Z, ur, vr, Xd, Zd, mul(U, g, U) + mul(V, g, V), U.T @ (g*(ur.astype(float) - U @ ym.astype(LD))) + V.T @ (g*(vr.astype(float) - V @ ym.astype(LD)))
        X, Z, ur, vr, Xd, Zd, m_, r_ = REF[p]; MR += m_; rr += r_; s = float(max(abs(ur).max(), abs(vr).max()))
        if v == "orig":
            class S: pass
            o = {}
            for q in "0m": S_ = S(); S_.N, S_.lut, S_.nodes, S_.off, S_.ndof = len(sp[p, q][0]), {p: sp[p, q][0]}, {p: range(int(sp[p, q][0].max()) + 1)}, {p: sp[p, q][1]}, sp[p, q][3]; o[q] = S_
            Xv, Zv, *_ = T3.flow(o["0"], p, y0, x, z, float(h2)); b = G.bmat(o["0"], p, x, z)[0] @ y0; u, vv = b[:len(x)], b[len(x):]; Bm = G.bmat(o["m"], p, Xd, Zd)[0]; W = np.tile(w, 2); M += rho*(Bm.T @ sps.diags(W) @ Bm).toarray(); r += rho*(Bm.T @ (W*(np.r_[ur.astype(float), vr.astype(float)] - Bm @ ym)))
        else: Xv, Zv, *_ = Kn.carry(A, y0, x, z, float(h2), F); u, vv, _ = Kn.vel(A, y0, x, z, F); Kn.assemble(B, Xd, Zd, w, rho, F, M); Kn.load(B, Xd, Zd, w, rho, ur.astype(float), vr.astype(float), ym, F, r)
        e["vel"] = max(e.get("vel", 0), float(max(abs(u - ur).max(), abs(vv - vr).max()))/s); e["carry"] = max(e.get("carry", 0), float(max(abs(Xv - X).max(), abs(Zv - Z).max())))
    e["matrix"] = float(abs(M - MR).max()/abs(MR).max()); e["load"] = float(abs(r - rr).max()/abs(rr).max()); e["asym"] = float(np.abs(M - M.T).max()/np.abs(M).max()); print(v, json.dumps(e), flush=True)
if "nb" in sys.argv[4]:
    import crest_proto.k_numba as Q; F2 = F.copy(); F2[3, 2] *= 1 + 1e-10; x, z, w, rho = pt["L"]; x, z = x[::ST].copy(), z[::ST].copy(); U, V = rows(sp["L", "0"], x.astype(LD), z.astype(LD)); u, v, _ = Q.vel(sp["L", "0"], y0, x, z, F2); print("control: table off by 1e-10 ->", float(abs(u - U @ y0).max()/abs(U @ y0).max()))
