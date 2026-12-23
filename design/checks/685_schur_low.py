"""#685 (B 7987053456, C): lowest directions of the all-constraint matrix (matrix as E's betaall.py, read-only import of A's modules) and how a CCD-space
approximation residual enters them. usage: N Nc circle|m3 thx thy ; A's scratch directory on sys.path through CREST_A."""
import sys, os, json, numpy as np
sys.path.insert(0, os.environ["CREST_A"])
import m3w as M
from t4 import pphi
N, Nc, sh, tx, ty = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]); ctr = complex((np.floor(.6*N) + tx)/N, (np.floor(.55*N) + ty)/N)
S = M.R.Space(M.shape(Nc, 3 if sh == "m3" else 1, .1 if sh == "m3" else 0., ctr), N, {"L": 1., "H": 1.}); E, _ = M.R.build_ext(S, 1)
sp_ = np.hypot(*S.Xp.T); ds = S.wsig*sp_; Hc = ds.sum()/Nc; sg = np.arange(Nc); F, Ft = (np.stack([pphi(S.sig - j - a, Nc) for j in sg], 0) for a in (.5, 0.)); dF, dFt = (np.stack([pphi(S.sig - j - a, Nc, 1) for j in sg], 0)/sp_ for a in (.5, 0.)); g = lambda A: (A*ds) @ A.T
def exact(x, y, ph):                                   # psi_H smooth; psi_L = psi_H + G^2 q (G = circle of radius .25): velocity continuous, 2nd derivative jumps
    a, b = 2*np.pi*x + .3, 2*np.pi*y + .7; px, py = np.cos(a)*np.cos(b), -np.sin(a)*np.sin(b)
    if ph == "L":
        dx, dy = (x - ctr.real + .5) % 1 - .5, (y - ctr.imag + .5) % 1 - .5; G = dx*dx + dy*dy - .25**2; q = 40*(2 + np.cos(2*np.pi*x)); qx = -80*np.pi*np.sin(2*np.pi*x)
        px = px + 4*G*dx*q + G*G*qx; py = py + 4*G*dy*q
    return py, -px
P = {}
for ph in "LH":
    x, y, w = S.pts[ph]; u, v, cols, bad = M.G.ev(S, ph, x, y); assert not bad.any(); ip = np.arange(0, cols.size + 1, 38); h = slice(0, S.off["H"]) if ph == "L" else slice(S.off["H"], S.ndof); use = np.nonzero(np.abs(E[h]).sum(0) > 0)[0]; Es = M.sp.csr_matrix(E[:, use])
    f = lambda q: M.sp.csr_matrix((q.ravel(), cols.ravel(), ip), shape=(len(x), S.ndof)) @ Es; B = M.sp.vstack([f(u), f(v)]).tocsr(); NN, NT = S.curve_vel_matrix(ph, "N") @ E[:, use], S.curve_vel_matrix(ph, "T") @ E[:, use]
    w2 = np.tile(w, 2); G0 = (B.T @ B.multiply(w2[:, None]).tocsr()).toarray(); d = 1/np.sqrt(np.maximum(np.diag(G0), 1e-300)); e, V = np.linalg.eigh(d[:, None]*G0*d); k = e > 1e-13*e[-1]*len(e); Q = d[:, None]*V[:, k]/np.sqrt(e[k])
    U = np.concatenate(exact(x, y, ph)); a = Q.T @ (B.T @ (w2*U)); err = np.sqrt(w2 @ (B @ (Q @ a) - U)**2)
    cu, cv = exact(S.Xc[:, 0], S.Xc[:, 1], ph); P[ph] = dict(N=NN @ Q, T=NT @ Q, a=a, err=float(err), cu=cu, cv=cv)
def white(G, drop):
    e, U = np.linalg.eigh(G); return U[:, drop:]/np.sqrt(e[drop:])
nx, ny = S.Xp[:, 1], -S.Xp[:, 0]
got = P["H"]["N"] @ P["H"]["a"]; ex = P["H"]["cu"]*nx + P["H"]["cv"]*ny; sgn = 1.0 if np.linalg.norm(got - ex) < np.linalg.norm(got + ex) else -1.0
o = dict(case=sys.argv[1:], trace_tool=float(np.linalg.norm(got - sgn*ex)/np.linalg.norm(ex)), err_proj=[P["L"]["err"], P["H"]["err"]])
for r in (1., 1e3):
    s = 1 + r; wj = r/s
    cat = lambda k, a, b: np.hstack([a*P["L"][k], b*P["H"][k]/np.sqrt(r)]); Jn, Jt, An = cat("N", 1, -1), cat("T", 1, -1), cat("N", 1/s, r/s)
    W1, W2, W3 = white(Hc*g(dF)/wj, 1), white(g(Ft)/Hc/wj, 0), white(Hc*g(dFt)/s, 1); Tm = np.vstack([W1.T @ ((F*S.wsig) @ Jn), W2.T @ ((F*S.wsig) @ Jt), W3.T @ ((Ft*S.wsig) @ An)])
    z = np.r_[P["L"]["a"], np.sqrt(r)*P["H"]["a"]]; mex = (Ft*S.wsig) @ (sgn*((P["L"]["cu"]*nx + P["L"]["cv"]*ny)/s + (P["H"]["cu"]*nx + P["H"]["cv"]*ny)*r/s))
    n1, n2 = W1.shape[1], W2.shape[1]; dat = -Tm @ z; dat[n1 + n2:] += W3.T @ mex
    U, sv, Vt = np.linalg.svd(Tm, full_matrices=False); cf = U.T @ dat; corr = cf/sv; m = len(sv); low = slice(m - max(3, m//10), m)
    modes = []
    for i in (m - 1, m - 2, m - 3):
        u = U[:, i]; blk = [u[:n1], u[n1:n1 + n2], u[n1 + n2:]]; sh_ = [float(b @ b) for b in blk]; j = int(np.argmax(sh_)); lam = [W1, W2, W3][j] @ blk[j]; c = np.abs(np.fft.rfft(lam)); p = lam**2
        modes.append(dict(sv=float(sv[i]), share_jn_jt_mean=[round(v, 3) for v in sh_], k_over_Nc=round(float(np.argmax(c))/Nc, 3), participation=round(float(p.sum()**2/(Nc*(p @ p))), 3), data_coef=float(abs(cf[i]))))
    o[f"r{r:g}"] = dict(sv_min=float(sv[-1]), modes=modes, data=float(np.linalg.norm(dat)), corr=float(np.linalg.norm(corr)), amp=float(np.linalg.norm(corr)/np.linalg.norm(dat)), low_share=float(np.sum(corr[low]**2)/np.sum(corr**2)), low_data=float(np.linalg.norm(cf[low])))
print(json.dumps(o))
