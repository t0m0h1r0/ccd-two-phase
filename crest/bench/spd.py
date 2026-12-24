"""Theory check for reusing the symbolic work: K = E^T (M + tau/2 A) E on the tied space (rows of the interface not yet imposed, one psi column per phase dropped as in the tool) is symmetric positive definite, so it has a Cholesky factor whose structure is fixed by the pattern (no pivots), and the 2 Nc - 1 interface rows C enter through a small dense Schur matrix S = C K^-1 C^T.
Own mass matrix (not the carried points). Prints conditions after diagonal scaling and the agreement with the tool's kernel form for random loads."""
import sys; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np, scipy.linalg as sl, json, r3o2 as D
RM, R, T3 = D.RM, D.R, D.T3; D.setup(); f = np.load(sys.argv[1]); P = RM.space(f["c"]); S, Z, E = P["S"], P["Z"], P["S"].E; w = np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"]); G = w[:, None]*S.M + D.TAU/2*S.A; keep = np.ones(E.shape[1], bool); Mr = E.T @ S.M @ E
for ph in "LH": i = [v for k, v in S.ext_rows[ph][0].items() if k[0] != "const"]; keep[i[int(np.argmax(np.diag(Mr)[i]))]] = False
E = E[:, keep]; K = E.T @ G @ E; C = R.rows_for_kernel(S.C, D.NC) @ E; d = 1/np.sqrt(np.diag(K)); K = d[:, None]*K*d; C = C*d; C /= np.linalg.norm(C, axis=1)[:, None]; ev = np.linalg.eigvalsh(K); L = sl.cho_factor(K); X = sl.cho_solve(L, C.T); Sc = C @ X; es = np.linalg.eigvalsh(Sc); LS = sl.cho_factor(Sc); r = np.random.default_rng(0); e = []; Mk = w[:, None]*S.M; Gz = Z.T @ G @ Z; dz = 1/np.sqrt(np.diag(Gz)); lz = sl.lu_factor(dz[:, None]*Gz*dz)
for _ in range(5):
    b = G @ (Z @ r.standard_normal(Z.shape[1])*1.0) + 0; y0 = np.zeros(S.ndof); y1 = np.zeros(S.ndof)
    for _ in range(4): y0 = y0 + Z @ (dz*sl.lu_solve(lz, dz*(Z.T @ (b - G @ y0))))
    q = np.zeros(len(d))
    for _ in range(4): g = d*(E.T @ (b - G @ (E @ (d*q)))); a = sl.cho_solve(L, g); lam = sl.cho_solve(LS, C @ (a + q)); q = q + a - X @ lam
    y1 = E @ (d*q); u = y1 - y0; e.append(float(np.sqrt(abs(u @ Mk @ u)/(y0 @ Mk @ y0))))
print(json.dumps(dict(N=D.N, n=len(d), rows=len(C), K_min=ev[0], K_cond=ev[-1]/ev[0], S_cond=es[-1]/es[0], S_min=es[0], cond_kernel_form=float(np.linalg.cond(dz[:, None]*Gz*dz)), rel_L2_difference=max(e))))
