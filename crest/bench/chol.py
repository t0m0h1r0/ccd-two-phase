"""Dense kernel form (as the tool) against sparse Cholesky + Schur on the captured matrices; one thread. chol.py <mat.npz> <repeat>
Everything a step replaces is timed: old = kernel basis Z, Z^T G Z, LU, response of the 2 Nc curve unknowns (stage only), the corrections; new = E^T G E, scaling, numeric factor, S, response, corrections. Diagnostics (singular/eigenvalues, seam) are separate lines."""
import sys, json, time, resource; import numpy as np, scipy.sparse as sps, scipy.linalg as sl, cvxopt, cvxopt.cholmod as ch
d = np.load(sys.argv[1]); rep = int(sys.argv[2]); N, NC, tau = int(d["N"]), int(d["NC"]), float(d["tau"]); get = lambda a, q: sps.csr_matrix((d[f"{a}_{q}_d"], d[f"{a}_{q}_i"], d[f"{a}_{q}_p"]), shape=tuple(d[f"{a}_{q}_s"])); tic = time.perf_counter
def old(a, D):
    t = {}; E, C, M, G, b = D["Ed"], D["Cd"], D["M1d"], D["Gd"], D["b"]; s = tic(); Mr = E.T @ M @ E; keep = np.ones(len(Mr), bool); keep[D["drop"]] = False; i = np.nonzero(keep)[0]; dj = 1/np.sqrt(np.diag(Mr)[i]); A = (C @ E)[:, i]*dj; A = A/np.linalg.norm(A, axis=1, keepdims=True); Q, _ = np.linalg.qr(A.T, mode="complete"); Zr = np.zeros((len(Mr), len(i) - len(A))); Zr[i] = dj[:, None]*Q[:, len(A):]; Z = E @ Zr; t["basis"] = tic() - s
    s = tic(); sv = np.linalg.svd(A, compute_uv=False); ev = np.linalg.eigvalsh(Z.T @ M @ Z); t["diag"] = tic() - s
    s = tic(); H = Z.T @ G @ Z; t["reduce"] = tic() - s; s = tic(); q = 1/np.sqrt(np.diag(H)); lu = sl.lu_factor(q[:, None]*H*q); t["factor"] = tic() - s
    if a == "m": s = tic(); KZ = D["Kst"] @ Z; R = Z @ np.linalg.solve(H, KZ.T); t["resp"] = tic() - s
    else: R = None; s = tic(); sl.eigh(H, Z.T @ D["Mownd"] @ Z, eigvals_only=True); t["diag"] += tic() - s
    s = tic(); y = np.zeros(len(b))
    for _ in range(5): y = y + Z @ (q*sl.lu_solve(lu, q*(Z.T @ (b - D["G"] @ y))))
    t["solve"] = tic() - s; return y, R, t, sv[-1]/sv[0]
SYM = {}
def new(a, D, reuse):
    t = {}; Es, G, C, b = D["Es"], D["G"], D["Cs"], D["b"]; s = tic(); K = (Es.T @ G @ Es).tocsc(); q = 1/np.sqrt(K.diagonal()); K = sps.diags(q) @ K @ sps.diags(q); L = sps.tril(K, format="coo"); CE = np.asarray((C @ Es).todense())*q; n = np.linalg.norm(CE, axis=1); CE = CE/n[:, None]; t["reduce"] = tic() - s
    s = tic(); A = cvxopt.spmatrix(cvxopt.matrix(L.data), cvxopt.matrix(L.row.astype(np.int64)), cvxopt.matrix(L.col.astype(np.int64)), L.shape); t["convert"] = tic() - s
    s = tic(); F = SYM[a] if reuse else ch.symbolic(A); SYM[a] = F; t["symbolic"] = tic() - s; s = tic(); ch.numeric(A, F); t["factor"] = tic() - s; X = cvxopt.matrix(CE.T.copy(order="F")); s = tic(); ch.solve(F, X); X = np.array(X); S = CE @ X; S = (S + S.T)/2; ls = sl.cho_factor(S); t["schur"] = tic() - s
    def app(R):                                                          # solution of the constrained problem for reduced right-hand sides (columns); second part: correction of C z = 0
        B = cvxopt.matrix(np.asfortranarray(R)); ch.solve(F, B); B = np.array(B); return B - X @ sl.cho_solve(ls, CE @ B)
    R = None
    if a == "m": s = tic(); R = Es @ (q[:, None]*app(q[:, None]*(Es.T @ D["Kst"].T))); t["resp"] = tic() - s
    s = tic(); z = np.zeros(len(q))
    for _ in range(5): r = q*(Es.T @ (b - G @ (Es @ (q*z)))); w = app(r[:, None])[:, 0]; z = z + w - X @ sl.cho_solve(ls, CE @ z)
    y = Es @ (q*z); t["solve"] = tic() - s; Ld = np.array(ch.diag(F)).ravel(); ev = np.linalg.eigvalsh(S); g = dict(pivot2=float((Ld.min()/Ld.max())**2), S=float(ev[0]/ev[-1]), S_cond=float(ev[-1]/ev[0]), Cz=float(np.abs(CE @ z).max()/np.abs(z).max()), n=len(q), nnzK=int(K.nnz)); return y, R, t, g
for a in "m1":
    E, C = get(a, "E"), get(a, "C"); keep = np.ones(E.shape[1], bool); keep[d[a + "_drop"]] = False; Ck = sps.csr_matrix(np.delete(C.toarray(), NC - 1, 0)); D = dict(Ed=E.toarray(), Es=E[:, np.nonzero(keep)[0]].tocsr(), Cd=Ck.toarray(), Cs=Ck, M1d=get(a, "M1phase").toarray(), Mownd=get(a, "Mown").toarray(), G=get(a, "G"), b=d[a + "_b"], drop=d[a + "_drop"], Kst=get(a, "Kst").toarray()); D["Gd"] = D["G"].toarray(); TO, TN = [], []
    for r in range(rep): yo, Ro, t, sm = old(a, D); TO.append(t)
    for r in range(rep + 1): yn, Rn, t, g = new(a, D, r > 0); TN.append(t)
    M = get(a, "Mown"); nm = lambda v: float(np.sqrt(max(v @ (M @ v), 0))); med = lambda T: {k: round(float(np.median([t[k] for t in T])), 4) for k in T[0]}; to, tn = med(TO), med(TN[1:]); so, sn = sum(v for k, v in to.items() if k != "diag"), sum(tn.values())
    print(json.dumps(dict(N=N, mat="stage" if a == "m" else "end", old=to, new=tn, first_symbolic=round(TN[0]["symbolic"], 4), old_sum=round(so, 3), new_sum=round(sn, 3), ratio=round(so/sn, 1), old_diag=to["diag"], diff_new_old=nm(yn - yo)/nm(yo), diff_old_tool=nm(yo - d[a + "_y"])/nm(yo), diff_resp=float(max(nm(Rn[:, j] - Ro[:, j]) for j in range(2*NC))/max(nm(Ro[:, j]) for j in range(2*NC))) if a == "m" else None, smin_rel=float(sm), **g)), flush=True)
print("rss_GB", round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, 2))
