"""#954: one quadrature level of one placement: quantities of section 3, conditions of section 4, examples 2-4 of section 5."""
import words
STEPS = (12, 24, 48, 96)

def quad(raised):
    """(cut cells of the space, uncut and cut cells of the step points)."""
    return (24, 16, 32) if raised else (16, 12, 24)

def analyse(E, c0, raised, L):
    np, sl, RM, G, T3 = E["np"], E["sl"], E["RM"], E["G"], E["T3"]; ngcs, ng, ngc = quad(raised); fail = []; chk = {}
    P = RM.space(c0, ngc=ngcs); S, Z = P["S"], P["Z"]; rho = G.rho
    q = G.Pts.__new__(G.Pts); q.p = G.points(c0, [(0, 0)], ng, ngc); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.0; B = {}
    for ph, (x, y, w) in q.p.items():
        B[ph], bad = G.bmat(S, ph, x, y)
        if bad.any(): fail.append(f"points outside the dofs ({ph})")
    NC = E["NC"]; chk.update(ncut=len(S.cut), ndof=int(S.ndof), nz=int(Z.shape[1]), E_columns=int(S.E.shape[1]), dim_formula=int(S.E.shape[1]) - 2 - (2*NC - 1), quadrature=dict(space_cut=ngcs, step_uncut=ng, step_cut=ngc))
    if not len(S.cut): fail.append("no cut cell")
    if chk["nz"] != chk["dim_formula"]: fail.append("dimension does not match the formula")
    chk.update(smin_rel=float(P["k"]["smin_rel"]), sat=float(P["k"]["sat"]))
    if not chk["smin_rel"] >= L["smin_min"]: fail.append("smin_rel")
    if not chk["sat"] <= L["sat_max"]: fail.append("sat")
    M = q.gram(B).toarray(); ML = q.gram({"L": B["L"]}).toarray(); Ar, Mr = Z.T @ S.A @ Z, Z.T @ M @ Z; Ar, Mr = (Ar + Ar.T)/2, (Mr + Mr.T)/2
    d = 1/np.sqrt(np.diag(Mr)); As, Ms = d[:, None]*Ar*d, d[:, None]*Mr*d
    ev = np.linalg.eigvalsh(Ms); chk["cond_scaled_M"] = float(ev[-1]/ev[0]) if ev[0] > 0 else float("inf")
    if not chk["cond_scaled_M"] <= L["cond_max"]: fail.append("condition number of the scaled mass")
    lam, V = sl.eigh(As, Ms)
    if not (np.isfinite(lam).all() and np.isfinite(V).all()): raise ValueError("NaN in the eigen solve")
    X = d[:, None]*V; Y = Z @ X; frac = (Y*(ML @ Y)).sum(0)/(Y*(M @ Y)).sum(0); n = len(lam); lmax = float(lam[-1])
    light = np.nonzero(frac >= L["light_fraction_min"])[0]
    if not len(light): fail.append("no eigenvector with light fraction >= .5")
    jl = int(light[-1]) if len(light) else None
    cho = sl.cho_factor(Ms); res = {}
    for j in list(range(n - 10, n)) + ([jl] if jl is not None else []):      # x = X[:, j], x^T M_r x = 1
        x = X[:, j]; r = d*(Ar @ x - lam[j]*(Mr @ x)); res[j] = float(np.sqrt(max(r @ sl.cho_solve(cho, r), 0.0))/abs(lam[j]))
    chk["residual_max_checked"] = max(res.values()) if all(np.isfinite(v) for v in res.values()) else float("nan")
    if not chk["residual_max_checked"] <= L["residual_max"]: fail.append("residual")
    C = np.linalg.cholesky(Mr); H = sl.solve_triangular(C, sl.solve_triangular(C, Ar, lower=True).T, lower=True)
    chk["cholesky_route_rel"] = float(abs(np.linalg.eigvalsh((H + H.T)/2)[-1]/lmax - 1))
    if not chk["cholesky_route_rel"] <= L["chol_rel_max"]: fail.append("second way of solving")
    # ---- examples 2, 3 (uniform translations)
    area = float(E["area_quad"](c0)); chk["zero_eigenvalues"] = int((lam <= L["ex2_zero"]*lmax).sum()); ex2 = []; ex3 = []
    if chk["zero_eigenvalues"] != 2: fail.append("example 2: number of zero eigenvalues")
    for U in ((1.0, 0.0), (0.0, 1.0)):
        t = {p: np.repeat(U, len(q.p[p][0])) for p in q.p}
        yU, _ = E["T"]._solve(Mr, Z, lambda y: q.load(B, {p: t[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)
        fit = float(np.sqrt(sum(rho[p]*(q.w[p] @ (B[p] @ yU - t[p])**2) for p in B))/np.sqrt(sum(rho[p]*(q.w[p] @ t[p]**2) for p in B)))
        ray = float((yU @ (S.A @ yU))/(lmax*(yU @ (M @ yU)))); kin = float(yU @ (M @ yU)); want = rho["L"]*area + rho["H"]*(1 - area)
        ex2.append(dict(fit=fit, rayleigh=ray)); ex3.append(dict(rel=abs(kin/want - 1)))
        if not (fit <= L["ex2_fit"] and ray <= L["ex2_rayleigh"]): fail.append(f"example 2: U={U}")
        if not abs(kin/want - 1) <= L["ex3_rel"]: fail.append(f"example 3: U={U}")
    chk["example2"], chk["example3"] = ex2, ex3
    # ---- example 4 (upper bound, phase by phase, before the jump constraint)
    bound = {}; heavy_diag = np.diag(S.E.T @ S.M @ S.E)
    for ph in "LH":
        cidx, _ = S.ext_rows[ph]; psi = [v for k, v in cidx.items() if k[0] != "const"]; drop = psi[int(np.argmax(heavy_diag[psi]))]
        W = S.E[:, sorted(v for v in cidx.values() if v != drop)]; Mp = W.T @ q.gram({ph: B[ph]}).toarray() @ W; Ap = W.T @ S.A @ W; k = len(Mp)
        bound[ph] = float(sl.eigh((Ap + Ap.T)/2, (Mp + Mp.T)/2, eigvals_only=True, subset_by_index=[k - 1, k - 1])[0])
    chk["example4_holds"] = bool(lmax <= max(bound.values())*(1 + L["ex4_rel"]))
    if not chk["example4_holds"]: fail.append("example 4")
    # ---- quantities of section 3
    lam_light = float(lam[jl]) if jl is not None else None
    values = None
    if jl is not None:
        TE = words.TE; z48 = lam*TE/48; hi = z48 > L["z_min"]
        adj = np.abs(words.R(z48[hi])**16 - words.R(z48[hi]/2)**32)
        def table(a): return {str(m): {f"{j}T/3": abs(words.R(a*TE/m))**(m*j//3) for j in (1, 2, 3)} for m in STEPS}
        # where the mass of the top vector sits
        N = E["N"]; cut = np.zeros((N, N), bool)
        for i, k in S.cut: cut[i, k] = True
        ring = np.zeros_like(cut); r = L["ring_chebyshev"]
        for a in range(-r, r + 1):
            for b in range(-r, r + 1): ring |= np.roll(cut, (a, b), (0, 1))
        ring &= ~cut; cls = np.where(cut, 0, np.where(ring, 1, 2)); y = Y[:, -1]; parts = {}
        for ph, (x, yy, w) in q.p.items():
            uv = B[ph] @ y; m_ = len(x); e = rho[ph]*w*(uv[:m_]**2 + uv[m_:]**2); c = cls[np.floor(x*N).astype(int) % N, np.floor(yy*N).astype(int) % N]
            for j, nm in enumerate(("cut", "ring", "away")): parts[f"{nm}_{ph}"] = float(e[c == j].sum())
        tot = sum(parts.values()); parts = {k: v/tot for k, v in parts.items()}; by = {nm: parts[f"{nm}_L"] + parts[f"{nm}_H"] for nm in ("cut", "ring", "away")}; big = max(by, key=by.get)
        nu = 0.1; values = dict(lam_all=lmax, lam_light=lam_light, light_fraction_of_top=float(frac[-1]), same_vector=bool(jl == n - 1))
        for k, a in (("all", lmax), ("light", lam_light)):
            values[k] = dict(z48=a*TE/48, g=abs(words.R(a*TE/48))**16, over_h2_nu=a/N**2/nu, ratio_to_uniform_2pi2=a/N**2/nu/(2*np.pi**2), table=table(a))
        values.update(where=dict(by_phase=parts, by_class=by, decides=big if by[big] > .5 else "分かれている", total_over_yMy=float(tot/(y @ (M @ y))), cells=dict(cut=int(cut.sum()), ring=int(ring.sum()), away=int((cls == 2).sum()))),
                      adjunct_max=float(adj.max()) if hi.any() else None, top10=[dict(lam=float(lam[j]), light_fraction=float(frac[j])) for j in range(n - 1, n - 11, -1)],
                      count_g_ge_1e3=int((np.abs(words.R(z48))**16 >= L["amp_max"]).sum()), dim=n, bound_before_constraint=bound)
    return dict(fail=fail, checks=chk, values=values)
