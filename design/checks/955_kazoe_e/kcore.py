"""#955 count E. Formulas: design/checks/944_karui.md 15.3 at a1940250. Lines and rows: design/checks/955_sen.md at 2aa5a581 (version 6).
The step-independent c_i and D(t) at the START configuration only. No step is taken; no file of any run of the scheme is read.
kink.py here = design/checks/842_a_runs/kink/kink.py at 39ed97ed, byte for byte."""
import os, sys, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); B954 = os.path.abspath(os.path.join(HERE, "..", "954_lambda"))
for p in (HERE, B954):
    if p not in sys.path: sys.path.append(p)
import prob, words                                   # prob pins the threads before numpy
REV = "39ed97ed10a640decf5331a0e3681980c1b24070"; BLOB = {"kink.py": "8e9dca2ad23e429a2eaf1cbf82878915b5ae9720", "tk.py": "cd0c091f32bf45de6ce01671f9f2f176b1cedff9"}   # paper section 0
TE = words.TE; BASES = (12, 24, 48)                  # Delta_1, Delta_2, Delta_3: tau = T/M against T/(2M)

def blob(path):
    d = open(path, "rb").read(); return hashlib.sha1(b"blob %d\0" % len(d) + d).hexdigest()

def load(N, radius):
    """prob.load (settings of the run) + the problem of kink.py laid over it."""
    E = prob.load(N)
    import kink as K, r3o2 as D, curve, r3t
    from r2step import cvec, cfrom
    assert blob(K.__file__) == BLOB["kink.py"] and os.path.dirname(os.path.abspath(K.__file__)) == HERE, "kink.py is not the copy"
    K.MU, K.RHO = {"L": D.muL, "H": D.muH}, {"L": D.rL, "H": D.rH}                 # what kink.install(T) does
    assert K.MU == prob.MU_WANT and all(abs(K.RHO[p]/prob.RHO_WANT[p] - 1) < 1e-15 for p in "LH") and K.R == prob.RADIUS
    if radius != prob.RADIUS: K.R, K.R2, K.bL = radius, radius + .06, K.W/radius**2  # tool circles only
    E.update(K=K, D=D, cvec=cvec, cfrom=cfrom, SG=float(E["T3"].SG), area_quad=curve.area_quad, T=r3t); assert E["SG"] == .1 == D.SGM     # area_quad, T: #954 core.analyse wants them
    return E

def place(E, ctr):
    """the exact solution moves with the circle (kink.X0 is the centre of the start)."""
    E["K"].X0 = E["np"].array(ctr, float); assert list(E["K"].X0) == list(ctr)

# ---------- exact solution at t = 0; the phase is chosen by r <= R, as kink.uref does (paper section 2) ----------
def switched(E, fun, x, y, t):
    np, K = E["np"], E["K"]; a, b = K.rel(x, y, t); i = a*a + b*b <= K.R*K.R; l, h = fun("L", x, y, t), fun("H", x, y, t); return tuple(np.where(i, p, q) for p, q in zip(l, h))
def acc(E, x, y, t): return switched(E, E["K"].acc, x, y, t)
def turning(E, x, y, t):
    """V e_theta = q(-b, a): the turning velocity in the frame of the drop (row E9)."""
    u, v = E["K"].uref(x, y, t); return u - E["K"].UV[0], v - E["K"].UV[1]

# ---------- surface tension: computed only for the rows that say it is zero (section 4) and E8 ----------
def sigma_load(E, P):
    """the surface-tension term of r3r_d.step (qf, st) at v = cvec(c0): -sigma K*^T (length gradient, area direction removed)."""
    np, RM = E["np"], E["RM"]; c0 = P["c"]; NC = len(c0); o0 = RM.Op(c0); v = E["cvec"](c0); dm = P["d"]
    X = np.stack([o0.dP @ v[0::2], o0.dP @ v[1::2]], 1); den = o0.sp + np.hypot(*X.T); g = np.zeros(2*NC)
    for d in range(2): g[d::2] = (o0.W*(o0.Xp[:, d] + X[:, d])/den) @ o0.dP
    nm = RM.gradA(E["cfrom"]((E["cvec"](c0) + v)/2)); q = g - nm*(dm @ g)/(nm @ dm)
    return -E["SG"]*(P["Kst"].T @ q)

def sigma_ref(E, P):
    """(reference of E8 from r2move.gbar(c0, c0), the same before the area direction is removed)."""
    RM, c0 = E["RM"], P["c"]; g = RM.gbar(c0, c0); n = RM.gradA(c0); d = P["d"]
    return -E["SG"]*(P["Kst"].T @ (g - n*(d @ g)/(n @ d))), E["SG"]*(P["Kst"].T @ g)

def sigma_scale(E, P):
    """line sheet v6: sigma (|K*|^T |gbar|)_j, the term before any cancellation, built from componentwise absolute values."""
    np = E["np"]; return E["SG"]*(np.abs(P["Kst"]).T @ np.abs(E["RM"].gbar(P["c"], P["c"])))

def e8c(E, P):
    ref = sigma_ref(E, P)[0]; return float(E["np"].abs(sigma_load(E, P) - ref).max()/sigma_scale(E, P).max())

# ---------- the space, its eigenpairs, the two point sets ----------
def build(E, c0):
    np, sl, G = E["np"], E["sl"], E["G"]; P = E["RM"].space(c0); S, Z = P["S"], P["Z"]
    q_step = prob.points(E, c0)                       # step points (12 / 24): mass, ||.||_rho, load of u' (as #954)
    q_start = G.Pts(c0, [(0, 0)])                     # points of the start projection in tk.py (6 / 24)
    B = {}; outside = False
    for nm, q in (("step", q_step), ("start", q_start)):
        B[nm] = {}
        for ph, (x, y, w) in q.p.items():
            B[nm][ph], bad = G.bmat(S, ph, x, y); outside = outside or bool(bad.any())
    M = q_step.gram(B["step"]).toarray()
    Ar, Mr = Z.T @ S.A @ Z, Z.T @ M @ Z; Ar, Mr = (Ar + Ar.T)/2, (Mr + Mr.T)/2   # viscosity on the space points (8 / 16)
    d = 1/np.sqrt(np.diag(Mr)); Ms = d[:, None]*Mr*d; ev = np.linalg.eigvalsh(Ms); cond = float(ev[-1]/ev[0]) if ev[0] > 0 else float("inf")
    lam, V = sl.eigh(d[:, None]*Ar*d, Ms); Phi = d[:, None]*V
    return dict(P=P, S=S, Z=Z, q=dict(step=q_step, start=q_start), B=B, M=M, Ar=Ar, Mr=Mr, lam=lam, Phi=Phi, Y=Z @ Phi, nz=len(lam), cond=cond, outside=outside)

def values(E, m, nm, fun):
    """fun(x, y) at the points of set nm, stacked (u..., v...) per phase."""
    np = E["np"]; return {ph: np.concatenate(fun(m["q"][nm].p[ph][0], m["q"][nm].p[ph][1])) for ph in m["q"][nm].p}

def load_of(m, nm, vals):
    return m["q"][nm].load(m["B"][nm], vals)

def start_velocity(E, m):
    """y0 of tk.py line 23: rho-projection of kink.uref(t=0) on the start points (G.solve, 5 corrections). Returns (y0, its load, its mass)."""
    np, q, B, Z = E["np"], m["q"]["start"], m["B"]["start"], m["Z"]; tg = values(E, m, "start", lambda x, y: E["K"].uref(x, y, 0.0)); Ms = q.gram(B).toarray()
    y0, _ = E["G"].solve(Z.T @ Ms @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(m["S"].ndof), 5)
    return y0, load_of(m, "start", tg), Ms

def aq_load(E, m, y=None, chunk=20000):
    """a_q(u - y, v_j) for every dof j: exact gradient (kink.grad, phase by r <= R), viscosity of the computed phase, space points, the form of S.A."""
    np, S, K = E["np"], m["S"], E["K"]; out = np.zeros(S.ndof); mu = E["RM"].MU
    for ph in "LH":
        X, Yc, W = S.pts[ph][:3]
        for s in range(0, len(W), chunk):
            x, z, w = X[s:s + chunk], Yc[s:s + chunk], W[s:s + chunk]; u, v, ux, uy, vx, vy, cols = S.evalv(ph, x, z, grads=True)
            gx, gy, hx, hy = switched(E, K.grad, x, z, 0.0)
            if y is not None:
                c = y[cols]; gx = gx - (ux*c).sum(1); gy = gy - (uy*c).sum(1); hx = hx - (vx*c).sum(1); hy = hy - (vy*c).sum(1)
            np.add.at(out, cols, (mu[ph]*w)[:, None]*(2*gx[:, None]*ux + 2*hy[:, None]*vy + (gy + hx)[:, None]*(uy + vx)))
    return out

# ---------- the production functions ----------
def nonzero(lam, zero_rel):
    return lam > zero_rel*lam[-1]

def c_of(lam, Y, M, y0, f, use):
    """c_i = a_i - phi_i^T Z^T f / lam_i, a_i = phi_i^T M_r y0 (paper section 2); f = b_f - l_a as a load on all dofs. Zero modes left out. Returns (c, a)."""
    import numpy as np
    a = Y.T @ (M @ y0); r = Y.T @ f; c = np.zeros_like(lam); c[use] = a[use] - r[use]/lam[use]; return c, a

def predict(lam, c, M0, j):
    """coefficients of D(t) at t = j T/3, tau = T/M0 against tau/2: n = M0 j/3."""
    R = words.R; t1, t2 = TE/M0, TE/(2*M0); n = M0*j//3
    return (R(lam*t1)**n - R(lam*t2)**(2*n))*c

def D_field(lam, Y, c, mask, M0, j):
    return Y @ (predict(lam, c, M0, j)*mask)

def norms(E, m, y):
    """unweighted L2 of the velocity of y per phase, on the space's own points (8 / 16)."""
    np, G, S = E["np"], E["G"], m["S"]; o = {}
    for ph in "LH":
        x, z, w = S.pts[ph][:3]
        if ph not in m.setdefault("Bsp", {}): m["Bsp"][ph] = G.bmat(S, ph, x, z)[0]
        uv = m["Bsp"][ph] @ y; n = len(x); o[ph] = float(np.sqrt(w @ (uv[:n]**2 + uv[n:]**2)))
    return o

def table_D(E, m, c, masks):
    """the field first, then the unweighted L2 of each phase (phi_i are not orthogonal phase by phase)."""
    return {part: {f"Delta{k + 1}": {f"{j}T/3": norms(E, m, D_field(m["lam"], m["Y"], c, mask, M0, j)) for j in (1, 2, 3)} for k, M0 in enumerate(BASES)} for part, mask in masks.items()}

def light_share(E, m):
    """s_i = rho_L ||phi_i||^2 over the light phase, space points."""
    G, S, Y = E["G"], m["S"], m["Y"]; q = G.Pts.__new__(G.Pts); q.p = {"L": S.pts["L"][:3]}
    ML = q.gram({"L": G.bmat(S, "L", *S.pts["L"][:2])[0]}).toarray(); return (Y*(ML @ Y)).sum(0)

# ---------- global rows of section 5 ----------
def row(value, line, ok=None):
    return dict(value=value, line=line, ok=bool(value <= line) if ok is None else bool(ok))

def e5(E, L):
    """small system, M = I, order 20, seed 0, constant right side: the production c and D against midpoint steps."""
    np = E["np"]; rng = np.random.default_rng(0); n = 20; lam = 10**rng.uniform(0, 5, n); hard = lam*TE/48 > 2; assert hard.any() and (~hard).any()
    Q = np.linalg.qr(rng.standard_normal((n, n)))[0]; A = (Q*lam) @ Q.T; I = np.eye(n); y0 = rng.standard_normal(n); f = rng.standard_normal(n); use = np.ones(n, bool)
    c, _ = c_of(lam, Q, I, y0, f, use); yinf = Q @ ((Q.T @ f)/lam); worst = 0.0
    def run(start, tau, steps):
        y = start.copy()
        for _ in range(steps): y = np.linalg.solve(I + tau/2*A, (I - tau/2*A) @ y + tau*f)
        return y
    for part, mask, start in (("all", use, y0), ("hard", hard, yinf + Q @ (c*hard))):
        for M0 in BASES:
            for j in (1, 2, 3):
                m_ = M0*j//3; d = run(start, TE/M0, m_) - run(start, TE/(2*M0), 2*m_)
                worst = max(worst, float(np.abs(D_field(lam, Q, c, mask, M0, j) - d).max()/np.abs(d).max()))
    return row(worst, L["e5"])

def e6(E, L):
    """kink.acc against the central difference (1e-4) of kink.vel along the exact orbit; 400 points of both phases and the chi layer, |r - R| > 2e-3."""
    np, K = E["np"], E["K"]; rng = np.random.default_rng(1); r = rng.uniform(.02, K.R1 - .01, 4000); r = r[np.abs(r - K.R) > 2e-3][:400]; assert len(r) == 400 and (r < K.R).any() and (r > K.R2).any()
    th = rng.uniform(0, 2*np.pi, 400); a0, b0 = r*np.cos(th), r*np.sin(th); h = 1e-4; worst = 0.0; top = 0.0
    for ph, i in (("L", r < K.R), ("H", r > K.R)):
        q0 = K.g(ph, r[i]**2)[0]
        def path(t):
            ang = q0*(1 - np.exp(-K.LAM*t))/K.LAM; return K.X0[0] + K.UV[0]*t + a0[i]*np.cos(ang) - b0[i]*np.sin(ang), K.X0[1] + K.UV[1]*t + a0[i]*np.sin(ang) + b0[i]*np.cos(ang)
        U = lambda t: np.array(K.vel(ph, *path(t), t)); d = (U(h) - U(-h))/(2*h); ex = np.array(K.acc(ph, *path(0), 0.0)); worst = max(worst, float(np.abs(d - ex).max())); top = max(top, float(np.abs(ex).max()))
    return row(worst/top, L["e6"])

def e8(E, L):
    """E8a, E8b on a non-circle and E8c on the tool circle, grid 18 (the process must have loaded N = 18)."""
    np, RM, G = E["np"], E["RM"], E["G"]; assert E["N"] == 18; NC = E["NC"]; cvec, cfrom = E["cvec"], E["cfrom"]; th = 2*np.pi*np.arange(NC)/NC
    z = .5 + .5j + .3*(1 + .1*np.cos(3*th))*np.exp(1j*th); c = np.linalg.solve(np.stack([G.pphi(np.arange(NC) - m, NC) for m in range(NC)], 1), z)
    P = RM.space(c); F = sigma_load(E, P); ref, before = sigma_ref(E, P); pre = float(np.abs(ref).max()/np.abs(before).max()); va = float(np.abs(F - ref).max()/np.abs(ref).max())
    a = row(va, L["e8a"], va <= L["e8a"] and pre >= L["e8a_pre"]); a["precondition"] = pre
    y = P["Z"] @ np.random.default_rng(3).standard_normal(P["Z"].shape[1]); w = P["Kst"] @ y; n = RM.gradA(c); d = P["d"]; Pw = w - d*(n @ w)/(n @ d); h = 1e-6/np.abs(w).max()
    fd = -E["SG"]*(RM.Wlen(cfrom(cvec(c) + h*Pw)) - RM.Wlen(cfrom(cvec(c) - h*Pw)))/(2*h); rel = lambda v: float(abs(v - fd)/abs(fd))
    b = row(rel(y @ F), L["e8b"]); b.update(control_sign=rel(-(y @ F)), control_zero=rel(0.0)); b["ok"] = b["ok"] and b["control_sign"] > L["e8b"] and b["control_zero"] > L["e8b"]
    P0 = RM.space(prob.circle(E, (.5, .5), .3))
    return dict(E8a=a, E8b=b, E8c_tool_circle=row(e8c(E, P0), L["e8c"]))

# ---------- one placement ----------
E10_NOTE = "c は弱い形の残り（界面の曲線の外れ・求積）を含み、質量と粘性の 2 つの射影の差だけではない"

def count(E, ctr, radius, L, lam_ref, go_on=False):
    """one placement: rows E1-E4, E7, E8c, E9 and section 4 first; values only if all hold (go_on: tool runs only); then E10, a note."""
    np = E["np"]; place(E, ctr); c0 = prob.circle(E, ctr, radius); m = build(E, c0); lam, Y, M, Z = m["lam"], m["Y"], m["M"], m["Z"]; use = nonzero(lam, L["zero_rel"])
    y0, load0, Ms = start_velocity(E, m); n0 = float(np.sqrt(y0 @ (M @ y0)))
    bf = E["K"].force(m["P"], 0.0); la = load_of(m, "step", values(E, m, "step", lambda x, y: acc(E, x, y, 0.0)))
    c, a = c_of(lam, Y, M, y0, bf - la, use); Fs = sigma_load(E, m["P"]); scale = sigma_scale(E, m["P"])
    hard = use & (lam*TE/48 > 2); D = table_D(E, m, c, dict(all=use, hard=hard))
    G_ = {}                                            # every gate: value, line, ok
    # section 5
    G_["E1"] = row(float(abs(lam[-1]/lam_ref - 1)), L["e1_rel"])
    Pu = Z @ np.linalg.lstsq(Z.T @ Ms @ Z, Z.T @ load0, rcond=None)[0]                # "another solve (least squares)"
    G_["E2_1"] = row(float(np.abs(Y.T @ (Ms @ (Pu - y0))).max()/n0), L["e2_proj"])
    G_["E2_2"] = row(float(np.abs(Ms - M).max()/np.abs(M).max()), L["e2_mass"])
    G_["E2_3"] = row(float(np.abs(a - Y.T @ load0).max()/n0), L["e2_a"])
    ys = Z @ np.random.default_rng(0).standard_normal(m["nz"]); ns = float(np.sqrt(ys @ (M @ ys)))
    c3, a3 = c_of(lam, Y, M, ys, m["S"].A @ ys, use); G_["E3"] = row(float(np.linalg.norm(c3)/ns), L["e3"])
    c4, _ = c_of(lam, Y, M, ys, 0*ys, use); Y0 = Y[:, ~use]; e = Y @ c4 - (ys - Y0 @ (Y0.T @ (M @ ys))); G_["E4"] = row(float(np.sqrt(max(e @ (M @ e), 0))/ns), L["e4"])
    aq = aq_load(E, m); nr = lambda f: float(np.sqrt(((Y.T @ f)[use]**2/lam[use]).sum()))  # ||x||_* = sqrt(x^T A_r^+ x), over the non-zero modes
    r_w, c_sign, c_drop = nr(bf - la - aq), nr(-bf - la - aq), nr(bf - la)
    G_["E7"] = row(r_w/min(c_sign, c_drop), L["e7"]); G_["E7"].update(r_w=r_w, control_sign=c_sign, control_no_aq=c_drop)
    G_["E8c"] = row(e8c(E, m["P"]), L["e8c"])
    c_no, _ = c_of(lam, Y, M, y0, bf, use); x = (lam*(c_no - c))[use]; v = (Y.T @ load_of(m, "step", values(E, m, "step", lambda x_, y_: turning(E, x_, y_, 0.0))))[use]
    G_["E9"] = row(float(np.linalg.norm(x - 4*v)/np.linalg.norm(4*v)), L["e9"])
    # section 4
    Phi, Ar, Mr = m["Phi"], m["Ar"], m["Mr"]; Rm = Ar @ Phi - (Mr @ Phi)*lam; W = E["sl"].solve_triangular(np.linalg.cholesky(Mr), Rm, lower=True)
    G_["residual"] = row(float(np.linalg.norm(W, axis=0).max()/lam[-1]), L["residual"])
    G_["orth"] = row(float(np.abs(Phi.T @ Mr @ Phi - np.eye(m["nz"])).max()), L["orth"])
    e = y0 - Y @ a; G_["recon"] = row(float(np.sqrt(max(e @ (M @ e), 0))/n0), L["recon"])
    G_["cond"] = row(m["cond"], L["cond"])
    k = m["P"]["k"]; G_["smin_rel"] = row(float(k["smin_rel"]), L["smin"], k["smin_rel"] >= L["smin"]); G_["sat"] = row(float(k["sat"]), L["sat"])
    G_["zero_modes"] = row(int((~use).sum()), 2, int((~use).sum()) == 2)
    dim = int(m["S"].E.shape[1]) - 2 - (2*E["NC"] - 1); G_["dim"] = row(m["nz"], dim, m["nz"] == dim)
    G_["cut_cells"] = row(len(m["S"].cut), 0, len(m["S"].cut) > 0); G_["hard_modes"] = row(int(hard.sum()), 0, hard.sum() > 0); G_["outside"] = row(int(m["outside"]), 0)
    nc = float(np.linalg.norm(c)); zeros36 = [t[ph] for p_ in D.values() for d_ in p_.values() for t in d_.values() for ph in "LH"]
    G_["nothing"] = row(nc/n0, L["nothing"], nc > L["nothing"]*n0 and bf.any() and la.any() and scale.any() and len(zeros36) == 36 and all(v_ != 0 for v_ in zeros36))
    G_["surf"] = row(float(np.abs(Y.T @ Fs).max()/np.abs(Y.T @ bf).max()), L["surf"])
    G_["finite"] = row(0, 0, all(np.isfinite(z).all() for z in (lam, Y, y0, c, np.array(zeros36))))
    failed = [n for n, g in G_.items() if not g["ok"]]
    info = dict(nz=m["nz"], ndof=int(m["S"].ndof), ncut=len(m["S"].cut), X0=E["K"].X0.tolist(), centre=list(ctr), SG=E["SG"])
    if failed and not go_on: return dict(gates=G_, failed=failed, info=info, values=None, E10=None, notes=[])
    # values
    rhoL = E["G"].rho["L"]; s_i = light_share(E, m)
    def bound(z):
        n = float(np.linalg.norm(z)); return dict(norm_c_rho=n, two_norm_c=2*n, B=2*n/rhoL**.5)
    a12 = Y.T @ load_of(m, "step", values(E, m, "step", lambda x_, y_: E["K"].uref(x_, y_, 0.0)))  # record only
    vals = dict(lam=lam.tolist(), c=c.tolist(), light_share=s_i.tolist(), n_modes=m["nz"], n_excluded=int((~use).sum()), n_hard=int(hard.sum()),
                D=D, bound=dict(all=bound(c), hard=bound(c*hard)),
                light=dict(hard_modes_with_share_over_half=int((hard & (s_i > .5)).sum()), c2_weighted_share_hard=float((c[hard]**2 @ s_i[hard])/(c[hard]**2).sum())),
                surf_ratio=G_["surf"]["value"], record_a_at_step_points=dict(norm_of_change_of_c=float(np.linalg.norm((a12 - a)[use])), rel=float(np.linalg.norm((a12 - a)[use])/nc)))
    notes = []
    try:                                               # E10: a note row; its failure or exception never stops the count
        diff = aq_load(E, m, y0); cj = np.zeros_like(lam); cj[use] = -(Y.T @ diff)[use]/lam[use]
        v10 = float(np.linalg.norm((cj - c)[hard])/np.linalg.norm(c[hard])); e10 = row(v10, L["e10"])
        if not np.isfinite(v10): notes.append("E10: NaN / Inf")
        elif not e10["ok"]: notes.append(f"E10 {v10:.3g}: " + E10_NOTE)
    except Exception as ex:
        e10 = None; notes.append(f"E10 failed: {type(ex).__name__}: {ex}")
    return dict(gates=G_, failed=failed, info=info, values=vals, E10=e10, notes=notes)
