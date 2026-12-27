"""#955 count E (design/checks/944_karui.md 15.3 at a1940250, version 4): the step-independent c_i, D(t), 2||c||, at the START configuration only.
No step is taken. No file of any run of the scheme is read. Matrices and eigenpairs are built as in #954 (954_lambda/prob.py).
kink.py here = design/checks/842_a_runs/kink/kink.py at 39ed97ed, byte for byte (the problem of the run: exact velocity and body force)."""
import os, sys, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); B954 = os.path.abspath(os.path.join(HERE, "..", "954_lambda"))
for p in (HERE, B954):
    if p not in sys.path: sys.path.append(p)
import prob, words                                   # prob pins the threads before numpy
KINK_SHA = "2c7d3d38689c47882637e7e999c6c8da56d26a465716ade982d823a83d302f6b"
TE = words.TE; BASES = (12, 24, 48)                  # Delta_1, Delta_2, Delta_3: tau = T/M against T/(2M)

def load(N, radius):
    """prob.load (settings of the run) + the problem of kink.py laid over it."""
    E = prob.load(N)
    import kink as K, r3o2 as D
    from r2step import cvec, cfrom
    assert hashlib.sha256(open(K.__file__, "rb").read()).hexdigest() == KINK_SHA and os.path.dirname(os.path.abspath(K.__file__)) == HERE, "kink.py is not the copy"
    K.MU, K.RHO = {"L": D.muL, "H": D.muH}, {"L": D.rL, "H": D.rH}                 # what kink.install(T) does
    assert K.MU == prob.MU_WANT and all(abs(K.RHO[p]/prob.RHO_WANT[p] - 1) < 1e-15 for p in "LH") and K.R == prob.RADIUS
    if radius != prob.RADIUS: K.R, K.R2, K.bL = radius, radius + .06, K.W/radius**2  # tool circles only
    import curve, r3t
    E.update(K=K, D=D, cvec=cvec, cfrom=cfrom, SG=float(E["T3"].SG), area_quad=curve.area_quad, T=r3t); assert E["SG"] == .1 == D.SGM     # area_quad, T: #954 core.analyse wants them
    return E

def place(E, ctr):
    """the exact solution moves with the circle (kink.X0 is the centre of the start)."""
    E["K"].X0 = E["np"].array(ctr, float)

# ---------- exact solution at t = 0: the derivative following the point ----------
def _inside(E, x, y, t):
    K = E["K"]; a, b = K.rel(x, y, t); return a*a + b*b <= K.R*K.R                    # the switch of kink.uref (not the computed phase)

def acc(E, x, y, t):
    """kink.acc with the switch of kink.uref."""
    np, K = E["np"], E["K"]; i = _inside(E, x, y, t); l, h = K.acc("L", x, y, t), K.acc("H", x, y, t); return np.where(i, l[0], h[0]), np.where(i, l[1], h[1])

# ---------- F_i(0) is the body force only (kink.force); the surface-tension term is computed only for the zero check ----------
def sigma_load(E, P):
    """the surface-tension term of r3r_d.step (qf, st) at c1 = c0: -sigma K*^T (length gradient, area direction removed)."""
    np, RM = E["np"], E["RM"]; c0 = P["c"]; NC = len(c0); o0 = RM.Op(c0); v = E["cvec"](c0); dm = P["d"]
    X = np.stack([o0.dP @ v[0::2], o0.dP @ v[1::2]], 1); den = o0.sp + np.hypot(*X.T); g = np.zeros(2*NC)
    for d in range(2): g[d::2] = (o0.W*(o0.Xp[:, d] + X[:, d])/den) @ o0.dP
    nm = RM.gradA(E["cfrom"]((E["cvec"](c0) + v)/2)); q = g - nm*(dm @ g)/(nm @ dm)
    return -E["SG"]*(P["Kst"].T @ q)

# ---------- the space, its eigenpairs, the two point sets ----------
def build(E, c0):
    np, G = E["np"], E["G"]; P = E["RM"].space(c0); S, Z = P["S"], P["Z"]
    q_step = prob.points(E, c0)                       # step points (12 / 24): the mass of #954
    q_start = G.Pts(c0, [(0, 0)])                     # points of the start projection in tk.py (defaults set by r3o2: 6 / 24)
    B = {}
    for nm, q in (("step", q_step), ("start", q_start)):
        B[nm] = {}
        for ph, (x, y, w) in q.p.items():
            B[nm][ph], bad = G.bmat(S, ph, x, y); assert not bad.any(), "points outside the dofs"
    M = q_step.gram(B["step"]).toarray()
    e = prob.eig(E, S.A, M, Z)
    return dict(P=P, S=S, Z=Z, q=dict(step=q_step, start=q_start), B=B, M=M, lam=e["lam"], Y=e["V"], nz=e["nz"], asym=e["asym"])

def values(E, m, nm, fun):
    """fun(x, y) at the points of set nm, stacked (u..., v...) per phase."""
    np = E["np"]; return {ph: np.concatenate(fun(m["q"][nm].p[ph][0], m["q"][nm].p[ph][1])) for ph in m["q"][nm].p}

def pair(m, nm, vals):
    """<phi_i, f>_rho for all i, on the point set nm."""
    return m["Y"].T @ m["q"][nm].load(m["B"][nm], vals)

def start_velocity(E, m):
    """y0 of tk.py line 23: rho-projection of kink.uref(t=0) on the start points (G.solve, 5 corrections)."""
    np, q, B, Z = E["np"], m["q"]["start"], m["B"]["start"], m["Z"]; tg = values(E, m, "start", lambda x, y: E["K"].uref(x, y, 0.0))
    y0, _ = E["G"].solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(m["S"].ndof), 5)
    rhs = pair(m, "start", tg); res = rhs - m["Y"].T @ (q.gram(B).toarray() @ y0)
    return y0, float(np.abs(res).max()/np.abs(rhs).max())

def nonzero(E, lam, zero_rel):
    return lam > zero_rel*lam[-1]

def inspace_row(E, m, use, seed=955):
    """known answer: u, u' in the space, F = M u' + A u  =>  c = 0. u at the start points and u' at the step points, paired like the exact ones."""
    np = E["np"]; rng = np.random.default_rng(seed); a0 = rng.standard_normal(m["nz"])*use; b0 = rng.standard_normal(m["nz"])*use
    u, du = m["Y"] @ a0, m["Y"] @ b0
    vals = lambda y: {p: m["B"]["start"][p] @ y for p in m["B"]["start"]}
    F = m["M"] @ du + m["S"].A @ u
    vs = {p: m["B"]["step"][p] @ du for p in m["B"]["step"]}
    c = coef(E, m["lam"], use, pair(m, "start", vals(u)), m["Y"].T @ F, pair(m, "step", vs))
    return float(np.abs(c).max()/np.abs(a0).max())

def eig954(m_lam, ref):
    """relative gap of lam_max and the top ten from the values of #954."""
    a = max(abs(float(m_lam[-1])/ref["lam_all"] - 1), *(abs(float(m_lam[-1 - k])/t["lam"] - 1) for k, t in enumerate(ref["top10"])))
    return float(a)

def coef(E, lam, use, a, Fi, b1):
    """c_i = <phi_i, u(0)> - (F_i(0) - <phi_i, u'(0)>)/lam_i ; zero modes (uniform translations) left out. No step-dependent add (version 4)."""
    np = E["np"]; c = np.zeros_like(lam); c[use] = a[use] - (Fi[use] - b1[use])/lam[use]; return c

def predict(E, lam, c, M0, j):
    """coefficients of D(t) at t = j T/3, tau = T/M0 against tau/2."""
    R = words.R; t1, t2 = TE/M0, TE/(2*M0); n = M0*j//3
    return (R(lam*t1)**n - R(lam*t2)**(2*n))*c

def norms(E, m, y):
    """unweighted L2 of the velocity of y per phase, on the space's own points (8 / 16)."""
    np, G, S = E["np"], E["G"], m["S"]; o = {}
    for ph in "LH":
        x, z, w = S.pts[ph][:3]
        if ph not in m.setdefault("Bsp", {}): m["Bsp"][ph] = G.bmat(S, ph, x, z)[0]
        uv = m["Bsp"][ph] @ y; n = len(x); o[ph] = float(np.sqrt(w @ (uv[:n]**2 + uv[n:]**2)))
    return o

def table_D(E, m, c, masks):
    """the production assembly of D: the field first, then the unweighted L2 of each phase (phi_i are not orthogonal phase by phase)."""
    return {part: {f"Delta{k + 1}": {f"{j}T/3": norms(E, m, m["Y"] @ (predict(E, m["lam"], c, M0, j)*mask)) for j in (1, 2, 3)} for k, M0 in enumerate(BASES)} for part, mask in masks.items()}

def light_share(E, m):
    """rho_L ||phi_i||^2 over the light phase, space points (8 / 16), for every i."""
    np, G, S, Y = E["np"], E["G"], m["S"], m["Y"]; q = G.Pts.__new__(G.Pts); q.p = {"L": S.pts["L"][:3]}
    ML = q.gram({"L": G.bmat(S, "L", *S.pts["L"][:2])[0]}).toarray(); return (Y*(ML @ Y)).sum(0)

def pairs_at_t0(E, m):
    """the three pairings on the point sets of 15.3 (2): <phi,u(0)> 6/24, mass and <phi,u'(0)> 12/24, F_i(0) 8/16."""
    a = pair(m, "start", values(E, m, "start", lambda x, y: E["K"].uref(x, y, 0.0)))
    b1 = pair(m, "step", values(E, m, "step", lambda x, y: acc(E, x, y, 0.0)))
    Fi = m["Y"].T @ E["K"].force(m["P"], 0.0)
    return a, Fi, b1

def count(E, ctr, radius, L, ref954):
    """one placement: gates first; values only if all gates hold."""
    np = E["np"]; place(E, ctr); c0 = prob.circle(E, ctr, radius); m = build(E, c0); lam = m["lam"]; use = nonzero(E, lam, L["zero_rel"])
    y0, orth = start_velocity(E, m); a, Fi, b1 = pairs_at_t0(E, m); F_sig = m["Y"].T @ sigma_load(E, m["P"])
    gates = dict(zero_modes=int((~use).sum()), orth=orth, inspace=inspace_row(E, m, use), surf=float(np.abs(F_sig).max()/np.abs(Fi).max()),
                 eig954=None if ref954 is None else eig954(lam, ref954))
    ok = dict(zero_modes=gates["zero_modes"] == 2, orth=gates["orth"] <= L["orth_max"], inspace=gates["inspace"] <= L["inspace_max"], surf=gates["surf"] <= L["surf_max"],
              eig954=gates["eig954"] is not None and gates["eig954"] <= L["eig954_rel"])
    info = dict(nz=m["nz"], ndof=int(m["S"].ndof), ncut=len(m["S"].cut), asym=m["asym"], SG=E["SG"])
    if not all(ok.values()): return dict(gates=gates, ok=ok, info=info, values=None)
    info["mass_start_vs_step_rel"] = float(np.abs(m["q"]["start"].gram(m["B"]["start"]).toarray() - m["M"]).max()/np.abs(m["M"]).max())
    hard = use & (lam*TE/48 > 2); rhoL = E["G"].rho["L"]; e4T = float(np.exp(E["K"].LAM*TE))
    out = dict(lam=lam.tolist(), light_share=light_share(E, m).tolist(), F_body=Fi.tolist(), n_modes=len(lam), n_used=int(use.sum()), n_hard=int(hard.sum()), quad={})
    def bound(v):
        n = float(np.linalg.norm(v)); return dict(norm_c_rho=n, two_c=2*n, two_c_over_sqrt_rhoL=2*n/rhoL**.5, times_e4T=e4T*2*n/rhoL**.5, L2=norms(E, m, m["Y"] @ v))
    a_step = pair(m, "step", values(E, m, "step", lambda x, y: E["K"].uref(x, y, 0.0)))
    for nm, av in (("section", a), ("a_at_step", a_step)):   # "section": 15.3 (2), the main one. "a_at_step": <phi,u(0)> at 12/24 instead, record only
        c = coef(E, lam, use, av, Fi, b1)
        out["quad"][nm] = dict(c=c.tolist(), bound=dict(all=bound(c), hard=bound(c*hard)), D=table_D(E, m, c, dict(all=use, hard=hard)))
    out["u0_L2"] = norms(E, m, y0)                     # for a relative reading: ||y0|| per phase
    return dict(gates=gates, ok=ok, info=info, values=out)
