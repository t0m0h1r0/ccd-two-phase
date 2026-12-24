"""A0-A3 (#685): the quantities of E 8017414200 (tool rows 1-5, 7), B 8019820944 (J, b) and D1 8019763876 (switched nodes) from ONE saved step. Nothing is printed but 'written'. a03r.py STATE (reads STATE.npz/.json, writes STATE.read.json); a03r.py --tools: known answers on artificial states (no step, none of the five problems)."""
import sys, os, json, math, numpy as np, fastA, r3t as T, flow, theta
from curve import evalz, area_quad
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; D.setup(); F = flow.setup(D); N, NC, TAU, H = D.N, D.NC, D.TAU, 1/D.N; R0 = .25; rho = G.rho
class Proj:
    """rho-orthogonal projection on the constrained space of P with the carried points."""
    def __init__(s, P, q, B): s.Z, s.B, s.q, s.n = P["Z"], B, q, P["S"].ndof; s.G = s.Z.T @ q.gram(B).toarray() @ s.Z
    def __call__(s, t): y, _ = T3.G.solve(s.G, s.Z, lambda y: s.q.load(s.B, {p: t[p] - s.B[p] @ y for p in s.B}), np.zeros(s.n), 5); return {p: s.B[p] @ y for p in s.B}
def pts(c0): q = G.Pts.__new__(G.Pts); q.p = G.points(c0, [(0, 0)], T3.NGQ); q.w = {p: np.tile(q.p[p][2], 2) for p in q.p}; q.bad = 0.; return q      # the points of the step itself (NGQ = 12)
sub = lambda a, b: {p: a[p] - b[p] for p in a}; lin = lambda a, x, b, y: {p: a*x[p] + b*y[p] for p in x}
def ip(q, a, b): return float(sum(rho[p]*(q.w[p] @ (a[p]*b[p])) for p in a))
nr = lambda q, a: math.sqrt(max(ip(q, a, a), 0.))
CS = [math.comb(5 + k, k)*math.comb(11, 5 - k)*(-1)**k for k in range(6)]; sm = np.polynomial.Polynomial([0]*6 + CS)      # smooth step, five derivatives zero at both ends
def chi(s, d=0): x = np.clip(s, 0, 1); return 1 - sm(x) if d == 0 else np.where((s > 0) & (s < 1), -sm.deriv()(x), 0.)
def jumpfield(pts, side, cof, cen, wd=.2):
    """rot Psi on one phase, zero on the other: jump (H - L) of the tangential part = j(theta) = Re sum cof_k e^{ik theta} on r = R0, no normal jump."""
    o = {}
    for p in "LH":
        x, y = pts[p]; dx, dy = (x - cen[0] + .5) % 1 - .5, (y - cen[1] + .5) % 1 - .5; r = np.hypot(dx, dy)
        if p != side: o[p] = np.zeros(2*len(x)); continue
        th = np.arctan2(dy, dx); e = np.exp(1j*np.outer(th, np.arange(len(cof)))); j, jt = (e @ cof).real, (e @ (1j*np.arange(len(cof))*cof)).real; sg = 1. if p == "L" else -1.; s = sg*(R0 - r)/wd; c, cd = chi(s), chi(s, 1)*(-sg/wd); Pr = sg*j*(c + (r - R0)*cd); Pt = sg*jt*(r - R0)*c/np.maximum(r, 1e-9)      # d_r Psi, d_theta Psi / r ; u = (Psi_y, -Psi_x): u_theta = -Psi_r, u_r = Psi_t
        ut, ur = -Pr, Pt; o[p] = np.concatenate([ur*np.cos(th) - ut*np.sin(th), ur*np.sin(th) + ut*np.cos(th)])
    return o
def harm(z, cen, e, K=4): th = np.angle(z - cen[0] - 1j*cen[1]); A = np.concatenate([np.cos(np.outer(th, np.arange(K + 1))), np.sin(np.outer(th, np.arange(1, K + 1)))], 1); c = np.linalg.lstsq(A, e, rcond=None)[0]; return np.r_[c[0], c[1:K + 1] - 1j*c[K + 1:]].astype(complex), float(np.abs(e - A @ c).max())
def eps(Pm, c0, cm, ym):
    """offset of the midpoint image of the interface from the stage curve, outward positive, through both phases."""
    z = evalz(c0, np.arange(1024)*NC/1024); o = {}
    for p in "LH": X, Z, *_ = T3.flow(Pm["S"], p, ym, z.real, z.imag, TAU); m = (z + X + 1j*Z)/2; o[p] = (m, D.signed(m, cm)[0])
    return o
def ties(P):
    """node -> (tie row) per phase."""
    S = P["S"]; E = np.asarray(S.E); o = {}
    for p in "LH": inv = {v: k for k, v in S.ext_rows[p][0].items()}; o[p] = {nd: tuple((inv.get(int(c), int(c)), float(E[S.off[p] + j, c])) for c in np.nonzero(E[S.off[p] + j])[0]) for nd, j in S.nodes[p].items()}
    return o
def switched(*Ps): t = [ties(P) for P in Ps]; return {p: sorted({n for q in t for n in q[p] if any(n not in u[p] or u[p][n] != q[p][n] for u in t)}) for p in "LH"}
def kapmax(c): s = np.arange(0, NC, 1/64); a, b = evalz(c, s, 1), evalz(c, s, 2); return float(np.abs((np.conj(a)*b).imag/np.abs(a)**3).max())
def read(st, wm=None):
    """all quantities of one state (a dict with c0, cm, c1, y0, ym, XL.. ZH)."""
    c0, cm, c1, y0, ym = (st[k] for k in ("c0", "cm", "c1", "y0", "ym")); P0, Pm, P1 = RM.space(c0), RM.space(cm), RM.space(c1); q = pts(c0); x = {p: q.p[p][:2] for p in "LH"}; Xm = {p: T3.flow(P0["S"], p, y0, *x[p], TAU/2)[:2] for p in "LH"}; X1 = {p: (st["X" + p], st["Z" + p]) for p in "LH"}; assert all(len(X1[p][0]) == len(x[p][0]) for p in x), "points differ"
    B0, Bm, B1 = ({p: G.bmat(P["S"], p, *X[p])[0] for p in "LH"} for P, X in ((P0, x), (Pm, Xm), (P1, X1))); E0, Em, E1 = Proj(P0, q, B0), Proj(Pm, q, Bm), Proj(P1, q, B1); V0, Vm = {p: B0[p] @ y0 for p in x}, {p: Bm[p] @ ym for p in x}; w0 = {p: np.concatenate(F["u"](p, *x[p], 0.)) for p in x}; w1 = {p: np.concatenate(F["u"](p, *X1[p], TAU)) for p in x}; wm = lin(.5, w0, .5, w1); o = {}
    Pw, P0w = Em(wm), E0(w0); Gm, Gn = sub(wm, Pw), sub(w0, P0w); X = lin(2, Vm, -1, V0); zeta = sub(X, E1(X)); o["g"] = nr(q, Gm); o["d"] = ip(q, zeta, zeta)/2; em, en = sub(Vm, Pw), sub(V0, P0w); b_, a_ = lin(2, em, -1, en), lin(2, Gm, -1, Gn); xn = sub(b_, a_); Q = lambda f: sub(f, E1(f)); Qx, Qa, Qb = Q(xn), Q(a_), Q(b_); Pa = sub(a_, Qa); A, Bd = ip(q, a_, a_) - ip(q, Qx, Qx), ip(q, Pa, Pa) + 2*ip(q, Qb, Qa) - ip(q, Qb, Qb)
    sp = Em(Vm); r1 = nr(q, sub(Vm, sp))/nr(q, Vm); o.update(norm_PG=nr(q, sub(Gm, Q(Gm))), norm_Qx=nr(q, Qx), norm_a2=ip(q, a_, a_), Gn=nr(q, Gn), delta_G=4*ip(q, sub(en, Em(en)), Gm)); o["tool1"] = r1; o["tool2"] = dict(way1=A, way2=Bd, rel=abs(A - Bd)/max(abs(A), abs(Bd), 1e-300))
    ep = eps(Pm, c0, cm, ym); e = (ep["L"][1] + ep["H"][1])/2; cm_c = np.mean(evalz(cm, np.arange(0, NC, 1/16))); cc = (cm_c.real, cm_c.imag); cof, left = harm(ep["L"][0], cc, e); o["eps"] = dict(cof=[[v.real, v.imag] for v in cof], left=left, max=float(np.abs(e).max()), phases=float(np.abs(ep["L"][1] - ep["H"][1]).max()), over_tau2=float(np.abs(e).max()/TAU**2), ratio=(4*cof[1].real/(TAU**2*flow.U1[0]) if flow.U1[0] else None)); a = F["a"]; j = cof*a
    fm = jumpfield(Xm, "L", j, cc); o["g_j"] = nr(q, sub(fm, Em(fm))); en_ = float(np.sqrt(np.mean(np.abs(e)**2))); o["tool3"] = o["g_j"]/(en_*abs(a)*H**.5) if a and en_ else None
    ce = F["cen"](TAU); J = Q(jumpfield(X1, "L", j, ce)); JH = Q(jumpfield(X1, "H", j, ce)); o["J"] = jb(q, zeta, J); o["J"]["other_side"] = nr(q, sub(J, JH))/max(nr(q, J), 1e-300); o["d_round"] = (10*2.0**-52*nr(q, X))**2/2
    zi = evalz(c0, np.arange(1024)*NC/1024); th = np.angle(evalz(c1, np.arange(1024)*NC/1024) - ce[0] - 1j*ce[1]); z1 = evalz(c1, np.arange(1024)*NC/1024); jv = (np.exp(1j*np.outer(th, np.arange(len(j)))) @ j).real; val = {}      # direction: jump (H - L) of 2 y_m - y_n at the image points, against j
    for p in "LH": X_, Z_, *_ = T3.flow(P0["S"], p, y0, zi.real, zi.imag, TAU/2); um = T3.vel(Pm["S"], p, ym, X_, Z_); u0 = T3.vel(P0["S"], p, y0, zi.real, zi.imag); val[p] = (2*um[0] - u0[0], 2*um[1] - u0[1])
    t0 = np.angle(zi - np.mean(zi)); j0 = (np.exp(1j*np.outer(t0, np.arange(len(j)))) @ j).real; jt = -(val["H"][0] - val["L"][0])*np.sin(t0) + (val["H"][1] - val["L"][1])*np.cos(t0); o["J"]["direction"] = float((jt*j0).mean())
    sw = switched(P0, Pm, P1); o["switched"] = {p: len(sw[p]) for p in sw}; nd = np.array([n for p in "LH" for n in sw[p]], float).reshape(-1, 2)*H; near = {}
    for p in x: m = np.zeros(len(X1[p][0]), bool); [np.logical_or(m, (np.abs((X1[p][0] - a0 + .5) % 1 - .5) <= 3*H) & (np.abs((X1[p][1] - a1 + .5) % 1 - .5) <= 3*H), out=m) for a0, a1 in nd]; near[p] = np.tile(m, 2)
    part = lambda f, inside: {p: np.where(near[p] == inside, f[p], 0.) for p in f}; o["zeta2_near_far"] = [ip(q, part(zeta, k), part(zeta, k)) for k in (True, False)]; o["far"] = jb(q, part(zeta, False), part(J, False)); o["W_kappa"] = [D.T3.THETA*kapmax(c) for c in (c0, cm, c1)]; o["norm_x"] = nr(q, X); o["area"] = [area_quad(c) for c in (c0, cm, c1)]
    if "y1" in st: y1 = {p: B1[p] @ st["y1"] for p in x}; o["zeta_vs_step"] = nr(q, sub(sub(X, y1), zeta))/max(nr(q, zeta), 1e-300)
    return o, dict(q=q, E1=E1, X1=X1, Em=Em, Xm=Xm)
def jb(q, z, J):
    b = lin(1, z, -2, J); JJ, zJ, zz = ip(q, J, J), ip(q, z, J), ip(q, z, z); al = zJ/JJ if JJ else None; t = [2*JJ, 2*ip(q, J, b), ip(q, b, b)/2]; return dict(terms=t, d=zz/2, sum_rel=abs(sum(t) - zz/2)/max(zz/2, 1e-300), alpha=al, perp=(zz - zJ*zJ/JJ)/zz if JJ and zz else None, norm_J=math.sqrt(JJ), norm_b=math.sqrt(2*t[2]), zJ=zJ)
def tools():
    """artificial state: the flow is a plain translation U0 (elements of the space), the stage curve is moved by a KNOWN offset; no step."""
    r = np.random.default_rng(0); c0 = np.asarray(RM.make_c(NC, flow.TH, N)); P0 = RM.space(c0); v = np.array([.8, -.6]); own = lambda P: (lambda q, B: T3.G.solve(P["Z"].T @ q.gram(B).toarray() @ P["Z"], P["Z"], lambda y: q.load(B, {p: np.repeat(v, len(q.p[p][0])) - B[p] @ y for p in B}), np.zeros(P["S"].ndof), 5)[0])(*(lambda q: (q, q.B(P["S"], (0, 0))))(G.Pts(P["c"], [(0, 0)]))); y0 = own(P0); dl = 1e-4*(.7 - .4j); cm = c0 + TAU/2*(v[0] + 1j*v[1]) - dl; Pm = RM.space(cm); ym = own(Pm); c1 = c0 + TAU*(v[0] + 1j*v[1]); q = pts(c0); st = dict(c0=c0, cm=cm, c1=c1, y0=y0, ym=ym); [st.update({k + p: q.p[p][i] + TAU*v[i]}) for p in "LH" for i, k in enumerate("XZ")]; o, k = read(st); c = o["eps"]["cof"][1]; print("N %d offset: first harmonic %.6e %.6e, known %.6e %.6e, rest %.1e" % (N, c[0], c[1], dl.real, -dl.imag, o["eps"]["left"])); print("   space element: relative residual %.1e ; uniform flow: |zeta|/|x| %.1e" % (o["tool1"], math.sqrt(2*o["d"])/o["norm_x"]))
    j = np.array([0, 1.3 - .4j, .2j, 0, 0]); ce = F["cen"](TAU); s = np.linspace(0, 2*np.pi, 400, endpoint=False); jv = (np.exp(1j*np.outer(s, np.arange(5))) @ j).real
    for side, sg in (("L", 1 - 1e-13), ("H", 1 + 1e-13)): pt = {p: (ce[0] + R0*sg*np.cos(s), ce[1] + R0*sg*np.sin(s)) for p in "LH"}; f = jumpfield(pt, side, j, ce); g = f["H"] - f["L"]; ut = -g[:400]*np.sin(s) + g[400:]*np.cos(s); ur = g[:400]*np.cos(s) + g[400:]*np.sin(s); print("   jump field on %s: tangential jump - j %.1e, normal jump %.1e" % (side, np.abs(ut - jv).max(), np.abs(ur).max()))
    h = 1e-5; p0 = ce[:, None] + (.06 + .18*r.random(300))*np.array([np.cos(s[:300]), np.sin(s[:300])]); f = lambda dx, dy: jumpfield({p: (p0[0] + dx, p0[1] + dy) for p in "LH"}, "L", j, ce)["L"].reshape(2, -1); print("   jump field divergence %.1e (gradient scale %.1e)" % (np.abs((f(h, 0)[0] - f(-h, 0)[0] + f(0, h)[1] - f(0, -h)[1])/(2*h)).max(), np.abs((f(h, 0) - f(-h, 0))/(2*h)).max()))
    J = jumpfield(k["X1"], "L", j, ce); J = sub(J, k["E1"](J)); e = {p: r.standard_normal(len(J[p])) for p in J}; t = ip(k["q"], e, J)/ip(k["q"], J, J); e = lin(1, e, -t, J); e = {p: e[p]*2*nr(k["q"], J)/nr(k["q"], e) for p in e}; [print("   %-26s alpha %.6f, perpendicular share %.6f, |b|/|J| %.4f, sum rule %.0e" % (n, (o := jb(k["q"], z, J))["alpha"], o["perp"], o["norm_b"]/o["norm_J"], o["sum_rel"])) for n, z in (("zeta = 2 J", lin(2, J, 0, J)), ("b = -J", J), ("b normal to J, |b| = 2|J|", lin(2, J, 1, e)))]
    Ph = RM.space(c0 + .5*H); a, b = switched(P0, P0), switched(P0, Ph); f = {}      # known answer: inner nodes = support (6 x 6 cells) holds a whole cell of the phase; the tie rows can change only near nodes whose class changes
    cl = lambda P, p: {k: k in P["S"].ext_rows[p][0] for k in P["S"].nodes[p]}; print("   switched nodes: same space %s, curve moved by h/2 %s, of these class changed %s" % ({p: len(a[p]) for p in a}, {p: len(b[p]) for p in b}, {p: sum(cl(P0, p).get(k) != cl(Ph, p).get(k) for k in b[p]) for p in b}), "| changed class but not listed", sum(cl(P0, p).get(k) != cl(Ph, p).get(k) and k not in b[p] for p in b for k in set(cl(P0, p)) | set(cl(Ph, p))))
if __name__ == "__main__":
    if sys.argv[1] == "--tools": tools(); sys.exit()
    s = sys.argv[1]; m = json.load(open(s + ".json")); assert (m["N"], m["case"], m["place"], m["uprime"], m["ctrl"]) == (N, flow.CASE3, flow.PLACE, flow.UP, flow.CTRL); o, _ = read(dict(np.load(s + ".npz"))); json.dump(dict(**{k: m[k] for k in ("N", "case", "place", "uprime", "ctrl", "tau", "sL", "sH")}, a=F["a"], **o), open(s + ".read.json", "w"), default=float); print("written", N, flow.CASE3, flow.PLACE, flush=True)
