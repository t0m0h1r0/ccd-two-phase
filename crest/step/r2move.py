"""R2-b: moving interface, (ii-M) step with H = U = I (density ratio 1, transport stopped; D 7888105528 section 4,
D 7888002392 steps 1 and 3). Definition: #482 7910732704 (A). Tag: 延長つき（(M3) は未判定）.
Step: c~m = c0 + (tau/2) K*(c0) y0; S_m = Space(c~m) with kernel Z_m (k1+ext);
  Z_m^T (M_m + tau/2 A_m) Z_m b = Z_m^T G_m0 y0 - (tau/2) sigma Z_m^T K*_m^T Pi^T gbar,  c1 = c0 + tau K*_m y_m + lam d_m, A(c1) = A(c0);
  gbar = discrete gradient of |Gamma|_h (closed form per sigma node), Pi = I - d_m n_m^T/(n_m.d_m), n_m = grad A((c0 + c1)/2);
  fixed-point iteration in c1 (2-curve common points), final solve on the 3-curve common points;
  S_1 = Space(c1): (Z_1^T M_1 Z_1) a1 = Z_1^T (2 G_1m y_m - G_10 y0), y1 = Z_1 a1.
Six matrices M0, Mm, M1, Gm0, G1m, G10 on ONE set of points cut by the three curves (positive weights, Gauss ngc in cut cells).
(delta): reductions and right-hand sides in longdouble, double LU with 12 longdouble residual refinements.
Usage: r2move.py --tools | r2move.py   (env: N, NC, RV, OFF, UDIR = '1,0' | '2,1', M, NG (cut-cell Gauss), TAG)"""
import sys, os, math, json, time, numpy as np, scipy.sparse as sps, scipy.linalg
pass; pass
import r2space as R
from r2space import gauss, local
from t4 import make_c, Op
from curve import evalz, area_quad
from cut import crossings, curve_pieces
from r2step import curve_ops, cvec, cfrom, length
from dsolve import refine, red_ld, LD_
# ---------- R(N) noise (R2 fixed text section 3; R1a form: x -> x (1 + eta xi), xi standard normal) ----------
# Off unless R2ETA > 0. Three places: (1) point-evaluation values of the velocity basis (Space.evalv: every Gram, the viscous
# assembly, the curve rows), (2) the reductions Z^T G Z (red_ld), (3) the shape-coefficient update c_{k+1} (before the area Newton).
# xi is fixed per (seed, place, step, array shape): within a step the fixed point and the rebuilds see one fixed map
# (a content-seeded xi changed with every iterate and stopped the fixed point at dc ~ 10 eta: N = 24 check, 2026-12-22).
ETA = float(os.environ.get("R2ETA", 0.0)); ESEED = int(os.environ.get("R2SEED", 1)); STEPK = [0]
def _xi(a, place):
    return np.random.default_rng([ESEED, place, STEPK[0], *np.shape(a)]).standard_normal(np.shape(a))
def _noisy(a, place):
    if ETA <= 0: return a
    return (a*(1 + ETA*_xi(a, place))).astype(a.dtype)
if ETA > 0:
    _evalv0 = R.Space.evalv
    def _evalv_noisy(self, ph, x, y, grads=False):
        out = _evalv0(self, ph, x, y, grads); return tuple(_noisy(o, 1) if i < len(out) - 1 else o for i, o in enumerate(out))
    R.Space.evalv = _evalv_noisy
    _red0 = red_ld
    def red_ld(Za, G, Zb):
        A = _red0(Za, G, Zb); E = ETA*_xi(A, 2)
        if A.shape[0] == A.shape[1]: E = np.triu(E) + np.triu(E, 1).T     # keep the reduced matrix symmetric
        return A*(1 + E).astype(A.dtype)
N = int(os.environ.get("N", 48)); NC = int(os.environ.get("NC", 16)); RV = float(os.environ.get("RV", 1.0))
OFF = tuple(float(v) for v in os.environ.get("OFF", "0.31,0.17").split(",")); M_ = int(os.environ.get("M", 16))
_ud = np.array([float(v) for v in os.environ.get("UDIR", "2,1").split(",")]); UV = _ud/np.linalg.norm(_ud)
NGC = int(os.environ.get("NG", 16))
SIG = 1.0; MU = {"L": 1.0, "H": RV}; R0 = 0.25; H = 1.0/N
T = 2.5*H/np.linalg.norm(UV)                     # |U| T = 2.5 h (fixed text section 1)
TOL = 1e-14; MAXIT = 30; CRHO = 10.0; REBUILD = 3

# ---------- spaces ----------
def space(c, ngc=None):
    S = R.Space(c, N, MU, ngc=ngc or NGC); E, info = R.build_ext(S, 1); Z, k = R.kernel_ext(S, E); k["ext"] = info
    op = Op(c); Cn, Cm, Kst, gA, d, Phi = curve_ops(S, op)
    return dict(S=S, Z=Z, k=k, op=op, Kst=Kst, gA=gA, d=d, c=c)

def gradA(c):
    o = Op(c); g = np.zeros(2*len(c))
    for dd in range(2): g[dd::2] = (o.P*o.W[:, None]*o.Nv[:, dd:dd+1]).sum(0)
    return g

def Wlen(c): return length(Op(c))

def gbar(c0, c1):
    """closed-form discrete gradient of |Gamma|_h = sum_q W_q |X'(sigma_q)| (t4.Op nodes, fixed by Nc): gbar.(c1 - c0) = |G(c1)| - |G(c0)|."""
    o0, o1 = Op(c0), Op(c1); g = np.zeros(2*len(c0)); den = o0.sp + o1.sp
    for dd in range(2): g[dd::2] = (o0.W[:, None]*o0.dP*((o0.Xp[:, dd] + o1.Xp[:, dd])/den)[:, None]).sum(0)
    return g

# ---------- common quadrature over several curves ----------
def multi_points(cs, ngc=None, ng=8):
    """points (x, y, w) and isL (npts x ncurves): every cell cut by any curve is integrated by lines (direction from the minimum
    |x'|, |y'| of all curves in the cell), split at the crossings of all curves; outer breaks = union of all curves' breaks."""
    ngc = ngc or NGC; cvs = [R.Curve(c, N) for c in cs]; nc_ = len(cs); gx, wx = gauss(ng)
    cutset = set(); mins = {}; xb, yb = [], []
    for cv in cvs:
        sc = crossings(cv.c, N); zc = evalz(cv.c, sc % cv.Nc)
        xb += list(zc.real) + list(cv.xext); yb += list(zc.imag) + list(cv.yext)
        for cell, a, b in curve_pieces(cv.c, N):
            cutset.add(cell)
            sg = (a + (b - a)*np.linspace(0, 1, 21)) % cv.Nc; zp = evalz(cv.c, sg, 1)
            m0 = mins.get(cell, (np.inf, np.inf)); mins[cell] = (min(m0[0], np.abs(zp.real).min()), min(m0[1], np.abs(zp.imag).min()))
    if XCROSS:                                                          # B 7923361545 (2): curve-curve intersections as outer breaks
        for za, zb in curve_intersections(cvs): xb.append(za); yb.append(zb)
    xb = np.array(xb); yb = np.array(yb)
    X, Y, Wt, PH = [], [], [], []
    W2 = (wx[:, None]*wx[None, :]).ravel()*H*H; colc = {}
    for i in range(N):
        for k in range(N):
            if (i, k) in cutset: continue
            xc, yc = (i + 0.5)*H, (k + 0.5)*H
            if i not in colc: colc[i] = [cv.ycross(xc) for cv in cvs]
            ph = [(cc < yc).sum() % 2 == 1 for cc in colc[i]]
            xx, yy = np.meshgrid((i + gx)*H, (k + gx)*H, indexing="ij")
            X.append(xx.ravel()); Y.append(yy.ravel()); Wt.append(W2); PH.append(np.tile(ph, (len(W2), 1)))
    gcx, wcx = gauss(ngc)
    for (i, k) in sorted(cutset):
        x0, x1, y0, y1 = i*H, (i + 1)*H, k*H, (k + 1)*H
        mx, my = mins.get((i, k), (np.inf, np.inf)); horiz = mx < my
        (o0, o1, i0, i1, ball, along) = (y0, y1, x0, x1, yb, "x") if horiz else (x0, x1, y0, y1, xb, "y")
        br = sorted(set([o0, o1] + [v for v in ball if o0 < v < o1]))
        for a, b in zip(br[:-1], br[1:]):
            if b - a < 1e-16: continue
            for g, w in zip(gcx, wcx):
                o = a + (b - a)*g; wo = (b - a)*w; css = [cv.cross(along, o) for cv in cvs]
                inner = np.concatenate([cc[(cc > i0) & (cc < i1)] for cc in css])
                ib = np.unique(np.concatenate([[i0], inner, [i1]]))
                for ia, ib_ in zip(ib[:-1], ib[1:]):
                    if ib_ - ia <= 0: continue
                    mid = 0.5*(ia + ib_); ph = [(cc < mid).sum() % 2 == 1 for cc in css]
                    inn = ia + (ib_ - ia)*gcx; wt = wo*(ib_ - ia)*wcx
                    if horiz: X.append(inn); Y.append(np.full(ngc, o))
                    else: X.append(np.full(ngc, o)); Y.append(inn)
                    Wt.append(wt); PH.append(np.tile(ph, (ngc, 1)))
    return np.concatenate(X), np.concatenate(Y), np.concatenate(Wt), np.concatenate(PH, 0).reshape(-1, nc_)

XCROSS = int(os.environ.get("XCROSS", 1))
def _inside(cv, x, y):
    ys = cv.ycross(x); return (ys < y).sum() % 2 == 1

def curve_intersections(cvs, per=64):
    """points where curve a crosses curve b (all pairs): sign changes of 'inside b' along dense samples of a, bisection in sigma."""
    out = []
    for ia, ca in enumerate(cvs):
        for ib, cb in enumerate(cvs):
            if ib <= ia: continue
            sg = np.arange(ca.Nc*per)/per; z = evalz(ca.c, sg); ins = np.array([_inside(cb, p.real, p.imag) for p in z])
            for t in np.nonzero(ins != np.roll(ins, -1))[0]:
                a, b = sg[t], sg[t] + 1.0/per; fa = ins[t]
                for _ in range(60):
                    mid = 0.5*(a + b); zm = evalz(ca.c, np.array([mid % ca.Nc]))[0]
                    if _inside(cb, zm.real, zm.imag) == fa: a = mid
                    else: b = mid
                zz = evalz(ca.c, np.array([(0.5*(a + b)) % ca.Nc]))[0]; out.append((float(zz.real), float(zz.imag)))
    return out

def evalmat(S, x, y, isL):
    """sparse (npts x ndof) value matrices Bu, Bv of the velocity basis of S, each point in its phase for S's curve."""
    n = len(x); Bu = sps.csr_matrix((n, S.ndof)); Bv = sps.csr_matrix((n, S.ndof))
    for ph, m in (("L", isL), ("H", ~isL)):
        idx = np.nonzero(m)[0]
        if len(idx) == 0: continue
        u, v, cols = S.evalv(ph, x[idx], y[idx]); rows = np.repeat(idx, cols.shape[1])
        Bu = Bu + sps.csr_matrix((u.ravel(), (rows, cols.ravel())), shape=(n, S.ndof))
        Bv = Bv + sps.csr_matrix((v.ravel(), (rows, cols.ravel())), shape=(n, S.ndof))
    return Bu, Bv

def gram(Bi, Bj, w):
    Dw = sps.diags(w); return (Bi[0].T @ Dw @ Bj[0] + Bi[1].T @ Dw @ Bj[1]).toarray()

# ---------- one step ----------
DBG = None                                                              # set to {} by u7split.py only
FINALPROJ = os.environ.get("FINALPROJ", "ne")                          # "tsqr": diagnostic of B 7928466257 only
def final_proj_tsqr(B, w, Z1, ym, y0, chunk=6000):
    """argmin_a || sqrt(w) (B_1 Z1 a - (2 B_m ym - B_0 y0)) ||, u and v rows, TSQR over point chunks (common points)."""
    nz = Z1.shape[1]; Rm = None; sw = np.sqrt(w); n = len(w)
    for a0 in range(0, n, chunk):
        sl_ = slice(a0, a0 + chunk); blks = []
        for comp in (0, 1):
            A = np.asarray(B[2][comp][sl_] @ Z1)*sw[sl_, None]
            t = (2*(B[1][comp][sl_] @ ym) - B[0][comp][sl_] @ y0)*sw[sl_]
            blks.append(np.hstack([A, t[:, None]]))
        M_ = np.vstack(blks if Rm is None else [Rm] + blks); Rm = scipy.linalg.qr(M_, mode="r")[0][:nz + 1]
    a, *_ = np.linalg.lstsq(Rm[:nz, :nz], Rm[:nz, nz], rcond=None)
    return a
def matvec_ld(Z, G, v):
    """Z^T G v in longdouble, right to left (matrix-vector products only)."""
    return Z.T.astype(LD_) @ (G.astype(LD_) @ v.astype(LD_))

def area_newton(cv, d, A0):
    lam = 0.0
    for _ in range(8):
        cn = cfrom(cv + lam*d); g_ = area_quad(cn) - A0
        if g_ == 0: break
        lam -= g_/(gradA(cn) @ d)
    return lam, cfrom(cv + lam*d)

def step(P0, y0, tau, sig=SIG, gfun=None, A0=None):
    """one (ii-M) step from (P0 = space(c0), y0 in ndof_0). gfun(c0, c1): the surface gradient (default: discrete gradient)."""
    gfun = gfun or gbar; c0 = P0["c"]; A0 = area_quad(c0) if A0 is None else A0
    cm = cfrom(cvec(c0) + (tau/2)*(P0["Kst"] @ y0)); Pm = space(cm); prog("step: Pm built")
    Zm = Pm["Z"]; Km = Pm["Kst"] @ Zm; dm = Pm["d"]
    def stage(cs, c1):
        x, y, w, isL = multi_points(cs); B = [evalmat(P["S"], x, y, isL[:, t]) for t, P in enumerate(Ps[:len(cs)])]
        return B, w
    Ps = [P0, Pm]
    B, w = stage([c0, cm], None); Mm = gram(B[1], B[1], w); Gm0 = gram(B[1], B[0], w); prog("step: 2-curve points")
    def solve_mid(Mm, Gm0, c1):
        if "Asys" not in CACHE:                                     # same math; reduction once per stage (was per iteration: hours)
            CACHE["Asys"] = red_ld(Zm, Mm + (tau/2)*Pm["S"].A, Zm); CACHE["r0"] = matvec_ld(Zm, Gm0, y0)
        Asys, r0 = CACHE["Asys"], CACHE["r0"]
        g = gfun(c0, c1); nm = gradA(0.5*(c0 + c1)); PiTg = g - nm*(dm @ g)/(nm @ dm)
        f = -(tau/2)*sig*(Km.T.astype(LD_) @ PiTg.astype(LD_)); b = refine(Asys, r0 + f)
        lam, c1n = area_newton(_noisy(cvec(c0) + tau*(Km @ b.astype(float)), 3), dm, A0)
        SOL["r0"], SOL["f"] = r0, f
        return b, lam, c1n, Asys
    SOL = {}
    CACHE = {}; Asys0 = red_ld(Zm, Mm + (tau/2)*Pm["S"].A, Zm); CACHE.update(Asys=Asys0, r0=matvec_ld(Zm, Gm0, y0)); rho = float(np.linalg.cond(Asys0.astype(float)))*2.0**-64
    tol = max(TOL, CRHO*rho)                                            # E 7910754359 (1): stop line above the solve noise
    c1 = cfrom(cvec(c0) + tau*(P0["Kst"] @ y0)); its = 0; dc = np.inf
    for its in range(1, MAXIT + 1):
        b, lam, c1n, Asys = solve_mid(Mm, Gm0, c1); dc = float(np.abs(c1n - c1).max())/R0; c1 = c1n
        prog(f"step: iteration {its} dc {dc:.2e}")
        if dc <= tol and abs(area_quad(c1) - A0) <= TOL*A0: break
    else:
        raise RuntimeError(f"fixed point not converged (読めない): {MAXIT} iterations, last dc {dc:.3e}, tol {tol:.3e}")
    rebuilds = []                                                       # E (2): 3-curve points use c1; re-solve until c1 is self-consistent
    for rb in range(REBUILD + 1):
        P1 = space(c1); Ps = [P0, Pm, P1]
        B, w = stage([c0, cm, c1], c1)
        M0 = gram(B[0], B[0], w); Mm = gram(B[1], B[1], w); M1 = gram(B[2], B[2], w)
        Gm0 = gram(B[1], B[0], w); G1m = gram(B[2], B[1], w); G10 = gram(B[2], B[0], w)
        CACHE.clear(); b, lam, c1f, Asys = solve_mid(Mm, Gm0, c1)
        res_final = float(np.abs(c1f - c1).max())/R0; rebuilds.append(res_final)
        if res_final <= tol: break
        c1 = c1f
    else:
        raise RuntimeError(f"3-curve re-solve not self-consistent (読めない): {rebuilds}, tol {tol:.3e}")
    # E (6): residuals of the three original equations, evaluated once more independently of the iteration
    ymf = Zm @ b.astype(float)
    res_lin = float(np.abs((Asys @ b - SOL["r0"] - SOL["f"]).astype(float)).max()/np.abs(SOL["r0"].astype(float)).max()) if np.abs(SOL["r0"]).max() > 0 else float(np.abs((Asys @ b - SOL["f"]).astype(float)).max())
    res_c1 = float(np.abs(cvec(c1) - (cvec(c0) + tau*(Km @ b.astype(float)) + lam*dm)).max())/R0
    res_area = abs(area_quad(c1) - A0)/A0
    ym = Zm @ b.astype(float); Z1 = P1["Z"]
    rhs = matvec_ld(Z1, 2*G1m, ym) - matvec_ld(Z1, G10, y0)
    a1 = refine(red_ld(Z1, M1, Z1), rhs); y1 = Z1 @ a1.astype(float)
    if DBG is not None:                                                 # B 7929831989 (4): U7_y split, diagnostic only
        DBG.update(Pm=Pm, P1=P1, B=B, w=w, isL=None, Gm0=Gm0, Asys=Asys, r0=SOL["r0"], f=SOL["f"], b=b, ym=ym, Mm=Mm, M1=M1, a1=a1, rhs=rhs)
    if FINALPROJ == "tsqr":                                             # B 7928466257: diagnostic only (not the method (δ)); same
        y1 = Z1 @ final_proj_tsqr(B, w, Z1, ym, y0)                     # M1-projection of 2 u_m - u_0 as least squares on the common points
    # energy identity in longdouble: E1 - E0 + tau a + 1/2 ||(I - P1) z||^2, z = 2 ym - y0 (all on the common points)
    L = lambda v: v.astype(LD_)
    q = lambda u, G, v: L(u) @ L(G) @ L(v)
    zz = 4*q(ym, Mm, ym) - 4*q(ym, Gm0, y0) + q(y0, M0, y0); y1n = q(y1, M1, y1)
    E0 = q(y0, M0, y0)/2 + sig*LD_(Wlen(c0)); E1 = y1n/2 + sig*LD_(Wlen(c1)); a = q(ym, Pm["S"].A, ym)
    loss = (zz - y1n)/2; ident = E1 - E0 + LD_(tau)*a + loss
    cond = float(np.linalg.cond(Asys.astype(float)))
    va = Zm.T.astype(LD_) @ (((tau/2)*Pm["S"].A).astype(LD_) @ (Zm @ b).astype(LD_))   # B 7935279001: viscous residual column
    visc_rel = float(np.linalg.norm(va.astype(float))/np.linalg.norm(SOL["r0"].astype(float)))  # same definition as u7split2 (1a)
    hl = {}                                                             # B 7914046859: matrix health, separate columns
    for nm, Z_, M_ in (("m", Zm, Mm), ("1", Z1, M1)):
        ev = np.linalg.eigvalsh(Z_.T @ M_ @ Z_); hl[f"ZMZ_{nm}_min"] = float(ev[0]); hl[f"ZMZ_{nm}_cond"] = float(ev[-1]/ev[0]) if ev[0] > 0 else float("inf")
    info = dict(visc_rel=visc_rel, health=hl, its=its, dc_last=dc, tol=tol, rho_pre=rho, res_final=res_final, rebuilds=rebuilds, res_lin=res_lin, res_c1=res_c1, res_area=res_area, lam=float(lam), E0=float(E0), ident_rel=float(ident/E0), loss=float(loss),
                tau_a=float(LD_(tau)*a), ndof=[P0["S"].ndof, Pm["S"].ndof, P1["S"].ndof], dimK=[P0["Z"].shape[1], Zm.shape[1], Z1.shape[1]],
                kinfo_m={k_: v for k_, v in Pm["k"].items() if k_ != "ext"}, ext_m=Pm["k"]["ext"], rho=cond*2.0**-64, npts=int(len(w)))
    return P1, y1, ym, info, dict(M0=M0, Mm=Mm, M1=M1, Gm0=Gm0, G1m=G1m, G10=G10)


# ---------- U9: independent reference for the mixed matrices (E 7910754359 (4)) ----------
# Green form per region: int_R p dA = oint_{dR} P dy, P(x, y) = int_{x0}^{x} p(s, y) ds (x0 = left cell edge), CCW boundary.
# Path independent of the line quadrature: boundary = right cell edge (split at edge roots of all curves) + curve arcs (sigma split
# at knots and at roots with the four cell lines, by np.roots + Newton); region membership by winding numbers of dense polylines.
from cut import seg_poly
from ba import S1

def _cellbasis(S, ph, i, k, x, y):
    xi, et = x*N - i, y*N - k; Sx = [S1(xi, e)*N**e for e in range(2)]; Sy = [S1(et, e)*N**e for e in range(2)]
    T_ = lambda P, Q: (P[:, :, None]*Q[:, None, :]).reshape(len(x), 36)
    lut = S.lut[ph]; o = S.off[ph]; cols = np.empty(38, int)
    for a in range(6):
        for b in range(6):
            j = lut[(i + a - 2) % N, (k + b - 2) % N]; assert j >= 0; cols[6*a + b] = o + j
    e1 = 1.0 if ph == "H" else 0.0; n = len(x); cols[36:] = (o + len(S.nodes[ph]) + np.arange(2)) if ph == "H" else 0
    u = np.concatenate([T_(Sx[0], Sy[1]), np.c_[e1*np.ones(n), np.zeros(n)]], 1)
    v = np.concatenate([-T_(Sx[1], Sy[0]), np.c_[np.zeros(n), e1*np.ones(n)]], 1)
    return u, v, cols

def _poly_pts(c, per=400):
    sg = np.arange(len(c)*per)/per; return evalz(c, sg)

def _wind(poly, z):
    d = poly[None, :] - z[:, None]; ang = np.angle(np.roll(d, -1, axis=1)/d).sum(1); return np.rint(ang/(2*np.pi)).astype(int) != 0

def _roots_seg(q, val):
    """sigma in [0, 1) with q(sigma) = val (q ascending real), np.roots + Newton polish."""
    r = np.roots((q - np.r_[val, np.zeros(len(q) - 1)])[::-1]); out = []
    for t in r:
        if abs(t.imag) > 1e-9: continue
        t = t.real
        for _ in range(4):
            dq = np.polyval(np.polyder(q[::-1]), t)
            if dq != 0: t -= (np.polyval(q[::-1], t) - val)/dq
        if 0.0 <= t < 1.0: out.append(t)
    return out

def green_cell(Si, Sj, ti, tj, cs, polys, i, k, gs=8, ga=64):
    """cell (i, k) part of G_ij = int (u_i u_j + v_i v_j) over all regions, by the Green form. Returns dict (col_i, col_j) -> value
    and a validity flag (False if a curve arc changes membership of another curve inside the cell, or comes within 1e-3 h of it)."""
    x0, x1, y0, y1 = i*H, (i + 1)*H, k*H, (k + 1)*H; gsx, gsw = gauss(gs); gax, gaw = gauss(ga); acc = {}; ok = True
    def add(xb, yb, wdy, tp):
        # P(x, y) dy contributions at boundary points (xb, yb) with weights wdy, region tuple tp
        for g, wg in zip(gsx, gsw):
            xs = x0 + (xb - x0)*g; om = wdy*(xb - x0)*wg
            ui, vi, ci = _cellbasis(Si, "L" if tp[ti] else "H", i, k, xs, yb); uj, vj, cj = _cellbasis(Sj, "L" if tp[tj] else "H", i, k, xs, yb)
            Mloc = np.einsum("p,pa,pb->ab", om, ui, uj) + np.einsum("p,pa,pb->ab", om, vi, vj)
            for a in range(38):
                for b in range(38):
                    if Mloc[a, b] != 0.0: acc[(ci[a], cj[b])] = acc.get((ci[a], cj[b]), 0.0) + Mloc[a, b]
    # right edge x = x1, upward
    br = [y0, y1]
    for c in cs:
        for j in range(len(c)):
            q = seg_poly(c, j)
            for t in _roots_seg(q.real, x1):
                yv = np.polyval(q.imag[::-1], t)
                if y0 < yv < y1: br.append(yv)
    br = sorted(br)
    for a, b in zip(br[:-1], br[1:]):
        if b - a <= 0: continue
        zm = np.array([complex(x1, 0.5*(a + b))]); tp = tuple(bool(_wind(pp, zm)[0]) for pp in polys)
        yb = a + (b - a)*gsx; add(np.full(gs, x1), yb, (b - a)*gsw, tp)
    # curve arcs inside the cell
    for t_, c in enumerate(cs):
        for j in range(len(c)):
            q = seg_poly(c, j); sb = [0.0, 1.0]
            for xv in (x0, x1): sb += _roots_seg(q.real, xv)
            for yv in (y0, y1): sb += _roots_seg(q.imag, yv)
            sb = sorted(set(sb))
            for a, b in zip(sb[:-1], sb[1:]):
                if b - a <= 0: continue
                zm = np.polyval(q[::-1], 0.5*(a + b))
                if not (x0 < zm.real < x1 and y0 < zm.imag < y1): continue
                zs = np.polyval(q[::-1], a + (b - a)*np.linspace(0.05, 0.95, 9))
                others = [s_ for s_ in range(len(cs)) if s_ != t_]
                memb = [_wind(polys[s_], zs) for s_ in others]
                if any(m.min() != m.max() for m in memb): ok = False
                for s_ in others:
                    if np.abs(polys[s_][None, :] - zs[:, None]).min() < 1e-3*H: ok = False
                sg = a + (b - a)*gax; z = np.polyval(q[::-1], sg); zp = np.polyval(np.polyder(q[::-1]), sg)
                for side in (True, False):                       # region inside curve t (traverse +sigma) or outside (-sigma)
                    tp = [None]*len(cs); tp[t_] = side
                    for s_, m in zip(others, memb): tp[s_] = bool(m[4])
                    add(z.real, z.imag, (b - a)*gaw*zp.imag*(1.0 if side else -1.0), tuple(tp))
    return acc, ok

def points_cell(Si, Sj, ti, tj, x, y, w, isL, i, k):
    m = (np.floor(x*N).astype(int) == i) & (np.floor(y*N).astype(int) == k); acc = {}
    for tp in set(map(tuple, isL[m])):
        mm = m & np.all(isL == np.array(tp)[None, :], 1)
        if not mm.any(): continue
        ui, vi, ci = Si.evalv("L" if tp[ti] else "H", x[mm], y[mm]); uj, vj, cj = Sj.evalv("L" if tp[tj] else "H", x[mm], y[mm])
        for p_ in range(mm.sum()):
            loc = w[mm][p_]*(np.outer(ui[p_], uj[p_]) + np.outer(vi[p_], vj[p_]))
            for a in range(38):
                for b in range(38):
                    if loc[a, b] != 0.0: acc[(ci[p_, a], cj[p_, b])] = acc.get((ci[p_, a], cj[p_, b]), 0.0) + loc[a, b]
    return acc

def green_check(c0, cm, c1, Ps, want=2):
    cs = [c0, cm, c1]; polys = [_poly_pts(c) for c in cs]; ncut = {}
    for t_, c in enumerate(cs):
        for cell, a, b in curve_pieces(c, N): ncut.setdefault(cell, set()).add(t_)
    x, y, w, isL = multi_points(cs); Mmax = np.abs(Ps[0]["S"].M).max(); rows = []; got = {2: 0, 3: 0}
    for cell in sorted(ncut):
        nc_ = len(ncut[cell])
        if nc_ < 2 or got[nc_] >= want: continue
        i, k = cell; res = {}
        for name, (ti, tj) in (("Gm0", (1, 0)), ("G10", (2, 0))):
            ag, ok = green_cell(Ps[ti]["S"], Ps[tj]["S"], ti, tj, cs, polys, i, k)
            if not ok: break
            ap = points_cell(Ps[ti]["S"], Ps[tj]["S"], ti, tj, x, y, w, isL, i, k)
            keys = set(ag) | set(ap); res[name] = max(abs(ag.get(q_, 0.0) - ap.get(q_, 0.0)) for q_ in keys)/Mmax
        else:
            rows.append(dict(cell=[int(i), int(k)], ncurves=nc_, **res)); got[nc_] += 1
        if got[2] >= want and got[3] >= want: break
    return dict(rows=rows, n2=got[2], n3=got[3], max_rel=max((max(r["Gm0"], r["G10"]) for r in rows), default=float("nan")))

# ---------- uniform flow helpers ----------
def u_load(S, U):
    m = np.zeros(S.ndof)
    for ph in ("L", "H"):
        x, y, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, y); np.add.at(m, cols, (u*U[0] + v*U[1])*w[:, None])
    return m

def project_U_ne(P, U):
    """old form (normal equations Z^T M Z in longdouble + refine; Z and the load in double). Kept for the record only."""
    S, Z = P["S"], P["Z"]; a = refine(red_ld(Z, S.M, Z), Z.T.astype(LD_) @ u_load(S, U).astype(LD_))
    return Z @ a.astype(float)

def tsqr_U(S, chunk=8000):
    """B 7926767401: R factor of [A | b_x | b_y], A = sqrt(w)[u-values; v-values] of S's basis on S's own points, b = sqrt(w)[e_x; e_y]
    (same form as u4diag2.py / D 7923725687). A^T A is the M of S's own points; cached on S."""
    if getattr(S, "_tsqr", None) is not None: return S._tsqr
    Rm = None
    for ph in ("L", "H"):
        x, y, w = S.pts[ph]
        for a0 in range(0, len(x), chunk):
            sl_ = slice(a0, a0 + chunk); u, v, cols = S.evalv(ph, x[sl_], y[sl_]); n = len(w[sl_]); sw = np.sqrt(w[sl_])
            blk = np.zeros((2*n, S.ndof + 2))
            np.add.at(blk, (np.repeat(np.arange(n), cols.shape[1]), cols.ravel()), (u*sw[:, None]).ravel())
            np.add.at(blk, (n + np.repeat(np.arange(n), cols.shape[1]), cols.ravel()), (v*sw[:, None]).ravel())
            blk[:n, S.ndof] = sw; blk[n:, S.ndof + 1] = sw
            M_ = blk if Rm is None else np.vstack([Rm, blk]); Rm = scipy.linalg.qr(M_, mode="r")[0][:S.ndof + 2]
    S._tsqr = Rm; return Rm

def project_U_coef(P, U, Z=None):
    """coefficients a of project_U (y = Z a)."""
    S = P["S"]; Z = P["Z"] if Z is None else Z; Rm = tsqr_U(S); nd = S.ndof
    qb = U[0]*Rm[:nd, nd] + U[1]*Rm[:nd, nd + 1]; a, *_ = np.linalg.lstsq(Rm[:nd, :nd] @ Z, qb, rcond=None)
    return a

def project_U(P, U, Z=None):
    """B 7926767401: the same M-projection of the uniform field U onto span(Z), solved as least squares on point values:
    min_a || R Z a - Q^T b ||, Q^T b = U_x qb_x + U_y qb_y (TSQR R of [A | b_x | b_y])."""
    S = P["S"]; Z = P["Z"] if Z is None else Z; Rm = tsqr_U(S); nd = S.ndof
    qb = U[0]*Rm[:nd, nd] + U[1]*Rm[:nd, nd + 1]; a, *_ = np.linalg.lstsq(Rm[:nd, :nd] @ Z, qb, rcond=None)
    return Z @ a

def verr(S, y, U):
    """||y - U||_L2 / |U| on S's own points (box area 1)."""
    tot = 0.0
    for ph in ("L", "H"):
        x, yy, w = S.pts[ph]; u, v, cols = S.evalv(ph, x, yy); uu = (u*y[cols]).sum(1) - U[0]; vv = (v*y[cols]).sum(1) - U[1]
        tot += float((w*(uu*uu + vv*vv)).sum())
    return math.sqrt(tot)/float(np.linalg.norm(U))

def shift(c, s): return c + complex(s[0], s[1])

# ---------- tool rows U1-U8 (#482 7910732704 section 3) ----------
T0 = time.time()
def prog(msg): print(json.dumps(dict(progress=msg, secs=round(time.time() - T0, 1))), file=sys.stderr, flush=True)

def tools_u2u9():
    """B 7923361545 (2): U2 and U9 only, with the intersection breaks (XCROSS=1) or without (XCROSS=0)."""
    out = {}; c0 = make_c(NC, OFF, N); P0 = space(c0); cm, c1 = shift(c0, (0.3*H, 0.2*H)), shift(c0, (0.6*H, 0.4*H)); Ps = [P0, space(cm), space(c1)]
    mats = {}
    for ng in (16, 24):
        x, y, w, isL = multi_points([c0, cm, c1], ngc=ng); B = [evalmat(P["S"], x, y, isL[:, t]) for t, P in enumerate(Ps)]
        mats[ng] = [gram(B[i], B[j], w) for i, j in ((0, 0), (1, 1), (2, 2), (1, 0), (2, 1), (2, 0))]
    out["U2_16v24"] = max(float(np.abs(a - b).max()/np.abs(b).max()) for a, b in zip(mats[16], mats[24]))
    out["n_intersections"] = len(curve_intersections([R.Curve(c, N) for c in (c0, cm, c1)]))
    out["U9_green_ref"] = green_check(c0, cm, c1, Ps); out["XCROSS"] = XCROSS
    out["pass"] = dict(U2=bool(out["U2_16v24"] <= 1e-12), U9=bool(out["U9_green_ref"]["max_rel"] <= 1e-12 and out["U9_green_ref"]["n2"] >= 1 and out["U9_green_ref"]["n3"] >= 1))
    return out

def tools():
    prog("start"); out = {}; c0 = make_c(NC, OFF, N); P0 = space(c0); S0 = P0["S"]; tau = T/M_; U = UV.copy()
    # U1: three identical curves -> the six matrices equal S0.M
    x, y, w, isL = multi_points([c0, c0, c0]); B = evalmat(S0, x, y, isL[:, 0]); Mc = gram(B, B, w)
    out["U1_same"] = float(np.abs(Mc - S0.M).max()/np.abs(S0.M).max()); prog('U1_same"')
    # U2/U3: translated configurations (0.3h, 0.2h), (0.6h, 0.4h)
    cm, c1 = shift(c0, (0.3*H, 0.2*H)), shift(c0, (0.6*H, 0.4*H)); Pm, P1 = space(cm), space(c1); Ps = [P0, Pm, P1]
    mats = {}
    for ng in (16, 24):
        x, y, w, isL = multi_points([c0, cm, c1], ngc=ng); B = [evalmat(P["S"], x, y, isL[:, t]) for t, P in enumerate(Ps)]
        mats[ng] = [gram(B[i], B[j], w) for i, j in ((0, 0), (1, 1), (2, 2), (1, 0), (2, 1), (2, 0))]
        if ng == 16:
            out["U3_area"] = max(abs(w[isL[:, t]].sum() - area_quad(cc))/area_quad(cc) for t, cc in enumerate((c0, cm, c1)))
            out["U3_box"] = abs(w.sum() - 1.0)
    out["U2_16v24"] = max(float(np.abs(a - b).max()/np.abs(b).max()) for a, b in zip(mats[16], mats[24])); prog('U2_16v24"')
    # B 7926767401: tool rows for the TSQR projection. KM: R^T R = S.M (same M); U4v: known answer, extension columns with
    # kernel_ext's gauge and no C (u4diag2 (v) form), both directions, on S0.
    Rm0 = tsqr_U(S0); nd = S0.ndof; RtR = Rm0[:nd, :nd].T @ Rm0[:nd, :nd]
    out["KM_RtR_vs_M"] = float(np.abs(RtR - S0.M).max()/np.abs(S0.M).max())
    E0, _ = R.build_ext(S0, 1); Mr = E0.T @ S0.M @ E0; keep = np.ones(E0.shape[1], bool)
    for ph in ("L", "H"):
        cidx, _ = S0.ext_rows[ph]; ids = [v for k, v in cidx.items() if k[0] != "const"]; keep[ids[int(np.argmax(np.diag(Mr)[ids]))]] = False
    Zv = E0[:, keep]
    out["U4v_known_noC"] = max(verr(S0, project_U(P0, Ud, Zv), Ud) for Ud in (np.array([1.0, 0.0]), np.array([2.0, 1.0])/math.sqrt(5)))
    prog('U4v_known_noC"')
    # B 7929831989 (4): standing rank rows on K0, Km, K1: theoretical rank 2Nc-1 (one closed curve, D 7923725687) vs numerical rank
    # (singular values of the Jacobi-scaled, row-normalized C E above 1e-8 sigma_1), kernel dimension = columns - 2 gauge - rank,
    # all 2Nc rows (incl. the dropped one) on Z, uniform flow x and y reproduced.
    rk = []
    for nm, P in zip(("0", "m", "1"), Ps):
        S_ = P["S"]; E_ = S_.E; C_ = S_.constraint_rows(); Dj = 1/np.sqrt(np.diag(E_.T @ S_.M @ E_))
        A_ = (C_ @ E_)*Dj[None, :]; A_ = A_/np.linalg.norm(A_, axis=1, keepdims=True); sv = np.linalg.svd(A_, compute_uv=False)
        rnum = int((sv > 1e-8*sv[0]).sum()); rth = 2*NC - 1; dim = int(P["Z"].shape[1]); dim_th = int(E_.shape[1] - 2 - rth)
        sat = float(np.abs(C_ @ P["Z"]).max()/np.abs(C_).max())
        ux = verr(S_, project_U(P, np.array([1.0, 0.0])), np.array([1.0, 0.0])); uy = verr(S_, project_U(P, np.array([0.0, 1.0])), np.array([0.0, 1.0]))
        rk.append(dict(space=nm, rank_th=rth, rank_num=rnum, sv_last2=[float(sv[-2]/sv[0]), float(sv[-1]/sv[0])], dim=dim, dim_th=dim_th,
                       sat_all=sat, uni_x=ux, uni_y=uy, ok=bool(rnum == rth and dim == dim_th and sat <= 1e-12 and ux <= 1e-13 and uy <= 1e-13)))
    out["RK_rank_rows"] = rk; prog('RK_rank_rows"')
    # U4: uniform flow in K0, Km, K1 for both directions
    u4 = 0.0
    for Ud in (np.array([1.0, 0.0]), np.array([2.0, 1.0])/math.sqrt(5)):
        for P in Ps: u4 = max(u4, verr(P["S"], project_U(P, Ud), Ud))
    out["U4_uniform_in_K"] = u4; prog('U4_uniform_in_K"')
    # U5: K* U = translation (coefficient vector U on every node), via the uniform field's exact curve values
    S = S0; w_ = S.wsig; op = P0["op"]; Cn, Cm, Kst, gA, d, Phi = curve_ops(S, op); u5 = 0.0
    for e in ((1.0, 0.0), (0.0, 1.0)):
        vN = e[0]*S.Nv[:, 0] + e[1]*S.Nv[:, 1]; vT = e[0]*S.Xp[:, 0] + e[1]*S.Xp[:, 1]
        rhs = np.concatenate([(Phi*w_[None, :]) @ vN, [w_ @ vT], np.zeros(NC)]); cd, *_ = np.linalg.lstsq(op.B, rhs, rcond=None)
        u5 = max(u5, float(np.abs(cd - np.tile(e, NC)).max()))
    yU = project_U(P0, U); cdU = P0["Kst"] @ yU; u5 = max(u5, float(np.abs(cdU - np.tile(U, NC)).max()/np.linalg.norm(U)))
    out["U5_Kstar_translation"] = u5; prog('U5_Kstar_translation"')
    # U6: discrete gradient identity on random small shape changes
    rng = np.random.default_rng(0); u6 = 0.0
    for _ in range(5):
        cc = cfrom(cvec(c0) + 0.05*R0*rng.uniform(-1, 1, 2*NC)); g = gbar(c0, cc)
        u6 = max(u6, abs(g @ (cvec(cc) - cvec(c0)) - (Wlen(cc) - Wlen(c0)))/Wlen(c0))
    out["U6_discrete_gradient"] = float(u6)
    u6b = 0.0                                                           # E (3): A(c1) - A(c0) = n_m.(c1 - c0), n_m = grad A((c0 + c1)/2)
    for _ in range(5):
        ca = cfrom(cvec(c0) + 0.05*R0*rng.uniform(-1, 1, 2*NC)); cb = cfrom(cvec(c0) + 0.05*R0*rng.uniform(-1, 1, 2*NC))
        u6b = max(u6b, abs(area_quad(cb) - area_quad(ca) - gradA(0.5*(ca + cb)) @ (cvec(cb) - cvec(ca)))/area_quad(c0))
    out["U6b_area_midpoint"] = float(u6b); prog('U6b_area_midpoint"')
    out["U9_green_ref"] = green_check(c0, cm, c1, Ps)                    # E (4): independent reference for mixed matrices; prog('U9_green_ref"')
    # U7: sigma = 0, one step from U
    y0 = project_U(P0, U); P1s, y1, ym, inf7, _ = step(P0, y0, tau, sig=0.0)
    out["U7_y"] = verr(P1s["S"], y1, U); out["U7_c"] = float(np.abs(P1s["c"] - shift(c0, tau*U)).max())/R0; out["U7_its"] = inf7["its"]; prog('U7_its"')
    # U8: sigma = 1, non-equilibrium start (U + random kernel field, seed 0, norm 0.1 |U|); negative control gbar -> grad W(c0)
    Z0 = P0["Z"]; r = Z0 @ np.random.default_rng(0).standard_normal(Z0.shape[1]); nr = math.sqrt(r @ S0.M @ r)
    y0 = project_U(P0, U) + 0.1*np.linalg.norm(U)*r/nr
    _, _, _, inf8, _ = step(P0, y0, tau); out["U8_identity"] = abs(inf8["ident_rel"]); out["U8_info"] = inf8; prog('U8_info"')
    _, _, _, inf8n, _ = step(P0, y0, tau, gfun=lambda a, b: Op(a).gW); out["U8_neg_gradW"] = abs(inf8n["ident_rel"]); prog('U8_neg_gradW"')
    lines = dict(KM_RtR_vs_M=1e-12, U4v_known_noC=1e-13, U1_same=1e-13, U2_16v24=1e-12, U3_area=1e-13, U3_box=1e-14, U4_uniform_in_K=1e-13, U5_Kstar_translation=1e-13,
                 U6_discrete_gradient=1e-14, U6b_area_midpoint=1e-14, U7_y=1e-13, U7_c=1e-13, U8_identity=1e-13)
    out["pass"] = {k: bool(out[k] <= v) for k, v in lines.items()}
    out["pass"]["RK_rank_rows"] = all(r["ok"] for r in out["RK_rank_rows"]); out["pass"]["U7_its"] = bool(out["U7_its"] <= 3); out["pass"]["U9_green_ref"] = bool(out["U9_green_ref"]["max_rel"] <= 1e-12 and out["U9_green_ref"]["n2"] >= 1 and out["U9_green_ref"]["n3"] >= 1); out["pass"]["U8_neg_fails"] = bool(out["U8_neg_gradW"] > 1e-10)
    out["all_pass"] = all(out["pass"].values()); out["cfg"] = dict(N=N, Nc=NC, r=RV, off=OFF, U=list(UV), m=M_, tau=tau, T=T, ngc=NGC)
    return out

# ---------- hard-mode record on the moving row (B 7913372305; #482 7913415851 + E 7913435422) ----------
STIFFREC = int(os.environ.get("STIFFREC", 0)); SFLOOR = 1e-12
def stiff_rec(P1, mats, yk, y1, tau):
    import scipy.linalg as sl_
    Z1 = P1["Z"]; Mz = Z1.T @ mats["M1"] @ Z1; Az = Z1.T @ P1["S"].A @ Z1; lam, V = sl_.eigh(Az, Mz)
    Vh = V[:, -5:][:, ::-1]; Vs = V[:, :5]; lh = lam[-5:][::-1]; g = (1 - tau*lh/2)/(1 + tau*lh/2)
    cm = Vh.T @ (Z1.T @ (mats["G10"] @ yk)); cp = Vh.T @ (Z1.T @ (mats["M1"] @ y1)); q = cp - g*cm
    ny = float(np.sqrt(max(y1 @ mats["M1"] @ y1, 0.0))); thr = SFLOOR*ny; use = (np.abs(cm) >= thr) & (np.abs(cp) >= thr)
    return dict(lam_hard=lh.tolist(), lam_soft=lam[:5].tolist(), lam_max=float(lam[-1]), gap_5_6=float(lam[-5]/lam[-6]),
                n_zero=int((np.abs(lam) <= 1e-12*lam[-1]).sum()), g=g.tolist(), c_minus=cm.tolist(), c_plus=cp.tolist(), q=q.tolist(),
                q_over_gc=[float(abs(a)/abs(b)) if b != 0 else None for a, b in zip(q, g*cm)],
                n_counted=int(use.sum()), n_flip=int((np.sign(cm[use]) != np.sign(cp[use])).sum()), n_q_small=int((np.abs(q) < np.abs(g*cm))[use].sum()),
                c_soft=(Vs.T @ (Z1.T @ (mats["M1"] @ y1))).tolist(), ny=ny)

# ---------- main row ----------
def run():
    t0 = time.time(); c0 = make_c(NC, OFF, N); P = space(c0); tau = T/M_; U = UV.copy(); A0 = area_quad(c0); W0 = Wlen(c0)
    y = project_U(P, U); e0 = verr(P["S"], y, U); recs = []
    assert e0 <= 1e-13 or ETA > 0, f"initial value: ||P_K U - U||/|U| = {e0:.3e}"   # with noise: recorded only
    for k in range(M_):
        STEPK[0] = k + 1
        P1, y1, ym, inf, mats = step(P, y, tau, A0=A0); tk = (k + 1)*tau; c = P1["c"]
        if STIFFREC: inf["stiff"] = stiff_rec(P1, mats, y, y1, tau)
        recs.append(dict(k=k, t=tk, verr=verr(P1["S"], y1, U), trans=float(np.abs(c - shift(c0, tk*U)).max())/R0,
                         dA=abs(area_quad(c) - A0)/A0, dW=abs(Wlen(c) - W0)/W0, **inf))
        P, y = P1, y1
        print(json.dumps(dict(progress=k, secs=time.time() - t0)), file=sys.stderr, flush=True)
    return dict(eta=ETA, seed=ESEED, threads=os.environ.get("OPENBLAS_NUM_THREADS"), N=N, Nc=NC, r=RV, off=OFF, U=list(UV), m=M_, tau=tau, T=T, ngc=NGC, init_verr=e0, ext=1,
                tag="延長つき（(M3) は未判定）", secs=time.time() - t0, steps=recs)

if __name__ == "__main__":
    if "--u2u9" in sys.argv: print(json.dumps(tools_u2u9()), flush=True); sys.exit(0)
    if "--tools" in sys.argv: print(json.dumps(tools()), flush=True)
    else: print(json.dumps(run()), flush=True)
