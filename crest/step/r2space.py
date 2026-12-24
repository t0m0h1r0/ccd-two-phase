"""R2 body: two-phase velocity space cut by the closed spline curve (periodic unit box, grid N, h = 1/N).
Velocity per phase = curl of a CCD tensor stream function Psi = sum psi_AB phi~(x/h - A) phi~(y/h - B) + constant (Ux, Uy) per phase
(the R1 curl kernel span written directly; pointwise divergence free). Interface rows: M2 multipliers phi~(sigma - m - delta),
delta = 1/2 on the normal rows and 0 on the tangent rows, (v_L - v_H) . (N or X'), N = (y', -x'). All double precision except
where noted. Curve: CCW, inside = phase L."""
import sys, os, math, numpy as np
# B 7923742689 (あ), D 7923725687: the 2Nc interface rows have design rank 2Nc-1 (sum of the Nc normal rows = flux of u_L-u_H
# through the closed curve = 0 for every column). Drop the last normal row (index Nc-1) before the kernel QR. R2DROPN=0 = old 2Nc-row form.
DROPN = os.environ.get("R2DROPN", "1") == "1"
def rows_for_kernel(C, Nc):
    return np.delete(C, Nc - 1, axis=0) if DROPN else C
pass; pass
from ba import S1, F as FMAT
from curve import evalz, area_quad
from cut import seg_poly, crossings, _roots_monotone
from t4 import pphi, Op
GQ = {}
def gauss(n):
    if n not in GQ:
        g, w = np.polynomial.legendre.leggauss(n); GQ[n] = ((g + 1)/2, w/2)
    return GQ[n]

class Curve:
    def __init__(s, c, N):
        s.c = c; s.N = N; s.Nc = len(c)
        s.polys = [seg_poly(c, j) for j in range(s.Nc)]
        s.mono = []                                   # monotone pieces of x(sigma): (j, a, b, xa, xb)
        for j, p in enumerate(s.polys):
            dr = np.roots(np.polyder(p.real[::-1])); ex = sorted(r.real for r in dr if abs(r.imag) < 1e-7 and 0 < r.real < 1)
            pts = [0.0] + ex + [1.0]
            for a, b in zip(pts[:-1], pts[1:]):
                xa, xb = np.polyval(p.real[::-1], a), np.polyval(p.real[::-1], b); s.mono.append((j, a, b, xa, xb))
        s.mono = s._share(s.mono, "real")
        s.xext = [m[3] for m in s.mono]               # x at piece ends (knots and x-extrema)
        s.monoy = []; s.vt = []                       # monotone pieces of y(sigma); vertical tangents (x' = 0 inside a segment)
        for j, p in enumerate(s.polys):
            dr = np.roots(np.polyder(p.imag[::-1])); ex = sorted(r.real for r in dr if abs(r.imag) < 1e-7 and 0 < r.real < 1)
            pts = [0.0] + ex + [1.0]
            for a, b in zip(pts[:-1], pts[1:]):
                s.monoy.append((j, a, b, np.polyval(p.imag[::-1], a), np.polyval(p.imag[::-1], b)))
        for j, a, b, xa, xb in s.mono:
            if a > 0.0: s.vt.append(complex(np.polyval(s.polys[j].real[::-1], a), np.polyval(s.polys[j].imag[::-1], a)))
        for j in range(s.Nc):                         # vertical tangents at knots: x' changes sign across sigma = j
            pm, pp = s.polys[(j - 1) % s.Nc], s.polys[j]
            dm = np.polyval(np.polyder(pm.real[::-1]), 1.0); dp = np.polyval(np.polyder(pp.real[::-1]), 0.0)
            dm2 = np.polyval(np.polyder(pm.real[::-1]), 0.99); dp2 = np.polyval(np.polyder(pp.real[::-1]), 0.01)
            if dm2*dp2 < 0: s.vt.append(complex(pp.real[0], pp.imag[0]))
        s.monoy = s._share(s.monoy, "imag")
        s.yext = [m[3] for m in s.monoy]
    def _share(s, mono, comp):
        """end values at b = 1 replaced by the next segment's value at 0 (one shared knot value: half-open counting is exact)."""
        out = []
        for j, a, b, va, vb in mono:
            if b == 1.0: vb = getattr(s.polys[(j + 1) % s.Nc], comp)[0]
            if a == 0.0: va = getattr(s.polys[j], comp)[0]
            out.append((j, a, b, va, vb))
        return out
    def cross(s, along, v0):
        """along = 'y': all y where the curve meets x = v0; along = 'x': all x where it meets y = v0 (sorted)."""
        mono, fc, oc = (s.mono, "real", "imag") if along == "y" else (s.monoy, "imag", "real"); out = []
        for (j, a, b, va, vb), (_, _, _, pa, _) in zip(mono, mono[-1:] + mono[:-1]):
            lo, hi = min(va, vb), max(va, vb)
            # half-open per piece: the start value counts, the end value does not (shared knot values; v4 double-counted knots)
            if v0 == va and va != vb:
                if (pa - v0)*(vb - v0) > 0: continue                 # a knot or extremum exactly on the line where the curve only touches it: no crossing (it was counted once and flipped the parity of a whole column)
                out.append(np.polyval(getattr(s.polys[j], oc)[::-1], a))
            elif lo < v0 < hi:
                q = getattr(s.polys[j], fc); sg = _roots_monotone(q, a, b, v0); out.append(np.polyval(getattr(s.polys[j], oc)[::-1], sg))
        return np.sort(np.array(out))
    def ycross(s, x0): return s.cross("y", x0)
    def ycross_in(s, xa, xb):
        """crossings of a vertical line inside (xa, xb), used for the parity of uncut cells: any x of the strip will do, so one is taken away from the knots and x-extrema (a line touching the curve at a knot flipped a whole column)."""
        e = np.array(s.xext); t = np.array([.5, .4142, .5858, .3178, .6822, .2361, .7639]); d = [np.abs(e - (xa + (xb - xa)*q)).min() for q in t]; ok = [q for q, k in zip(t, d) if k > 1e-3*(xb - xa)]; return s.ycross(xa + (xb - xa)*(ok[0] if ok else t[int(np.argmax(d))]))

def cell_points(cv, ng, ns=6, nc=55, ngc=16):
    """quadrature points per phase: dict ph -> (x, y, w) arrays, plus the set of cut cells. Uncut cells: Gauss ng x ng, phase by parity.
    Cut cells: lines across the cell (vertical, or horizontal in cells holding a vertical tangent), split at the curve crossings,
    Gauss ng on both levels; positive weights. (v1 vertical everywhere: Q1 8.3e-10 from the sqrt behaviour at vertical tangents.
    v2 Green form with signed weights: exact, but cancellation made tiny mass diagonals negative; dropped.) ns, nc unused."""
    N = cv.N; h = 1.0/N; gx, wx = gauss(ng)
    sc = crossings(cv.c, N); zc = evalz(cv.c, sc % cv.Nc)
    # cut cells: cells containing a piece of the curve
    from cut import curve_pieces
    pcs = curve_pieces(cv.c, N); cut = sorted({p[0] for p in pcs})
    cutset = set(cut)
    # x breakpoints per cell column: curve x at all crossings and x-extrema/knots
    xb_all = np.concatenate([zc.real, np.array(cv.xext)])
    P = {"L": [], "H": []}
    # uncut cells: phase from the centre by parity
    ii, kk = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    XX, YY = np.broadcast_arrays((ii[..., None, None] + gx[:, None])*h, (kk[..., None, None] + gx[None, :])*h)
    W2 = (wx[:, None]*wx[None, :])*h*h
    colcross = {}
    for i in range(N):
        for k in range(N):
            if (i, k) in cutset: continue
            xc, yc = (i + 0.5)*h, (k + 0.5)*h
            if i not in colcross: colcross[i] = cv.ycross_in(i*h, (i + 1)*h)
            ph = "L" if (colcross[i] < yc).sum() % 2 == 1 else "H"
            P[ph].append((XX[i, k].ravel(), YY[i, k].ravel(), np.broadcast_to(W2, XX[i, k].shape).ravel()))
    # cut cells, positive weights. Default: vertical lines (outer x, inner y). Cells holding a vertical tangent of the curve
    # (x' = 0): horizontal lines (outer y, inner x), so the crossing function is smooth on every outer interval.
    # direction per cut cell from the curve inside it: horizontal lines if min |x'| < min |y'| on its pieces (the crossing
    # function is then x(y) with bounded slope); v3 used only cells holding a vertical tangent and missed the cells just below it.
    from cut import curve_pieces as _cp2
    mins = {}
    for cell, a, b in _cp2(cv.c, N):
        sg = (a + (b - a)*np.linspace(0, 1, 21)) % cv.Nc; zp = evalz(cv.c, sg, 1)
        m0 = mins.get(cell, (np.inf, np.inf)); mins[cell] = (min(m0[0], np.abs(zp.real).min()), min(m0[1], np.abs(zp.imag).min()))
    vtc = {cell for cell, (mx, my) in mins.items() if mx < my}
    yb_all = np.concatenate([zc.imag, np.array(cv.yext)])
    for (i, k) in cut:
        x0, x1, y0, y1 = i*h, (i + 1)*h, k*h, (k + 1)*h
        horiz = (i, k) in vtc
        (o0, o1, i0, i1, ball, along) = (y0, y1, x0, x1, yb_all, "x") if horiz else (x0, x1, y0, y1, xb_all, "y")
        br = sorted(set([o0, o1] + [v for v in ball if o0 < v < o1]))
        gcx, wcx = gauss(ngc)                         # cut cells: Gauss ngc on both levels (7910042020; 8 was short near +-45 deg)
        for a, b in zip(br[:-1], br[1:]):
            if b - a < 1e-16: continue
            for g, w in zip(gcx, wcx):
                o = a + (b - a)*g; wo = (b - a)*w; cs = cv.cross(along, o)
                below = (cs <= i0).sum(); inner = cs[(cs > i0) & (cs < i1)]
                ib = np.concatenate([[i0], inner, [i1]])
                for t, (ia, ib_) in enumerate(zip(ib[:-1], ib[1:])):
                    ph = "L" if (below + t) % 2 == 1 else "H"
                    if ib_ - ia <= 0: continue
                    inn = ia + (ib_ - ia)*gcx; wt = wo*(ib_ - ia)*wcx
                    if horiz: P[ph].append((inn, np.full(ngc, o), wt))
                    else: P[ph].append((np.full(ngc, o), inn, wt))
    out = {}
    for ph in P:
        x = np.concatenate([p[0] for p in P[ph]]); y = np.concatenate([p[1] for p in P[ph]]); w = np.concatenate([p[2] for p in P[ph]])
        out[ph] = (x, y, w)
    return out, cut

def local(x, y, N, d):
    """for points (x, y): cell (i, k), local values phi~^(dx)(X - A) for the 6 nodes A = i + a - 2 (a = 0..5), dx in 0..d."""
    X, Y = x*N, y*N; i = np.floor(X).astype(int); k = np.floor(Y).astype(int); xi, et = X - i, Y - k
    Sx = [S1(xi, e)*N**e for e in range(d + 1)]; Sy = [S1(et, e)*N**e for e in range(d + 1)]
    return i, k, Sx, Sy

class Space:
    PAD = 0                                              # 1: also carry the nodes of the neighbouring cells (all tied by build_ext: the space is unchanged; points carried slightly over the curve get the extended field)
    def __init__(s, c, N, mu, ng=8, nq_curve=28, ns=6, nc=55, ngc=16):
        s.N = N; s.c = c; s.cv = Curve(c, N); s.mu = mu
        s.pts, s.cut = cell_points(s.cv, ng, ns, nc, ngc)
        # active stream-function nodes per phase: nodes whose support meets a point of the phase
        s.nodes = {}; s.off = {}; n0 = 0
        for ph in ("L", "H"):
            x, y, w = s.pts[ph]; i, k, _, _ = local(x, y, N, 0)
            cells = np.unique(np.stack([i, k], 1), axis=0); act = set()
            if s.PAD: cells = np.unique(np.concatenate([(cells + np.array([p, q])) % N for p in (-1, 0, 1) for q in (-1, 0, 1)]), axis=0)
            for (ci, ck) in cells:
                for a in range(6):
                    for b in range(6): act.add(((ci + a - 2) % N, (ck + b - 2) % N))
            act = sorted(act); s.nodes[ph] = {nd: j for j, nd in enumerate(act)}
            lut = -np.ones((N, N), int)
            for nd, j in s.nodes[ph].items(): lut[nd] = j
            s.lut = getattr(s, "lut", {}); s.lut[ph] = lut
            s.off[ph] = n0; n0 += len(act) + (2 if ph == "H" else 0)   # + (Ux, Uy) in H only (periodic); in L a linear Psi gives them
        s.ndof = n0
        s.M = np.zeros((n0, n0)); s.A = np.zeros((n0, n0))
        for ph in ("L", "H"):
            x, y, w = s.pts[ph]; mu_ = mu[ph]
            u, v, ux, uy, vx, vy, cols = s.evalv(ph, x, y, grads=True)
            # mass: int u u' + v v' ; viscous: int mu 2 D:D = mu (2 ux ux' + 2 vy vy' + (uy + vx)(uy' + vx'))
            s._acc(s.M, cols, [(u, u, w), (v, v, w)])
            s._acc(s.A, cols, [(ux, ux, 2*mu_*w), (vy, vy, 2*mu_*w), (uy + vx, uy + vx, mu_*w)])
        s.nq_curve = nq_curve; s._curve_quad()
    def evalv(s, ph, x, y, grads=False):
        """velocity basis at points: returns per point 36 psi columns + 2 constant columns (global indices)."""
        N = s.N; i, k, Sx, Sy = local(x, y, N, 2 if grads else 1); nd = s.nodes[ph]; o = s.off[ph]
        cols = np.empty((len(x), 38), int)
        lut = s.lut[ph]
        for a in range(6):
            for b in range(6):
                j = lut[(i + a - 2) % N, (k + b - 2) % N]; assert (j >= 0).all(); cols[:, 6*a + b] = o + j
        cols[:, 36] = o + len(nd); cols[:, 37] = o + len(nd) + 1
        if ph == "L": cols[:, 36:] = 0                    # no constant columns in L: their values are zeroed below
        def T(P, Q): return (P[:, :, None]*Q[:, None, :]).reshape(len(x), 36)
        z2 = np.zeros((len(x), 2))
        e1 = 1.0 if ph == "H" else 0.0
        u = np.concatenate([T(Sx[0], Sy[1]), np.c_[e1*np.ones(len(x)), np.zeros(len(x))]], 1)
        v = np.concatenate([-T(Sx[1], Sy[0]), np.c_[np.zeros(len(x)), e1*np.ones(len(x))]], 1)
        if not grads: return u, v, cols
        ux = np.concatenate([T(Sx[1], Sy[1]), z2], 1); uy = np.concatenate([T(Sx[0], Sy[2]), z2], 1)
        vx = np.concatenate([-T(Sx[2], Sy[0]), z2], 1); vy = np.concatenate([-T(Sx[1], Sy[1]), z2], 1)
        return u, v, ux, uy, vx, vy, cols
    def _acc(s, Mat, cols, terms):
        for P, Q, w in terms:
            for a in range(0, len(w), 4000):
                sl = slice(a, a + 4000); loc = np.einsum("pi,pj,p->pij", P[sl], Q[sl], w[sl])
                np.add.at(Mat, (cols[sl, :, None], cols[sl, None, :]), loc)
    def _curve_quad(s):
        """sigma nodes on [0, Nc): split at knots, half knots and grid crossings; Gauss nq_curve per piece."""
        cv = s.cv; Nc = cv.Nc
        br = np.unique(np.concatenate([np.arange(2*Nc)/2.0, crossings(s.c, s.N) % Nc, np.asarray(getattr(s, "extra_sig", ())) % Nc, [float(Nc)]]))
        g, w = gauss(s.nq_curve); sg, ws = [], []
        for a, b in zip(br[:-1], br[1:]):
            if b - a < 1e-15: continue
            sg.append(a + (b - a)*g); ws.append((b - a)*w)
        s.sig = np.concatenate(sg); s.wsig = np.concatenate(ws)
        z = evalz(s.c, s.sig); zp = evalz(s.c, s.sig, 1)
        s.Xc = np.c_[z.real, z.imag]; s.Xp = np.c_[zp.real, zp.imag]; s.Nv = np.c_[s.Xp[:, 1], -s.Xp[:, 0]]
        # the cell of each curve node: take the midpoint rule cell (node strictly inside a piece)
        s.cvel = {ph: s.evalv(ph, s.Xc[:, 0], s.Xc[:, 1]) for ph in ("L", "H")}
    def curve_vel_matrix(s, ph, comp):
        """(n_sigma x ndof) matrix of v_ph . comp at the curve nodes (comp: 'N' or 'T' (X'))."""
        u, v, cols = s.cvel[ph]; D = s.Nv if comp == "N" else s.Xp
        Mx = np.zeros((len(s.sig), s.ndof)); vals = u*D[:, :1] + v*D[:, 1:]
        np.add.at(Mx, (np.arange(len(s.sig))[:, None], cols), vals); return Mx
    def constraint_rows(s, delta=(0.5, 0.0)):
        Nc = s.cv.Nc; rows = []
        for comp, dl in (("N", delta[0]), ("T", delta[1])):
            J = s.curve_vel_matrix("L", comp) - s.curve_vel_matrix("H", comp)
            Phi = np.stack([pphi(s.sig - m - dl, Nc) for m in range(Nc)], 0)*s.wsig[None, :]
            rows.append(Phi @ J)
        return np.vstack(rows)
    def kernel(s, form="k1"):
        """form 'k1' (B 7909076719, E 7909061204; used since): per phase drop the heaviest-mass psi column (gauge; R1 (K1) idea),
        complete QR of the Jacobi-scaled interface rows, Z = Dj Zc (not M-orthonormal: the step uses Z^T M Z). form 'chol': the
        first version (gauge rows + Cholesky, M-orthonormal), kept as the negative control (Q6 1.43e-12)."""
        if form == "k1":
            C = s.constraint_rows(); Ck = rows_for_kernel(C, s.cv.Nc); keep = np.ones(s.ndof, bool)
            for ph in ("L", "H"):
                o = s.off[ph]; n = len(s.nodes[ph]); keep[o + int(np.argmax(np.diag(s.M)[o:o + n]))] = False
            idx = np.nonzero(keep)[0]; Dj = 1/np.sqrt(np.diag(s.M)[idx])
            A_ = Ck[:, idx]*Dj[None, :]; A_ = A_/np.linalg.norm(A_, axis=1, keepdims=True)
            Q, _ = np.linalg.qr(A_.T, mode="complete"); sv = np.linalg.svd(A_, compute_uv=False)
            Z = np.zeros((s.ndof, A_.shape[1] - A_.shape[0])); Z[idx] = Dj[:, None]*Q[:, A_.shape[0]:]
            ev = np.linalg.eigvalsh(Z.T @ s.M @ Z); s.C = C; s.Z = Z
            return Z, dict(form="k1", dropn=DROPN, rows=int(A_.shape[0]), smin_rel=float(sv[-1]/sv[0]), condMz=float(ev[-1]/ev[0]),
                           sat=float(np.abs(C @ Z).max()/np.abs(C).max()), max_coef=float(np.abs(Z).max()))
        return s.kernel_chol()
    def kernel_chol(s):
        """Z: M-orthonormal basis of {constraint rows = 0} with the psi gauge (constant Psi per phase) removed."""
        C = s.constraint_rows(); g = np.zeros((2, s.ndof))
        for t, ph in enumerate(("L", "H")):
            o = s.off[ph]; g[t, o:o + len(s.nodes[ph])] = 1.0
        Dj = 1/np.sqrt(np.diag(s.M))                     # Jacobi scaling first (R1 'psiscaled' idea): x = Dj x~
        Aall = np.vstack([C*Dj[None, :], g/Dj[None, :]])   # gauge rows: the null direction in x~ is Dj^-1 g, so the row is g/Dj
        Aall = Aall/np.linalg.norm(Aall, axis=1, keepdims=True)
        Q, R = np.linalg.qr(Aall.T, mode="complete"); sv = np.linalg.svd(Aall, compute_uv=False)
        rank = Aall.shape[0]; Z0 = Q[:, rank:]
        Mz = Z0.T @ (Dj[:, None]*s.M*Dj[None, :]) @ Z0; Lc = np.linalg.cholesky(Mz); Z = Dj[:, None]*np.linalg.solve(Lc, Z0.T).T
        s.C = C; s.Z = Z
        return Z, dict(rows=int(Aall.shape[0]), smin_rel=float(sv[-1]/sv[0]), condMz=float(np.linalg.cond(Mz)),
                       sat=float(np.abs(C @ Z).max()/np.abs(C).max()))

# ---- extension of outer nodes (D 7909485984 sections 1-2; B 7909507597: "延長つき（(M3) は未判定）") ----
from fractions import Fraction
LAM = {0: 1, 1: 63, 2: 321, 3: 1023, 4: 2561, 5: 5503}
def lagrange_int(t):
    """values L_k(t), k = 0..5, of the Lagrange basis on nodes 0..5 at integer t (exact Fractions -> ints)."""
    out = []
    for k in range(6):
        v = Fraction(1)
        for m in range(6):
            if m != k: v *= Fraction(t - m, k - m)
        assert v.denominator == 1; out.append(int(v))
    return out
def _dist(j, l):
    return 0 if l <= j <= l + 5 else (l - j if j < l else j - l - 5)
def build_ext(S, nmin=1):
    """E (ndof x nr, integer entries) with x = E x_r; inner nodes keep their column, outer nodes are tied to a 6x6 inner block.
    Classification: n_full(j, ph) = cells of the 6x6 support wholly in ph (uncut cells holding points of ph); inner iff >= nmin."""
    N = S.N; cut = set(S.cut); full = {}
    for ph in ("L", "H"):
        x, y, w = S.pts[ph]; i = np.floor(x*N).astype(int); k = np.floor(y*N).astype(int)
        full[ph] = {(a, b) for a, b in zip(i, k) if (a, b) not in cut}
    cols = []; rows = {}; info = {}
    for ph in ("L", "H"):
        nd = S.nodes[ph]; o = S.off[ph]
        nf = {j: sum(((j[0] + a) % N, (j[1] + b) % N) in full[ph] for a in range(-3, 3) for b in range(-3, 3)) for j in nd}
        inner = {j for j in nd if nf[j] >= nmin}; outer = [j for j in nd if nf[j] < nmin]
        cidx = {}
        for j in sorted(inner): cidx[j] = len(cols); cols.append(o + nd[j])
        if ph == "H":
            for t in range(2): cidx[("const", t)] = len(cols); cols.append(o + len(nd) + t)
        ties = {}; lam_max = 0; dmax = 0
        for j in outer:
            best = None
            pd = 2 if S.PAD else 0
            for lx in range(j[0] - 8 - pd, j[0] + 4 + pd):
                for ly in range(j[1] - 8 - pd, j[1] + 4 + pd):
                    dx, dy = _dist(j[0], lx), _dist(j[1], ly)
                    if dx > 3 + pd or dy > 3 + pd: continue
                    key = (LAM[dx]*LAM[dy], dx + dy, lx, ly)
                    if best is not None and key >= best[0]: continue
                    if all(((lx + a) % N, (ly + b) % N) in inner for a in range(6) for b in range(6)): best = (key, lx, ly)
            if best is None: raise RuntimeError(f"no inner block for outer node {j} in {ph}: outside the specification")
            (lk, dsum, _, _), lx, ly = best; lam_max = max(lam_max, lk)
            ex, ey = lagrange_int(j[0] - lx), lagrange_int(j[1] - ly)
            ties[j] = [(((lx + a) % N, (ly + b) % N), ex[a]*ey[b]) for a in range(6) for b in range(6)]
        info[ph] = dict(n_inner=len(inner), n_outer=len(outer), lam_max=lam_max)
        rows[ph] = (cidx, ties)
    E = np.zeros((S.ndof, len(cols)))
    for c_, r_ in enumerate(cols): E[r_, c_] = 1.0
    for ph in ("L", "H"):
        cidx, ties = rows[ph]; nd = S.nodes[ph]; o = S.off[ph]
        for j, tl in ties.items():
            for i_, e in tl: E[o + nd[j], cidx[i_]] += e
    S.E = E; S.ext_rows = rows; S.ext_info = info
    return E, info

def kernel_ext(S, E):
    """(K1) form on the extended columns: per phase drop the heaviest inner psi column, Jacobi-scaled complete QR of C E; Z = E Dj Zc."""
    C = S.constraint_rows(); Mr = E.T @ S.M @ E; nr = E.shape[1]; keep = np.ones(nr, bool)
    for ph in ("L", "H"):
        cidx, _ = S.ext_rows[ph]; ids = [v for k, v in cidx.items() if k[0] != "const"]
        keep[ids[int(np.argmax(np.diag(Mr)[ids]))]] = False
    idx = np.nonzero(keep)[0]; Dj = 1/np.sqrt(np.diag(Mr)[idx])
    A_ = (rows_for_kernel(C, S.cv.Nc) @ E)[:, idx]*Dj[None, :]; A_ = A_/np.linalg.norm(A_, axis=1, keepdims=True)
    Q, _ = np.linalg.qr(A_.T, mode="complete"); sv = np.linalg.svd(A_, compute_uv=False)
    Zr = np.zeros((nr, A_.shape[1] - A_.shape[0])); Zr[idx] = Dj[:, None]*Q[:, A_.shape[0]:]
    Z = E @ Zr; ev = np.linalg.eigvalsh(Z.T @ S.M @ Z); S.C = C; S.Z = Z
    return Z, dict(form="k1+ext", dropn=DROPN, rows=int(A_.shape[0]), smin_rel=float(sv[-1]/sv[0]), condMz=float(ev[-1]/ev[0]),
                   sat=float(np.abs(C @ Z).max()/np.abs(C).max()), max_coef=float(np.abs(Z).max()))
