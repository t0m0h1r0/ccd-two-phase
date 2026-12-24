"""#482 (A, E spec 7882142226 v1): 2-D best approximation in X_Lambda ∩ ker B on the slope-1/2 band (double precision).
Grid units: cell = 1 (h = 1); physical coordinate = grid / N. Bloch over T = (2,1) with kappa = 2 pi m / N (m = 1).
Basis per phase copies as in ro2.py (BandPQ); all matrices from point evaluations."""
import os, sys, math, json, time
import numpy as np, sympy as sp
ns = {}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "a14.py")).read().split("L = sp.Matrix")[0].replace("print(", "(lambda *a, **k: None)("), ns)
F = np.array([[float(sp.Rational(ns["F"][p, a])) for a in range(6)] for p in range(6)])
def S1(xi, d=0):
    """xi array -> (len, 6) values of phi~ offsets -2..3 (column a <-> offset a-2)."""
    xi = np.asarray(xi, float)
    P = np.stack([xi**p if p >= d else 0*xi for p in range(6)], -1)
    coef = np.array([math.prod(range(p - d + 1, p + 1)) if p >= d else 0 for p in range(6)], float)
    Pd = np.stack([(xi**(p - d) if p >= d else 0*xi) for p in range(6)], -1)*coef
    return Pd @ F
def T1(xi, d=0):
    s = S1(xi, d + 1)                    # offsets -2..3 in columns 0..5
    return np.stack([s[:, j + 2:].sum(1) for j in range(-1, 4)], -1)   # offsets -1..3
SOFF = np.arange(-2, 4); TOFF = np.arange(-1, 4)
def local_eval(x, y):
    """local point arrays -> dict of (P, nb) arrays: q, u, v, divu, divv and offsets lists."""
    Sx, Tx, Sy, Ty = S1(x), T1(x), S1(y), T1(y); Sx1, Ty1, Tx1, Sy1 = S1(x, 1), T1(y, 1), T1(x, 1), S1(y, 1)
    Tx1 = T1(x, 1)
    q = np.einsum("pa,pb->pab", Tx, Ty).reshape(len(x), -1)
    qx = np.einsum("pa,pb->pab", Tx1, Ty).reshape(len(x), -1); qy = np.einsum("pa,pb->pab", Tx, Ty1).reshape(len(x), -1)
    u = np.einsum("pa,pb->pab", Sx, Ty).reshape(len(x), -1); du = np.einsum("pa,pb->pab", Sx1, Ty).reshape(len(x), -1)
    v = np.einsum("pa,pb->pab", Tx, Sy).reshape(len(x), -1); dv = np.einsum("pa,pb->pab", Tx, Sy1).reshape(len(x), -1)
    return dict(q=q, qx=qx, qy=qy, u=u, du=du, v=v, dv=dv)
OFF_Q = [(a, b) for a in TOFF for b in TOFF]; OFF_U = [(a, b) for a in SOFF for b in TOFF]; OFF_V = [(a, b) for a in TOFF for b in SOFF]
def gl(n):
    x, w = np.polynomial.legendre.leggauss(n); return (x + 1)/2, w/2
def tri_pts(P0, P1, P2, n):
    g, w = gl(n); U, V = np.meshgrid(g, g, indexing="ij"); WU, WV = np.meshgrid(w, w, indexing="ij")
    det = abs((P1[0] - P0[0])*(P2[1] - P1[1]) - (P1[1] - P0[1])*(P2[0] - P1[0]))
    x = P0[0] + U*((P1[0] - P0[0]) + V*(P2[0] - P1[0])); y = P0[1] + U*((P1[1] - P0[1]) + V*(P2[1] - P1[1]))
    return x.ravel(), y.ravel(), (WU*WV*U*det).ravel()
def clip(poly, s, g, above):
    out = []; f = (lambda P: (P[1] - s*P[0] - g)) if above else (lambda P: -(P[1] - s*P[0] - g))
    for i in range(len(poly)):
        P, Q = poly[i], poly[(i + 1) % len(poly)]; fp, fq = f(P), f(Q)
        if fp >= 0: out.append(P)
        if (fp > 0 and fq < 0) or (fp < 0 and fq > 0):
            t = fp/(fp - fq); out.append((P[0] + t*(Q[0] - P[0]), P[1] + t*(Q[1] - P[1])))
    return out
class Geo:
    """slope p/q = 1/2 band. c1, c2 in grid units of d = y - x/2 (period Lp = N/2). between = phase between c1 and c2."""
    def __init__(self, N, c1, c2, between="H", nq=12, p=1, q=2, extra=()):
        self.N, self.p, self.q = N, p, q; self.s = p/q; self.Lp = (p*N//q) % N or N
        self.c = [c1, c2] if c1 is not None else []; self.between = between; self.nq = nq
        self.pieces = []                 # (cx, cy, phase, xloc, yloc, w)
        g, w = gl(nq); X, Y = np.meshgrid(g, g, indexing="ij"); WX, WY = np.meshgrid(w, w, indexing="ij")
        sq = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]
        for cx in range(q):
            for cy in range(self.Lp):
                dlo = cy - self.s*(cx + 1); dhi = cy + 1 - self.s*cx; cuts = []
                for ci in list(self.c) + list(extra):
                    for sh in (-2, -1, 0, 1, 2):
                        cc = ci + sh*self.Lp
                        if dlo < cc < dhi and all(abs(cc - z) > 1e-12 for z in cuts): cuts.append(cc)
                if not cuts:
                    self.pieces.append((cx, cy, self.phase_d((dlo + dhi)/2), X.ravel(), Y.ravel(), (WX*WY).ravel())); continue
                polys = [sq]
                for cc in sorted(cuts):
                    gg = cc + self.s*cx - cy; new = []
                    for poly in polys:
                        for above in (True, False):
                            pp = clip(poly, self.s, gg, above)
                            if len(pp) >= 3 and abs(sum(pp[i][0]*pp[(i+1) % len(pp)][1] - pp[(i+1) % len(pp)][0]*pp[i][1] for i in range(len(pp)))) > 1e-14: new.append(pp)
                    polys = new
                for poly in polys:
                    xs, ys, ws = [], [], []
                    for i in range(1, len(poly) - 1):
                        a, b, c_ = tri_pts(poly[0], poly[i], poly[i + 1], nq); xs.append(a); ys.append(b); ws.append(c_)
                    cxm = sum(P_[0] for P_ in poly)/len(poly); cym = sum(P_[1] for P_ in poly)/len(poly)
                    ph = self.phase_d((cy + cym) - self.s*(cx + cxm))
                    self.pieces.append((cx, cy, ph, np.concatenate(xs), np.concatenate(ys), np.concatenate(ws)))
        self.build_keys()
    def phase_d(self, d):
        if not self.c: return "L"
        c1, c2 = self.c; t = (d - c1) % self.Lp
        return self.between if 0 < t < (c2 - c1) else ("H" if self.between == "L" else "L")
    def key(self, a, b):
        p, q, N, Lp = self.p, self.q, self.N, self.Lp
        ar = a % q; n0 = (a - ar)//q; br = b - p*n0; k = br // Lp
        return (ar, br - k*Lp), n0 + (N//q)*k
    def build_keys(self):
        idx = {"q": {}, "w": {}}
        for (cx, cy, ph, *_ ) in self.pieces:
            for (a, b) in OFF_Q: idx["q"].setdefault((self.key(cx + a, cy + b)[0], ph), None)
            for f, offs in (("u", OFF_U), ("v", OFF_V)):
                for (a, b) in offs: idx["w"].setdefault((f, self.key(cx + a, cy + b)[0], ph), None)
        self.qk = sorted(idx["q"], key=lambda z: (z[1], z[0])); self.wk = sorted(idx["w"], key=lambda z: (z[2], z[0], z[1]))
        self.qi = {k: i for i, k in enumerate(self.qk)}; self.wi = {k: i for i, k in enumerate(self.wk)}
    def local_maps(self, cx, cy, ph, kap):
        qcols, qph = [], []
        for (a, b) in OFF_Q: K, n = self.key(cx + a, cy + b); qcols.append(self.qi[(K, ph)]); qph.append(np.exp(1j*kap*n))
        ucols, uph = [], []
        for (a, b) in OFF_U: K, n = self.key(cx + a, cy + b); ucols.append(self.wi[("u", K, ph)]); uph.append(np.exp(1j*kap*n))
        vcols, vph = [], []
        for (a, b) in OFF_V: K, n = self.key(cx + a, cy + b); vcols.append(self.wi[("v", K, ph)]); vph.append(np.exp(1j*kap*n))
        return np.array(qcols), np.array(qph), np.array(ucols), np.array(uph), np.array(vcols), np.array(vph)
def assemble(geo, kap, r):
    """M (rho-weighted mass), B (per-phase q div w), G (1/rho q q) in the Bloch basis."""
    nq, nw = len(geo.qk), len(geo.wk); M = np.zeros((nw, nw), complex); B = np.zeros((nq, nw), complex); G = np.zeros((nq, nq), complex)
    for (cx, cy, ph, x, y, w) in geo.pieces:
        rho = r if ph == "H" else 1.0; ev = local_eval(x, y); qc, qp, uc, up, vc, vp = geo.local_maps(cx, cy, ph, kap)
        Q = ev["q"]*qp; U = ev["u"]*up; V = ev["v"]*vp; DU = ev["du"]*up; DV = ev["dv"]*vp
        Mu = (U.conj().T*(rho*w)) @ U; Mv = (V.conj().T*(rho*w)) @ V
        np.add.at(M, (uc[:, None], uc[None, :]), Mu); np.add.at(M, (vc[:, None], vc[None, :]), Mv)
        Bu = (Q.conj().T*w) @ DU; Bv = (Q.conj().T*w) @ DV
        np.add.at(B, (qc[:, None], uc[None, :]), Bu); np.add.at(B, (qc[:, None], vc[None, :]), Bv)
        np.add.at(G, (qc[:, None], qc[None, :]), (Q.conj().T*(w/rho)) @ Q)
    return M, B, G
def line_rows(geo, lam, kap, shift=(0.5, 0.0), nq=12):
    """constraint rows (Lambda) over the w keys; M2 multipliers phi~(s - m - delta), s = x + y; M1 phi~(x - m)."""
    p, q, s = geo.p, geo.q, geo.s; nw = len(geo.wk); rows = {}
    nrm = {"n": (-p, q), "t": (q, p)}
    for ci in geo.c:
        c = ci; brk = set([0.0, float(q)]) | set(float(j) for j in range(0, q + 1))
        for j in range(int(math.floor(c)) - 3, int(math.ceil(c + s*q)) + 4): brk.add((j - c)/s)
        if lam == "M2":
            for dl in set(shift):
                for j in range(int(math.floor(c)) - 4, int(math.ceil(c + (1 + s)*q)) + 5): brk.add((j + dl - c)/(1 + s))
        brk = sorted(b for b in brk if 0 <= b <= q)
        g, wg = gl(nq)
        for lo, hi in zip(brk[:-1], brk[1:]):
            if hi - lo < 1e-13: continue
            for gx, ww in zip(g, wg):
                x = lo + (hi - lo)*gx; W = ww*(hi - lo); y = s*x + c; cx, cy = int(math.floor(x)), int(math.floor(y))
                ev = local_eval(np.array([x - cx]), np.array([y - cy]))
                mult = {}
                for ci_, cn in enumerate(("n", "t")):
                    ml = []
                    if lam == "M2":
                        sv = x + y - shift[ci_]; sc = int(math.floor(sv)); vals = S1(np.array([sv - sc]))[0]
                        for a in range(6):
                            m = sc + a - 2; P = m % (p + q); ml.append((("M2", P), vals[a]*np.exp(-1j*kap*((m - P)//(p + q)))))
                    else:
                        vals = S1(np.array([x - cx]))[0]
                        for a in range(6):
                            m = cx + a - 2; P = m % q; ml.append((("M1", P), vals[a]*np.exp(-1j*kap*((m - P)//q))))
                    mult[cn] = ml
                for f, offs, vals in (("u", OFF_U, ev["u"][0]), ("v", OFF_V, ev["v"][0])):
                    for (a, b), val in zip(offs, vals):
                        K, nb = geo.key(cx + a, cy + b); fac = np.exp(1j*kap*nb)*W*val
                        for ph, sg in (("L", 1), ("H", -1)):
                            i = geo.wi.get((f, K, ph))
                            if i is None: continue
                            for cn in ("n", "t"):
                                cf = nrm[cn][0] if f == "u" else nrm[cn][1]
                                for tag, mf in mult[cn]:
                                    key = (ci,) + tag + (cn,); r_ = rows.setdefault(key, np.zeros(nw, complex)); r_[i] += sg*cf*fac*mf
    line_rows.last_keys = sorted(rows, key=str)
    return np.array([rows[k] for k in sorted(rows, key=str)]) if rows else np.zeros((0, nw), complex)
def nullspace(A, rtol=None):
    if A.shape[0] == 0: return np.eye(A.shape[1], dtype=complex), 0, (None, None)
    U, S, Vh = np.linalg.svd(A, full_matrices=True); rtol = rtol or 1e-11
    rank = int((S > rtol*S[0]).sum())
    return Vh[rank:].conj().T, rank, (S[rank - 1]/S[0], (S[rank]/S[0]) if rank < len(S) else 0.0)
# ---------------- exact field (E spec section 1) ----------------
SQ5 = math.sqrt(5.0); KPH = 2*math.pi/SQ5; WB = 0.15
def chi(z):
    out = np.zeros_like(z); m = np.abs(z) < WB; t = (z[m]/WB)**2; out[m] = np.exp(1 - 1/(1 - t)); return out
def chi_d(z):
    out = np.zeros_like(z); m = np.abs(z) < WB; zz = z[m]; t = (zz/WB)**2; e = np.exp(1 - 1/(1 - t))
    out[m] = e*(-1/(1 - t)**2)*(2*zz/WB**2); return out
def gfun(xi, j, smooth=False):
    """g(xi) and g'(xi): j-kink profile xi_+^(j+1)/(j+1)! chi, or smooth chi (T2/T3), or j=0."""
    if smooth: return chi(xi), chi_d(xi)
    xp = np.maximum(xi, 0.0); f = math.factorial(j + 1)
    g = xp**(j + 1)/f*chi(xi); gp = (xp**j/math.factorial(j))*chi(xi) + xp**(j + 1)/f*chi_d(xi)
    return g, gp
def field(geo, X, Y, j, side, smooth=False, c1phys=None):
    """u, v at grid coordinates (X, Y) [unreduced]; physical = grid/N. Returns complex arrays."""
    N = geo.N; x = X/N; y = Y/N; d = y - x/2; c1 = c1phys
    jj = np.round((d - c1)/0.5); dd = d - c1 - jj*0.5
    xi = 2*dd/SQ5; sstar = (2*x + y)/SQ5 + 2*jj/SQ5
    sgn = 1.0 if side == "H" else -1.0
    g, gp = gfun(sgn*xi, j, smooth); gp = sgn*gp
    A = np.exp(1j*KPH*sstar); Ap = 1j*KPH*A
    # psi = A(s*) g(xi); s_x = 2/sqrt5, s_y = 1/sqrt5, xi_x = -1/sqrt5, xi_y = 2/sqrt5
    psix = Ap*(2/SQ5)*g + A*gp*(-1/SQ5); psiy = Ap*(1/SQ5)*g + A*gp*(2/SQ5)
    return psiy, -psix
