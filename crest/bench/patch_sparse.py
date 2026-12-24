"""Put the sparse Cholesky + Schur solve into the unchanged tool. Import BEFORE r3t / r3r_d (two expressions of r3r_d.step are replaced when it is loaded). DIAG=full keeps every dense diagnostic of the tool (kernel basis, singular values, condition number, seam) at every step; DIAG=light leaves them out (nan);
DIAG=some takes them at the start and at the steps M/4, M/2, M, and at any step whose pivot or Schur ratio comes within a factor 100 of the stop lines (#729 8018431890). In every mode each step records inf["watch"] = [(pivot ratio, Schur ratio), ...] and |q|; inf["dense_diag"] tells whether the dense ones were taken."""
import os, sys, types, numpy as np, scipy.linalg as sl, scipy.sparse as sps
from crest_proto import saddle
from crest_proto.saddle import Saddle
A = next(p for p in sys.path if os.path.exists(p + "/r3r_d.py")); MODE = os.environ.get("DIAG", "full"); assert MODE in ("full", "light", "some"), MODE; LOG = []; NOW = dict(want=MODE != "light"); NEAR = 100.0      # the space made before the first step counts as the start
src = open(A + "/r3r_d.py").read()
for a, b in (("resp = Zm @ np.linalg.solve(Gm, (Km @ Zm).T)", "resp = Gm.apply(Km.T)"), ("ev = sl.eigh(H1, own, eigvals_only=True)", "ev = SEAM(H1, own)")): assert src.count(a) == 1, a; src = src.replace(a, b)
den = lambda A: A.toarray() if sps.issparse(A) else A
class Half:
    def __init__(s, Z, G=None): s.Z, s.G = Z, G
    def __matmul__(s, o): return Half(s.Z, o) if s.G is None else System(s.Z, s.G)
class Basis:
    """stands for the kernel basis Z; the dense one is built only for the diagnostics"""
    __array_ufunc__ = None
    def __init__(s, S, E, info): s.S, s.C, s.info, s.D = S, R.rows_for_kernel(S.C, S.cv.Nc), info, None; s.E0 = E; keep = np.ones(E.shape[1], bool); E = sps.csc_matrix(E); m = np.asarray(E.multiply(sps.csr_matrix(S.M) @ E).sum(0)).ravel(); ids = [[v for k, v in S.ext_rows[ph][0].items() if k[0] != "const"] for ph in "LH"]; keep[[i[int(np.argmax(m[i]))] for i in ids]] = False; s.E = E[:, np.nonzero(keep)[0]].tocsr(); s.Cs = sps.csr_matrix(s.C)
    T = property(lambda s: Half(s))
    def dense(s):
        """the tool's own kernel basis and its numbers, made when asked for"""
        if s.D is None:
            S = s.S; M, C = S.M, S.C; S.M = den(M)
            try: s.D, k = k0(S, den(s.E0))
            finally: S.M, S.C = M, C; S.__dict__.pop("Z", None)
            s.info.update(k)
        return s.D
class System(Saddle):
    def __init__(s, Z, G):
        s.G = G; s.Z = Z; super().__init__(G, Z.E, Z.C); LOG.append((s.pivot, s.schur))
        if MODE == "some" and not (s.pivot >= NEAR*saddle.PIVOT and s.schur >= NEAR*saddle.SCHUR): NOW["want"] = True; Z.dense()
def seam(H, own):
    if not NOW["want"]: return [np.nan, np.nan]
    Z = H.Z.dense(); return sl.eigh(Z.T @ den(H.G) @ Z, Z.T @ den(own.G) @ Z, eigvals_only=True)
import r3fast; r3fast.install(); import r2space as R
k0 = R.kernel_ext
def kernel_ext(S, E):
    S.C = S.constraint_rows(); n = float("nan"); k = dict(form="sparse", rows=len(S.C) - 1, smin_rel=n, condMz=n, sat=n, max_coef=n); Z = Basis(S, E, k)
    if NOW["want"]: Z.dense()
    return Z, k
R.kernel_ext = kernel_ext
m = types.ModuleType("r3r_d"); m.__file__ = A + "/r3r_d.py"; sys.modules["r3r_d"] = m; m.SEAM = seam; exec(compile(src, m.__file__, "exec"), m.__dict__)
def install():
    """after r3t is imported: replace its (wrapped) solve"""
    import r3t, r3g as G, r3o2 as D
    def solve(Gm, Z, res, y, n=4):
        y1, h = Gm.solve(res, Z.Cs, y, n); S = Z.S
        if not hasattr(S, "_rho"): w = np.where(np.arange(S.ndof) >= S.off["H"], G.rho["H"], G.rho["L"]); S._rho = Saddle(w[:, None]*S.M, Z.E, Z.C)
        r3t.REC.append(S._rho.dual(res(y1))); D.RESID.append(float("nan")); return y1, h
    G.solve = solve
    T3 = D.T3; step0 = T3.step
    def step(P0, y0, A0, tn):
        k = int(round(tn/D.TAU)) + 1; NOW["want"] = MODE == "full" or (MODE == "some" and k in (1, D.M//4, D.M//2, D.M)); n = len(LOG); P1, y1, inf = step0(P0, y0, A0, tn); inf.update(watch=LOG[n:], dense_diag=bool(NOW["want"])); return P1, y1, inf
    T3.step = step
