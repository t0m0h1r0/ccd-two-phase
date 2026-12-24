"""Node matrices of the tool (M, A, E, curve rows, gram) kept sparse, on top of patch_sparse (dense diagnostics, when asked for, are made from dense copies: about N^6 time). Import before r3t; call install() last. Expressions of the tool that need a dense array are replaced when the module is loaded (each must be found exactly once)."""
import os, sys, inspect, textwrap, numpy as np, scipy.sparse as sps
os.environ.setdefault("DIAG", "light"); import patch_sparse as PS; import r2space as R, crest_proto.k_numba as K, ba
F = np.ascontiguousarray(ba.F); c_ = np.ascontiguousarray
def swap(mod, name, *pairs, own=None):
    f = getattr(own or mod, name); s = textwrap.dedent(inspect.getsource(f))
    for a, b in pairs: assert s.count(a) == 1, (name, a, s.count(a)); s = s.replace(a, b)
    d = {}; exec(compile(s, mod.__file__, "exec"), mod.__dict__, d); setattr(own or mod, name, d[name])
class Tie:                                                               # E while it is filled entry by entry
    def __init__(s, shape): s.d = {}; s.shape = shape
    def __getitem__(s, k): return s.d.get(k, 0.0)
    def __setitem__(s, k, v): s.d[int(k[0]), int(k[1])] = float(v)
    def done(s): k = np.array(list(s.d)); return sps.csr_array((np.array(list(s.d.values())), (k[:, 0], k[:, 1])), shape=s.shape)
R.Tie = Tie; R.sps_ = sps
swap(R, "build_ext", ("E = np.zeros((S.ndof, len(cols)))", "E = Tie((S.ndof, len(cols)))"), ("S.E = E;", "E = E.done(); S.E = E;"))
swap(R, "curve_vel_matrix", ("Mx = np.zeros((len(s.sig), s.ndof)); ", ""), ("np.add.at(Mx, (np.arange(len(s.sig))[:, None], cols), vals); return Mx", "return sps_.csr_array((vals.ravel(), cols.ravel(), np.arange(0, cols.size + 1, 38)), shape=(len(s.sig), s.ndof))"), own=R.Space)
class Basis(PS.Basis):
    def __init__(s, S, E, info): s.S, s.info, s.D, s.E0 = S, info, None, E; s.C = R.rows_for_kernel(S.C, S.cv.Nc); m = np.asarray(E.multiply(S.M @ E).sum(0)).ravel(); keep = np.ones(E.shape[1], bool); keep[[i[int(np.argmax(m[i]))] for i in ([v for k, v in S.ext_rows[ph][0].items() if k[0] != "const"] for ph in "LH")]] = False; s.E = E[:, np.nonzero(keep)[0]].tocsr(); s.Cs = sps.csr_array(s.C)
PS.Basis = Basis
def sp(S, ph): return S.__dict__.setdefault("_sp", {}).setdefault(ph, (c_(S.lut[ph]).astype(np.int64), S.off[ph], 2 if ph == "H" else 0, S.ndof))
def stack(n, parts): return sps.vstack([sps.csr_array((v, i, p), shape=(len(p) - 1, n)) for v, i, p in parts], format="csr")
class Keep:
    def __init__(s, M): s.M = M
    def toarray(s): return s.M
CHUNK = 60000
def install():
    """call after patch.install('nb') and patch_sparse.install()"""
    import r3t, r3g as G, r3r_d as T3
    init = [c.cell_contents for c in R.Space.__init__.__closure__ if callable(c.cell_contents) and getattr(c.cell_contents, "__name__", "") == "__init__"][0]; ev0, acc0 = R.Space.evalv, R.Space._acc      # the tool's own __init__ under patch.py
    def new(S, *a, **k):
        R.Space._acc = lambda *_: None; R.Space.evalv = lambda s, ph, x, y, grads=False: (0.0,)*7 if grads else ev0(s, ph, x, y)
        try: init(S, *a, **k)
        finally: R.Space._acc, R.Space.evalv = acc0, ev0
        p = {ph: [c_(v) for v in S.pts[ph]] for ph in "LH"}; S.M = stack(S.ndof, [K.sparse(sp(S, ph), *p[ph], 1.0, 1.0, F, False) for ph in "LH"]); S.A = stack(S.ndof, [K.sparse(sp(S, ph), *p[ph], 4*S.mu[ph], S.mu[ph], F, True) for ph in "LH"])
    R.Space.__init__ = new
    def gram(q, Bs): n = next(iter(Bs.values())).shape[1]; return Keep(stack(n, [K.sparse(Bs[ph].a[0], *Bs[ph].a[1:], c_(q.w[ph][:len(Bs[ph].a[1])]), G.rho[ph], G.rho[ph], F, False) for ph in "LH"]))
    G.Pts.gram = gram
    swap(G, "mult", ("np.sqrt(np.diag(Et @ S.M @ S.E))", "np.sqrt(np.asarray(S.E.multiply(S.M @ S.E).sum(0)).ravel())"))
    g0 = r3t.gradm
    def gradm(Pm, ym):                                                   # the same sum, in pieces (the basis values of all points at once take several GB at N = 96)
        S = Pm["S"]; full, tot = S.pts, dict(L=0.0, H=0.0)
        try:
            for ph in "LH":
                x, z, w = full[ph]
                for a in range(0, len(x), CHUNK): q = slice(a, a + CHUNK); S.pts = {ph: (x[q], z[q], w[q])}; g1(Pm, ym, ph); tot[ph] += r3t.GR[ph]
        finally: S.pts = full
        r3t.GR.update(tot)
    s = textwrap.dedent(inspect.getsource(g0)); assert s.count("def gradm(Pm, ym):") == 1 and s.count('for p in "LH":') == 1; d = {}; exec(s.replace("def gradm(Pm, ym):", "def g1(Pm, ym, only):").replace('for p in "LH":', "for p in only:"), r3t.__dict__, d); g1 = d["g1"]; r3t.gradm = gradm
