"""A4 of #757: A2 (improved Python, points in blocks: fastB, unchanged) with the node matrices kept sparse and the sparse solve. No Numba. The part up to Basis is the text of patch_nodal.py (#729) without its Numba import. Import before r3t; install() after r3t is imported."""
import os, sys, inspect, textwrap, numpy as np, scipy.sparse as sps
os.environ.setdefault("DIAG", "light"); import patch_sparse as PS; import r2space as R, ba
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
import fastB as B, fastA as A, r3g as G, r3r_d as T3
class Coo:
    """collects what fastB adds to a dense matrix: cell matrices, and whole rows / columns / entries of the two constant velocities"""
    def __init__(s, n): s.shape = (n, n); s.p = []
    def cells(s, cols, Q):
        k = cols.shape[1]; i, j = np.broadcast_to(cols[:, :, None], Q.shape).ravel(), np.broadcast_to(cols[:, None, :], Q.shape).ravel(); v = Q.ravel(); m = v != 0; s.p.append(sps.coo_array((v[m], (i[m], j[m])), shape=s.shape).tocsr())
        if len(s.p) > 8: s.p = [sum(s.p[1:], s.p[0])]
    def __getitem__(s, k): return 0.0
    def __setitem__(s, k, v):
        n = s.shape[0]; v = np.atleast_1d(np.asarray(v, float)); q = np.nonzero(v)[0]
        if not isinstance(k, tuple): ij = (np.full(len(q), k), q)
        elif isinstance(k[0], slice): ij = (q, np.full(len(q), k[1]))
        else: ij = (np.array([k[0]]*len(q)), np.array([k[1]]*len(q)))
        s.p.append(sps.csr_array((v[q], ij), shape=s.shape))
    def done(s): return sps.csr_array(sum(s.p[1:], s.p[0]))
add0 = B.add
def add(M, cols, Q): return M.cells(cols, Q) if isinstance(M, Coo) else add0(M, cols, Q)
B.add = add
_it = B._init_terms
def init_terms(S, a, k): _it(S, a, k); S.M, S.A = Coo(S.ndof), Coo(S.ndof)            # the dense zeros made by the tool are never written
B._init_terms = init_terms
_in = R.Space.__init__
def init(S, *a, **k): _in(S, *a, **k); S.M, S.A = S.M.done(), S.A.done()
R.Space.__init__ = init
class Keep:
    def __init__(s, M): s.M = M
    def toarray(s): return s.M
def gram(s, Bs):
    M = Coo(next(iter(Bs.values())).shape[1])
    for ph in Bs: Bs[ph].gram_into(M, s.p[ph][2], G.rho[ph])
    return Keep(M.done())
G.Pts.gram = gram
swap(G, "mult", ("np.sqrt(np.diag(Et @ S.M @ S.E))", "np.sqrt(np.asarray(S.E.multiply(S.M @ S.E).sum(0)).ravel())"))
install = PS.install
