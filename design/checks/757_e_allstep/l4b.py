"""E: discrete choices of the space built from each saved curve, old code (arg old) and G's version with a4.install() (arg new).  No flow step is run."""
import sys, os, pickle
which = sys.argv[1]; RUN = os.environ["OLDRUN" if which == "old" else "NEWRUN"]
sys.path.insert(0, os.environ["STEPDIR"]); import version; T = version.load("dense" if which == "old" else "sparse", "tau_h4")
import numpy as np
D, RM = T.D, T.RM; D.a = D.a_ = T.D.T3.a = .26; D.CTR = np.array([.5473, .5119]); D.T = .075; D.TAU = .075/24; D.setup()
def plain(o):
    if isinstance(o, dict): return {repr(k): plain(v) for k, v in sorted(o.items(), key=lambda z: repr(z[0]))}
    if isinstance(o, (list, tuple)): return [plain(v) for v in o]
    if isinstance(o, set): return sorted(map(repr, o))
    if isinstance(o, np.ndarray): return plain(o.tolist())
    if isinstance(o, (np.integer, np.bool_)): return o.item()
    return o
def cellsum(P):
    x, z, w = [np.ravel(np.asarray(q)) for q in P[:3]]; i = np.floor(x*24).astype(int); j = np.floor(z*24).astype(int); key = i*1000 + j
    u, inv, n = np.unique(key, return_inverse=True, return_counts=True); return [(k//1000, k % 1000) for k in u], n, np.bincount(inv, weights=w)
out = []
for k in range(25):
    d_ = RUN; c = np.load(d_ + '/s_%03d.npz' % k)['c1']; R_ = RM.space(c); S = R_['S']
    E_ = S.E.E0 if hasattr(S.E, 'E0') else S.E; E_ = np.asarray(E_.toarray() if hasattr(E_, 'toarray') else E_)
    out.append(dict(cut=plain(S.cut), nodes=plain(S.nodes), off=plain(S.off), lut=plain(S.lut), ext=plain(S.ext_rows), ndof=S.ndof, Eshape=E_.shape, Epat=np.packbits(E_ != 0).tobytes(), Zshape=getattr(R_.get('Z'), 'shape', None), rows=plain(R_['k'].get('rows')) if 'k' in R_ else None, dropn=plain(R_['k'].get('dropn')) if 'k' in R_ else None, Zinfo=type(R_.get('Z')).__name__, keys=sorted(R_),
                    npts={p: [len(q) for q in S.pts[p]] for p in 'LH'}, area={p: float(np.sum(S.pts[p][2])) for p in 'LH'}, cells={p: {(int(i), int(j)): (int(n), float(w)) for (i, j), n, w in zip(*cellsum(S.pts[p]))} for p in 'LH'}, M=np.asarray(S.M.toarray() if hasattr(S.M, 'toarray') else S.M) if which == 'old' else None, bases=[str(type(R_.get('Z')).__name__)]))
pickle.dump(out, open('l4_%s.pkl' % which, 'wb')); print(which, 'states', len(out), 'cut cells', len(out[0]['cut']), 'Space.__init__', sys.modules['r2space'].Space.__init__.__module__)
