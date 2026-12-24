"""Speed-ups for the R2/R3 step (B 7956956774 (3)); import and call install(). Existing files unchanged.
(1) cut._roots_monotone / Curve.cross: scalar np.polyval -> the same Horner recursion on python floats, bisection stops when neither end moves
    (the original keeps looping without change): bit-identical. (2) Space._acc: np.add.at -> sparse B^T W B (same sum, other order)."""
import numpy as np, scipy.sparse as sps
import cut, r2space as R
def _h(q, x):
    y = 0.0
    for p in reversed(q): y = y*x + p
    return y
def roots(q, lo, hi, val):
    q = [float(v) for v in q]; a, b, val = float(lo), float(hi), float(val); s = _h(q, a) - val > 0
    for _ in range(200):
        m = 0.5*(a + b)
        if (_h(q, m) - val > 0) == s:
            if m == a: break
            a = m
        else:
            if m == b: break
            b = m
        if b - a < 1e-17: break
    return 0.5*(a + b)
def cross(s, along, v0):
    if not hasattr(s, "_fc"):
        s._fc = {k: [(tuple(map(float, getattr(s.polys[j], f))), tuple(map(float, getattr(s.polys[j], o))), float(a), float(b), float(va), float(vb)) for j, a, b, va, vb in m]
                 for k, m, f, o in (("y", s.mono, "real", "imag"), ("x", s.monoy, "imag", "real"))}
    out = []; v0 = float(v0)
    L = s._fc[along]
    for (q, o, a, b, va, vb), pv in zip(L, L[-1:] + L[:-1]):
        if v0 == va and va != vb:
            if (pv[4] - v0)*(vb - v0) < 0: out.append(_h(o, a))                             # touching without crossing does not count
        elif (va < v0 < vb) or (vb < v0 < va): out.append(_h(o, roots(q, a, b, v0)))
    return np.sort(np.array(out))
def acc(s, Mat, cols, terms):
    n = Mat.shape[0]; m, k = cols.shape; ip = np.arange(0, m*k + 1, k)
    for P, Q, w in terms:
        B = sps.csr_matrix(((P*w[:, None]).ravel(), cols.ravel(), ip), shape=(m, n)); D = sps.csr_matrix((Q.ravel(), cols.ravel(), ip), shape=(m, n)); Mat += (B.T @ D).toarray()
def install(): cut._roots_monotone = roots; R._roots_monotone = roots; R.Curve.cross = cross; R.Space._acc = acc
