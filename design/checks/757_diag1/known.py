"""Examples whose answer is known on paper, for diag1.smin_rel (LINES.md, plan 1, line 4). By o4, made without the random examples of G's --known. Exit 1 if a row is outside its line.
Rows of unit length: m - 2 orthonormal rows and two unit rows at the angle t, orthogonal to the others: the singular values are 1 (m - 2 times) and sqrt(1 +- cos t), so smin/smax = tan(t/2). An orthogonal matrix from the right changes no singular value; it fills the non-zero columns. The zero columns are then put in between."""
import sys, os, json, numpy as np; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import diag1
g = np.random.default_rng(20261226); m, p, n = 31, 90, 400; full = lambda A: (lambda v: float(v[-1]/v[0]))(np.linalg.svd(A, compute_uv=False))
def pair(r, mix=True, tiny=False):
    """answer r = tan(t/2)"""
    s, c = 2*r/(1 + r*r), (1 - r*r)/(1 + r*r); A = np.eye(m, p); A[-1] = 0; A[-1, m - 2] = c; A[-1, m - 1] = s
    if mix: A = A @ np.linalg.qr(g.standard_normal((p, p)))[0]
    elif tiny: Q = np.linalg.qr(g.standard_normal((m - 1, m - 1)))[0]; A = np.hstack([A[:, :m - 1] @ Q, A[:, m - 1:m]])      # the last column has the single entry s
    return A
Z = pair(.05); Z[4] = 0; W = np.linalg.qr(g.standard_normal((20, 20)))[0]; F = np.vstack([W, W[:11]])
rows = [("rank falls by one", pair(0.), 0.), ("nearly falls, below the line", pair(.9e-8), .9e-8), ("nearly falls, above the line", pair(1.1e-8), 1.1e-8), ("fewer non-zero columns than rows", F, 0.), ("a zero row", Z, 0.), ("ordinary size", pair(.05), .05), ("a tiny column that decides", pair(1.5e-8, False, True), 1.5e-8)]; bad = 0
for nm, a, x in rows:
    A = np.zeros((m, n)); A[:, np.sort(g.choice(n, a.shape[1], replace=False))] = a; nz = (A != 0).any(0); u, v = full(A), diag1.smin_rel(A[:, nz]); ok = abs(u - v) <= 1e-12 and abs(v - x) <= 1e-12 and (u > 1e-8) == (v > 1e-8) == (x > 1e-8); bad += not ok
    print(json.dumps(dict(example=nm, answer=x, all_columns=u, plan1=v, diff=abs(u - v), diff_answer=abs(v - x), nonzero=int(nz.sum()), rows=m, passes=v > 1e-8, inside=ok)))
print(json.dumps(dict(control="without the rule 'fewer columns than rows -> 0' the fourth example would give", value=full(F)))); sys.exit(bool(bad))
