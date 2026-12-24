"""mass and viscous matrices of the tool's own space against the variants (relative to the largest entry); pass line 1e-13."""
import sys; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np, r3o2 as D, patch, importlib, ba
R, T3 = D.R, D.T3; D.setup(); c = D.RM.make_c(D.NC, (0.10*D.N, 0.05*D.N), D.N); c = c*(1 + .03j); S = R.Space(c, D.N, {"L": .01, "H": .03}); g = lambda S, ph: (S.lut[ph].astype(np.int64), S.off[ph], 2 if ph == "H" else 0, S.ndof)
for v in ("k_numpy", "k_numba", "k_rust"):
    K = importlib.import_module("crest_proto." + v); M, A = np.zeros_like(S.M), np.zeros_like(S.A)
    for ph in "LH": x, z, w = S.pts[ph]; K.assemble(g(S, ph), x, z, w, 1.0, ba.F, M); K.viscous(g(S, ph), x, z, w, S.mu[ph], ba.F, A)
    e = [float(abs(a - b).max()/abs(b).max()) for a, b in ((M, S.M), (A, S.A))]; print(v, e, "ok" if max(e) < 1e-13 else "NG")
import math
x, z, w = S.pts["H"]; i = S.off["H"] + len(S.nodes["H"]); d = np.abs(M - S.M); print("largest difference at", np.unravel_index(d.argmax(), d.shape), "constant column", i, "| area of H: exact sum vs tool, vs Rust:", abs(math.fsum(w) - S.M[i, i]), abs(math.fsum(w) - M[i, i]), "| without the constant columns:", float(np.delete(np.delete(d, [i, i+1], 0), [i, i+1], 1).max()/np.abs(S.M).max()))
