"""sparse nodal matrices against the dense ones of the same kernels: must be equal bit for bit"""
import sys, numpy as np, scipy.sparse as sps, crest_proto.k_numba as K; d = np.load(sys.argv[1]); F, n = d["F"], int(d["ndm"])
for visc in (False, True):
    M = np.zeros((n, n)); R = []
    for ph in "LH":
        s = (np.ascontiguousarray(d[ph + "_lutm"]), int(d[ph + "_offm"]), 2 if ph == "H" else 0, n); a = (d[ph + "_x"], d[ph + "_z"], d[ph + "_w"])
        (K.viscous(s, *a, .3, F, M) if visc else K.assemble(s, *a, float(d[ph + "_rho"]), F, M)); g = (4*.3, .3) if visc else (float(d[ph + "_rho"]),)*2; R.append(K.sparse(s, *a, *g, F, visc))
    S = sps.vstack([sps.csr_array((v, i, p), shape=(len(p) - 1, n)) for v, i, p in R]); print("viscous" if visc else "mass", S.shape, "nnz", S.nnz, "equal:", bool((S.toarray() == M).all()), "sorted:", bool(S.has_sorted_indices))
