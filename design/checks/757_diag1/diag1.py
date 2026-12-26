"""#757 section 4, plan 1: smin_rel = sigma_min(A)/sigma_max(A) of the scaled interface rows from the columns that are not exactly zero. Same quantity as r2space.kernel_ext; no kernel basis."""
import numpy as np, scipy.sparse as sps, scipy.linalg as sl
def scaled_rows(Ck, E, M, drop):
    """A as in kernel_ext, from sparse parts; returns A (dense, m x n') on the columns with a non-zero, and n, n'. Ck: rows (m x dof), E: ties (dof x nr), M: phase mass (dof x dof), drop: the two gauge columns."""
    E = sps.csc_array(E); d = np.asarray(E.multiply(sps.csr_array(M) @ E).sum(0)).ravel(); keep = np.ones(E.shape[1], bool); keep[list(drop)] = False; i = np.nonzero(keep)[0]
    if not (d[i] > 0).all(): raise ValueError("a kept column has no mass")
    A = (sps.csr_array(Ck) @ E[:, i]).tocsc()*1.0; A = A @ sps.diags_array(1/np.sqrt(d[i])); nz = np.nonzero(np.asarray(abs(A).max(0).todense()).ravel() != 0.0)[0]; B = A[:, nz].toarray(); s = np.linalg.norm(B, axis=1)
    if not (s > 0).all(): return B, len(i), len(nz)                      # a zero row: rank falls, left to smin_rel
    return B/s[:, None], len(i), len(nz)
def smin_rel(A):
    """0 when there are fewer non-zero columns than rows (the full matrix then has a zero singular value that the reduced one does not show)"""
    m, n = A.shape
    if n < m: return 0.0
    v = np.linalg.svd(A, compute_uv=False); return float(v[-1]/v[0])
