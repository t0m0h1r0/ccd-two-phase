"""Pattern and Cholesky fill of K = E^T G E for a circle at larger N (pattern only: values are a diagonally dominant stand-in, so the counts are structural). fill.py N ..."""
import sys, os, json, time
import numpy as np
N = int(sys.argv[1]); os.environ.update(N=str(N), NC=str(2*N//3), M="8"); import structure as T
import scipy.sparse as sps, scipy.sparse.linalg as sla
D = T.D; q = T.build(D.RM.make_c(D.NC, (0.10*N, 0.05*N), N)); P = q["P"]; k = np.flatnonzero(np.diff(P.indptr)); P = P[k][:, k].tocsc(); A = -P*1.0; A.setdiag(np.asarray(P.sum(1)).ravel() + 1.); t = time.perf_counter(); lu = sla.splu(A.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0., options=dict(SymmetricMode=True)); t = time.perf_counter() - t; Lp = np.diff(lu.L.indptr).astype(float)
print(json.dumps(dict(N=N, n=len(k), nnz=int(P.nnz), fill=int(lu.L.nnz), chol_flops=float((Lp**2).sum()), secs_splu=round(t, 2), dense_entries=len(k)**2, dense_chol_flops=len(k)**3/3)))
