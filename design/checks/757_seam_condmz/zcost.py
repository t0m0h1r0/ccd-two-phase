"""CPU seconds of the parts of kernel_ext + r3r_d's eigh at the shapes of N = 48 (random entries: dense linear algebra, the time depends on the shapes only). Which parts stay if sat and max_coef are kept."""
import sys, time, numpy as np, scipy.linalg as sl, scipy.sparse as sps
nd, n, m = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); r = np.random.default_rng(0); c = time.process_time; T = {}
def tic(k, f): t = c(); o = f(); T[k] = round(c() - t, 2); return o
nr = n + 2; E = np.zeros((nd, nr)); E[np.arange(nr), np.arange(nr)] = 1; E[nr:, :] = (r.random((nd - nr, nr)) < 36/nr)*3.; M = np.eye(nd) + 1e-3*r.standard_normal((nd, nd)); M = (M + M.T)/2; C = r.standard_normal((m + 1, nd)); keep = np.arange(n)
Mr = tic("E^T M E", lambda: E.T @ M @ E); D = 1/np.sqrt(np.abs(np.diag(Mr))[keep]); A = (C[:m] @ E)[:, keep]*D; A /= np.linalg.norm(A, axis=1, keepdims=True); q = tic("QR complete", lambda: np.linalg.qr(A.T, mode="complete")[0])
def z(): Z = np.zeros((nr, n - m)); Z[keep] = D[:, None]*q[:, m:]; return Z
Zr = tic("Zr", z); Z = tic("Z = E Zr", lambda: E @ Zr); Es = sps.csr_matrix(E); tic("Z = E Zr, E sparse", lambda: Es @ Zr); H = tic("Z^T M Z", lambda: Z.T @ M @ Z); tic("eigvalsh", lambda: np.linalg.eigvalsh(H)); tic("sat", lambda: np.abs(C @ Z).max()); tic("max_coef", lambda: np.abs(Z).max())
tic("seam grams", lambda: (Z.T @ M @ Z, Z.T @ M @ Z)); tic("seam eigh", lambda: sl.eigh(H, np.eye(n - m), eigvals_only=True)); print(T)
