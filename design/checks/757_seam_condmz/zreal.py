"""as zcost.py, on one real end space kept by real.py (SAVE): zreal.py FILE.npz. CPU seconds of the dense parts of kernel_ext (after the constraint rows) and of r3r_d's eigh; each part three times."""
import sys, time, numpy as np, scipy.linalg as sl, scipy.sparse as sps
f = np.load(sys.argv[1]); M, G1, E, C, keep = (f[k] for k in ("M", "G1", "E", "C", "keep")); G0 = np.where(np.arange(len(M)) >= f["h"], f["rho"][1], f["rho"][0])[:, None]*M; c = time.process_time; T = {}; m, n = len(C), len(keep); Es, Ms = sps.csr_matrix(E), sps.csr_matrix(M)
def tic(k, g): t = c(); o = g(); T.setdefault(k, []).append(round(c() - t, 3)); return o
def build(): Zr = np.zeros((E.shape[1], n - m)); Zr[keep] = Dj[:, None]*q[:, m:]; return Zr
for _ in range(3):
    Mr = tic("E^T M E dense", lambda: E.T @ M @ E); tic("E^T M E sparse", lambda: Es.T @ Ms @ Es); Dj = 1/np.sqrt(np.diag(Mr)[keep]); A = (C @ E)[:, keep]*Dj[None, :]; A = A/np.linalg.norm(A, axis=1, keepdims=True); q = tic("QR complete", lambda: np.linalg.qr(A.T, mode="complete")[0]); Zr = tic("Zr", build); Z = tic("Z = E Zr dense", lambda: E @ Zr); tic("Z = E Zr, E sparse", lambda: Es @ Zr); tic("sat", lambda: np.abs(C @ Z).max()/np.abs(C).max()); tic("max_coef", lambda: np.abs(Z).max())
    H = tic("Z^T M Z", lambda: Z.T @ M @ Z); tic("eigvalsh", lambda: np.linalg.eigvalsh(H)); g = tic("seam grams", lambda: (Z.T @ G1 @ Z, Z.T @ G0 @ Z)); tic("seam eigh", lambda: sl.eigh(*g, eigvals_only=True))
print("n", n, "m", m, "rows of E", len(M))
for k, v in T.items(): print(k, v)
