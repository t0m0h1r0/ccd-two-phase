"""#757 cost of the two diagnostics alone, on one end space kept by real.py (SAVE=file.npz). cost.py prep FILE.npz OUTDIR ; cost.py dense|new OUTDIR (one process each: CPU seconds, largest memory above the loaded inputs).
dense: the code of kernel_ext after the constraint rows (Z and its numbers; smin_rel, sat, max_coef are in it) + r3r_d's sl.eigh. new: seamcond (condMz + seam only)."""
import sys, time, resource, numpy as np, scipy.sparse as sps, scipy.linalg as sl
mode, d = sys.argv[1], sys.argv[2]; mem = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
if mode == "prep":
    f = np.load(d); o = sys.argv[3]; w = np.where(np.arange(len(f["M"])) >= f["h"], f["rho"][1], f["rho"][0])
    for n, v in (("M", f["M"]), ("G1", f["G1"]), ("G0", w[:, None]*f["M"]), ("E", f["E"]), ("C", f["C"])): sps.save_npz(f"{o}/{n}.npz", sps.csr_matrix(v))
    np.save(o + "/keep.npy", f["keep"]); sys.exit()
M, G1, G0, E, C = (sps.load_npz(f"{d}/{n}.npz") for n in ("M", "G1", "G0", "E", "C")); keep = np.load(d + "/keep.npy")
if mode == "dense": M, G1, G0, E, C = (v.toarray() for v in (M, G1, G0, E, C))
else: import seamcond as Q
m0 = mem(); t0 = time.process_time()
if mode == "dense":
    Mr = E.T @ M @ E; Dj = 1/np.sqrt(np.diag(Mr)[keep]); A = (C @ E)[:, keep]*Dj[None, :]; A = A/np.linalg.norm(A, axis=1, keepdims=True); q, _ = np.linalg.qr(A.T, mode="complete"); sv = np.linalg.svd(A, compute_uv=False)
    Zr = np.zeros((E.shape[1], A.shape[1] - A.shape[0])); Zr[keep] = Dj[:, None]*q[:, A.shape[0]:]; Z = E @ Zr; e = np.linalg.eigvalsh(Z.T @ M @ Z); np.abs(C @ Z).max(); np.abs(Z).max(); t1 = time.process_time()
    s = sl.eigh(Z.T @ G1 @ Z, Z.T @ G0 @ Z, eigvals_only=True); r = [e[-1]/e[0], s[0] - 1, s[-1] - 1]
else: K = Q.Kernel(M, E, C, keep); c = Q.condmz(K, M)[0]; t1 = time.process_time(); r = [c, *Q.seam(K, G1, G0)[0]]
print(f"{mode}: n {len(keep)} condMz part {t1 - t0:.2f} s, seam part {time.process_time() - t1:.2f} s, memory above the inputs {(mem() - m0)*1024:.0f} MB, whole process {mem():.2f} GB", ["%.12e" % v for v in r])
