"""line 5 of E 0da941fa: the state of one step (N = 24, from the kept state s_000) with and without the new diagnostics taken inside the step. Usage: same.py RUNDIR"""
import sys, numpy as np, fastA, r3t as T, t4, stop, seamcond as Q, scipy.sparse as sps
D, RM, G, T3, R2 = T.D, T.RM, T.G, T.D.T3, T.D.T3.R; N = D.N; D.a = D.a_ = T3.a = t4.R0 = .26; D.CTR = np.array([.5473, .5119]); D.T = .075; D.TAU = .075/24; D.setup(); f = np.load(sys.argv[1] + "/s_000.npz"); z0 = D.CTR[0] + 1j*D.CTR[1] + .26*np.exp(2j*np.pi*np.arange(1024)/1024); A0 = D.area_quad(f["c1"]); g = np.load(sys.argv[1] + "/s_001.npz"); o = []; seen = []
def go(): stop.LOG.clear(); P = RM.space(f["c1"]); D.ZEX.update(z=z0, t=0.); D.STAGE.update(t=.5*D.TAU, z=z0, save=""); D.LAM.update(L=0., H=0., sL=0., sH=0.); P1, y1, i = T3.step(P, f["y1"].copy(), A0, 0.); return P1["c"], y1, i
a = go(); k0 = R2.kernel_ext; e0 = T3.sl.eigh
def kernel(S, E):
    Z, k = k0(S, E); m = np.diag(E.T @ S.M @ E); keep = np.ones(E.shape[1], bool)
    for p in "LH": i = [v for q, v in S.ext_rows[p][0].items() if q[0] != "const"]; keep[i[int(np.argmax(m[i]))]] = False
    K = S._K = Q.Kernel(S.M, E, R2.rows_for_kernel(S.C, S.cv.Nc), np.nonzero(keep)[0]); seen.append((k["condMz"], Q.condmz(K, S.M)[0])); return Z, k
R2.kernel_ext = kernel; g0 = G.Pts.gram; GR = []
def gram(s, B): M = g0(s, B); GR.append(M); return M
G.Pts.gram = gram; s0 = T3.step
def step(P0, y0, A0_, t):
    P1, y1, i = s0(P0, y0, A0_, t); S = P1["S"]; G0 = np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S.M; seen.append((i["seam"], Q.seam(S._K, GR[-1].toarray(), G0)[0])); return P1, y1, i
T3.step = step; b = go(); print("c bits", np.array_equal(a[0], b[0]), "y bits", np.array_equal(a[1], b[1]), "seam record bits", a[2]["seam"] == b[2]["seam"], "| against the kept state: c %.1e y %.1e" % (np.abs(a[0] - g["c1"]).max(), np.abs(a[1] - g["y1"]).max()), seen)
