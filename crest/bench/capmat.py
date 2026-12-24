"""Stage and end matrices of one real step (state M/2), saved sparse: capmat.py <state.npz> <out.npz>. The step itself is run with the Numba cluster and the trigonometric evaluation of 8017200693 (evn). Nothing about errors is printed."""
import sys, os; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np, scipy.sparse as sps, theta, r3o2 as D, fastpy, trig_mode, patch
patch.install("nb", 1); T3, RM, G = D.T3, D.RM, D.G; D.setup(); f = np.load(sys.argv[1]); c, y0 = f["c"], f["y"]; A0 = D.area_quad(RM.make_c(D.NC, (0.10*D.N, 0.05*D.N), D.N)); k = D.M//2; t = k*D.TAU; z = D.trace(D.CTR[0] + 1j*D.CTR[1] + D.a*np.exp(2j*np.pi*np.arange(1024)/1024), 0., t); D.ZEX.update(z=z, t=t)
SO, GR, SP = [], [], []; s0, g0, p0 = G.solve, G.Pts.gram, RM.space
def solve(Gm, Z, res, y, n=4): o = s0(Gm, Z, res, y, n); SO.append((res(np.zeros(len(y))), o[0])); return o
def gram(q, B): o = g0(q, B); GR.append(o.toarray().copy()); return o
def space(*a, **k): o = p0(*a, **k); SP.append(o); return o
G.solve, G.Pts.gram, RM.space = solve, gram, space; T3.LEAK = lambda *a: {}; P0 = p0(c); T3.step(P0, y0, A0, t); out = dict(N=D.N, NC=D.NC, tau=D.TAU)
for nm, P, M, (b, y) in (("m", SP[0], GR[0], SO[-2]), ("1", SP[1], GR[1], SO[-1])):
    S = P["S"]; Mo = np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S.M; drop = []
    Mr = np.einsum("ij,ij->j", S.E, S.M @ S.E)
    for ph in "LH": i = [v for q, v in S.ext_rows[ph][0].items() if q[0] != "const"]; drop.append(i[int(np.argmax(Mr[i]))])
    for q, v in (("G", M + (D.TAU/2*S.A if nm == "m" else 0)), ("Mown", Mo), ("M1phase", S.M), ("E", S.E), ("C", S.C), ("Kst", P["Kst"])): v = sps.csr_matrix(v); out.update({f"{nm}_{q}_d": v.data, f"{nm}_{q}_i": v.indices, f"{nm}_{q}_p": v.indptr, f"{nm}_{q}_s": v.shape})
    ids = np.full(S.E.shape[1], -1); 
    for p, ph in enumerate("LH"):
        for q, v in S.ext_rows[ph][0].items(): ids[v] = p*D.N**2 + q[0]*D.N + q[1] if q[0] != "const" else 2*D.N**2 + q[1]
    out.update({f"{nm}_b": b, f"{nm}_y": y, f"{nm}_drop": drop, f"{nm}_ids": ids})
np.savez(sys.argv[2], **out); print("saved", D.N, T3.rho)
