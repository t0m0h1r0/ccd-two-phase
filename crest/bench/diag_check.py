"""The dense diagnostics of the sparse version against the tool's own (relative, C's line 1e-3), and the schedule of DIAG=some. Usage: DIAG=some diag_check.py <state.npz at M/2> [near]   (near: raises the watch factor so that every step counts as near the stop line)"""
import sys, os, json; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np, patch_nodal, patch_sparse as PS, r3t as RT, fastpy, trig_mode, patch
if len(sys.argv) > 2: PS.NEAR = 1e9
patch.install("nb", 1); PS.install(); patch_nodal.install(); D = RT.D; T3, RM = D.T3, D.RM; D.setup(); f = np.load(sys.argv[1]); c, y = f["c"], f["y"]; A0 = D.area_quad(RM.make_c(D.NC, (0.10*D.N, 0.05*D.N), D.N)); z0 = D.CTR[0] + 1j*D.CTR[1] + D.a*np.exp(2j*np.pi*np.arange(1024)/1024); k0 = D.M//2; P = RM.space(c)
for k in ((k0 - 1, k0) if PS.MODE == "some" else (k0,)):                 # as step M/2 (scheduled) and M/2 + 1 (not scheduled), from the same state
    t = k*D.TAU; D.ZEX.update(z=D.trace(z0, 0., t), t=t); D.STAGE.update(t=t + D.TAU/2, z=D.ZEX["z"], save=""); P1, y1, inf = T3.step(P, y, A0, t); print(json.dumps(dict(step=k + 1, M=D.M, dense=inf["dense_diag"], smin=inf["smin"], seam=inf["seam"], rows=inf["rows"], watch=inf["watch"], q=[inf["q_mid"], inf["q_end"]])), flush=True)
