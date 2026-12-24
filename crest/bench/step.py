"""One (or a few) whole steps of series T from a saved state with a variant of the cluster. Times only are printed; the end state and the quantities of C's lines are SAVED, not shown (the lines are read later, after E's own-noise values S are posted).
Usage: step.py <state.npz> <k0> <steps> <orig|all|all+sp|all+sp+nodal>  (all = cached tables, FFT form with the old middle mode, Numba; sp = sparse solve, DIAG=full|light; nodal = sparse node matrices, DIAG=light only); start = init: the tool's own start.
<k0> <steps> <threads> <out.npz> as before."""
import sys, os, json, time, resource; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np
start, k0, ns, var, nt, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]), sys.argv[6]; t0 = time.perf_counter()
if "nodal" in var: import patch_nodal
if "sp" in var: import patch_sparse
import r3t as RT
D, T3, RM = RT.D, RT.D.T3, RT.D.RM
if var != "orig": import fastpy, trig_mode
if var != "orig": import patch; patch.install("nb", nt)
if "sp" in var: patch_sparse.install()
if "nodal" in var: patch_nodal.install()
D.setup(); G = D.G; f = None if start == "init" else np.load(start); c, y = (RM.make_c(D.NC, (0.10*D.N, 0.05*D.N), D.N), None) if f is None else (f["c"], f["y"]); A0 = D.area_quad(RM.make_c(D.NC, (0.10*D.N, 0.05*D.N), D.N)); z0 = D.CTR[0] + 1j*D.CTR[1] + D.a*np.exp(2j*np.pi*np.arange(1024)/1024); t = k0*D.TAU; D.ZEX.update(z=D.trace(z0, 0., t), t=t); t1 = time.perf_counter(); P = RM.space(c)
if y is None:                                                            # the tool's start: projection of the exact velocity
    S, Z = P["S"], P["Z"]; q = G.Pts(c, [(0, 0)]); B = q.B(S, (0, 0)); tg = {ph: np.concatenate(D.uref(q.p[ph][0], q.p[ph][1], 0.0)) for ph in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {ph: tg[ph] - B[ph] @ y for ph in B}), np.zeros(S.ndof), 5); del q, B, tg
print(json.dumps(dict(ready=round(time.perf_counter() - t1, 2), ndof=len(y), rss_GB=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, 2))), flush=True); T = []; I = []
for s in range(ns):
    k = k0 + s; a = time.perf_counter(); b = time.process_time(); D.STAGE.update(t=(k + .5)*D.TAU, z=D.ZEX["z"], save=""); P, y, inf = T3.step(P, y, A0, k*D.TAU); D.ZEX.update(z=D.trace(D.ZEX["z"], k*D.TAU, (k + 1)*D.TAU), t=(k + 1)*D.TAU); inf.update(D.meas(P, y, (k + 1)*D.TAU, D.ZEX["z"])); T.append((time.perf_counter() - a, time.process_time() - b)); I.append(inf)
np.savez(out, c=P["c"], y=y, inf=json.dumps(I, default=float), var=var); print(json.dumps(dict(N=D.N, var=var, threads=nt, imports=round(t1 - t0, 2), first_step=round(T[0][0], 2), wall=[round(a, 2) for a, _ in T], cpu=[round(b, 2) for _, b in T], rss_GB=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, 2))), flush=True)
