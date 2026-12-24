"""One step of series T from the start (k0 = 0) or from a saved state (file with c, y; k0 its step number): one_step.py old|A K0 OUT.npz [STATE.npz]. old = the research scripts as they are, A = the improved Python (fastA). Prints the time of the step and the largest memory."""
import sys, time, resource, numpy as np
mode, k0, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; assert mode in ("old", "A")
if mode == "A": import fastA
import r3t as T
D, T3, RM, G = T.D, T.D.T3, T.RM, T.G; D.setup(); c0 = RM.make_c(D.NC, (0.10*D.N, 0.05*D.N), D.N); A0 = D.area_quad(c0); z0 = D.CTR[0] + 1j*D.CTR[1] + D.a*np.exp(2j*np.pi*np.arange(1024)/1024)
if k0 == 0: P = RM.space(c0); S, Z = P["S"], P["Z"]; q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], 0.0)) for p in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)
else: Q = np.load(sys.argv[4]); P = RM.space(Q["c"]); y = Q["y"]
D.ZEX.update(z=D.trace(z0, 0., k0*D.TAU), t=k0*D.TAU); D.STAGE.update(t=(k0 + .5)*D.TAU, z=D.ZEX["z"], save=""); t = time.perf_counter(); P1, y1, inf = T3.step(P, y, A0, k0*D.TAU); t = time.perf_counter() - t; S = P1["S"]; u = {p: np.concatenate(T3.vel(S, p, y1, *S.pts[p][:2])[:2]) for p in "LH"}
np.savez(out, c=P1["c"], y=y1, mass2=[float(np.tile(S.pts[p][2], 2) @ u[p]**2) for p in "LH"], its=[inf["its"], *inf["map_its"], len(inf["theta"]["L"]), len(inf["theta"]["H"])], q=[inf["q_mid"], inf["q_end"]], smin=inf["smin"], ndof=S.ndof, npts=inf["npts"]); print("%s N %d k0 %d: step %.1f s, peak %.2f GB" % (mode, D.N, k0, t, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))
