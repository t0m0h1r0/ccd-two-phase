"""#757 on kept states: real.py RUNDIR OUT.jsonl STEPS CPU_SECONDS   (STEPS: a:b[:c]; environment of crest/step/env.sh theoremA + stop_tau_h4 + RHO). For every step k: spaces of the stage and of the end, carried points and Theta
from st_k, s_(k-1), s_k with the functions of the step scripts (nothing is solved again), then condMz (stage, end) and seam: dense = kernel_ext / the run's own record / sl.eigh on the same matrices (every 6th step), new = seamcond."""
import sys, os, json, time, resource, numpy as np, scipy.linalg as sl, scipy.sparse as sps; import fastA, r3t as T, t4, stop
from curve import evalz; import seamcond as Q
D, RM, G, T3, R2 = T.D, T.RM, T.G, T.D.T3, T.D.T3.R; N, NC = D.N, D.NC; R = .26; TE = .075; M = {24: 24, 36: 54, 48: 96}[N]; D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = np.array([.5473, .5119]); D.T = TE; D.TAU = TE/M; D.setup(); TAU = D.TAU
run, out, steps, lim = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); log = {}; clock = time.process_time
for l in open(run + "/log"):
    d = json.loads(l)
    if "head" in d: head = d["head"]
    if "rec" in d and "seam" in d["rec"]: log[d["rec"]["k"]] = d["rec"]["seam"]
assert head["N"] == N and head["M"] == M and head["r"] == D.r and head["shift"] == 0
had = {json.loads(l)["k"] for l in open(out)} if os.path.exists(out) else set(); KEEP = {}; _nk = R2.kernel_ext
def space(c):
    S = R2.Space(c, N, RM.MU, ngc=RM.NGC); E, _ = R2.build_ext(S, 1); t = clock(); Z, k = _nk(S, E); t = clock() - t; Mr = np.diag(E.T @ S.M @ E); keep = np.ones(E.shape[1], bool)     # the choice of the dropped columns as in kernel_ext, and as in patch_sparse.Basis
    ids = [[v for a, v in S.ext_rows[p][0].items() if a[0] != "const"] for p in "LH"]; drop = [i[int(np.argmax(Mr[i]))] for i in ids]; Es = sps.csc_matrix(E); m2 = np.asarray(Es.multiply(sps.csr_matrix(S.M) @ Es).sum(0)).ravel(); d2 = [i[int(np.argmax(m2[i]))] for i in ids]; keep[drop] = False
    t2 = clock(); K = Q.Kernel(S.M, Es, R2.rows_for_kernel(S.C, S.cv.Nc), np.nonzero(keep)[0]); v, r = Q.condmz(K, S.M); t2 = clock() - t2; o = dict(dense=k["condMz"], new=v, rel=v/k["condMz"] - 1, its=r["its"], width=r["width"], tries=[r["big"]["tries"], r["small"]["tries"]], rho=[r["big"]["rho"], r["small"]["rho"]], s_dense_with_rows=t, s_new=t2, other_drop=d2 != drop)
    if d2 != drop: keep[:] = True; keep[d2] = False; o["new_other_drop"] = Q.condmz(Q.Kernel(S.M, Es, R2.rows_for_kernel(S.C, S.cv.Nc), np.nonzero(keep)[0]), S.M)[0]
    return S, Z, K, o
def one(k):
    s0, st, s1 = (np.load(f"{run}/{n}.npz") for n in (f"s_{k - 1:03d}", f"st_{k:03d}", f"s_{k:03d}")); c0, c1, ym = s0["c1"], s1["c1"], st["ym"]; Sm, Zm, Km, cm = space(st["cm"]); S1, Z1, K1, ce = space(c1); q = G.Pts.__new__(G.Pts); q.p = G.points(c0, [(0, 0)], T3.NGQ); B1 = {}
    for ph, (x, z, w) in q.p.items(): X, Z, *_ = T3.flow(Sm, ph, ym, x, z, TAU); X, Z, _ = T3.fit_theta(Sm, ph, ym, c0, c1, TAU, X, Z); B1[ph], _ = G.bmat(S1, ph, X, Z)
    G1 = q.gram(B1).toarray(); G0 = np.where(np.arange(S1.ndof) >= S1.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S1.M; t = clock(); v, r = Q.seam(K1, G1, G0); t = clock() - t; o = dict(record=log[k], new=v, diff_record=[v[i] - log[k][i] for i in (0, 1)], its=r["its"], res=r["res"], width=[r[a]["width"] for a in ("low", "high")], tries=[r[a]["tries"] for a in ("low", "high")], rho=[r[a]["rho"] for a in ("low", "high")], s_new=t)
    if k % 6 == 0 or N == 24: t = clock(); e = sl.eigh(Z1.T @ G1 @ Z1, Z1.T @ G0 @ Z1, eigvals_only=True); o.update(dense=[float(e[0] - 1), float(e[-1] - 1)], s_dense=clock() - t); o["diff_dense"] = [v[i] - o["dense"][i] for i in (0, 1)]
    if os.environ.get("SAVE"): np.savez(os.environ["SAVE"], M=S1.M, G1=G1, E=S1.E, C=R2.rows_for_kernel(S1.C, S1.cv.Nc), keep=K1.keep, h=S1.off["H"], rho=[T3.rho["L"], T3.rho["H"]])
    return dict(k=k, N=N, r=D.r, ndof=S1.ndof, cond_stage=cm, cond_end=ce, seam=o)
a = [int(v) for v in steps.split(":")]; f = open(out, "a")
for k in range(a[0], a[1], a[2] if len(a) > 2 else 1):
    if k in had: continue
    if clock() > lim: print("CPU limit before step", k); break
    if os.path.exists(os.path.dirname(out) + "/OUT"): print("stopped before step", k, "(a step outside the lines)"); break
    t = clock()
    try: d = one(k)
    except Q.NotSettled as e: d = dict(k=k, N=N, r=D.r, not_settled=str(e))
    d.update(cpu=clock() - t, peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20); print(json.dumps(d), file=f, flush=True)
    if "not_settled" in d or max(abs(d[c]["rel"]) for c in ("cond_stage", "cond_end")) > 1e-6 or max(map(abs, d["seam"]["diff_record"] + d["seam"].get("diff_dense", []))) > 1e-9: print("OUT of the lines at step", k); open(os.path.dirname(out) + "/OUT", "w").write(f"{out} {k}"); break      # added 12-26 for the last 128 steps (B): stop at the first one outside
print("cpu %.0f s" % clock())
