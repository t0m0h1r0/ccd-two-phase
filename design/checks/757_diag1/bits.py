"""Line 5 of plan 1 (LINES.md): one step of the present scheme from a kept state, with the tool's diagnostic or with plan 1 in its place. By o4.
  (environment as in case1.py, N = 24)   python bits.py RUNDIR K tool|plan1 OUT.npz      one step from s_K
  python bits.py --compare A.npz B.npz ...                                               bit comparison, exit 1 if the state differs
Only the line `sv = np.linalg.svd(A_, compute_uv=False)` of r2space.kernel_ext is replaced, in memory; the files of crest/ are not touched."""
import sys, os, json, numpy as np; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
STATE = ("c1", "y1", "cm", "ym")
if sys.argv[1] == "--compare":
    a, b = [np.load(p) for p in sys.argv[2:4]]; o = {k: a[k].tobytes() == b[k].tobytes() and a[k].shape == b[k].shape for k in a.files}; ok = all(o[k] for k in STATE) and all(np.isfinite(a[k]).all() for k in STATE)
    print(json.dumps(dict(a=str(a["mode"]), b=str(b["mode"]), k=int(a["k"]), N=int(a["N"]), state_bits_equal=ok, equal=[k for k in o if o[k]], different=[k for k in o if not o[k]], smin_a=a["smin"].tolist(), smin_b=b["smin"].tolist(), smin_diff=float(np.abs(a["smin"] - b["smin"]).max()), plan1_calls=[int(a["calls"]), int(b["calls"])], numbers=int(sum(a[k].size for k in STATE))))); sys.exit(not ok)
RUN, K, MODE, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]; assert MODE in ("tool", "plan1")
h = json.loads(open(RUN + "/log").readline())["head"]; assert (h["N"], h["r"], h["shift"]) == (24, 100., 0.), "line 5 names the grid 24 only"
import inspect, fastA, r3t as T, t4, stop; from case1 import reduced; from curve import area_quad
D, RM, T3 = T.D, T.RM, T.D.T3; R = T3.R; CALLS = []
if MODE == "plan1":
    def sv(A): CALLS.append(reduced(A)[0]); return np.array([1.0, CALLS[-1]])
    src = inspect.getsource(R.kernel_ext); a = "sv = np.linalg.svd(A_, compute_uv=False)"; assert src.count(a) == 1; R.PLAN1 = sv; exec(compile(src.replace(a, "sv = PLAN1(A_)"), "kernel_ext_plan1", "exec"), R.__dict__)
N, NC = D.N, D.NC; CTR = np.array([.5473, .5119]); D.a = D.a_ = T3.a = t4.R0 = .26; D.CTR = CTR; D.T = .075; D.TAU = .075/D.M; D.setup(); TAU = D.TAU      # the setting of tac.py
assert (N, D.M, D.r, T3.NTH) == (24, 24, 100., 64*NC) and T3.TAU == TAU; A0 = area_quad(np.asarray(RM.make_c(NC, (CTR - .5)*N, N))); z = CTR[0] + 1j*CTR[1] + .26*np.exp(2j*np.pi*np.arange(1024)/1024)
q = np.load(f"{RUN}/s_{K:03d}.npz"); P = RM.space(q["c1"]); y = q["y1"]; assert P["S"].ndof == len(y); z = D.trace(z, 0., K*TAU); D.ZEX.update(z=z, t=K*TAU); D.STAGE.update(t=(K + .5)*TAU, z=z, save=OUT + ".st.npz"); P1, y1, inf = T3.step(P, y, A0, K*TAU); s = np.load(OUT + ".st.npz")
sm = [p["k"] for p in T.SP.values()]; np.savez(OUT, N=N, k=K, mode=MODE, calls=len(CALLS), c1=P1["c"], y1=y1, cm=s["cm"], ym=s["ym"], smin=[p["smin_rel"] for p in sm], condMz=[p["condMz"] for p in sm], sat=[p["sat"] for p in sm], max_coef=[p["max_coef"] for p in sm], seam=inf["seam"], q=[inf["q_mid"], inf["q_end"]]); os.remove(OUT + ".st.npz"); print("written", MODE, K, "plan 1 used", len(CALLS), "times")
