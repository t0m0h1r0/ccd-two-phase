"""Time and largest memory of the diagnostic before and after (plan 1), one space of a kept state. By o4.   (environment as in case1.py)   python cost.py RUNDIR K WHAT
WHAT, one process each: kernel = r2space.kernel_ext as it is (basis Z, SVD of all columns, the other diagnostics); kernel1 = the same with plan 1 in place of the SVD; alone = plan 1 alone from the constraint rows (no Z); svd = the two SVDs only, in turn, 5 rounds, medians.
Memory: resident size just before, and the highest one during the part (Linux clear_refs / VmHWM); rows C and the matrices S.M, S.A, E of the space exist before in every case."""
import sys, os, json, time, inspect, numpy as np; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
RUN, K, WHAT = sys.argv[1], int(sys.argv[2]), sys.argv[3]; h = json.loads(open(RUN + "/log").readline())["head"]; assert (h["N"], h["r"], h["shift"]) == (int(os.environ["N"]), 100., 0.) and h["N"] in (24, 36, 48)
import fastA, r3t as T, diag1; from case1 import reduced, fast, Tap; RM, R = T.RM, T.T3.R
def stat(k): return next(int(l.split()[1]) for l in open("/proc/self/status") if l.startswith(k))/2**20
def part(f): open("/proc/self/clear_refs", "w").write("5"); a = stat("VmRSS"); t = time.perf_counter(); v = f(); return v, dict(seconds=round(time.perf_counter() - t, 4), before_GB=round(a, 3), peak_GB=round(stat("VmHWM"), 3))
t = time.perf_counter(); S = R.Space(np.load(f"{RUN}/s_{K:03d}.npz")["c1"], T.D.N, RM.MU, ngc=RM.NGC); E, _ = R.build_ext(S, 1); o = dict(N=T.D.N, k=K, what=WHAT, build_s=round(time.perf_counter() - t, 2))
if WHAT == "kernel": v, m = part(lambda: R.kernel_ext(S, E)[1]["smin_rel"])
elif WHAT == "kernel1":
    a = "sv = np.linalg.svd(A_, compute_uv=False)"; src = inspect.getsource(R.kernel_ext); assert src.count(a) == 1; R.PLAN1 = lambda A: np.array([1.0, reduced(A)[0]]); exec(compile(src.replace(a, "sv = PLAN1(A_)"), "k", "exec"), R.__dict__); v, m = part(lambda: R.kernel_ext(S, E)[1]["smin_rel"])
elif WHAT == "alone": v, m = part(lambda: fast(S, E, R.rows_for_kernel(S.constraint_rows(), T.D.NC))[0])
else:
    tap = np.linalg.svd = Tap(); R.kernel_ext(S, E); np.linalg.svd = tap.f; A = tap.A; x, y = [], []
    for _ in range(5): t0 = time.perf_counter(); s = np.linalg.svd(A, compute_uv=False); t1 = time.perf_counter(); v = reduced(A)[0]; t2 = time.perf_counter(); x.append(t1 - t0); y.append(t2 - t1)
    m = dict(all_columns_s=float(np.median(x)), plan1_s=float(np.median(y)), shape=list(A.shape), all_s=x, plan1_all_s=y)
print(json.dumps(dict(**o, smin_rel=v, **m, load=round(os.getloadavg()[0], 1))))
