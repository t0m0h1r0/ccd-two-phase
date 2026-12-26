"""audit: the first step of a finished run is made again with a CLEAN environment (only the values of the launch line), and compared bit for bit with the saved states. A variable that was set differently at the launch and matters for the step would change the bits. one.py LABEL DRIVER(abs path) RUNDIR OUT : makes a copy of the driver with one step instead of all, runs it, compares."""
import sys, os, re, runpy, numpy as np, json
lab, drv, ref, out = sys.argv[1:5]; s = open(drv).read(); a = [m for m in re.findall(r"^for k in range\((?:M|NS|int\(os\.environ\.get\('NST', 0\)\) or M)\):", s, re.M)]; assert len(a) == 1, a; s = s.replace(a[0], "for k in range(1):"); d = os.path.dirname(drv); tmp = f"{out}.driver"; os.makedirs(tmp, exist_ok=True); f = f"{tmp}/{os.path.basename(drv)}"; open(f, "w").write(s); sys.path.insert(0, d); sys.argv = [f, out]
try: runpy.run_path(f, run_name="__main__")
except SystemExit as e: print(lab, "driver exit", e.code)
r = {}
for n in ("s_000", "st_001", "s_001"):
    if os.path.exists(f"{ref}/{n}.npz"): x, y = np.load(f"{ref}/{n}.npz"), np.load(f"{out}/{n}.npz"); r[n] = "same bits" if sorted(x) == sorted(y) and all(x[k].tobytes() == y[k].tobytes() for k in x) else "DIFFERENT " + " ".join(f"{k}:{np.abs(x[k] - y[k]).max():.1e}" for k in x if x[k].shape == y[k].shape)
h = [json.loads(open(q + "/log").readline())["head"] for q in (ref, out)]; diff = [k for k in h[0] if k != "sha256" and h[0][k] != h[1].get(k)]; print(json.dumps(dict(run=lab, **r, head_differs=diff)), flush=True)
