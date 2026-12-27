"""names only, no value of a measured quantity: entries of the real records that are missing or not finite, and whether the new checks of read145.py pass with room. TREE=<tree> kagi.py ROOT (reads only)"""
import os, sys, json, math
D = os.environ["TREE"] + "/design/checks"; sys.path[:0] = [os.environ["TREE"] + "/crest/step", D + "/145_teki_run"]
import numpy as np, read145 as A
from curve import area_quad
def walk(v, p=""):
    if isinstance(v, dict):
        for k, x in v.items(): yield from walk(x, f"{p}.{k}" if p else k)
    elif isinstance(v, list):
        for x in v: yield from walk(x, p + "[]")
    elif not (isinstance(v, (int, float)) and math.isfinite(v)): yield p
K = A.keys(); T = A.scripts()
for n, (kind, N, M) in A.RUNS.items():
    d = f"{sys.argv[1]}/{n}"
    if not os.path.exists(d + "/log"): print(n, "absent"); continue
    L = []
    for l in open(d + "/log"):
        try: L.append(json.loads(l))
        except ValueError: pass
    R = [q["rec"] for q in L if "rec" in q]; odd, gone = {}, {}; ap = {1e-9: 0, 1e-12: 0, 1e-13: 0}
    for r in R:
        for p in set(walk(r)): odd[p] = odd.get(p, 0) + 1
        for q in K["step" if r["k"] else "first"]:
            if q not in r: gone[q] = gone.get(q, 0) + 1
        f = f"{d}/s_{r['k']:03d}.npz"
        if os.path.exists(f):
            c = np.load(f)["c1"]
            for t in ap: ap[t] += not abs(area_quad(c) - r["area"]) <= t*abs(r["area"])
    c = np.load(d + "/s_000.npz")["c1"]; e = float(np.abs(c - A.start_curve(kind, 2*N//3)).max()); m = [t for t in (0., 1e-15, 1e-14, 1e-13, 1e-12, 1e-11, 1e-10) if e <= t]
    print(n, "records", len(R), "| not finite (name: steps)", odd or "none", "| missing", gone or "none", "| extra", sorted({q for r in R for q in r} - set(K["step"])), "| steps with area apart over", {str(k): v for k, v in ap.items()}, "| start made again inside", m[0] if m else "NOT 1e-10", "| scripts", "same" if L[0]["head"]["sha256"] == T else "OTHER", flush=True)
