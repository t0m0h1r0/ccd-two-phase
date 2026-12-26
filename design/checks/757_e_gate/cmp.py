"""E: cmp.py DIR N STEPS -> lines 1-4 and 6 of 757_e_gate/LINES.md."""
import sys, json, math, numpy as np
d, N, M = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); h = 1/N; T = .075; tau = T/M
G = {q["rec"]["k"]: q["rec"]["gate"] for q in map(json.loads, open(d + "/with_gate/log")) if "gate" in q.get("rec", {})}
import glob; R = {}
for f in glob.glob(d + "/with_gate/gate*.jsonl"):
    for l in open(f): r = json.loads(l); R[r["k"]] = r
assert sorted(G) == sorted(R) == list(range(1, M + 1)), ("steps missing", len(G), len(R))
flat = lambda x: [w for y in (x if isinstance(x, list) else [x]) for w in (flat(y) if isinstance(y, list) else [y])]
FIX = ("gap", "gapmax", "omega", "grad", "grad_y0", "area", "W_kappa", "ratio"); RES = ("q", "m", "eta", "kappa", "qend", "s", "st"); worst = {}; keys = sorted(R[1])
def Rh4(x):
    u = tau*h**4; g = [x[k] for k in range(1, M + 1)]
    return (math.sqrt(sum(v["eta"]**2 for v in g)/tau) + sum(v["m"] + v["qend"] + v["s"] + v["st"] + v["area"] + sum(v["kappa"])*(1 + tau*h**-1.5) + sum(v["omega"]) + sum(v["gap"])*u for v in g))/h**4
for k in R:
    for n in keys:
        if n == "k": continue
        a, b = np.array(flat(G[k][n]), float), np.array(flat(R[k][n]), float)
        if n in RES: v = float(max(np.abs(a).max(), np.abs(b).max())); w = ("abs, both", v)
        else:
            small = np.abs(b) < 1e-12; v = float(max(np.abs(a - b)[small].max(initial=0)/1e-15*1e-9, np.abs(a/np.where(b == 0, 1, b) - 1)[~small].max(initial=0))); w = ("rel", v)
        worst[n] = max(worst.get(n, ("", 0.)), w, key=lambda z: z[1])
print("keys", keys, "| missing classes", [n for n in keys if n != "k" and n not in FIX + RES])
for n, (kind, v) in worst.items(): print("  %-8s %-9s %.2e  %s" % (n, kind, v, "ok" if v <= (1e-13 if n in RES else 1e-9) else "OVER"))
a, b = Rh4(G), Rh4(R); print("line 4: R/h4 in-run %.6e gate %.6e rel %.1e | pass %s %s" % (a, b, abs(a/b - 1), a <= .1, b <= .1))
bad = [(f, k) for f in ("s", "st") for k in range(1, M + 1) if any(np.load("%s/without/%s_%03d.npz" % (d, f, k))[x].tobytes() != np.load("%s/with_gate/%s_%03d.npz" % (d, f, k))[x].tobytes() for x in np.load("%s/without/%s_%03d.npz" % (d, f, k)).files)]
print("line 6: states bit-identical with and without the gate:", not bad, bad[:4])
