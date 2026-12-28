"""Is a run the same as another? kurabe.py bits A B : states s_*.npz, st_*.npz bit for bit and every log line but the seconds.
kurabe.py record RUN KEPT : RUN against the kept record KEPT of the same setting. Lines fixed before the run (those of check24.py, applied to every step): e_L un_L, e_H un_H, e_G relative <= 1e-8; E, area relative <= 1e-12; bad_w, step count, setting equal. Bit equality of the states is reported, not required.
Prints differences only (no run values). Exit 0 same, 1 not. Standard library and numpy."""
import sys, os, json, glob, numpy as np
mode, A, B = sys.argv[1:4]
L = lambda d: [json.loads(l) for l in open(d + "/log")]
def states(d): return {os.path.basename(p): p for p in glob.glob(d + "/s_*.npz") + glob.glob(d + "/st_*.npz")}
a, b = states(A), states(B); names = sorted(a.keys() & b.keys()); same = 0
for n in names:
    x, y = np.load(a[n]), np.load(b[n]); same += sorted(x.files) == sorted(y.files) and all(x[k].dtype == y[k].dtype and x[k].shape == y[k].shape and x[k].tobytes() == y[k].tobytes() for k in x.files)
print(f"states: {len(a)} and {len(b)} files, {same} of {len(names)} common names bit-identical")
bad = not (len(a) > 0 and a.keys() == b.keys())
la, lb = L(A), L(B)
if mode == "bits":
    def strip(q):
        if isinstance(q, dict): return {k: strip(v) for k, v in q.items() if k != "secs" and k != "peak_GB"}
        return q
    diff = sum(json.dumps(strip(p), sort_keys=True) != json.dumps(strip(q), sort_keys=True) for p, q in zip(la, lb)) + abs(len(la) - len(lb))
    print(f"log: {len(la)} and {len(lb)} lines, {diff} differ (seconds and peak memory not compared)"); bad |= diff > 0 or same != len(names)
else:
    ha, hb = la[0]["head"], lb[0]["head"]; keys = [k for k in ("N", "Nc", "M", "r", "mmu", "theta", "NTH", "CASE", "WT", "WL", "SGM", "R", "center", "shift", "T", "tau") if ha[k] != hb[k]]
    print("setting differs in:", keys, "| script sha256 that differ:", sorted(k for k in ha["sha256"] if ha["sha256"][k] != hb["sha256"].get(k))); bad |= bool(keys)
    bad |= not (la[-1].get("done") and lb[-1].get("done"))
    R = lambda l: {q["rec"]["k"]: q["rec"] for q in l if "rec" in q}; ra, rb = R(la), R(lb); bad |= ra.keys() != rb.keys() or len(ra) != ha["M"] + 1
    rel = lambda p, q: 0.0 if p == q else abs(p/q - 1) if q else float("inf")
    for name, f, line in (("e_L un_L", lambda r: r["e_L"]*r["un_L"] if "un_L" in r else r["e_L"], 1e-8), ("e_H un_H", lambda r: r["e_H"]*r["un_H"] if "un_H" in r else r["e_H"], 1e-8), ("e_G", lambda r: r["e_G"], 1e-8), ("E", lambda r: r["E"], 1e-12), ("area", lambda r: r["area"], 1e-12)):
        d = max(rel(f(ra[k]), f(rb[k])) for k in ra.keys() & rb.keys()); bad |= not d <= line; print(f"{name:10s} largest relative difference, steps {min(ra)}..{max(ra)}: {d:.1e}  line {line:.0e}")
    w = sum(ra[k].get("bad_w") != rb[k].get("bad_w") for k in ra.keys() & rb.keys()); print("bad_w: steps that differ:", w); bad |= w > 0
print("SAME" if not bad else "NOT SAME"); sys.exit(int(bad))
