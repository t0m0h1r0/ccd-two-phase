"""C's independent reader for the three extra time measurements (B 8056389069), extension of tread.py; fixed before any value is read.
Run inside crest/step after `source env.sh theoremA N` (and `export RHO=1e3` for the density-1000 runs; `export M=<finest M>`):
  python <this file> diff OUT.json RUN_A RUN_B [RUN_A RUN_B ...]
RUN_B is the finer run of the same grid. The number of steps of a run is (number of s_*.npz) - 1; times T/3, 2T/3, T.
`read3 J24 J36 J48` and `read12 J` apply the lines of E's TABLE2.md / TABLE.md to the written files.
Each pair gives, per time, the L2 difference per phase on the finer run's quadrature points and sqrt(gamma)||d_s nu|| (same definitions as tread.py),
and d_fix = d / (1 - (M_A/M_B)^2), the second-order correction for the time error left in the finer run."""
import sys, os, glob, json, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); spec = importlib.util.spec_from_file_location("tread", here + "/tread.py"); tr = importlib.util.module_from_spec(spec); spec.loader.exec_module(tr)
TS = tr.TS
def steps(d):
    n = len(glob.glob(d + "/s_[0-9]*.npz")) - 1; assert n > 0 and n % 3 == 0 and os.path.exists("%s/s_%03d.npz" % (d, n)), (d, n); return n
def state(d, k):
    z = np.load("%s/s_%03d.npz" % (d, k)); return z["c1"], z["y1"]
def diff(a, b):
    ma, mb = steps(a), steps(b); assert ma < mb; out = {"A": os.path.basename(a), "B": os.path.basename(b), "M_A": ma, "M_B": mb, "N": tr.N, "cols": {}}
    for nm, p, q in TS:
        ca, ya = state(a, ma*p//q); cb, yb = state(b, mb*p//q); A = tr.RM.space(ca)["S"]; B = tr.RM.space(cb)["S"]; assert len(ya) == A.ndof and len(yb) == B.ndof
        for ph in ("L", "H"):
            x, yy, w = B.pts[ph]; ua, va, ok = tr.field(A, ph, ya, x, yy); ub, vb, ok2 = tr.field(B, ph, yb, x, yy); lost = float(w[~(ok & ok2)].sum())
            d = float(np.sqrt(w @ ((ua - ub)**2 + (va - vb)**2))); out["cols"]["%s %s" % (ph, nm)] = dict(d=d, d_fix=d/(1 - (ma/mb)**2), lost=lost)
        d, res, numax = tr.curve_diff(ca, cb); out["cols"]["curve %s" % nm] = dict(d=d, d_fix=d/(1 - (ma/mb)**2), newton=res, numax=numax)
    return out
def bad(res):
    return [(r["A"], r["B"], k) for r in res for k, v in r["cols"].items() if v.get("lost", 0) != 0]
def read3(res):   # TABLE2 (E, commit 90c5a904) section 3: res = [pair N=24, pair N=36, pair N=48], coarse against fine
    assert [r["N"] for r in res] == [24, 36, 48] and [r["M_A"] for r in res] == [6, 9, 12] and [r["M_B"] for r in res] == [24, 54, 96]
    slow, ok = [], True
    for k in res[0]["cols"]:
        e = [r["cols"][k]["d_fix"] for r in res]; p1 = np.log(e[0]/e[1])/np.log(1.5); p2 = np.log(e[1]/e[2])/np.log(4/3)
        ok &= p1 >= 1.72 and p2 >= 1.72; slow += [k] if p1 <= 1.5 and p2 <= 1.5 else []; print("%-10s E %.4e %.4e %.4e  p1 %.3f p2 %.3f" % (k, *e, p1, p2))
    print("UNREADABLE: weight outside", bad(res)) if bad(res) else print("reading (gates of TABLE.md not checked here):", "passes" if ok else ("does not agree %s" % slow) if slow else "unreadable")
def read12(res):  # sections 1 and 2: res = three adjacent pairs of one grid (lines of TABLE.md)
    assert len(res) == 3 and res[0]["M_B"] == res[1]["M_A"] and res[1]["M_B"] == res[2]["M_A"]
    low, hi = [], True
    for k in res[0]["cols"]:
        d = [r["cols"][k]["d"] for r in res]; r1, r2 = d[0]/d[1], d[1]/d[2]; hi &= r1 >= 3.3 and r2 >= 3.3
        low += [k] if r1 <= 2.83 and r2 <= 2.83 else []; print("%-10s d %.4e %.4e %.4e  r1 %.3f r2 %.3f" % (k, *d, r1, r2))
    print("UNREADABLE: weight outside", bad(res)) if bad(res) else print("reading (gates of TABLE.md not checked here):", "agrees with 2nd order" if hi else ("does not agree %s" % low) if low else "unreadable")
if __name__ == "__main__":
    if sys.argv[1] in ("read3", "read12"):
        res = [r for f in sys.argv[2:] for r in json.load(open(f))]; (read3 if sys.argv[1] == "read3" else read12)(res); sys.exit()
    assert sys.argv[1] == "diff" and len(sys.argv) % 2 == 1
    res = [diff(sys.argv[i], sys.argv[i + 1]) for i in range(3, len(sys.argv), 2)]
    json.dump(res, open(sys.argv[2], "w"), indent=1); print("written", len(res))
