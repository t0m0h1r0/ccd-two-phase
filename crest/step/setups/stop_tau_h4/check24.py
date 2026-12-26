"""check24.py DIR: the values of the run (density ratio 100, N = 24, 24 steps) at T/3, 2T/3, T against the kept run n24 (2026-12-25). Standard library only. Exit 0 if every value is inside its line, 1 if not, 2 if the run did not end or the setting is another one."""
import json, sys
REF = {8: (0.0003429880525810909, 0.0001240420611303498, 0.00029251951276274403, 0.1854248639923917), 16: (0.0007544167565688365, 0.0007009699788224544, 0.0009408508529254588, 0.17850040710432727), 24: (0.0013901711098298617, 0.0021525474306115654, 0.0021309011528699495, 0.1717583507080146)}
NAME = ("velocity error, light phase (drop), L2", "velocity error, heavy phase, L2", "interface, largest distance", "kinetic energy"); LINE = (1e-8, 1e-8, 1e-8, 1e-12); AREA = 0.2123716633826661
L = [json.loads(l) for l in open(sys.argv[1] + "/log")]; h = L[0]["head"]; want = dict(N=24, Nc=16, M=24, r=100., mmu=1., R=.26, center=[.5473, .5119], SGM=.1, theta=.08, CASE="tgs", shift=0.)
if any(h[k] != v for k, v in want.items()) or not L[-1].get("done"): print("another setting, or the run did not end:", {k: h[k] for k in want}, L[-1]); sys.exit(2)
R = {q["rec"]["k"]: q["rec"] for q in L if "rec" in q}; lines = next(q["lines"] for q in L if "lines" in q); bad = 0
for k, ref in REF.items():
    r = R[k]
    for n, a, b, t in zip(NAME, (r["e_L"]*r["un_L"], r["e_H"]*r["un_H"], r["e_G"], r["E"]), ref, LINE): d = abs(a/b - 1); bad += d > t; print(f"step {k:2d}  {n:40s} {a:.10e}  kept {b:.10e}  relative difference {d:.1e}  {'ok' if d <= t else 'OUTSIDE ' + str(t)}")
d = max(abs(r["area"]/AREA - 1) for r in R.values()); bad += d > 1e-12; print("area, every step: relative difference %.1e" % d)
o = max(r["bad_w"] for r in R.values() if "bad_w" in r); bad += o != 0; print("points outside the space (weight):", o)
s = [k for k, r in R.items() if "stop" in r and any(r["stop"][q] > v*(1 + 1e-9) for q, v in lines.items())]; bad += len(s); print("steps over a stop line:", s); sys.exit(bool(bad))
