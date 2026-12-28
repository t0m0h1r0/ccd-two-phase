"""V #1024: number of roots in the upper half plane by the argument principle, on a graded fixed mesh of the boundary; the largest single turn is printed (must stay well below pi).  python -I kazu.py
(first version, bisection of rectangles with an adaptive step, was stopped by the time limit of 200 s without output)"""
import os, sys, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from kon import D
M = mp.mpf; mp.mp.dps = 15; R, g, mu = M(".26"), M(".1"), M(".01")

def count(a, x0, x1, y0, y1, n=160):
    q = lambda p0, p1: [p0 + (p1-p0)*k/n for k in range(n)]
    up = [y0*(y1/y0)**(M(k)/n) for k in range(n)]                      # logarithmic in the height on the two sides
    pts = q(mp.mpc(x0, y0), mp.mpc(x1, y0)) + [mp.mpc(x1, y) for y in up] + q(mp.mpc(x1, y1), mp.mpc(x0, y1)) + [mp.mpc(x0, y) for y in reversed(up + [y1])][:-1]
    v = [D(p, *a) for p in pts]; r = [mp.arg(v[(k+1) % len(v)]/v[k]) for k in range(len(v))]
    return sum(r)/(2*mp.pi), max(abs(t) for t in r)

t0 = time.time()
for k, a in {"light 1000": (3, M("1e-3"), M(1), mu, mu, g, R), "heavy 1000": (3, M(1), M("1e-3"), mu, mu, g, R)}.items():
    for x0, x1, y0, y1 in ((-30, 10, 1, 30), (-30, 10, M(".2"), 100), (-150, 10, 1, 100)):
        c, m = count(a, M(x0), M(x1), M(y0), M(y1)); print(k, (x0, x1, float(y0), y1), "count", mp.nstr(c, 8), "largest turn", mp.nstr(m, 3), f"{time.time()-t0:.0f} s", flush=True)
