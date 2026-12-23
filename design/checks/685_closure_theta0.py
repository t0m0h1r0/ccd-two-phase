"""#685: label closure at theta = 0 (B's closure.py, part 1), recomputed with ball arithmetic.  The line lies on a grid line; the cells of the one column that touches it from
inside may be full or not.  Two changes: F = an interval of w cells, or everything but an interval of w cells (w = 0..W).  Three changes (tangent parallel to the grid line
at an inflection point, C 8000949836): half-line in, x cells out, y cells in, half-line out, x, y = 1..W3, and its mirror image; W3 exceeds the reach of J plus 6 nodes.  Only the nodes at d = 2 are tied with a nonzero trace (d <= 1: inside;
d >= 3: no trace).  m = c * max |t|_* over the patches of least (Lambda, distance), c^2 = (phi~(2)^2 + phi~'(2)^2) int phi~^2 exactly, |t|_* from 685_arb_check.Tie at theta = 0,
r in [r0 - HR, r0 + HR]; A, B: sums of upper bounds (doubles, inflated), J outwards.   usage: python 685_closure_theta0.py HR r0 [r0 ...]"""
import sys, math, importlib, numpy as np
from fractions import Fraction as F
C = importlib.import_module("685_arb_check"); arb, Z, W, FAR, W3 = C.arb, C.ZERO, 110, 60, 44; LAM = (1, 63, 321, 1023); dist = lambda o: 0 if -5 <= o <= 0 else (o if o > 0 else -o - 5)
PT = sorted((LAM[dist(x)]*LAM[dist(y)], dist(x) + dist(y), x, y) for x in range(-8, 4) for y in range(-8, 4) if 0 < dist(x) + dist(y))
lam = lambda o: sum(abs(math.prod((F(-o - m, k - m) for m in range(6) if m != k), start=F(1))) for k in range(6)); assert all(lam(o) == LAM[dist(o)] for o in range(-8, 4)), "Lebesgue sums"
sq = sum((a*b*F(1, i + j + 1) for p in C.PIECE for i, a in enumerate(p) for j, b in enumerate(p)), F(0)); c2 = (F(1, 90)**2 + F(1, 20)**2)*sq                     # phi~(2) = 1/90, phi~'(2) = -1/20
def main(HR, r, hs):
    c = C.A(c2).sqrt(); T = {}
    def tie(o):
        if o not in T: t = C.Tie(o, Z, Z, C.A(F(r)), C.A(F(HR)), hs); T[o] = (float((c*t(arb(2), arb(2))).upper())*(1 + 1e-15), float(t.J[0].lower()) - 1e-9, float(t.J[1].upper()) + 1e-9)
        return T[o]
    def value(full, a, b, tag):                                            # nodes a..b; the pattern is constant beyond
        inside = {x: any(full(x + q) for q in range(-3, 3)) for x in range(a - 20, b + 21)}; X = [x for x in range(a, b + 1) if not inside[x]]; V = []
        for x in X:
            ok = [k for k in PT if 2 + k[2] + 5 <= 1 or (2 + k[2] + 5 == 2 and all(inside[x + k[3] + q] for q in range(6)))]; k0 = ok[0][:2]; v = [tie(k[2:]) for k in ok if k[:2] == k0]; V.append((max(t[0] for t in v), x + min(t[1] for t in v), x + max(t[2] for t in v)))
        if not V: return (0.,)
        m, lo, hi = map(np.array, zip(*V)); x = np.array(X); q = np.sqrt(np.outer(m, m)); return (math.sqrt((q*(np.abs(x[:, None] - x) < 6)).sum(1).max()*(q*((hi[:, None] > lo) & (lo[:, None] < hi))).sum(1).max())*(1 + 1e-12), float(m.max())) + tag
    two = max(value(lambda j: (0 <= j < w) != hole, -FAR, w + FAR, ("all but" if hole else "interval", w)) for hole in (False, True) for w in range(W + 1))
    f3 = lambda x, y: lambda j: j < 0 or x <= j < x + y; three = max(value(f3(x, y), -FAR, x + y + FAR, (x, y)) for x in range(1, W3 + 1) for y in range(1, W3 + 1)); mir = max(value(lambda j: f3(x, y)(-1 - j), -x - y - FAR, FAR, (x, y)) for x in range(1, W3 + 1) for y in range(1, W3 + 1))
    reach = max(t[2] for t in T.values()) - min(t[1] for t in T.values()); assert reach + 6 < W3 + 1 or reach < W3
    print("theta = 0, r %s +- %s, phase step %g: two changes sqrt(AB) <= %.6f (m <= %.6f, %s %d) | three changes <= %.6f (m <= %.6f, out %d, in %d); mirror image <= %.6f | patches %d, reach of J %.1f, hulls %d" % (r, HR, hs, *two, *three, mir[0], len(T), reach, C.COUNT["hull"]), flush=True)
if __name__ == "__main__":
    for hs in (2.5e-3, 1.25e-3):
        for r in sys.argv[2:]: main(sys.argv[1], r, hs)
