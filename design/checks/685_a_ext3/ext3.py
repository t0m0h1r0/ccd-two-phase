"""Diagnostic candidate "a" (LINES_EXT3.md e72fb2eb, #685): the extrapolation that ties an outer node to its 6 x 6 inner block uses, in every direction in which the node is 2 or more away from the block, the cubic through the 4 nearest nodes of the block instead of the quintic through all 6. Distance 0 and 1, the choice of the block, the constraints and the rules are unchanged. EXT3=0: off, the method as it is."""
import os, r2space as R
from fractions import Fraction
ON = int(os.environ.get("EXT3", 0)); _l = R.lagrange_int
def cubic(t):
    n = range(0, 4) if t < 0 else range(2, 6); o = [0]*6
    for k in n:
        v = Fraction(1)
        for m in n:
            if m != k: v *= Fraction(t - m, k - m)
        assert v.denominator == 1; o[k] = int(v)
    return o
def lagrange_int(t): return cubic(t) if R._dist(t, 0) >= 2 else _l(t)
if ON: R.lagrange_int = lagrange_int
def far(S):
    """outer nodes with a direction at distance >= 2 from their block, per phase: {phase: {node: (dx, dy)}}; from the tie table itself (the block is the 6 x 6 set of its partners)"""
    o = {}
    for p in "LH":
        o[p] = {}
        for j, tl in S.ext_rows[p][1].items():
            d = []
            for a in (0, 1):
                b = sorted({((q[0][a] - j[a] + S.N//2) % S.N) - S.N//2 for q in tl}); d.append(0 if b[0] <= 0 <= b[-1] else (b[0] if b[0] > 0 else -b[-1]))
            if max(d) >= 2: o[p][j] = tuple(d)
    return o
