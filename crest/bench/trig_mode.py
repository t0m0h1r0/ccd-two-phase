"""The trigonometric evaluation by FFT + 16-point kernel (fastpy.py of #729) with the middle mode n/2 treated as the tool does (its coefficient is added to the constant). Import after fastpy."""
import theta, fastpy; e = fastpy.ev
def ev(s, p, d=0, F=None):
    F = s.F if F is None else F; m = s.__dict__.setdefault("_ny", {}); h = m.get(id(F))
    if h is None or h[0] is not F: G = F.copy(); G[0] += G[s.n//2]; G[s.n//2] = 0; h = m[id(F)] = (F, G)
    return e(s, p, d, h[1])
theta.Curve.ev = ev
