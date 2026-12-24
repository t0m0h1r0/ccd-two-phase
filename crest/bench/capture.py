"""Real inputs of the cluster, taken from a saved state of series T (only c and y are read; no error value). Usage: capture.py <state.npz> <out.npz>; environment as series T."""
import sys; sys.path[:0] = __import__("os").environ["CREST_TOOL_PATH"].split(":")
import numpy as np, r3o2 as D, ba
T3, RM, G = D.T3, D.RM, D.G; D.setup(); f = np.load(sys.argv[1]); c, y0 = f["c"], f["y"]; P0 = RM.space(c); S0 = P0["S"]
Pm = RM.space(T3.cfrom(T3.cvec(c) + D.TAU/2*(P0["Kst"] @ y0))); Sm = Pm["S"]; q = G.points(c, [(0, 0)], T3.NGQ); o = dict(N=D.N, NC=D.NC, tau=D.TAU, F=ba.F, y0=y0, nd0=S0.ndof, ndm=Sm.ndof, c=c, cm=Pm["c"])
for ph in "LH":
    x, z, w = q[ph]; o.update({f"{ph}_x": x, f"{ph}_z": z, f"{ph}_w": w, f"{ph}_rho": T3.rho[ph]})
    for n, S in (("0", S0), ("m", Sm)): o[f"{ph}_lut{n}"] = S.lut[ph].astype(np.int64); o[f"{ph}_off{n}"] = S.off[ph]
np.savez(sys.argv[2], **o); print({k: (v.shape if hasattr(v, "shape") else v) for k, v in o.items() if k[-2:] in ("_x", "dm", "0") or k in ("N", "ndm")})
