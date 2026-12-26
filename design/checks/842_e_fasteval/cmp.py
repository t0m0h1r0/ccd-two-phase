"""E: cmp.py ORIG.npz FAST.npz N -> the quantities of LINES.md and the word."""
import sys, numpy as np, scipy.linalg as sl
o, f, N = np.load(sys.argv[1]), np.load(sys.argv[2]), int(sys.argv[3]); TAU = .075/{24: 24, 48: 96}[N]; line = .1*.01*TAU/N**4
for k in ("lutL", "lutH", "lut1L", "lut1H"): assert np.array_equal(o[k], f[k]), "dof order differs: " + k
Z, Mr = o["Zm"], o["Mrm"]; H = sl.cho_factor(Z.T @ Mr @ Z)
dual = lambda r: float(np.sqrt(max((Z.T @ r) @ sl.cho_solve(H, Z.T @ r), 0)))
nrm = lambda v, M: float(np.sqrt(max(v @ (M @ v), 0)))
v = {"Q1 mass action (load / gram)": max(dual(f["q1a"] - o["q1a"]), dual(f["q1b"] - o["q1b"])), "Q2 viscous action": dual(f["q2"] - o["q2"]), "Q3 load": dual(f["q3"] - o["q3"]),
     "Q4 stage field y_m": nrm(f["ym"] - o["ym"], Mr), "Q4 end field y_1": nrm(f["y1"] - o["y1"], o["Mr1"]), "Q5 curve c_1": float(np.abs(f["c1"] - o["c1"]).max()),
     "Q6 interpolant: fast - direct sum": float(f["q6"][:, 0].max()), "Q7 carried points": max(float(np.abs(f["X_" + p] - o["X_" + p]).max()) for p in "LH")}
print("N =", N, "line L = %.3e" % line)
for k, x in v.items(): print("  %-36s %.3e  %s" % (k, x, "<= L" if x <= line else "OVER"))
print("  (record) original interpolant - direct sum %.3e | entries: max |dM| %.1e of %.1e, max |dA| %.1e of %.1e" % (f["q6"][:, 1].max(), np.abs(f["SmM"] - o["SmM"]).max(), np.abs(o["SmM"]).max(), np.abs(f["SmA"] - o["SmA"]).max(), np.abs(o["SmA"]).max()))
print("  word:", "same" if all(x <= line for x in v.values()) else "different values appear")
