"""the value before the end projection as a FIELD on the stage space: 2 y_m - Pi_m y_n, y_n read at the same positions (Eulerian; Pi_m = rho-weighted fit on the stage space, own points of the stage space). Writes DIR/pre2.npz."""
import os, sys, numpy as np; dirs = sys.argv[1:]; sys.argv = ["tac.py", "--lib"]; src = open(os.environ["TAC"]).read(); import fastA, ext3; exec(src[:src.index("def check():")])
for d in dirs:
    a, s = np.load(d + "/s_000.npz"), np.load(d + "/st_001.npz"); P0, Pm = RM.space(a["c1"]), RM.space(s["cm"]); S0, Sm, Z = P0["S"], Pm["S"], Pm["Z"]; q = G.Pts(s["cm"], [(0, 0)]); B = q.B(Sm, (0, 0)); bad = 0.; v = {}
    for p in "LH": u, w, b = T3.vel(S0, p, a["y1"], *q.p[p][:2]); v[p] = np.concatenate([u, w]); bad = max(bad, float(q.p[p][2][b].sum()))
    old, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: v[p] - B[p] @ y for p in B}), np.zeros(Sm.ndof), 5); n = lambda f: float(np.sqrt(sum(T3.rho[p]*(q.w[p] @ f[p]**2) for p in "LH"))); np.savez(d + "/pre2.npz", c=s["cm"], y=2*s["ym"] - old, old=old)
    b1 = np.load(d + "/s_001.npz"); S1 = RM.space(b1["c1"])["S"]; x = {p: np.concatenate(T3.vel(S1, p, b1["y1"], *q.p[p][:2])[:2]) for p in "LH"}; f = {p: B[p] @ (2*s["ym"] - old) for p in "LH"}
    print(d, "points outside %.0e | fit of y_n: residual/size %.1e | max coefficient %.3e | |end value - (2ym - yn)| / |end value| %.2e" % (bad, n({p: v[p] - B[p] @ old for p in "LH"})/n(v), np.abs(2*s["ym"] - old).max(), n({p: x[p] - f[p] for p in "LH"})/n(x)))
