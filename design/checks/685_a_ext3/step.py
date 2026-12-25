"""first step at N = 48 (tau h^4 version, density ratio 100, centre placement) with EXT3 = 0 | 1. step.py OUT | step.py --tools"""
import sys, os, json, time, hashlib, numpy as np; A_ = sys.argv[1:]; sys.argv = ["tac.py", "--lib"]; TAC = os.environ["TAC"]; src = open(TAC).read(); t0 = time.time(); import fastA, ext3; exec(src[:src.index("def check():")]); R_ = T3.R
P = RM.space(c0); S, Z = P["S"], P["Z"]; fr = ext3.far(S)
if A_[0] == "--tools":
    ok = True; row = lambda n, v, g: (print("%-86s %s %s" % (n, v, "OK" if g else "NG")), g)[1]
    f = lambda t, k: sum(Fr*((i - 2)**k) for i, Fr in enumerate(ext3.cubic(t))); from fractions import Fraction
    ok &= row("cubic, distances 2..5 on both sides: degrees 0..3 reproduced exactly, degree 4 not", "", all(f(t, k) == (t - 2)**k for t in (-5, -4, -3, -2, 7, 8, 9, 10) for k in range(4)) and all(f(t, 4) != (t - 2)**4 for t in (-2, 7)))
    on, R_.lagrange_int = R_.lagrange_int, ext3._l; E5, _ = R_.build_ext(S, 1); f5 = ext3.far(S); R_.lagrange_int = ext3.lagrange_int; E3, _ = R_.build_ext(S, 1); f3 = ext3.far(S); R_.lagrange_int = on; E_ = {p: [S.off[p] + S.nodes[p][j] for j in f5[p]] for p in "LH"}; ch = np.nonzero(np.abs(E5 - E3).max(1) > 0)[0]
    ok &= row("rows of the tie matrix that change = nodes with a direction at distance >= 2", "%d %d (light %d, heavy %d)" % (len(ch), sum(map(len, E_.values())), len(E_["L"]), len(E_["H"])), set(ch.tolist()) == set(E_["L"]) | set(E_["H"]) and f5 == f3)
    def co(g): y = np.zeros(S.ndof); [y.__setitem__(S.off[p] + j, g((n[0] - N/2)/8., (n[1] - N/2)/8.)) for p in "LH" for n, j in S.nodes[p].items()]; return y
    cols = {p: S.ext_rows[p][0] for p in "LH"}
    def rep(E, g):
        y = co(g); x = np.zeros(E.shape[1])
        for p in "LH":
            for n, c in cols[p].items(): x[c] = 0. if n[0] == "const" else y[S.off[p] + S.nodes[p][n]]
        nr = [S.off[p] + S.nodes[p][n] for p in "LH" for n in f5[p] if all(abs(n[a] - N/2) < N/2 - 6 for a in (0, 1))]; return float(np.abs((E @ x - y)[nr]).max()/np.abs(y).max())
    a = max(rep(E3, lambda x, z: x**i*z**k) for i in range(4) for k in range(4)); b = max(rep(E3, lambda x, z: x**4), rep(E3, lambda x, z: z**4)); c = max(rep(E5, lambda x, z: x**i*z**k) for i in range(6) for k in range(6)); ok &= row("far nodes: degree <= 3 (new), degree 4 (new), degree <= 5 (as it is)", "%.1e %.1e %.1e" % (a, b, c), a < 1e-12 and b > 1e-4 and c < 1e-9)
    from collections import Counter; print("record: distances of the far nodes:", {p: dict(Counter(f5[p].values())) for p in "LH"}); print("TOOLS OK" if ok else "TOOLS NG"); sys.exit()
q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], 0.)) for p in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); del q, B; out = A_[0]; os.makedirs(out)
stop.LOG.clear(); D.RESID.clear(); D.ZEX.update(z=z0, t=0.); D.STAGE.update(t=TAU/2, z=z0, save=out + "/st_001.npz"); P1, y1, inf = T3.step(P, y, A0, 0.); np.savez(out + "/s_000.npz", c1=c0, y1=y); np.savez(out + "/s_001.npz", c1=P1["c"], y1=y1); r = np.abs(evalz(P1["c"], np.arange(0, NC, 1/64), 1))*N
json.dump(dict(N=N, NC=NC, ext3=ext3.ON, density_ratio=D.r, tau=TAU, far_nodes={k: {p: len(v) for p, v in ext3.far(s_).items()} for k, s_ in (("start", S), ("end", P1["S"]))}, E_step=inf["E_step"], dsurf=inf["dsurf"], work=inf["work"], bad_w=inf["bad_w"], ratio=[float(r.min()), float(r.max())], lines={z: stop.line(z) for z in ("curve", "solve", "theta", "map")}, reached={z: max(v) for z, v in stop.LOG.items() if not z.endswith("_it")}, sha256={os.path.basename(f): hashlib.sha256(open(f, "rb").read()).hexdigest()[:12] for f in (TAC, stop.__file__, ext3.__file__, __file__)}, secs=time.time() - t0), open(out + "/info.json", "w"), default=float); print("done", out, "%.0fs" % (time.time() - t0))
