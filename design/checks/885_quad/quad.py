"""Remainder of the quadrature of the mass difference on saved states (TABLE 545fe97d, design/checks/885_e_quad/TABLE.md; user #145 8112336006 (3)).
The scheme, the maps, the curve and the fields are not touched: only the rule of the mass term is replaced. The run's rule, the maps and the norms are the code of the residual gate itself (its text is
executed, `one` hands back its locals). The reference: the same pieces (uncut cells, strips of the cut cells) cut into s x s equal parts in their reference coordinates, the same Gauss count in each part.
quad.py tools GATE DIR k         : tool rows 1-5 of the table and row 6 (mine), rows 5-6 on step k of the record DIR; prints them, no value of delta.
quad.py count GATE DIR OUT k[:8] ... : one JSON line per step into OUT (s = 4; k:8 also s = 8). The terminal gets only 'written' and the seconds.
The sums over the points are done by kernel.c (KERNEL = its shared object; built by go.sh): the numpy form took 225 s for one step at N = 24, s = 4 (about 6 core hours for the table); `loads` is that form and is kept for tool row 6.
GATE = the gate script that wrote DIR/gate.jsonl; its Theta (stop line) is the one used here."""
import sys, os, json, time, numpy as np, scipy.linalg as sl
MODE, GATE, DIR = sys.argv[1:4]; REST = sys.argv[4:]; CH = 200000
def load_gate():
    src = open(GATE).read()
    if "runpy" in src: import fastA, stop; path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(GATE))), "ta_gate.py"); src = open(path).read()      # gate.py: the body with the run's stop lines
    else: path = os.path.abspath(GATE)
    a, b = src.split("\nwith open(D_ +"); assert a.count("return o") == 2 and a.endswith("return o"); a = a[:-len("return o")] + "return o, dict(locals())"
    sys.argv = ["gate", DIR]; ns = dict(__file__=path, __name__="gate"); exec(compile(a, path, "exec"), ns); return ns
g = load_gate(); G, RM, T3, D, R = g["G"], g["RM"], g["T3"], g["D"], g["R_"]; TAU, N, NC, M, rho = g["TAU"], g["N"], g["NC"], g["M"], g["rho"]
import theta; SEQ = []; _one, _fit = theta.one, theta.fit
def one_rec(Gc, e, W, x):
    if x is Gc.z: SEQ[-1].append((Gc, e, W))
    return _one(Gc, e, W, x)
def fit_rec(*a, **k): SEQ.append([]); return _fit(*a, **k)
theta.one, theta.fit = one_rec, fit_rec
_g = R.gauss
def rule(c, s):
    """points of the gate's construction with every 1-D Gauss rule replaced by the same rule in s equal parts."""
    def comp(n):
        if n % s: return _g(n)
        x, w = _g(n//s); return (np.arange(s)[:, None] + x[None, :]).ravel()/s, np.tile(w/s, s)
    R.gauss = comp
    try: return G.points(c, [(0, 0)], T3.NGQ*s, NGCT*s)
    finally: R.gauss = _g
NGCT = G.points.__defaults__[1]; assert T3.NGQ == 12 and NGCT == 24
BADW = [0.]
def loads(pts, S0, y0, Sm, ym, S1=None, y1=None, seq=None, tau=None):
    """load vectors of  y_n(x) - y_m(X)  on Sm at X and of  2 y_m(X) - y_n(x) - y_{n+1}(X1)  on S1 at X1 (weights w rho), in chunks."""
    tau = TAU if tau is None else tau; a = np.zeros(Sm.ndof); b = np.zeros(S1.ndof) if S1 is not None else None
    for p in "LH":
        x_, y_, w_ = pts[p]
        for i in range(0, len(x_), CH):
            x, y, w = x_[i:i + CH], y_[i:i + CH], w_[i:i + CH]; w2 = rho[p]*np.tile(w, 2); u, v, b0 = T3.vel(S0, p, y0, x, y); V0 = np.concatenate([u, v]); X, Y, _, _, b1 = T3.flow(S0, p, y0, x, y, tau/2); B, b2 = G.bmat(Sm, p, X, Y); Vm = B @ ym; a += B.T @ (w2*(V0 - Vm)); BADW[0] += float(w[b0 | b1 | b2].sum()); del B
            if S1 is None: continue
            X, Y, _, _, b1 = T3.flow(Sm, p, ym, x, y, tau); z = X + 1j*Y
            for Gc, e, W in seq[p]: z = _one(Gc, e, W, z)
            B, b2 = G.bmat(S1, p, z.real, z.imag); b += B.T @ (w2*(2*Vm - V0 - B @ y1)); BADW[0] += float(w[b1 | b2].sum()); del B
    return a, b
import ctypes as ct, fastA, fastpy
LIB = ct.CDLL(os.environ["KERNEL"]); FA = lambda x, t: np.ascontiguousarray(x, dtype=t); dp = lambda x: x.ctypes.data_as(ct.c_void_p)
class Fld(ct.Structure): _fields_ = [("n", ct.c_long), ("H", ct.c_long), ("nd", ct.c_long), ("off", ct.c_long), ("Y", ct.c_void_p), ("miss", ct.c_void_p), ("lut", ct.c_void_p), ("ux", ct.c_double), ("uy", ct.c_double)]
class Th(ct.Structure): _fields_ = [("n", ct.c_long), ("W", ct.c_double), ("cc", ct.c_double)] + [(q, ct.c_void_p) for q in ("z", "g0", "g1", "g2", "q0", "q1", "K")]
B0_, B1_ = FA(fastA.FD[0], float), FA(fastA.FD[1], float); LIB.basis(dp(B0_), dp(B1_)); LIB.loads.restype = ct.c_double; KEEP = []
def fld(S, p, y):
    n = S.N; q = S.lut[p]; ix = np.ix_(*[np.arange(-2, n + 3) % n]*2); Y = FA(np.where(q >= 0, y[S.off[p] + np.maximum(q, 0)], 0.)[ix], float); m = FA((q < 0)[ix], np.int8); l = FA(q, np.int64); nd = len(S.nodes[p]); H = p == "H"; u = y[S.off[p] + nd:S.off[p] + nd + 2] if H else (0., 0.)
    KEEP.append((Y, m, l)); return Fld(n, H, nd, S.off[p], Y.ctypes.data, m.ctypes.data, l.ctypes.data, u[0], u[1])
def th(Gc, e, W):
    """tables of one map of theta.one: the lines of theta.one up to its point part."""
    n = Gc.n; ds = np.abs(Gc.d1); ep = (e - (e*ds).sum()/ds.sum())*ds; Fe = np.fft.fft(ep)/n; k = np.fft.fftfreq(n, 1/n); FE = np.zeros_like(Fe); FE[k != 0] = Fe[k != 0]/(1j*k[k != 0])
    v = [FA(Gc.z, complex)] + [FA(fastA.tabs(Gc, d), complex) for d in (0, 1, 2)] + [FA(fastA.tabs(Gc, 0, F), complex) for F in (Fe, FE)] + [FA(fastpy.COEF, float)]; assert v[-1].shape == (18, 16) and all(len(x) == 4*n for x in v[1:6]); KEEP.append((v, Fe, FE)); return Th(n, W, Gc.cc, *(x.ctypes.data for x in v))
def cloads(pts, S0, y0, Sm, ym, S1=None, y1=None, seq=None, tau=None, X1=None):
    tau = TAU if tau is None else tau; a = np.zeros(Sm.ndof); b = np.zeros(S1.ndof) if S1 is not None else np.zeros(1); KEEP.clear()
    for p in "LH":
        x, y, w = (FA(v, float) for v in pts[p]); f0, fm = fld(S0, p, y0), fld(Sm, p, ym); f1 = fld(S1, p, y1) if S1 is not None else None; t = [th(*q) for q in seq[p]] if seq else []; T = (Th*max(len(t), 1))(*t); o = np.zeros((len(x), 2)) if X1 is not None else None
        BADW[0] += LIB.loads(ct.c_long(len(x)), dp(x), dp(y), dp(w), ct.c_double(rho[p]), ct.c_double(tau), ct.byref(f0), ct.byref(fm), ct.byref(f1) if f1 else None, ct.c_long(len(t)), T, dp(a), dp(b), dp(o) if o is not None else None)
        if o is not None: X1[p] = o
    return a, (b if S1 is not None else None)
def dual(L, rz): t = rz - L["T_"] @ np.linalg.solve(L["Ez"].T @ L["T_"], L["Ez"].T @ rz); w = np.linalg.solve(L["Kz"], t); return float(np.sqrt(max(w @ t, 0)))
def norms(L, d, d1): r1 = L["P1"]["Z"].T @ d1; return dict(eta=dual(L, L["Z"].T @ d), m=float(np.abs(L["E"].T @ d).sum()), qend=float(np.sqrt(max(r1 @ sl.solve(L["H1"], r1, assume_a="pos"), 0))))
def gate_line(k):
    for l in open(DIR + "/gate.jsonl"):
        o = json.loads(l)
        if o["k"] == k: return {q: o[q] for q in ("k", "eta", "m", "qend")}
def step(k):
    SEQ.clear(); o, L = g["one"](k); assert len(SEQ) == 2; ga = gate_line(k); rel = {q: abs(o[q]/ga[q] - 1) for q in ("eta", "qend")}; q = L["q"]; run = (q.load(L["Bm"], {p: L["V0"][p] - L["Vm"][p] for p in "LH"}), q.load(L["B1"], {p: 2*L["Vm"][p] - L["V0"][p] - L["B1"][p] @ L["y1"] for p in "LH"}))
    for u in ("Bm", "B0", "B1", "X", "xx", "V0", "Vm", "e", "Mm", "e_"): L.pop(u, None)
    return o, L, ga, rel, q, run, dict(zip("LH", SEQ))
def wsum(q, p): return max(abs(p[a][2].sum()/q.p[a][2].sum() - 1) for a in "LH")
def count(out, ks):
    with open(out, "w") as f:
        for a in ks:
            k, e8 = int(a.split(":")[0]), a.endswith(":8"); t0 = time.process_time(); o, L, ga, rel, q, run, seq = step(k); t1 = time.process_time(); r = dict(k=k, N=N, M=M, tau=TAU, rho=1/rho["L"], gate=ga, own={u: o[u] for u in ("eta", "m", "qend")}, rel=rel, nrun=sum(len(v[2]) for v in q.p.values()), secs_gate=t1 - t0); dd = {}
            for s in (4, 8)[:1 + e8]:
                t0 = time.process_time(); BADW[0] = 0.; p = rule(L["cp"], s); a_, b_ = cloads(p, L["S0"], L["y0"], L["Sm"], L["ym"], L["S1"], L["y1"], seq); dd[s] = (a_ - run[0], b_ - run[1]); r["s%d" % s] = dict(**norms(L, *dd[s]), wsum=wsum(q, p), bad_w=BADW[0], npts=sum(len(v[2]) for v in p.values()), secs=time.process_time() - t0); del p
            if e8: r["d48"] = norms(L, dd[8][0] - dd[4][0], dd[8][1] - dd[4][1])
            f.write(json.dumps(r) + "\n"); f.flush(); print("step", k, "cpu %.0f" % sum([r["secs_gate"]] + [r[u]["secs"] for u in ("s4", "s8") if u in r]), flush=True)
    print("written")
def tools(k):
    ok = []; say = lambda n, c, t: (ok.append(bool(c)), print("row %s %s  %s" % (n, "ok " if c else "OUT", t), flush=True))
    P = RM.space(g["c0"]); S = P["S"]; rng = np.random.default_rng(1); y = P["Z"] @ rng.standard_normal(P["Z"].shape[1]); q = g["pts"](g["c0"]); r4, r8 = rule(g["c0"], 4), rule(g["c0"], 8); no = {"L": [], "H": []}; sc = float(np.abs(y).max())*S.N
    full = lambda p: cloads(p, S, 0*y, S, y, tau=0.)[0]; base = full(q.p); big = float(np.abs(base).max())
    v = [float(np.abs(x).max())/big for x in (*cloads(q.p, S, y, S, y, S, y, no, 0.), *cloads(r4, S, y, S, y, S, y, no, 0.))]; say(1, max(v) < 1e-13, "y_m = y_n = y_{n+1}, identity map: |load|/|mass load of y| (run stage, end; s=4 stage, end) " + " ".join("%.1e" % x for x in v))
    gs, ws = _g(12); res = []
    for d in (.0023, .0075, .02, .0375, .05, .075, .3, .61):
        e = [abs(sum((ws/s) @ np.maximum(d - (i + gs)/s, 0)**2 for i in range(s)) - d**3/3)/(d**3/3) for s in (1, 4, 8)]; res.append(e)
    dd = np.linspace(0, .61, 6101)[1:]; mx = [[max(abs(sum((ws/s) @ np.maximum(d - (i + gs)/s, 0)**2 for i in range(s)) - d**3/3) for d in dd[dd <= top]) for s in (1, 4, 8)] for top in (.0750001, .61)]
    say(2, all(m[2] < m[1] < m[0] for m in mx), "kink (d - x)_+^2, 12 points in 1 | 4 | 8 parts, largest error over 0 < d <= .075: %.1e|%.1e|%.1e ; <= .61: %.1e|%.1e|%.1e ; error/(d^3/3) at d = .0023 (just inside the first point .002305 of s = 4: not seen) .0075 .02 .0375 .05 .075 .3 .61: " % (*mx[0], *mx[1]) + "; ".join("%.0e|%.0e|%.0e" % tuple(e) for e in res))
    v = [float(np.abs(full(p) - base).max())/big for p in (r4, r8)]; say(3, max(v) < 1e-12, "piecewise polynomial field (no transport), mass load, s = 4, 8 against the run's rule: " + " ".join("%.1e" % x for x in v))
    v = [wsum(q, p) for p in (r4, r8)]; say(4, max(v) < 1e-12, "weights per phase, s = 4, 8: " + " ".join("%.1e" % x for x in v)); n = [sum(len(u[2]) for u in p.values()) for p in (q.p, r4, r8)]; print("points", n, "bad_w", BADW[0])
    del r4, r8; o, L, ga, rel, q, run, seq = step(k); say(5, max(rel.values()) < 1e-8, "step %d of the record: own/gate eta %.6e/%.6e (rel %.1e), qend %.6e/%.6e (rel %.1e)" % (k, o["eta"], ga["eta"], rel["eta"], o["qend"], ga["qend"], rel["qend"]))
    X1 = {}; h4 = N**-4.; R = lambda v: float(np.sqrt(M/TAU)*v["eta"] + M*(v["m"] + v["qend"]))/h4; a, b = cloads(q.p, L["S0"], L["y0"], L["Sm"], L["ym"], L["S1"], L["y1"], seq, X1=X1); v = norms(L, a - run[0], b - run[1]); dx = max(float(np.abs(X1[p][:, i] - L["X1"][p][i]).max()) for p in "LH" for i in (0, 1))
    c, d = loads(q.p, L["S0"], L["y0"], L["Sm"], L["ym"], L["S1"], L["y1"], seq); u = norms(L, c - run[0], d - run[1]); say(6, dx < 1e-13 and R(v) < 1e-3*.1, "kernel.c with the run's points against the gate's own arrays: carried points %.1e, loads eta %.1e m %.1e qend %.1e = %.1e h^4 in R (numpy form %.1e h^4)" % (dx, v["eta"], v["m"], v["qend"], R(v), R(u)))
    print("TOOLS", "ALL OK" if all(ok) else "OUT")
if MODE == "tools": tools(int(REST[0]))
else: count(REST[0], REST[1:])
