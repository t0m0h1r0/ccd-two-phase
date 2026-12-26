"""stop lines proportional to tau h^4 ((Q) of note 187, 5.1), laid over the present step (import after fastA). Lines CQ tau h^4, CQ = .01 (curve and maps: min of today's fixed line and CQ tau h^4; Theta: CQ tau h^4 alone, repeated until reached, at most 6 times: today's 1e-12 with 3 repeats was not reached at N = 24);
a line that is not reached stops the run (RuntimeError), nothing is accepted above it. LOG holds, per call, the value reached, for the floor.
curve: max |v - phi(v)| (it enters R only through the force of the stage, with a factor tau sigma/2 N: the line is on the safe side); solves (stage, end projection): dual mass norm of the residual on the constrained space;
Theta: max |e_n| at the samples, per phase, both phases together <= line; midpoint maps: last change (already at round-off)."""
import inspect, math, os, numpy as np, theta, r3t as T
D, T3, RM, G = T.D, T.T3, T.RM, T.G; CQ = float(os.environ.get("CQ", .01)); LOG = {}; DEEP = int(os.environ.get("DEEP", 0))   # DEEP: floor test, every iteration goes on past its line
def u(): return D.TAU/D.N**4
def line(k): return min(dict(curve=1e-13*T3.a, solve=math.inf, theta=math.inf, map=8.9e-16)[k], CQ*u()/(math.sqrt(2*math.pi*T3.a)*2 if k == "theta" else 1))
def note(k, v, ok=True):
    LOG.setdefault(k, []).append(float(v))
    if not ok: raise RuntimeError(f"stop line not reached: {k} {v:.2e} > {line(k):.2e} (N = {D.N})")
src = inspect.getsource(T3.__dict__["_step_src"] if "_step_src" in T3.__dict__ else T._step)
def rep(a, b):
    global src; assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
rep("if dc <= 1e-13: break", "STOP.note('curve_it', dc*a)\n            if dc*a <= STOP.line('curve') and not (STOP.DEEP and its < 12): break")
rep("lam, c1 = RM.area_newton(cvec(c0) + tau*(Km @ ym), dm, A0); dc = float(np.abs(cvec(c1) - v).max())/a", "lam, c1 = RM.area_newton(cvec(c0) + tau*(Km @ ym), dm, A0); dc = float(np.abs(cvec(c1) - v).max())/a; STOP.note('curve', dc*a, dc*a <= max(STOP.line('curve'), 4e-16) if STOP.DEEP else dc*a <= STOP.line('curve'))")
import sys; T3.STOP = sys.modules[__name__]; exec(compile(src, "step_with_lines", "exec"), T3.__dict__); T._step = T3.step; T3.step = T.step
_in = T._solve
def solve(Gm, Z, res, y, n=4):
    y1, h = _in(Gm, Z, res, y, n); P = T.SP[id(Z)]; S = P["S"]
    if "Mr" not in P: w = np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"]); P["Mr"] = T.sl.cho_factor(Z.T @ (w[:, None]*S.M) @ Z)
    nrm = lambda y: float(np.sqrt(max((r := Z.T @ res(y)) @ T.sl.cho_solve(P["Mr"], r), 0.))); v = nrm(y1); more = 0
    while (v > line("solve") or DEEP) and more < (4 if not DEEP else 2):
        y2, _ = _in(Gm, Z, res, y1, 2); v2 = nrm(y2); more += 1
        if v2 < v: y1, v = y2, v2
    note("solve", v, v <= line("solve")); return y1, h
T._solve = solve
_f = T._fit
def fit(z, c, W, pts, tol=None, nmax=None):
    t = line("theta"); o = _f(z, c, W, pts, tol=0. if DEEP else t, nmax=5 if DEEP else 6); LOG.setdefault("theta_it", []).append([float(x) for x in o[1]]); note("theta", o[1][-1], bool(o[1][-1] <= t or DEEP)); return o
T._fit = fit
_fl = T3.flow
def flow(*a, **k):
    o = _fl(*a, **k); note("map", o[2], o[2] <= max(line("map"), 0.) or o[2] < 8.9e-16); return o
T3.flow = flow
