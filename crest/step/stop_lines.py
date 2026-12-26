"""Stop lines of the iterations proportional to tau h^4 (condition (Q), note 187 5.1; #685 8051400553), laid over any build of version.py after loading. The discrete equations are not changed: only where an iteration ends.
  curve   Newton on the end curve: max |v - phi(v)|        <= min(1e-13 R0, CQ tau h^4)
  solve   stage and end projection: dual mass norm of the residual on the constrained space <= CQ tau h^4, extra corrections until reached (at most 4 x 2)
  theta   largest gap at the samples, per phase            <= CQ tau h^4/(2 sqrt(2 pi R0)), repeated until reached (at most 6 times)
  map     midpoint maps, last change                       <= min(8.9e-16, CQ tau h^4)
CQ = .01. A line that is not reached raises NotReached: nothing above its line is accepted. Every step records inf["stop"] = the values reached, inf["stop_lines"] = the lines.
The former lines ("fixed": curve 1e-13 R0; 5 and 3 corrections, no line; theta 1e-12, at most 3 repeats, no mark when missed) stay available: CREST_STOP=fixed."""
import ast, math, os, sys
CQ = .01; LOG = {}; ON = False
class NotReached(RuntimeError): pass
def line(k):
    D = sys.modules["r3o2"]; R0 = D.T3.a; u = CQ*D.TAU/D.N**4
    return min(1e-13*R0, u) if k == "curve" else u if k == "solve" else u/(2*math.sqrt(2*math.pi*R0)) if k == "theta" else min(8.9e-16, u)
def note(k, v):
    LOG.setdefault(k, []).append(float(v))
    if not v <= line(k): raise NotReached(f"stop line not reached: {k} {v:.2e} > {line(k):.2e} (N = {sys.modules['r3o2'].N})")
def install():
    global ON
    if ON: return
    ON = True; import r3t as T; D, T3, G = T.D, T.D.T3, T.G; inner, fit0, flow0 = G.solve, T._fit, T3.flow; ps = sys.modules.get("patch_sparse")
    text = ps.src if ps else open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "r3r_d.py")).read()      # the step as this build loaded it
    src = ast.get_source_segment(text, next(f for f in ast.parse(text).body if isinstance(f, ast.FunctionDef) and f.name == "step"))
    for a, b in (("if dc <= 1e-13: break", "if dc*a <= STOP.line('curve'): break"), ("dc = float(np.abs(cvec(c1) - v).max())/a", "dc = float(np.abs(cvec(c1) - v).max())/a; STOP.note('curve', dc*a)")):
        assert src.count(a) == 1, a; src = src.replace(a, b)
    outer = T3.step; T3.STOP = sys.modules[__name__]; exec(compile(src, "r3r_d.step with the lines of stop_lines.py", "exec"), T3.__dict__); T._step = T3.step
    def step(*a): LOG.clear(); P1, y1, inf = outer(*a); inf.update(stop={k: max(v) for k, v in LOG.items()}, stop_lines={k: line(k) for k in LOG}); return P1, y1, inf
    T3.step = step
    def solve(Gm, Z, res, y, n=4):
        y1, h = inner(Gm, Z, res, y, n); more = 0
        while T.REC[-1] > line("solve") and more < 4:                  # T.REC: the dual mass norm of the residual left, recorded by every build after each solve
            q, r = T.REC[-1], D.RESID[-1]; y2, _ = inner(Gm, Z, res, y1, 2); q2, r2 = T.REC.pop(), D.RESID.pop(); more += 1
            if q2 < q: y1 = y2; T.REC[-1], D.RESID[-1] = q2, r2
        note("solve", T.REC[-1]); return y1, h
    G.solve = solve
    def fit(z, c, W, pts, tol=None, nmax=None): o = fit0(z, c, W, pts, tol=line("theta"), nmax=6); note("theta", o[1][-1]); return o
    T._fit = fit
    def flow(*a, **k): o = flow0(*a, **k); note("map", o[2]); return o
    T3.flow = flow
