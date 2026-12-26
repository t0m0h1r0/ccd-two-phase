"""run of 145_teki_LINES.md: run145.py DIR [--steps n]. The name of the run is the last part of DIR (S0_24, S1_24, S2_24, W_24, Wp_24, S1_36, S2_36, W_36, W_48). LIGHT DROP: density 1/1000 inside, 1 outside.
The step of the scheme is the one of the present runs (crest/step: fastA, r3t, stop lines tau h^4), not touched. Replaced from outside: start shape, start velocity, no body force and no load on the interface, no exact velocity (0), nothing traced, end time.
DIR/log: head, lines, one record per step (the keys of the present runs + umax_L, umax_H, u_rho), done | died. DIR/s_%03d.npz (c1, y1), DIR/st_%03d.npz (cm, ym). Nothing measured goes to the terminal.
Started again on a DIR that did not end, it goes on after the last complete step. --steps n: stop after n more steps (trial, test of the restart)."""
import sys, os, json, time, hashlib, numpy as np; t0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fastA, r3t as T, t4
from curve import evalz, area_quad
import stop, start145 as ST
RUNS = dict(S0_24=("S0", 24, 80, .25), S1_24=("S1", 24, 80, .25), S2_24=("S2", 24, 80, .25), W_24=("W", 24, 120, .375), Wp_24=("Wp", 24, 120, .375), S1_36=("S1", 36, 180, .25), S2_36=("S2", 36, 180, .25), W_36=("W", 36, 270, .375), W_48=("W", 48, 480, .375))
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; SH = 0.; R = ST.R; CTR = ST.CTR
def prepare(name):
    """problem -> the globals that the gate reads too"""
    global KIND, M, TE, TAU, c0, z0, A0, FIELD, OFF
    KIND, n, M, TE = RUNS[name]; assert n == N and D.M == M and NC == 2*N//3 and T3.NTH == 64*NC and T3.NGQ == 12 and D.r == 1000. and D.mm == 1. and D.CASE == "tgs" and D.WT == "mass" and D.SGM == ST.GAM == .1 and T3.R.Space.PAD == 1 and D.rL == ST.RL and D.rH == ST.RH and D.muL == D.muH == ST.MU, "environment and run do not agree"
    D.force = lambda Pm, t: np.zeros(Pm["S"].ndof); D.uref = lambda x, y, t: (0*x, 0*x); D.trace = lambda z, a, b: z
    D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.T = TE; D.TAU = TE/M; D.setup(); TAU = D.TAU; assert T3.TAU == TAU and T3.a == R and T3.FORCE is D.force and T3.uref is D.uref and T3.SG == .1 and T3.THETA == .08 and abs(TAU*N*N - 1.8) < 1e-12
    OFF = (CTR - .5)*N; c0, FIELD = ST.start(KIND, NC); z0 = evalz(c0, np.arange(1024)*NC/1024); A0 = area_quad(c0)
def first():
    """start space and velocity: the rho projection of the start field (points and solve of the present runs), or 0"""
    P = RM.space(c0); S, Z = P["S"], P["Z"]
    if FIELD is None: return P, np.zeros(S.ndof)
    q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(FIELD(p, q.p[p][0], q.p[p][1])) for p in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); return P, y
def more(P, y, m):
    o = {"umax_" + p: float(np.hypot(*T3.vel(P["S"], p, y, *P["S"].pts[p][:2])[:2]).max()) for p in "LH"}; o["u_rho"] = float(np.sqrt(2*m["E"])); return o
def save(f, **k): np.savez(f + ".tmp.npz", **k); os.replace(f + ".tmp.npz", f)
def old(out):
    """complete steps of a log that did not end: records kept, last step"""
    keep, last = [], -1
    for l in open(out + "/log"):
        try: q = json.loads(l)
        except ValueError: break
        if "rec" in q:
            if q["rec"]["k"] != last + 1 or not os.path.exists(f"{out}/s_{last + 1:03d}.npz"): break
            last += 1
        if "done" in q or "died" in q: raise SystemExit("this run has ended: nothing to do")
        keep.append(l)
    return keep, last
def main(out, steps=None):
    name = os.path.basename(out.rstrip("/")); prepare(name); os.makedirs(out, exist_ok=True); lg = out + "/log"; keep, last = old(out) if os.path.exists(lg) else ([], -1); sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    with open(lg + ".tmp", "w") as f: f.writelines(keep)
    os.replace(lg + ".tmp", lg); log = open(lg, "a"); w = lambda d: print(json.dumps(d, default=float), file=log, flush=True)
    files = {f: sha(HERE + "/" + f) for f in ("run145.py", "start145.py")} | {os.path.basename(m.__file__): sha(m.__file__) for m in (stop, fastA, fastA.fastpy, T, D, T3, T3.R, T.theta)}
    head = dict(name=name, drop="light inside", N=N, Nc=NC, M=M, r=D.r, rL=D.rL, rH=D.rH, muL=D.muL, muH=D.muH, theta=T3.THETA, NTH=T3.NTH, WT=D.WT, WL=D.WL, SGM=D.SGM, R=R, center=CTR.tolist(), T=TE, tau=TAU, force=0, load=0, CQ=stop.CQ, DEEP=stop.DEEP, lines_sha256=sha(HERE + "/../145_teki_LINES.md"), start_sha256=hashlib.sha256(np.asarray(c0).tobytes()).hexdigest(), sha256=files); np.seterr(divide="ignore", invalid="ignore"); z = evalz(c0, np.arange(0, NC, 1/32)); D.ZEX.update(z=z0, t=0.)
    if last < 0:
        P, y = first(); m = D.meas(P, y, 0., z); w(dict(head=head)); w(dict(lines={q: stop.line(q) for q in ("curve", "solve", "theta", "map")}, CQ=stop.CQ)); save(out + "/s_000.npz", c1=c0, y1=y); w(dict(rec=dict(k=0, **m, **more(P, y, m)))); last = 0
    else:
        h = json.loads(keep[0])["head"]; assert {k: v for k, v in h.items()} == json.loads(json.dumps(head)), "the kept part was made by another setting or script"; q = np.load(f"{out}/s_{last:03d}.npz"); P, y = RM.space(q["c1"]), q["y1"]; w(dict(resumed=last))
    k = last - 1
    try:
        for k in range(last, M if steps is None else min(M, last + steps)):
            stop.LOG.clear(); D.RESID.clear(); D.STAGE.update(t=(k + .5)*TAU, z=z, save=f"{out}/st_{k + 1:03d}.npz"); P, y, inf = T3.step(P, y, A0, k*TAU); inf["resid"] = max(D.RESID); m = D.meas(P, y, (k + 1)*TAU, z); mo = more(P, y, m); s = np.arange(0, NC, 1/64); a, b = evalz(P["c"], s, 1), evalz(P["c"], s, 2); save(f"{out}/s_{k + 1:03d}.npz", c1=P["c"], y1=y)
            w(dict(rec=dict(k=k + 1, stop={q: (v if q.endswith("_it") else max(v)) for q, v in stop.LOG.items()}, **m, **mo, **inf, smin_all=[float(p["k"]["smin_rel"]) for p in T.SP.values()], W_kappa=float(T3.THETA*np.abs((np.conj(a)*b).imag/np.abs(a)**3).max()), secs=time.time() - t0)))
            if inf["bad_w"] or not abs(m["mass_L"]/m["area"] - 1) <= 1e-9 or not np.isfinite([m["E"], m["area"], *mo.values()]).all(): w(dict(died=k + 1, why="points outside, phase area, or a number that is not finite")); print("STOPPED", name, "step", k + 1); return 2
    except (MemoryError, OSError): raise      # the machine, not the scheme: no mark, the same command goes on from the last step
    except Exception as e: w(dict(died=k + 1, why=type(e).__name__ + ": " + str(e)[:200])); print("STOPPED", name, "step", k + 1, type(e).__name__); return 2
    import resource; u = resource.getrusage(resource.RUSAGE_SELF); end = dict(secs=time.time() - t0, cpu=u.ru_utime + u.ru_stime, peak_GB=u.ru_maxrss/2**20); fin = k + 1 == M if last < M else True; w(dict(done=True, **end) if fin else dict(paused=k + 1, **end)); print("finished" if fin else "paused", name, "step", k + 1, "s %.0f GB %.2f" % (end["secs"], end["peak_GB"])); return 0
if __name__ == "__main__": a = sys.argv[1:]; sys.exit(main(a[0], int(a[a.index("--steps") + 1]) if "--steps" in a else None))
