"""V-145-sen: ends and restarts of main() of run145.py, its text taken as it is, with stand-ins for the scheme (scipy is not at hand, so the scheme cannot be loaded).  usage: check_end.py DIR_OF_run145.py TMP"""
import sys, os, json, types, time, hashlib, shutil, io, contextlib, numpy as np
src = open(sys.argv[1] + "/run145.py").read(); src = src[src.index("def more("):src.index("if __name__")]; NS = types.SimpleNamespace; f_ = __file__; mod = NS(__file__=f_)
def world(step, M=6):
    D = NS(r=1000., rL=.001, rH=1., muL=.01, muH=.01, WT="mass", WL=.1, SGM=.1, __file__=f_, ZEX={}, RESID=[0.], STAGE={}, meas=lambda P, y, t, z: dict(E=float(y @ y), mass_L=.2, area=.2)); S = NS(pts={p: (np.zeros(2), np.zeros(2)) for p in "LH"}); P = dict(S=S, c=np.ones(4) + 0j)
    T3 = NS(THETA=.08, NTH=1024, __file__=f_, R=mod, vel=lambda S, p, y, *a: (np.zeros(2), np.zeros(2), None), step=lambda *a: (D.RESID.append(0.), step(*a))[1]); g = dict(os=os, json=json, np=np, hashlib=hashlib, time=time, sys=sys, t0=time.time(), HERE=sys.argv[1], D=D, T3=T3, T=NS(theta=mod, SP={}, __file__=f_), RM=NS(space=lambda c: P), stop=NS(CQ=.01, DEEP=0, LOG={}, line=lambda q: 1., __file__=f_), fastA=NS(fastpy=mod, __file__=f_), N=24, NC=4, M=M, R=.26, CTR=np.zeros(2), TE=.25, TAU=.1, c0=np.ones(4) + 0j, z0=0, A0=1., evalz=lambda c, s, d=0: np.ones(len(s)) + 0j, prepare=lambda name: None, first=lambda: (P, np.zeros(3)))
    exec(src, g); return g["main"]
n = [0, 0]; out = sys.argv[2] + "/S1_24"; log = lambda: [json.loads(l) for l in open(out + "/log")]; ks = lambda: [q["rec"]["k"] for q in log() if "rec" in q]; info = dict(bad_w=0., q_mid=0., q_end=0.)
def say(t, ok, v=""): n[0] += bool(ok); n[1] += 1; print("ok " if ok else "NO ", t, v)
def go(e=None, at=3, new=True):
    new and shutil.rmtree(out, ignore_errors=True); c = [0]
    def step(P, y, A0, t):
        c[0] += 1
        if e and c[0] == at: raise e
        return P, y, dict(info)
    try:
        with contextlib.redirect_stdout(io.StringIO()): r = world(step)(out)
    except BaseException as x: r = type(x).__name__
    return r, c[0]
for e in (ValueError("nan"), IndexError("i"), FloatingPointError("f"), np.linalg.LinAlgError("l"), RuntimeError("line")): r = go(e); say(f"{type(e).__name__}: marked at step 3, not started again", r[0] == 2 and log()[-1].get("died") == 3 and go(new=False)[0] == "SystemExit")
for e in (MemoryError("m"), OSError("disk")): r = go(e); ok = not any("died" in q for q in log()) and ks() == [0, 1, 2]; q = go(new=False); say(f"{type(e).__name__}: no mark, goes on to the end", ok and q == (0, 4) and ks() == list(range(7)) and log()[-1].get("done"))
go(); L = open(out + "/log").read().splitlines(); open(out + "/log", "w").write("\n".join(L[:-1]) + "\n"); r = go(new=False); say("cut after the last step: exit 0 (the gate follows), done, no step", r == (0, 0) and log()[-1].get("done"), str(r)); shutil.rmtree(out); print(f"{n[0]}/{n[1]}")
