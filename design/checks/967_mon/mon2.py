"""#967 gate 2: model B (plane layer) of 944/karui.py: how much F = u_32(2T/3) - u_64(2T/3) changes when the start is moved by delta, with (U = 1) and without (U = 0) the translation. Sheet: V_967_LINES.md at lines.json "fixed_at", section 3.
karui.py here = design/checks/944/karui.py at ee2986d0, byte for byte; its slab() is called as it is. No state and no record of any run is read.
mon2.py [NAME]       the count, ONCE (refuses if out/mon2 exists; only after gate 1 passed). Through the ledger only.
mon2.py --try NAME   tool runs: grid 24, or c0 = .5 and .5063 only; no q and no Q of any two placements (the formula of Q is tried on made-up numbers)"""
import os, sys, json, time, math, signal, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"): os.environ[v] = "1"
from mon1 import SHEET, LIN, limits, scrub, used_seconds, add_used, cpu, write
L2 = LIN["mon2"]; REV = "ee2986d0bcbb41c633fb6a7bb1e2b7f7bca918d8"; BLOB = "d398ae30315bb99c6014e0929636ccedc4f7837e"

class Off(Exception): pass                                                         # a tool row is off, or the time is over: the word is 外れる
def b1():
    import hashlib
    d = open(HERE + "/karui.py", "rb").read(); got = hashlib.sha1(b"blob %d\0" % len(d) + d).hexdigest(); rev = subprocess.run(["git", "-C", HERE, "rev-parse", REV + ":design/checks/944/karui.py"], capture_output=True, text=True).stdout.strip()
    return dict(value=got, line=BLOB, at_revision=rev, ok=got == BLOB == rev)

class Runs:
    """slab() for one (U, c0), M = 32 and 64, and the row B2 over every run made."""
    def __init__(s, K, N):
        import numpy as np
        s.K, s.np, s.N, s.ref, s.start, s.off, s.n, s.time_rel = K, np, N, None, {}, [], 0, 0.
    def const(s): K = s.K; return repr((K.R, K.RHO, K.MU, K.W, K.LAM, K.R2, K.R1, K.TE))
    def F(s, U, c0):
        """(F on the points eL, the weights): F = u_32 - u_64 at the last step, light phase."""
        np, K, u = s.np, s.K, []
        for M in L2["steps"]:
            kw = dict(quad="scheme", t_end=2*K.TE/3, read="L"); c = s.const(); out, w, d = K.slab(M, s.N, Un=U, c0=c0, **kw); set_ = (s.N, repr(kw), c, s.const()); t = out[-1][0]; rel = abs(t/(2*.075/3) - 1); s.time_rel = max(s.time_rel, rel); s.n += 1
            if s.ref is None: s.ref = (set_, d["x"].copy(), w.copy())
            first = s.start.setdefault(c0, out[0][1].copy()); here = f"U={U:g} c0={c0!r} M={M}"
            for name, ok in (("settings", set_ == s.ref[0] and c == s.const()), ("points and weights", np.array_equal(d["x"], s.ref[1]) and np.array_equal(w, s.ref[2])), ("start field", np.array_equal(out[0][1], first)), ("steps", len(out) - 1 == M), ("end time", rel <= L2["b2_time"])):
                if not ok: s.off.append(f"{name}: {here}")
            u.append(out[-1][1])
        return u[0] - u[1], w
    def b2(s): return dict(value=len(s.off), line=0, ok=not s.off, off=s.off[:20], runs=s.n, end_time_rel=s.time_rel, settings=None if s.ref is None else dict(grid=s.ref[0][0], call=s.ref[0][1], constants_R_RHO_MU_W_LAM_R2_R1_TE=s.ref[0][2]))
def norm(F, w): return math.sqrt(float(w @ (F*F)))
def b3(runs, N):
    """one cell apart: |F - F'| / max(|F|, |F'|), U = 1 and 0; 0 is expected."""
    o = {}
    for U in (1., 0.):
        (a, w), (b, _) = runs.F(U, L2["b3_c0"]), runs.F(U, L2["b3_c0"] + 1/N); o[f"U={U:g}"] = norm(b - a, w)/max(norm(a, w), norm(b, w))
    return dict(value=max(o.values()), line=L2["b3_max"], ok=all(v <= L2["b3_max"] for v in o.values()), each=o)

def measures(Fs, w):
    """section 3.4, 3.5: from the list of the F_j (all placements of one U): q_j, Q and what is written beside them."""
    n = [norm(F, w) for F in Fs]; d2 = [norm(b - a, w)**2 for a, b in zip(Fs[:-1], Fs[1:])]; q = [math.sqrt(d)/max(a, b) for d, a, b in zip(d2, n[:-1], n[1:])]; tot = sum(d2); s = sorted(q); m = len(q)
    Q = math.sqrt(tot)/math.sqrt(max(sum(v*v for v in n[:-1]), sum(v*v for v in n[1:]))); lo, hi = L2["q_low"], L2["q_high"]; pick = lambda f: [j for j, v in enumerate(q) if f(v)]
    sets = {"q<=.2": pick(lambda v: v <= lo), "q>.2": pick(lambda v: v > lo), "q>=.7": pick(lambda v: v >= hi)}; top = sorted(range(m), key=lambda j: -d2[j])[:2]
    return dict(Q=Q, q_min=s[0], q_median=s[m//2] if m % 2 else (s[m//2 - 1] + s[m//2])/2, q_max=s[-1], counts={k: len(v) for k, v in sets.items()}, j=sets, share_of_two_largest=sum(d2[j] for j in top)/tot if tot else None, two_largest_j=top, q=q, norms=n)
def notes(one, zero):
    o = []
    if one["counts"]["q<=.2"]: o.append(f"模型では、並進が在っても q が .2 以下の置き方が 53 組のうち {one['counts']['q<=.2']} 組在る。D の『小さい』は、替わりが小さい事を示さない")
    if zero["counts"]["q>.2"]: o.append(f"模型では、並進が無くても q が .2 を超える置き方が 53 組のうち {zero['counts']['q>.2']} 組在る。D の『大きい』は、並進に伴う替わりだけを示さない")
    return o + [f"Q_{U} は 2 組でほぼ決まっている" for U, r in ((1, one), (0, zero)) if r["share_of_two_largest"] is not None and r["share_of_two_largest"] > .5]
def decide(ok, Q1, Q0):
    """section 3.7, rows 1 to 4: (row, word)."""
    if not ok or not all(isinstance(v, float) and math.isfinite(v) for v in (Q1, Q0)): return 1, "外れる"
    if Q1 >= L2["q1_min"] and Q0 <= L2["q0_max"]: return 2, "通る"
    if Q1 < L2["q1_min"] or Q0 > L2["q0_max"]: return 3, "外れる"
    return 4, "外れる"
def crossings(K, c0s, N):
    """cells of the two interfaces at the start, and the pairs (j, j + 1) between which one of them changes (section 3.2: 48 and 50 by hand)."""
    h = 1/N; f = [[math.floor((c - K.R)/h), math.floor((c + K.R)/h)] for c in c0s]; ch = [j for j in range(len(f) - 1) if f[j] != f[j + 1]]; return dict(cells=f, pairs=ch, as_by_hand=ch == [48, 50])

def alarm(sec):
    def stop(*_): raise Off("time: the wall stop")
    signal.signal(signal.SIGALRM, stop); signal.setitimer(signal.ITIMER_REAL, sec)

def the_count(out, used, budget):
    """3.6: B1 -> B3 -> time -> U = 1 -> U = 0 -> written."""
    t0 = time.time(); S = dict(sheet=SHEET, used_before_s=used, wall_stop_s=budget, row=1, word="外れる", why="started, not finished"); save = lambda: write(out + "/summary.json", {**S, "secs": time.time() - t0, "cpu_secs": cpu()}); save(); runs = None
    try:
        alarm(budget); S["B1"] = b1()
        if not S["B1"]["ok"]: raise Off("B1")
        import karui as K, numpy as np
        S["versions"] = dict(python=sys.version.split()[0], numpy=np.__version__); N = L2["grid"]; c0s = [L2["c0"] + j*L2["delta"] for j in range(L2["n_place"])]; runs = Runs(K, N); t = time.time(); S["B3"] = b3(runs, N); S["B3_secs"] = time.time() - t; S["B2"] = runs.b2(); save()
        if not (S["B3"]["ok"] and S["B2"]["ok"]): raise Off("B3 or B2")
        S["time_expected_s"] = L2["scale"]*S["B3_secs"] + used + time.time() - t0; print("B3", S["B3"]["each"], "secs", round(S["B3_secs"], 1), "expected in all", round(S["time_expected_s"]), flush=True)
        if S["time_expected_s"] > L2["stop_s"]: S.update(row=0, word="流していない", why="the time expected is over the line of 3.6; no placement was counted"); return S
        S["interfaces"] = crossings(K, c0s, N); R = {}
        for U in (1., 0.):
            Fs = []
            for c0 in c0s: F, w = runs.F(U, c0); Fs.append(F)
            v = [norm(F, w) for F in Fs]; S[f"B4_U{U:g}"] = dict(value=len(v), line=L2["n_place"], ok=len(v) == L2["n_place"] and all(np.isfinite(F).all() for F in Fs) and all(math.isfinite(x) and x > 0 for x in v)); S["B2"] = runs.b2(); print(f"U={U:g} counted, secs", round(time.time() - t0), flush=True)
            if not (S[f"B4_U{U:g}"]["ok"] and S["B2"]["ok"]): raise Off(f"B4 or B2, U={U:g}")
            R[U] = Fs; save()
        S["U1"], S["U0"] = measures(R[1.], w), measures(R[0.], w); S["pairs_48_50"] = {k: {str(j): S[k]["q"][j] for j in (48, 50)} for k in ("U1", "U0")}; S["notes"] = notes(S["U1"], S["U0"])
        S["row"], S["word"] = decide(True, S["U1"]["Q"], S["U0"]["Q"]); S["why"] = "all rows hold"
    except (Exception, KeyboardInterrupt) as ex: S.update(row=1, word="外れる", why=scrub(f"{type(ex).__name__}: {ex}"))
    finally: signal.setitimer(signal.ITIMER_REAL, 0); save()
    return S

def fake_flow(out):
    """the whole start with a made-up slab (F turns by a known angle per placement; no value of the model): rows 2, 0 and 1 of section 3.7."""
    import types, karui as real, numpy as np
    def fake(good):
        def slab(M, N, Un=1., c0=0., quad="", t_end=0., read=""):
            a = 2*math.pi*N*c0*(10 if Un else 1); end = np.array([math.cos(a), math.sin(a)])*(M == 32); return [(k*t_end/M, end if k == M else np.array([c0, 0.])) for k in range(M + good)], np.ones(2), dict(x=np.arange(2.))
        return types.SimpleNamespace(slab=slab, **{k: getattr(real, k) for k in ("R", "RHO", "MU", "W", "LAM", "R2", "R1", "TE")})
    o = {}
    for name, good, used in (("passes", 1, 0.), ("no_time", 1, 1601.), ("steps_off", 0, 0.)):
        sys.modules["karui"] = fake(good); d = f"{out}/fake_{name}"; os.makedirs(d, exist_ok=True); S = the_count(d, used, 30); o[name] = (S["row"], S["word"])
        if name == "passes": o["numbers"] = abs(S["U1"]["Q"] - 2*math.sin(math.pi*.1875)) < 1e-9 and abs(S["U0"]["Q"] - 2*math.sin(math.pi*.01875)) < 1e-9 and len(S["U1"]["q"]) == 53 and len(S["U0"]["norms"]) == 54 and S["B2"]["runs"] == 8 + 216 and S["notes"] == []
    sys.modules["karui"] = real; return dict(row_2=o["passes"] == (2, "通る"), row_0=o["no_time"] == (0, "流していない"), row_1=o["steps_off"] == (1, "外れる"), numbers=o["numbers"])

def tool_run():
    t0 = time.time(); o = dict(B1=b1()); import karui as K, numpy as np
    out = HERE + "/out/try2"; os.makedirs(out, exist_ok=True)
    # the formulas on made-up numbers: F_j = a_j e_j on 3 points of weight 1, so every sum is known by hand
    w = np.ones(3); e = np.eye(3); same = measures([e[0]]*5, w); turn = measures([e[j % 3] for j in range(5)], w); jump = measures([e[0], e[0], 100*e[1], e[0], e[0]], w)
    near = lambda a, b: abs(a - b) < 1e-12; o["formula"] = dict(same=near(same["Q"], 0) and same["counts"] == {"q<=.2": 4, "q>.2": 0, "q>=.7": 0}, turn=near(turn["Q"], 2**.5) and all(near(q, 2**.5) for q in turn["q"]) and turn["counts"]["q>=.7"] == 4, jump=near(jump["Q"], (20002/10003)**.5) and near(jump["share_of_two_largest"], 1) and jump["two_largest_j"] == [1, 2],
        one_pair=near(measures([np.array([1., 2, 0]), np.array([1., 0, 0])], np.array([1., .5, 1]))["Q"], (2/3)**.5), decide=[decide(*a) for a in ((True, .7, .2), (True, .69, .2), (True, .7, .21), (True, float("nan"), 0.), (False, 1., 0.))] == [(2, "通る"), (3, "外れる"), (3, "外れる"), (1, "外れる"), (1, "外れる")], notes=len(notes(jump, turn)) == 3 and notes(turn, same) == [], limits=limits(0, L2) == (1800, 1750) and limits(100, L2) == (1700, 1650))
    o["interfaces_of_the_54_starts"] = {k: v for k, v in crossings(K, [L2["c0"] + j*L2["delta"] for j in range(L2["n_place"])], L2["grid"]).items() if k != "cells"}
    r = Runs(K, 24); t = time.time(); o["B3_grid24"] = b3(r, 24); o["B2_grid24"] = r.b2(); o["secs_grid24"] = time.time() - t
    r = Runs(K, L2["grid"]); t = time.time(); F = [r.F(U, c) for c in (.5, .5063) for U in (1., 0.)]; o["B4_grid48"] = all(np.isfinite(f).all() and norm(f, w_) > 0 for f, w_ in F); o["B2_grid48"] = r.b2(); o["secs_grid48_4_of_the_calls"] = time.time() - t; o["time_expected_s"] = L2["scale"]*o["secs_grid48_4_of_the_calls"]
    o["fake_flow"] = fake_flow(HERE + "/_work/try2")
    try: alarm(.2); time.sleep(2); o["alarm"] = False
    except Off: o["alarm"] = True
    o["ok"] = all(v["ok"] if isinstance(v, dict) and "ok" in v else all(v.values()) if k in ("formula", "fake_flow") else v for k, v in o.items() if k in ("B1", "formula", "B3_grid24", "B2_grid24", "B4_grid48", "B2_grid48", "fake_flow", "alarm")); o["secs"] = time.time() - t0; write(out + "/summary.json", o); print(json.dumps(o, ensure_ascii=False)); return o

def main():
    a = sys.argv[1:]
    if LIN.get("fixed_at") != SHEET: raise SystemExit("STOP(not fixed): lines.json carries no fixed sheet; nothing computed")
    if a[:1] == ["--try"]:
        t = time.time(); ok = tool_run()["ok"]; add_used("mon2", what="--try", seconds=round(max(time.time() - t, cpu()), 2), ok=ok); return sys.exit(0 if ok else 1)
    if a not in ([], ["967_mon2"]): raise SystemExit("STOP: unknown arguments")
    g = HERE + "/out/mon1/summary.json"
    if not os.path.exists(g) or json.load(open(g)).get("row") != 1: raise SystemExit("流さない: gate 1 has not passed (section 2.6)")
    used = used_seconds("mon2"); left, budget = limits(used, L2)
    if budget <= 0: raise SystemExit(f"流していない: {left:.1f} s of the ticket are left")
    out = HERE + "/out/mon2"
    try: os.makedirs(out, exist_ok=False)
    except FileExistsError: raise SystemExit("STOP(once): out/mon2 exists; the count runs once")
    S = the_count(out, used, budget); print(json.dumps({k: S.get(k) for k in ("row", "word", "why", "notes")}, ensure_ascii=False), "Q1", S.get("U1", {}).get("Q"), "Q0", S.get("U0", {}).get("Q"))
if __name__ == "__main__": main()
