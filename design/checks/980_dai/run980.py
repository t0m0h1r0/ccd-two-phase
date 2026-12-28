"""#980 の走り：run980.py DIR [--steps n] [--nashi] [--kazu FILE]。DIR の最後の名 = 形_滴_格子_位置[_歩の数]（形は kotei980.KINDS、滴は l（中が軽い）| h（中が重い））。
run145.py（045f9d66）の写しに足した物：README の一覧。方式の 1 歩（crest/step、停止の線 tau h^4）は替えない。--nashi：K_n の足しを入れない（道具の照らしだけ）。--kazu：試しの数（格子 16 以下だけ）。
DIR/log：head・lines・歩ごとの記録（今の走りの欄 ＋ kn、step_secs、cells、kin_U ほか）・done | paused | died。DIR/s_%03d.npz (c1, y1, cells)、st_%03d.npz (cm, ym)。測った値は画面に出さない。同じ命令で、最後の歩の次から続く。"""
import sys, os, json, time, hashlib, resource, numpy as np; t0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fastA, r3t as T, t4
from curve import evalz, area_quad
import stop, start145, kotei980 as KO, mondai980 as MO, kn980 as KN
D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; N, NC = D.N, D.NC; KAZU = None; CELLS = np.zeros(2, int)
def prepare(name, aruku=True):
    global KIND, DROP, POS, M, TE, TAU, CTR, R, c0, z0, A0, L0, FIELD, U, MON
    kz = KO.Kazu(KAZU); kz.ready(name, aruku); KIND, DROP, n, POS, _ = KO.parse(name); B = kz.bussei(name); M, TE = B["M"], B["T"]; same = lambda a, b: abs(a/b - 1) < 1e-12
    assert n == N and D.M == M and NC == 2*N//3 and T3.NTH == B["ten"]*NC and T3.NGQ == 12 and same(D.r, B["rH"]/B["rL"]) and same(D.mm, B["muH"]/B["muL"]) and same(D.WL, B["rL"]/(B["rL"] + B["rH"])) and D.CASE == "tgs" and D.WT == "mass" and T3.R.Space.PAD == 1, "environment and run do not agree"
    D.rL, D.rH, D.muL, D.muH, D.SGM = B["rL"], B["rH"], B["muL"], B["muH"], B["gamma"]; G.rho.update(L=D.rL, H=D.rH); MON = MO.make(name, kz, G); CTR, c0, U, FIELD, R = MON.ctr, MON.c, MON.U, MON.field, MON.R; uc = complex(*U); w = MON.nami; CELLS[:] = 0
    D.force = (lambda Pm, t: w.load(D, Pm, t)) if w else (lambda Pm, t: MON.force(Pm, t, CELLS)) if MON.force else (lambda Pm, t: np.zeros(Pm["S"].ndof)); D.uref = lambda x, y, t: (0*x + U[0], 0*x + U[1]); D.trace = (lambda z, a, b: w.curve(b)) if w else (lambda z, a, b: z + (b - a)*uc)
    D.a = D.a_ = T3.a = t4.R0 = R; D.CTR = CTR; D.T = TE; D.TAU = TE/M; D.setup(); TAU = D.TAU; assert T3.TAU == TAU and T3.a == R and T3.FORCE is D.force and T3.uref is D.uref and T3.SG == B["gamma"] and T3.THETA == .08 and T3.rho == dict(L=D.rL, H=D.rH) and RM.MU == dict(L=D.muL, H=D.muH) and (KO.parse(name)[4] or same(TAU*N*N, 1.8))
    z0 = w.curve(0.) if w else evalz(c0, np.arange(1024)*NC/1024); A0 = area_quad(c0); L0 = RM.Op(c0)
def first():
    P = RM.space(c0); S, Z = P["S"], P["Z"]
    if FIELD is None: return P, np.zeros(S.ndof)
    q = G.Pts(c0, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(FIELD(p, q.p[p][0], q.p[p][1])) for p in q.p}; y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); return P, y
def shift(P, y, k):
    """the same state, k cells to the left/down: curve moved, coefficients relabelled (the grid is periodic; the curve scripts want the drop inside the unit box). None when the node sets differ by a rounding sliver"""
    Q = RM.space(P["c"] - complex(*k)/N); S, V = P["S"], Q["S"]; x = np.zeros(V.ndof)
    for p in "LH":
        a, b = np.roll(S.lut[p], (-k[0], -k[1]), (0, 1)), V.lut[p]; m = b >= 0
        if ((a >= 0) != m).any(): return None
        x[V.off[p] + b[m]] = y[S.off[p] + a[m]]
    x[-2:] = y[-2:]; assert V.off["H"] + len(V.nodes["H"]) + 2 == V.ndof; return Q, x
def home(P, y, cells):
    """back towards the middle of the box when the centre is N/8 cells or more away"""
    m = P["c"].mean(); k = np.round((np.array([m.real, m.imag]) - .5)*N).astype(int)
    if MON.nami or np.abs(k).max() < N//8: return P, y, cells
    q = shift(P, y, k); assert q is not None or np.abs(k).max() < N//8 + 2, "the drop leaves the box"; return (P, y, cells) if q is None else (*q, cells + k)
def more(P, y, t):
    """largest speeds, |u|_rho, and for line 12 (own points): kin_U = 1/2 int rho |u - U|^2, surf_U = sg (L - L_0) as a sum of differences"""
    o = {}; e = f = 0.
    for p in "LH": x, z, w = P["S"].pts[p]; u, v, _ = T3.vel(P["S"], p, y, x, z); a, b = u*u + v*v, (u - U[0])**2 + (v - U[1])**2; o["umax_" + p], o["dumax_" + p] = float(np.sqrt(a.max())), float(np.sqrt(b.max())); e += T3.rho[p]*float(w @ a); f += T3.rho[p]*float(w @ b)/2
    q = RM.Op(P["c"]); o.update(u_rho=float(np.sqrt(e)), kin_U=f, surf_U=T3.SG*float(q.W @ (((q.Xp - L0.Xp)*(q.Xp + L0.Xp)).sum(1)/(q.sp + L0.sp))), n_own=2*sum(len(P["S"].pts[p][2]) for p in "LH"))
    if MON.nami:      # 波：答えとの差（相ごとの L2 の比と、界面の法線の向きのずれの最大）
        o["dG"] = float(np.abs(D.signed(MON.nami.curve(t), P["c"])[0]).max())
        for p in "LH": x, z, w = P["S"].pts[p]; u, v, _ = T3.vel(P["S"], p, y, x, z); a, b = MON.nami.velocity(p, x, z, t); o["dw_" + p] = float(np.sqrt(w @ ((u - a)**2 + (v - b)**2)/(w @ (a*a + b*b))))
    return o
def save(f, **k): np.savez(f + ".tmp.npz", **k); os.replace(f + ".tmp.npz", f)
def old(out):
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
def main(out, steps=None, nashi=False):
    name = os.path.basename(out.rstrip("/")); prepare(name); nashi or KN.install(U); KN.U = U; os.makedirs(out, exist_ok=True); lg = out + "/log"; keep, last = old(out) if os.path.exists(lg) else ([], -1); sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    with open(lg + ".tmp", "w") as f: f.writelines(keep)
    os.replace(lg + ".tmp", lg); log = open(lg, "a"); w = lambda d: print(json.dumps(d, default=float), file=log, flush=True)
    files = {os.path.basename(m if isinstance(m, str) else m.__file__): sha(m if isinstance(m, str) else m.__file__) for m in (os.path.abspath(__file__), KO.FILE, start145, KO, MO, HERE + "/nami980.py", KN, stop, fastA, fastA.fastpy, T, D, T3, T3.R, RM, G, T.theta)}
    head = dict(name=name, kind=KIND, drop=DROP, pos=POS, kazu=KAZU and dict(file=os.path.basename(KAZU), sha256=sha(KAZU)), hyou=KO.Kazu(KAZU).d["hyou", KO.hyou(name)], notes=MON.notes, ten=T3.NTH//NC, kn=not nashi, U=U.tolist(), N=N, Nc=NC, M=M, r=D.r, rL=D.rL, rH=D.rH, muL=D.muL, muH=D.muH, theta=T3.THETA, NTH=T3.NTH, WT=D.WT, WL=D.WL, SGM=D.SGM, R=R, center=CTR.tolist(), T=TE, tau=TAU, force=bool(MON.force or MON.nami), load=bool(MON.nami), CQ=stop.CQ, DEEP=stop.DEEP, start_sha256=hashlib.sha256(np.asarray(c0).tobytes()).hexdigest(), sha256=files); np.seterr(divide="ignore", invalid="ignore"); s0 = np.arange(0, NC, 1/32); s1 = np.arange(0, NC, 1/64); at = lambda z, k, cells: MON.nami.curve(k*TAU) if MON.nami else z + k*TAU*complex(*U) - complex(*cells)/N; cells = np.zeros(2, int)
    if last < 0:
        P, y = first(); m = D.meas(P, y, 0., evalz(c0, s0)); w(dict(head=head)); w(dict(lines={q: stop.line(q) for q in ("curve", "solve", "theta", "map")}, CQ=stop.CQ)); save(out + "/s_000.npz", c1=c0, y1=y, cells=cells); w(dict(rec=dict(k=0, **m, **more(P, y, 0.)))); last = 0
    else:
        h = json.loads(keep[0])["head"]; assert h == json.loads(json.dumps(head)), "the kept part was made by another setting or script"; q = np.load(f"{out}/s_{last:03d}.npz"); P, y, cells = RM.space(q["c1"]), q["y1"], q["cells"]; w(dict(resumed=last))
    k = last - 1
    try:
        for k in range(last, M if steps is None else min(M, last + steps)):
            stop.LOG.clear(); D.RESID.clear(); P, y, cells = home(P, y, cells); CELLS[:] = cells; D.ZEX.update(z=at(z0, k, cells), t=k*TAU); D.STAGE.update(t=(k + .5)*TAU, z=D.ZEX["z"], save=f"{out}/st_{k + 1:03d}.npz")
            a, b = time.perf_counter(), time.process_time(); P, y, inf = T3.step(P, y, A0, k*TAU); inf["step_secs"], inf["step_cpu"] = time.perf_counter() - a, time.process_time() - b
            inf["resid"] = max(D.RESID); m = D.meas(P, y, (k + 1)*TAU, at(evalz(c0, s0), k + 1, cells)); mo = more(P, y, (k + 1)*TAU); a, b = evalz(P["c"], s1, 1), evalz(P["c"], s1, 2); save(f"{out}/s_{k + 1:03d}.npz", c1=P["c"], y1=y, cells=cells)
            w(dict(rec=dict(k=k + 1, cells=[int(q) for q in cells], stop={q: (v if q.endswith("_it") else max(v)) for q, v in stop.LOG.items()}, **m, **mo, **inf, smin_all=[float(p["k"]["smin_rel"]) for p in T.SP.values()], W_kappa=float(T3.THETA*np.abs((np.conj(a)*b).imag/np.abs(a)**3).max()), rss_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, secs=time.time() - t0)))
            if inf["bad_w"] or not abs(m["mass_L"]/m["area"] - 1) <= 1e-9 or not np.isfinite([m["E"], m["area"], *mo.values()]).all(): w(dict(died=k + 1, why="points outside, phase area, or a number that is not finite")); print("STOPPED", name, "step", k + 1); return 2
    except (MemoryError, OSError): raise
    except Exception as e: w(dict(died=k + 1, why=type(e).__name__ + ": " + str(e)[:200])); print("STOPPED", name, "step", k + 1, type(e).__name__); return 2
    u = resource.getrusage(resource.RUSAGE_SELF); end = dict(secs=time.time() - t0, cpu=u.ru_utime + u.ru_stime, peak_GB=u.ru_maxrss/2**20, E_next=KN.energy(P, y)); fin = k + 1 == M if last < M else True; w(dict(done=True, **end) if fin else dict(paused=k + 1, **end)); print("finished" if fin else "paused", name, "step", k + 1, "s %.0f GB %.2f" % (end["secs"], end["peak_GB"])); return 0
if __name__ == "__main__": a = sys.argv[1:]; KAZU = os.path.abspath(a[a.index("--kazu") + 1]) if "--kazu" in a else None; sys.exit(main(a[0], int(a[a.index("--steps") + 1]) if "--steps" in a else None, "--nashi" in a))
