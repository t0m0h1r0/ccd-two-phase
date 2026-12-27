"""計器と門の写しの配線の試し（V の Minor 1）：全部の欄を、計器・hat.py を使わない別の道で計算した値と照らす。正しい写しは通り、配線を 1 か所壊した写しは落ちる事。  tameshi_haisen.py 名
値が丸めに埋もれると取り違えが見えないので、自作の小さい走り（tameshi_kankyo.py、1 歩）に、決まった外れを入れて流す（方式の答えは意味を持たない。欄の行き先だけを見る）：
  点の写しの返り値に 1e-10×(半歩 1・全歩 2・標本 3)×決まった関数（始めの版は 1e-9。見分ける力の線に全歩 H の 1 組が届かず、値を見た後に、線でなくこの量を替えた）／基底 Z の全部の行に相対 1e-5 の雑音（y0・ym・y1 が z と拘束の残りを持つ）／one は 1 回で止める／測りの e に相対 1e-4 の誤り（ε ≈ −1e-4 e）
別の道：速度は密な基底 evalv、結びは E の恒等の行を自分で拾う、Θ は元の one・offset から組み直す、ϖ のノルムは差分。門の _a は、係数を ŷ に替えた状態を「元の門」に読ませ、点だけ走りの係数で流した値。
線（流す前に固定）：欄ごとに |計器 − 別の道| ≤ 1e-4·|別の道| ＋ 2e-15（ϖ は 3e-2、門は 1e-6 ＋ 1e-15）。
  見分ける力の線：half・full・gamma の run と hat、eps[0] と eps_last、z の 3 つどうし、門の欄と _a の欄が、相対 1e-2 より離れている（離れていなければ試しは外れ）
it.offset は、写しが呼ばれた順の控えと字まで合う事。
壊した写し：it.offset を 1 回目の写しにした物（V の Minor 4）、V の 6 つ（①〜⑥。① は形が合わず止まってもよい）と、別の 3 つ（⑦〜⑨）。どれも、壊した欄の名が外れに出る事。"""
import json, os, resource, shutil, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1]; sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); DELTA, NOISE, CUT = 1e-10, 1e-5, 1e-4
def low(fn, *subs):
    """fn の字を置き換えて作り直した関数"""
    import inspect; s = inspect.getsource(fn)
    for a, b in subs: assert s.count(a) == 1, a; s = s.replace(a, b)
    d = dict(fn.__globals__); exec(compile(s, "low", "exec"), d); return d[fn.__name__]
def noisy(Z): import numpy as np; return Z*(1 + NOISE*np.random.default_rng(943).standard_normal(Z.shape))
def put(T3, x, z, tau): import numpy as np; a = DELTA*(1 if tau != T3.TAU else 3 if len(x) == T3.NTH else 2); return a*np.cos(7*x), a*np.sin(5*z)
ONE1 = ("range(40)", "range(1)"); OFF = ("    return e\n", f"    e = e*(1 + {CUT})\n    return e\n"); OFFC = ("    r_k = evalz(c, t)", f"    e = e*(1 + {CUT})\n    r_k = evalz(c, t)")
if mode == "--ippo":      # 外れを入れた 1 歩を、置き場 sys.argv[2] の計器で流す
    sys.path.insert(0, sys.argv[2]); import run_keiki, runpy, fastA, r3t as T, stop, keiki, utsushi, theta; T3 = T.T3; F, SP = stop._fl, T._space
    def flow(S, ph, y, x, z, tau): o = F(S, ph, y, x, z, tau); d = put(T3, x, z, tau); return (o[0] + d[0], o[1] + d[1], *o[2:])
    def space(c, *a, **k): P = SP(c, *a, **k); P["Z"] = noisy(P["Z"]); return P
    keiki.install(sys.argv[3]); stop._fl, T._space = flow, space; theta.one = low(utsushi.one, ONE1); T._offset, utsushi.offset = low(T._offset, OFF), low(utsushi.offset, OFFC); seen, K_ = [], utsushi.KI; take = K_.offset; K_.offset = lambda G_, e, de, it, ch, ok: (seen.append([ok, it, ch]), take(G_, e, de, it, ch, ok))[1]; sys.argv = ["ts.py", sys.argv[3]]; runpy.run_path("src/ts.py", run_name="__main__"); open(sys.argv[1] + "/offset_marks.json", "w").write(json.dumps(seen)); sys.exit()
def rows(E):
    """恒等の行：0 でない成分が 1 つだけの行"""
    import numpy as np; i = np.nonzero((E != 0).sum(1) == 1)[0]; c = (E[i] != 0).argmax(1); assert (E[i, c] == 1).all() and sorted(c) == list(range(E.shape[1])); r = np.empty(len(i), int); r[c] = i; return r
def prefix():
    """試しの台本の、設定の所まで"""
    s = open("src/ts.py").read(); g = {"__name__": "settings", "__file__": os.path.abspath("src/ts.py")}; exec(compile(s[:s.index("def check():")], "ts", "exec"), g); return g
def load(d): import numpy as np; a, b, c = (np.load(f"{d}/{f}_{k}.npz") for f, k in (("s", "000"), ("st", "001"), ("s", "001"))); return a["c1"], a["y1"], b["cm"], b["ym"], c["c1"], c["y1"]
if mode == "--betsu":      # 別の道の値
    sys.path.insert(0, HERE); import run_keiki, numpy as np; g = prefix(); T, T3, RM, G, D = (g[k] for k in ("T", "T3", "RM", "G", "D")); import theta, stop; evalz = g["evalz"]; tau, NTH, NC = T3.TAU, T3.NTH, D.NC
    c0, y0, cm, ym, c1, y1 = load(sys.argv[2]); P0, Pm, P1 = RM.space(c0), RM.space(cm), RM.space(c1); S0, Sm, S1 = P0["S"], Pm["S"], P1["S"]; hat = lambda S, y: S.E @ y[rows(S.E)]; h0, hm, h1 = hat(S0, y0), hat(Sm, ym), hat(S1, y1); pr = lambda r, w: [float(np.sqrt((w*np.abs(r)**2).sum())), float(np.abs(r).max())]
    def uv(S, p, y, x, z): u, v, c = S.evalv(p, x, z); q = y[c]; return (u*q).sum(1), (v*q).sum(1)
    def flow(S, p, y, x, z, t):
        X, Z = x.copy(), z.copy()
        for _ in range(40): u, v = uv(S, p, y, (x + X)/2, (z + Z)/2); X, Z = x + t*u, z + t*v
        d = put(T3, x, z, t); return X + d[0], Z + d[1]
    def res(S, p, y, x, z, t, X, Z): u, v = uv(S, p, y, (x + X)/2, (z + Z)/2); return X - x - t*u + 1j*(Z - z - t*v)
    ones = [low(theta.one, ("range(40)", f"range({n})")) for n in (1, 2)]; off = T._offset; pts = G.points(c0, [(0, 0)], T3.NGQ); gz = evalz(c0, np.arange(NTH)*NC/NTH); O = dict(k=1, t=tau, half=dict(run={}, hat={}), full=dict(run={}, hat={}), gamma=dict(run={}, hat={}), theta_pts={}, theta_curve={}, eps={}, eps_last={}, j_stop={}, it={}, len={})
    for p in "LH":
        x, z, w = pts[p]; assert len(x) != NTH; A = flow(S0, p, y0, x, z, tau/2); B = flow(Sm, p, ym, x, z, tau); C = flow(Sm, p, ym, gz.real, gz.imag, tau); Q, Y = C[0] + 1j*C[1], B[0] + 1j*B[1]; es, tp, tc, ip, ic = [], [], [], [], []
        while True:
            Gc = theta.Curve(Q); e = off(Gc, c1); es.append(e); m = e*(1 + CUT)
            if np.abs(m).max() <= stop.line("theta") or len(es) == 7: break
            W = T3.THETA; (a1, a2), (b1, b2) = ([f(Gc, m, W, v) for f in ones] for v in (Y, Q)); tp.append(a2 - a1); tc.append(b2 - b1); ip.append([False, 1, float(np.abs(a1 - Y).max())]); ic.append([False, 1, float(np.abs(b1 - Q).max())]); Y, Q = a1, b1
        k = np.fft.fftfreq(NTH, 1/NTH); k[NTH//2] = 0; ln = float(np.abs(np.fft.ifft(1j*k*np.fft.fft(Q))).mean()*2*np.pi); v = ln/NTH; O["len"][p] = ln
        for f, a, b, c in (("run", y0, ym, ym), ("hat", h0, hm, hm)): O["half"][f][p] = pr(res(S0, p, a, x, z, tau/2, *A), w); O["full"][f][p] = pr(res(Sm, p, b, x, z, tau, *B), w); O["gamma"][f][p] = pr(res(Sm, p, c, gz.real, gz.imag, tau, *C), v)
        O["theta_pts"][p] = [pr(r, w) for r in tp]; O["theta_curve"][p] = [pr(r, v) for r in tc]; O["eps"][p] = [pr(CUT*e, v) for e in es[:-1]]; O["eps_last"][p] = pr(CUT*es[-1], v); O["j_stop"][p] = pr(es[-1]*(1 + CUT), v); O["it"][p] = dict(one_pts=ip, one_curve=ic, near=dict(calls=2*len(tp)))
    def comp(a, b): return float((np.abs(a)[b > 0]/b[b > 0]).max())
    def trial(P): S = P["S"]; Z = noisy(P["Z"]); Zr = Z[rows(S.E)]; C = np.delete(S.C, NC - 1, 0); e, c = Z - S.E @ Zr, C @ Z; n = np.sqrt((Z**2).sum()); return dict(E=[float(np.sqrt((e**2).sum())/n), comp(e, np.abs(S.E) @ np.abs(Zr))], C=[float(np.sqrt((c**2).sum())/n/np.sqrt((C**2).sum())), comp(c, np.abs(C) @ np.abs(Z))])
    def zz(S, y, h): o = np.ones(S.ndof, bool); o[rows(S.E)] = False; return [float(np.sqrt(((y - h)**2).sum())), float(np.sqrt((h[o]**2).sum()))]
    q = T3.cfrom(T3.cvec(cm) - T3.cvec(c0) - tau/2*(P0["Kst"] @ h0)); s = np.arange(64*NC)/64; zp = evalz(cm, s, 1); L = np.abs(zp); n = -1j*zp/L; sg = evalz(q, s); d = lambda f: (np.roll(f, 2) - 8*np.roll(f, 1) + 8*np.roll(f, -1) - np.roll(f, -2))*64/12/L; nr = lambda f: np.sqrt((L/64) @ f**2); a, b = (np.conj(n)*sg).real, (np.conj(1j*n)*sg).real
    O.update(ndof=[Sm.ndof, S1.ndof], ndof_0=S0.ndof)
    O.update(trial=dict(mid=trial(Pm), end=trial(P1)), z_0=zz(S0, y0, h0), z_mid=zz(Sm, ym, hm), z_end=zz(S1, y1, h1), varpi=dict(run=[0., 0.], hat=[float(np.sqrt(D.SGM)*nr(d(a)) + nr(a)), float(np.hypot(nr(d(b)), nr(b)))])); print("BETSU " + json.dumps(O)); sys.exit()
if mode == "--mon":      # 元の門に、係数を ŷ に替えた状態を読ませる。点は走りの係数で流す
    sys.path.insert(0, HERE); import run_keiki, terashi, numpy as np; g = prefix(); T3, RM = g["T3"], g["RM"]; d = sys.argv[2]; v = load(d); hats = []; os.makedirs(d + "_hat")
    for c, y in ((v[0], v[1]), (v[2], v[3]), (v[4], v[5])): E = RM.space(c)["S"].E; hats.append(E @ y[rows(E)])
    np.savez(d + "_hat/s_000.npz", c1=v[0], y1=hats[0]); np.savez(d + "_hat/st_001.npz", cm=v[2], ym=hats[1]); np.savez(d + "_hat/s_001.npz", c1=v[4], y1=hats[2]); F = T3.flow
    def flow(S, p, y, *a): k = [i for i in (0, 1) if np.array_equal(y, hats[i])]; assert len(k) == 1; return F(S, p, v[1 + 2*k[0]], *a)
    T3.flow = flow; sys.argv = ["ts_gate.py", d + "_hat", "1"]; exec(compile(terashi.read(os.path.join(terashi.STOP, "ts_gate.py")), "ts_gate", "exec"), {"__name__": "__main__", "__file__": os.path.abspath("src/ts_gate.py")}); sys.exit()
sys.path.insert(0, HERE); import tameshi_kankyo as K, terashi
def off(a, r, rel, ab, at=""):
    """r（別の道）の葉ごとに、a が合わない欄の名"""
    if isinstance(r, dict): return [q for k in r for q in (off(a[k], r[k], .03 if k == "varpi" else rel, ab, f"{at}.{k}") if isinstance(a, dict) and k in a else [f"{at}.{k} (missing)"])]
    if isinstance(r, list): return [q for i, v in enumerate(r) for q in off(a[i], v, rel, ab, f"{at}.{i}")] if isinstance(a, list) and len(a) == len(r) else [at + " (length)"]
    return [] if a is not None and abs(a - r) <= rel*abs(r) + ab else [at]
W = os.path.join(HERE, "_out", mode); os.makedirs(W + "/src"); T0 = time.time(); O = {}; BAD = []; open(W + "/src/ts.py", "w").write(K.toy(1)); me = os.path.abspath(__file__)
def say(k, ok, **v): O[k] = dict(ok=bool(ok), **v); ok or BAD.append(k)
def py(*a): return subprocess.run([sys.executable, "-B", "-I", *a], cwd=W, env=K.environ(), capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2))
def must(p):
    if p.returncode: raise SystemExit(p.stderr[-3000:])
    return p.stdout
line = lambda d: json.loads(open(f"{W}/{d}/keiki.jsonl").read().splitlines()[1]); gate = lambda d: json.loads(open(f"{W}/{d}/gate_1.jsonl").read())
must(py(me, "--ippo", HERE, "ari")); rec = line("ari"); ref = json.loads(must(py(me, "--betsu", "ari")).split("BETSU ")[1]); apart = lambda a, b: abs(a - b) > 1e-2*max(abs(a), abs(b))
def marks(o):
    """it.offset を、写しが呼ばれた順の控え（相 L の回、次に相 H の回）と照らす。字まで同じ事"""
    q = line(o)["it"]; return [] if q["L"]["offset"] + q["H"]["offset"] == json.loads(open(f"{W}/{o}/offset_marks.json").read()) else [".it.offset"]
def size(d): return sum(size(v) for v in (d.values() if isinstance(d, dict) else d)) if isinstance(d, (dict, list)) else 1
say("right_copy_all_columns", not off(rec, ref, 1e-4, 2e-15), numbers=size(ref), off=off(rec, ref, 1e-4, 2e-15), not_compared=["it.near.it_max・missed・last_max", "secs"], instrument=rec, other_way=ref)
say("offset_marks_in_call_order", not marks("ari"), marks=json.loads(open(W + "/ari/offset_marks.json").read()))
say("columns_are_apart", all(apart(ref[c]["run"][p][0], ref[c]["hat"][p][0]) for c in ("half", "full", "gamma") for p in "LH") and all(len(ref["eps"][p]) > 0 and apart(ref["eps"][p][0][0], ref["eps_last"][p][0]) for p in "LH") and all(apart(ref[a][0], ref[b][0]) for a, b in (("z_0", "z_mid"), ("z_mid", "z_end"), ("z_0", "z_end"))))
shutil.copytree(W + "/ari", W + "/state"); must(py(me, "--mon", "state")); must(py(os.path.join(HERE, "run_gate.py"), "ari", "1", "--ts-dir", "src", "--tameshi")); g1, gr = gate("ari"), gate("state_hat"); want = {**{q + "_a": gr[q] for q in ("eta", "m", "q", "qend", "kappa")}}
say("right_gate_copy", not off(g1, want, 1e-6, 1e-15), off=off(g1, want, 1e-6, 1e-15), copy={q: g1[q] for q in want}, original_gate_on_hat=want, run_field={q[:-2]: g1[q[:-2]] for q in want}); say("gate_columns_are_apart", all(apart(g1[q], gr[q]) for q in ("eta", "m", "q", "qend")) and all(apart(a, b) for a, b in zip(g1["kappa"], gr["kappa"])))
k, t = "keiki.py", "ts_gate_a.py"
BREAK = [("V1 theta_pts from the curve", k, 'theta_pts={p: [nm(r, W[p]) for r, _ in f["pts"]]', 'theta_pts={p: [nm(r, W[p]) for r, _ in f["curve"]]', ".theta_pts"), ("V2 half: hat of the middle", k, "o.update(half=two(hf, W, h0),", "o.update(half=two(hf, W, hm),", ".half.hat"), ("V3 eps_last from the first round", k, 'eps_last={p: nm(f["off"][-1][2]', 'eps_last={p: nm(f["off"][0][2]', ".eps_last"), ("V4 gamma: run field as hat", k, "gamma=two(ga, V, hm))", "gamma=two(ga, V, ym))", ".gamma.hat"),
         ("V5 stage residual with V0", t, "{p: V0_a[p] - Vm_a[p] for p in Bm}", "{p: V0[p] - Vm_a[p] for p in Bm}", ".eta_a"), ("V6 kappa_a of the end with y1", t, "kap(P1, y1_a)", "kap(P1, y1)", ".kappa_a.1"),
         ("own7 full: run field as hat", k, "full=two(fu, W, hm)", "full=two(fu, W, ym)", ".full.hat"), ("own8 varpi: run field as hat", k, 'hat=varpi(P0, h0, Pm["c"], tau)', 'hat=varpi(P0, y0, Pm["c"], tau)', ".varpi.hat"), ("own9 qend_a with y1", t, "- B1_a[p] @ y1_a for p in B1_a", "- B1_a[p] @ y1 for p in B1_a", ".qend_a"), ("V-M3 offset marks all from the first round", k, 'offset=[q[3] for q in f["off"]]', 'offset=[f["off"][0][3] for q in f["off"]]', ".it.offset")]
for i, (name, f, a, b, field) in enumerate(BREAK, 1):
    d = f"nise{i}"; K.nise(f"{W}/{d}", [(f, a, b)])
    if f == k: p = py(me, "--ippo", f"{W}/{d}", f"out{i}"); o = off(line(f"out{i}"), ref, 1e-4, 2e-15) + marks(f"out{i}") if not p.returncode else []
    else: shutil.copytree(W + "/state", f"{W}/out{i}"); p = py(f"{d}/run_gate.py", f"out{i}", "1", "--ts-dir", "src", "--tameshi"); o = off(gate(f"out{i}"), want, 1e-6, 1e-15) if not p.returncode else []
    stop = p.stderr.strip().splitlines()[-1][:160] if p.returncode else None; say("broken: " + name, any(q.startswith(field) for q in o) or (i == 1 and "broadcast" in (stop or "")), off=o, stopped=stop)
O["failed"] = BAD; O["secs"] = time.time() - T0; print(json.dumps(O, indent=1)); sys.exit(int(bool(BAD)))
