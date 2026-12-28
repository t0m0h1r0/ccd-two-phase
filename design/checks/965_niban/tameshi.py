"""niban.py の試し（自作の格子 16 の状態だけ。保存した走りは開かない）。  tameshi.py 名
試しの走りは ts.py の設定の字だけを替えた物（943 の tameshi_kankyo.py と同じ替え方：節点 12・密度比 10・3 歩・CQ 1）。
流す前に決めた線（試しの通り外れで、本の読みの合否の線ではない）。出力は _out/名/。"""
import json, os, resource, shutil, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import niban
ENV = dict(N="16", NC="12", M="3", RHO="10", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="6", NGCT="12", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", NTH="768", SHIFT="0", CQ="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", GIT_ALLOW_PROTOCOL="file")      # 試しから本物の origin は読めない
CLEAN = "DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG CASE3 PLACE UPRIME CTRL CREST_STEP CREST_STOP DIAG BLK".split()
def py(cwd, *a):
    env = {**{k: v for k, v in os.environ.items() if k not in CLEAN}, **ENV}
    return subprocess.run([sys.executable, "-B", "-I", *a], cwd=cwd, env=env, capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2))
def naka(W):
    """同じ過程の中で、別の道の値と照らす"""
    resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2)
    ns = niban.load(W + "/src", W + "/state"); np, D, RM, TAU, sl = ns["np"], ns["D"], ns["RM"], ns["TAU"], ns["sl"]; O = {}
    def say(n, ok, **v): O[n] = dict(ok=bool(ok), **v)
    a = np.load(W + "/state/s_000.npz"); cp, y0 = a["c1"], a["y1"]; cm = np.load(W + "/state/st_001.npz")["cm"]; P0, Pm, read = niban.gate_norm(ns, cp, y0, cm); S, Z = Pm["S"], Pm["Z"]
    K = niban.Kumi(ns, *niban.BASE); seen = {}      # ③も元と同じ許しにして、同じ設定は同じ値になる事を見る
    for n, (z, quad, tr) in list(K.k.items()):
        def q2(z_, *x, quad=quad, n=n): o = quad(z_, *x); seen[n] = (len(z_), len(o[0])); return o
        K.k[n] = (z, q2, tr)
    F = K.forces(Pm, 1); d = {n: float(np.abs(F[n] - F["base"]).max()) for n in F}; scale = float(np.abs(F["base"]).max())
    D.ZEX.update(z=ns["z0"], t=0.); direct = D.force(Pm, .5*TAU)
    say("base_is_the_load_of_the_run", np.array_equal(F["base"], direct))
    say("same_setting_gives_zero", d["g3"] == 0 and d["g4"] == 0, diff=[d["g3"], d["g4"]])      # g3 は元と同じ許し、g4 は歩 1 では運ばない
    say("only_the_named_thing_changes", seen["base"][0] == 1024 and seen["g2"][0] == 2048 and seen["g1"] == (1024, 2*seen["base"][1]) and seen["g2"][1] == seen["base"][1], points=seen)
    say("rounding_probe_is_small", d["r"] < 1e-9*scale, diff=d, scale=scale)
    t = .3; nj, nl = [], []; j = niban.trace_with(D, 1e-13, 1e-14, nj)(ns["z0"], 0., t); l = niban.trace_with(D, 1e-6, 1e-8, nl)(ns["z0"], 0., t)
    say("tolerance_copy", np.array_equal(j, D.trace(ns["z0"], 0., t)) and np.abs(l - j).max() > 1e-12, loose=float(np.abs(l - j).max()))
    say("evaluations_are_counted", len(nj) == len(nl) == 1 and nj[0] > nl[0] > 0, nfev=[nj, nl])
    say("cut_copy_with_step_one_is_the_original", all(np.array_equal(x, y) for x, y in zip(niban.quad_with(D, 1)(ns["z0"]), D.exact_quad(ns["z0"]))))
    # ノルム：一様な並進と直交する空間の上の sup を、別の式（並進と直交する部分空間の基底を作って直に解く。並進は段の空間の点で作り直す）で
    r = TAU/2*(S.A @ np.random.default_rng(965).standard_normal(S.ndof)) + 1e-3*F["base"]; eta, m = read(r)
    q = ns["pts"](cm); B = {p: ns["G"].bmat(S, p, *q.p[p][:2])[0] for p in "LH"}; G = q.gram(B).toarray()
    E = np.stack([Z @ np.linalg.solve(Z.T @ G @ Z, Z.T @ q.load(B, {p: np.repeat(f, len(q.p[p][0])) for p in B})) for f in np.eye(2)], 1); T = Z.T @ ns["own"](S) @ E; N_ = sl.null_space(T.T); Az = Z.T @ S.A @ Z; g = N_.T @ (Z.T @ r); eta2 = float(np.sqrt(g @ np.linalg.solve(N_.T @ Az @ N_, g))); m2 = float(np.abs(E.T @ r).sum())
    say("norm_by_another_route", abs(eta/eta2 - 1) < 1e-6 and abs(m/m2 - 1) < 1e-8, gate=[eta, m], other=[eta2, m2])
    e3, m3 = read(10*r); say("norm_scales", abs(e3/(10*eta) - 1) < 1e-10 and abs(m3/(10*m) - 1) < 1e-10)
    # ϖ：式のとおりに作った曲線は丸め、知った平行移動 δ を足せば、別の刻みと差分で出した値
    T3, evalz, Kst = ns["T3"], ns["evalz"], P0["Kst"]; c0 = np.asarray(T3.cfrom(T3.cvec(cp) + TAU/2*(Kst @ y0))); v0 = ns["varpi"](P0, y0, c0, TAU)
    dl = 1e-6 + 2e-6j; v1 = ns["varpi"](P0, y0, c0 + dl, TAU)      # 係数の全部に同じ数を足すと、曲線は同じ量だけ平行に動く
    c = c0 + dl; n_ = len(c); h = n_/6000; s = np.arange(6000)*h; X = evalz(c, s); d1 = (np.roll(X, -1) - np.roll(X, 1))/(2*h); L = np.abs(d1); tn = d1/L; nn = -1j*tn; w = L*h; nr = lambda f: float(np.sqrt(w @ f**2)); ds = lambda f: (np.roll(f, -1) - np.roll(f, 1))/(2*h)/L
    sn, st = (np.conj(nn)*dl).real, (np.conj(tn)*dl).real; want = [float(np.sqrt(D.SGM))*nr(ds(sn)) + nr(sn), float(np.hypot(nr(ds(st)), nr(st)))]
    say("varpi_zero", max(v0) < 1e-12, value=v0); say("varpi_known_shift", all(abs(x/y - 1) < 2e-2 for x, y in zip(v1, want)), got=v1, want=want)
    print(json.dumps(O))
def main(name):
    W = os.path.join(HERE, "_out", name); os.makedirs(W + "/src"); T0 = time.time(); O = {}; step, stopd = niban.STEP, niban.STOP
    def say(n, ok, **v): O[n] = dict(ok=bool(ok), **v)
    def must(p):
        if p.returncode: raise SystemExit(p.stderr[-4000:])
        return p
    s = open(stopd + "/ts.py").read()
    for a, b in (("R = .26; TE = .075; M = {24: 24, 36: 54, 48: 96, 60: 150}[N]; CTR = np.array([.5473, .5119]) + SH/N", "R = .3; TE = .02; M = D.M; CTR = np.array([.52, .49]) + SH/N"), ("T3.NTH == 64*NC and T3.NGQ == 12 and D.r == float(os.environ['RHO']) in (1., 100., 1000.)", "D.r == 10."), (" and abs(TAU*N*N - 1.8) < 1e-12", "")): assert s.count(a) == 1, a; s = s.replace(a, b)
    open(W + "/src/ts.py", "w").write(s); shutil.copy(stopd + "/ts_gate.py", W + "/src/")
    must(py(W, "-c", f"import sys, runpy; sys.path[:0] = {[step, stopd]!r}; sys.argv = ['src/ts.py', 'state']; runpy.run_path('src/ts.py', run_name='__main__')")); t1 = time.time()
    nb = os.path.join(HERE, "niban.py"); base = ["--tameshi", "--ts-dir", "src"]      # ③の許しは台本の既定（固定の表の下書きの値）
    must(py(W, nb, "out", "state", *base)); t2 = time.time(); R = [json.loads(l) for l in open(W + "/out/niban.jsonl")]; tau = R[0]["head"]["tau"]; st, S = R[1:-1], R[-1]["sum"]
    say("lines", [q["k"] for q in st] == [1, 2, 3] and set(S["L"]) == {"g1", "g2", "g3", "g4", "r"}, steps=st, sum=S, peak_GB=R[-1]["peak_GB"])
    say("sum_form", all(abs(S["L"][n]["eta_form"] - (sum((2*q["L"][n][0])**2 for q in st)/tau)**.5) <= 1e-12*S["L"][n]["eta_form"] and abs(S["L"][n]["m_form"] - sum(2*q["L"][n][1] for q in st)) <= 1e-12*S["L"][n]["m_form"] for n in S["L"]) and all(abs(S["varpi"][f][i] - sum(q["varpi"][f][i] for q in st)) <= 1e-12*S["varpi"][f][i] for f in ("run", "hat") for i in (0, 1)))
    four = ("g1", "g2", "g3", "g4"); we, wm = sum(S["L"][n]["eta_form"] for n in four), sum(S["L"][n]["m_form"] for n in four)
    say("sum_of_the_four_without_r", S["wa"] == dict(eta_form=we, m_form=wm, total=we + wm), wa=S["wa"])
    say("cm_is_rebuilt_bit_for_bit", S["cm"] == dict(matched=3, of=3, diff_max=0.) and all(q["cm"]["same"] for q in st), cm=S["cm"])
    say("g4_is_the_base_by_construction_at_steps_1_2", not st[0]["nonzero"]["g4"] and not st[1]["nonzero"]["g4"] and S["nonzero_steps"] == {n: sum(q["nonzero"][n] for q in st) for n in S["L"]}, nonzero=S["nonzero_steps"])
    say("g3_counts_are_written", all(min(q["tsui"]["nfev"]) > 0 and q["tsui"]["dz"] >= 0 for q in st), tsui=[q["tsui"] for q in st])
    shutil.copytree(W + "/state", W + "/state3"); import numpy as np
    q = dict(np.load(W + "/state3/st_002.npz")); c = q["cm"].copy(); c[0] = complex(np.nextafter(c[0].real, 9.), c[0].imag); q["cm"] = c; np.savez(W + "/state3/st_002.npz", **q)
    must(py(W, nb, "out3", "state3", *base)); R3 = [json.loads(l) for l in open(W + "/out3/niban.jsonl")]
    say("one_bit_in_cm_is_seen", R3[-1]["sum"]["cm"]["matched"] == 2 and not R3[2]["cm"]["same"] and R3[2]["cm"]["diff_max"] > 0, cm=R3[-1]["sum"]["cm"])
    # ym と記録を開かない：ym を壊した（読めば落ちる形の）写しと、記録の無い写しで、同じ値
    shutil.copytree(W + "/state", W + "/state2"); os.remove(W + "/state2/log")
    for k in (1, 2, 3): q = dict(np.load(f"{W}/state2/st_{k:03d}.npz")); np.savez(f"{W}/state2/st_{k:03d}.npz", cm=q["cm"], ym=np.array([None], dtype=object), t=q["t"])
    os.remove(W + "/state2/s_003.npz"); must(py(W, nb, "out2", "state2", *base)); R2 = [json.loads(l) for l in open(W + "/out2/niban.jsonl")]
    say("ym_log_last_state_not_read", R2[1:-1] == st and R2[-1]["sum"] == S)
    os.remove(W + "/state2/st_002.npz")
    ref = {"missing state": (py(W, nb, "o3", "state2", *base), "state files missing"), "other tolerance in the real reading": (py(W, nb, "o3", "state", "--kyoyou", "1e-6,1e-8", "--hyo", "0"*40), "fixed table only"), "tolerance equals base": (py(W, nb, "o3", "state", "--kyoyou", "1e-13,1e-14", *base), "equals the base"), "tolerance under floor": (py(W, nb, "o3", "state", "--kyoyou", "1e-15,1e-14", *base), "below 100 eps"), "no fixed table": (py(W, nb, "o3", "state"), "niban.py"), "not a commit": (py(W, nb, "o3", "state", "--hyo", "0"*39), "pushed commit"),"written twice": (py(W, nb, "out", "state", *base), "File exists")}
    say("refusals", all(p.returncode and w in p.stderr for p, w in ref.values()) and not os.path.exists(W + "/o3/niban.jsonl"), said={n: p.stderr.strip().splitlines()[-1][:120] for n, (p, w) in ref.items()})
    # 版の照らしは記録だけ：試しの ts.py は走りの版と違う。MANIFEST の 1 つを違えた写しでも、断らずに同じ値を出して名を残す
    vh, ve = R[0]["head"]["versions"], R[-1]["versions"]
    say("other_ts_is_recorded_not_refused", vh["runs_differ"] == ve["runs_differ"] == ["ts.py"] and vh["manifest_differ"] == ve["manifest_differ"] == [] and len(vh["manifest_commit"]) == 40, differ=[ve["runs_differ"], ve["manifest_differ"]], manifest_commit=ve["manifest_commit"])
    man = json.load(open(niban.MANIFEST)); man["r2move.py"]["sha256_copy"] = "0"*64; fake = W + "/MANIFEST_nise.json"; json.dump(man, open(fake, "w"))
    must(py(W, "-c", f"import sys; sys.path.insert(0, {HERE!r}); import niban; niban.MANIFEST = {fake!r}; niban.main(['out4', 'state', '--tameshi', '--ts-dir', 'src'])")); R4 = [json.loads(l) for l in open(W + "/out4/niban.jsonl")]
    say("other_part_is_recorded_not_refused", R4[0]["head"]["versions"]["manifest_differ"] == R4[-1]["versions"]["manifest_differ"] == ["r2move.py"] and R4[1:-1] == st and R4[-1]["sum"] == S, differ=R4[-1]["versions"]["manifest_differ"])
    O.update(json.loads(must(py(W, os.path.abspath(__file__), "--naka", W)).stdout.splitlines()[-1]))
    O["failed"] = [n for n, v in O.items() if not v["ok"]]; O["secs"] = dict(run=t1 - T0, niban=t2 - t1, all=time.time() - T0); O["children_peak_GB"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/2**20
    open(os.path.join(HERE, "kekka_tameshi.json"), "w").write(json.dumps(O, indent=1) + "\n"); print(json.dumps(O, indent=1)); sys.exit(int(bool(O["failed"])))
if __name__ == "__main__": naka(sys.argv[2]) if sys.argv[1] == "--naka" else main(sys.argv[1])
