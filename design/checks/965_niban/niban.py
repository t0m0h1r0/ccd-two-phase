"""#965 の順 2 の読み出し：荷重の差 L1・L2 と予測の曲線の残り ϖ。設計 965_mon_sekkei.md（983cbd52）の 2 節と 3 節の 2、固定の表の下書き V_965_kotei.md（41ac57b2）。流れは解かない。
  niban.py 出力の場所 状態の場所 （本の読み：--hyo 固定の表の commit ／ 試し：--tameshi --ts-dir 場所）[--kyoyou rtol,atol] [--maru] [--as-gb GB]
状態から読む配列は 3 つだけ：st_k の cm、s_{k-1} の c1・y1（ym と記録 log は開かない）。出力は 出力の場所/niban.jsonl。画面には written だけ。
組（元から 1 つだけ替える）：g1 片の点 12（L2）、g2 追う点 2048（区間の切れ目は 1 つおき＝元の 1024 の位置から）、g3 追跡の許し（2.3e-14・2.3e-15）、
g4 追跡を 0 から 1 回で運ぶ（g2〜g4 が L1）、r 追う点の並びを 1 つ回す（丸めの物差し。いつも付ける。--maru は書いても書かなくても同じ）。--kyoyou を替えられるのは試しだけ。
歩の行：L = {組: [eta, m]}（(τ/2)(F_組 − F_元) を門 ts_gate.py の字で読んだ値。2 倍する前）、nonzero = {組: 荷重の差がビットで 0 でないか}、
varpi = {run|hat: [法線の s のノルム, σ·t の H¹]}（R に使うのは run）、cm = 作り直した予測の曲線と保存の cm のビット比べ、
tsui = {dz: ③と元の追った点の差の最大, nfev: [元, ③] の右辺の評価の回数}。
版の判定は cm のビット比べ（全歩一致）。部品の SHA の照らしは記録だけで、違っても断らない：頭と終わりの行の versions に、照らした MANIFEST.json の commit と、違う部品の名を残す。
状態を開く前の門（hiraku.py）：本の読みは必ず require_open(--hyo の表の版, "965-jun2") を呼び、状態は B1 の 置き場/out/bN で、B1 の mon.py が 3 格子とも通る事を見る（1 つでも出口 1 なら開かない）。
--tameshi は呼ばないが、状態が この置き場の _out/ の中の実体（自作）の時だけ通る。
終わりの行 sum：L の eta_form = (Σ(2 eta)²/τ)^{1/2}、m_form = Σ 2 m。wa = g1〜g4 の和（r は足さない。上界ではない）。varpi は歩の和（2 倍しない）。合否の線は持たない。"""
import ast, functools, hashlib, inspect, json, os, re, resource, subprocess, sys, types
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")
HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
KEIKI = "499157c408c09299a1b79b223bd28df4e1316647"      # keiki.py・hat.py の版（main には無い）
BAN = {"theta.py": "521c204f", "fastA.py": "8e289adf", "r3r_d.py": "1655e5f9", "r3t.py": "d67a98b2", "r3o2.py": "1ff1ebe8", "r2space.py": "6e90fd31", "ts.py": "7ae70b15", "ts_gate.py": "aa627cf3", "stop.py": "fd91f0a4"}
GATE_TOOLS = ("envgate.py", "version.py")      # 起動の口。計算の部品ではない
MANIFEST = os.path.join(STEP, "MANIFEST.json")
sys.dont_write_bytecode = True; sys.path.insert(0, HERE); import hiraku
TOL = "rtol=1e-13, atol=1e-14"; BASE = (1e-13, 1e-14); HYO = (2.3e-14, 2.3e-15)
def git(*a): return subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True, check=True).stdout
def cut(s, a, b):
    """s の中の a の頭から b の手前まで（a は 1 所だけ、b は a の後の 1 つ目）"""
    assert s.count(a) == 1, (a, s.count(a)); i = s.index(a); return s[i:s.index(b, i)].rstrip("; ")
def sha(f): return hashlib.sha256(open(f, "rb").read()).hexdigest()
def load(ts_dir, state):
    """門の台本の頭（def one の手前）をそのまま流して、走りと同じ設定を作る。門のノルムの字と、keiki の ϖ も取り出す"""
    for p in (STOP, STEP): p in sys.path or sys.path.insert(0, p)
    f = os.path.join(ts_dir, "ts_gate.py"); src = open(f).read(); ns = {"__name__": "niban_gate", "__file__": f}; old = sys.argv; sys.argv = ["ts_gate.py", state]
    exec(compile(cut(src, '"""gate quantities', "def one(k):"), f, "exec"), ns); sys.argv = old
    ns["_hako"] = compile(cut(src, "q = pts(cp); X = ", "V0, Vm = "), f, "exec"); ns["_norm"] = compile(cut(src, "e = np.zeros((Sm.ndof, 2))", "      # a(v,v) form"), f, "exec")
    D, T3, np = ns["D"], ns["T3"], ns["np"]
    k = git("show", f"{KEIKI}:design/checks/943_keiki/keiki.py"); fn = [ast.get_source_segment(k, n) for n in ast.parse(k).body if isinstance(n, ast.FunctionDef) and n.name in ("curve_norms", "varpi")]
    assert len(fn) == 2; kns = dict(np=np, D=D, T3=T3, evalz=ns["evalz"]); exec("\n".join(fn), kns); ns["varpi"] = kns["varpi"]
    hat = types.ModuleType("hat943"); exec(git("show", f"{KEIKI}:design/checks/943_keiki/hat.py"), hat.__dict__); ns["hat"] = hat.hat
    return ns
def step_modules():
    """読み込んだ crest/step の部品の SHA-256 と、MANIFEST の写しの値と違う名"""
    man = json.load(open(MANIFEST)); got = {}
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and os.path.dirname(os.path.abspath(f)) == STEP and os.path.basename(f) not in GATE_TOOLS: got[os.path.basename(f)] = sha(f)
    return got, sorted(n for n, h in got.items() if man.get(n, {}).get("sha256_copy") != h)
def versions(ns, ts_dir):
    import theta, fastA, r2space, stop
    s = {os.path.basename(m.__file__): sha(m.__file__) for m in (theta, fastA, ns["T3"], ns["T"], ns["D"], r2space, stop)}
    s.update({n: sha(os.path.join(ts_dir, n)) for n in ("ts.py", "ts_gate.py")}); return s
def version_record(v):
    """部品の SHA の照らしの記録（判定ではない）。manifest_differ は MANIFEST の sha256_copy と違う名、runs_differ は BAN の頭と違う名"""
    parts, diff = step_modules()
    return dict(manifest_commit=git("log", "-1", "--format=%H", "--", MANIFEST).strip(), manifest_sha256=sha(MANIFEST), manifest_differ=diff, runs_differ=sorted(n for n, h in BAN.items() if not v[n].startswith(h)), parts=parts)
def trace_with(D, rtol, atol, count=None):
    """r3o2.trace の字の、許しの 2 つの数だけを替えた物。count を渡すと、解きごとの右辺の評価の回数を足していく"""
    s = inspect.getsource(D.trace); assert s.count(TOL) == 1; g = dict(D.__dict__); g.update(RTOL=rtol, ATOL=atol)
    if count is not None:
        solve = D.__dict__["solve_ivp"]
        def counted(*a, **k): r = solve(*a, **k); count.append(int(r.nfev)); return r
        g["solve_ivp"] = counted
    exec(s.replace(TOL, "rtol=RTOL, atol=ATOL"), g); return g["trace"]
def quad_with(D, kizami):
    """r3o2.exact_quad の字の、区間の切れ目を作る点だけを kizami おきにした物。曲線の値・微分・κ は渡した全部の点の補間のまま"""
    s = inspect.getsource(D.exact_quad)
    for a, b in (("n = C.n;", "n = C.n//KIZAMI;"), ("v = f(z)*N", "v = f(z[::KIZAMI])*N")):
        assert s.count(a) == 1, a; s = s.replace(a, b)
    g = dict(D.__dict__); g["KIZAMI"] = kizami; exec(s, g); return g["exact_quad"]
class Kumi:
    """元と組ごとの、荷重の呼び方。追う点 ZEX は組ごとに持つ"""
    def __init__(s, ns, rtol, atol):
        D, np = ns["D"], ns["np"]; s.ns, s.D = ns, D; s.quad, s.trace = D.exact_quad, D.trace; z0 = ns["z0"]; assert len(z0) == 1024
        z2 = D.CTR[0] + 1j*D.CTR[1] + ns["R"]*np.exp(2j*np.pi*np.arange(2048)/2048); Q, T = s.quad, s.trace
        s.count = {"base": [], "g3": []}; tb = trace_with(D, *BASE, s.count["base"]); tg = trace_with(D, rtol, atol, s.count["g3"])
        s.k = {"base": (z0, Q, tb), "g1": (z0, functools.partial(Q, ng=12), T), "g2": (z2, quad_with(D, 2), T), "g3": (z0, Q, tg), "g4": (z0, Q, T), "r": (np.roll(z0, 1), Q, T)}
        s.z = {n: v[0] for n, v in s.k.items()}; s.done = 0; s.at = {}
    def forces(s, Pm, k):
        """歩 k の荷重（時刻 (k−.5)τ）。歩は 1 から順に呼ぶ"""
        D, tau = s.D, s.ns["TAU"]; assert k == s.done + 1; t0 = (k - 1)*tau; o = {}
        for c in s.count.values(): c.clear()
        for n, (first, quad, tr) in s.k.items():
            if k > 1: s.z[n] = tr(first, 0., t0) if n == "g4" else tr(s.z[n], (k - 2)*tau, t0)
            def seen(z, *a, quad=quad, n=n): s.at[n] = z; return quad(z, *a)
            D.exact_quad, D.trace = seen, tr
            try: D.ZEX.update(z=s.z[n], t=t0); o[n] = D.force(Pm, (k - .5)*tau)
            finally: D.exact_quad, D.trace = s.quad, s.trace
        s.done = k; return o
    def tsui(s):
        """直前の歩の、③と元の追った点の差の最大と、右辺の評価の回数 [元, ③]"""
        np = s.ns["np"]; return dict(dz=float(max(np.abs(s.z["g3"] - s.z["base"]).max(), np.abs(s.at["g3"] - s.at["base"]).max())), nfev=[sum(s.count["base"]), sum(s.count["g3"])])
def gate_norm(ns, cp, y0, cm):
    """段の空間と、残差 r の (eta, m) を門の字で読む関数"""
    g = dict(ns); RM = ns["RM"]; P0, Pm = RM.space(cp), RM.space(cm); g.update(cp=cp, y0=y0, cm=cm, S0=P0["S"], Sm=Pm["S"], Pm=Pm); exec(ns["_hako"], g)
    Z, Sm = Pm["Z"], Pm["S"]; g.update(Z=Z, Mm=g["q"].gram(g["Bm"]).toarray(), Mz=Z.T @ ns["own"](Sm) @ Z)
    def read(r): h = dict(g, o={}, r=r, rz=Z.T @ r); exec(ns["_norm"], h); return [h["o"]["eta"], h["o"]["m"]]
    return P0, Pm, read
def cm_bits(ns, P0, cp, y0, cm):
    """予測の曲線を走り（r3r_d.step）と同じ式の倍精度で作り直し、保存の cm とビットで比べる"""
    np, T3 = ns["np"], ns["T3"]; again = T3.cfrom(T3.cvec(cp) + ns["TAU"]/2*(P0["Kst"] @ y0))
    return dict(same=bool(again.dtype == cm.dtype and np.array_equal(again, cm)), diff_max=float(np.abs(again - cm).max()))
def look(state, M):
    miss = [f for f in [f"s_{k:03d}.npz" for k in range(M)] + [f"st_{k:03d}.npz" for k in range(1, M + 1)] if not os.path.isfile(os.path.join(state, f))]
    if miss: raise SystemExit("niban: state files missing: " + " ".join(miss))
def options(a):
    o = {"maru": False, "tameshi": False, "as_gb": 8.0, "kyoyou": None, "hyo": None, "ts_dir": None}; rest = []; a = list(a)
    while a:
        w = a.pop(0); n = w[2:].replace("-", "_")
        if not w.startswith("--"): rest.append(w)
        elif n in ("maru", "tameshi"): o[n] = True
        elif n in o and a: o[n] = a.pop(0)
        else: raise SystemExit(__doc__)
    if len(rest) != 2: raise SystemExit(__doc__)
    rtol, atol = map(float, o["kyoyou"].split(",")) if o["kyoyou"] else HYO
    if not (rtol >= 100*sys.float_info.epsilon and atol > 0): raise SystemExit("niban: rtol below 100 eps is raised by scipy without saying it in the value; NOT STARTED")
    if (rtol, atol) == BASE: raise SystemExit("niban: --kyoyou equals the base; NOT STARTED")
    if o["tameshi"] != bool(o["ts_dir"]) or o["tameshi"] == bool(o["hyo"]): raise SystemExit(__doc__)
    if not o["tameshi"] and (rtol, atol) != HYO: raise SystemExit("niban: the real reading takes the tolerance of the fixed table only; NOT STARTED")
    if o["tameshi"] and int(os.environ.get("N", 99)) >= 24: raise SystemExit("niban: --tameshi is for grids below 24 only")
    if o["hyo"] and not (re.fullmatch(r"[0-9a-f]{40}", o["hyo"]) and git("branch", "-r", "--contains", o["hyo"]).strip()): raise SystemExit("niban: --hyo must be a pushed commit (40 characters)")
    return rest[0], rest[1], o, rtol, atol
def main(a):
    out, state, o, rtol, atol = options(a)
    if any(os.environ.get(k) != "1" for k in THREADS) or "numpy" in sys.modules: raise SystemExit("niban: set " + ", ".join(THREADS) + " to 1; NOT STARTED")
    state = os.path.abspath(state)      # ここから load の前までが、状態を開く前の門
    if o["tameshi"]:
        if not hiraku.mine([state] + ([os.path.join(state, n) for n in os.listdir(state)] if os.path.isdir(state) else [])): raise SystemExit("niban: --tameshi is for self-made states under _out only; NOT OPENED")
    else:
        hiraku.permit(o["hyo"], "965-jun2")
        at = re.fullmatch(r"(.+)/out/b(24|36|48)", os.path.realpath(state))
        if not at or os.environ.get("N") != at[2]: raise SystemExit("niban: the real state is <place>/out/bN with N of the environment; NOT OPENED")
    hard = resource.getrlimit(resource.RLIMIT_AS)[1]; lim = int(float(o["as_gb"])*2**30); lim = lim if hard == resource.RLIM_INFINITY else min(lim, hard)
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    if not o["tameshi"]: hiraku.check_b1(at[1], True)      # kurabe.py と mon.py を流し直す。通らなければここで終わる
    ts_dir = os.path.abspath(o["ts_dir"] or STOP); ns = load(ts_dir, state); np, D, stop = ns["np"], ns["D"], ns["stop"]; M, TAU = D.M, ns["TAU"]
    v = versions(ns, ts_dir); first = version_record(v)
    look(state, M); os.makedirs(out, exist_ok=True); f = open(os.path.join(out, "niban.jsonl"), "x")
    def w(d): f.write(json.dumps(d, allow_nan=False) + "\n"); f.flush()
    K = Kumi(ns, rtol, atol); w(dict(head=dict(N=D.N, M=M, tau=TAU, kumi=list(K.k), rtol=rtol, atol=atol, hyo=o["hyo"], tameshi=o["tameshi"], keiki=KEIKI, niban=sha(os.path.abspath(__file__)), sha256=v, versions=first)))
    names = [n for n in K.k if n != "base"]; tot = {n: [0., 0.] for n in names}; nz = {n: 0 for n in names}; vp = {"run": [0., 0.], "hat": [0., 0.]}; same, far = 0, 0.
    for k in range(1, M + 1):
        stop.LOG.clear()
        with np.load(f"{state}/s_{k - 1:03d}.npz") as a_: cp, y0 = a_["c1"], a_["y1"]
        with np.load(f"{state}/st_{k:03d}.npz") as b_: cm = b_["cm"]
        P0, Pm, read = gate_norm(ns, cp, y0, cm); bits = cm_bits(ns, P0, cp, y0, cm); F = K.forces(Pm, k); dF = {n: F[n] - F["base"] for n in names}; L = {n: read(TAU/2*dF[n]) for n in names}; hit = {n: bool(np.any(dF[n])) for n in names}
        p = {"run": ns["varpi"](P0, y0, Pm["c"], TAU), "hat": ns["varpi"](P0, ns["hat"](P0["S"], y0), Pm["c"], TAU)}
        for n, (e, m) in L.items(): tot[n][0] += (2*e)**2/TAU; tot[n][1] += 2*m; nz[n] += hit[n]
        for n in vp: vp[n] = [vp[n][0] + p[n][0], vp[n][1] + p[n][1]]
        same += bits["same"]; far = max(far, bits["diff_max"])
        w(dict(k=k, L=L, nonzero=hit, varpi=p, cm=bits, tsui=K.tsui()))
    Ls = {n: dict(eta_form=t[0]**.5, m_form=t[1]) for n, t in tot.items()}; four = ("g1", "g2", "g3", "g4"); we, wm = sum(Ls[n]["eta_form"] for n in four), sum(Ls[n]["m_form"] for n in four)
    w(dict(sum=dict(L=Ls, wa=dict(eta_form=we, m_form=wm, total=we + wm), nonzero_steps=nz, cm=dict(matched=int(same), of=M, diff_max=far), varpi=vp), versions=version_record(v), peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)); print("written")
if __name__ == "__main__": main(sys.argv[1:])
