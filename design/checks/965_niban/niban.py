"""#965 の順 2 の読み出し：荷重の差 L1・L2 と予測の曲線の残り ϖ。設計 965_mon_sekkei.md（983cbd52）の 2 節と 3 節の 2。流れは解かない。
  niban.py 出力の場所 状態の場所 --kyoyou rtol,atol （本の読み：--hyo 固定の表の commit ／ 試し：--tameshi --ts-dir 場所）[--maru] [--as-gb GB]
状態から読む配列は 3 つだけ：st_k の cm、s_{k-1} の c1・y1（ym と記録 log は開かない）。出力は 出力の場所/niban.jsonl。画面には written だけ。
組（元から 1 つだけ替える）：g1 片の点 12（L2）、g2 追う点 2048、g3 追跡の許し（--kyoyou。値は固定の表が決める。既定は無い）、g4 追跡を 0 から 1 回で運ぶ（g2〜g4 が L1）。
--maru：丸めの大きさを見る試しの候補 r（追う点の並びを 1 つ回す。曲線と求積は数の上で同じ）。表に入れるかは固定の時に決める。
欄：L = {組: [eta, m]} は (τ/2)(F_組 − F_元) を門（ts_gate.py）の字で読んだ値（2 倍する前）。終わりの行 sum の eta_form = (Σ(2 eta)²/τ)^{1/2}、m_form = Σ 2 m。
varpi = {run|hat: [s のノルム, σ·t の H¹]}（R に使うのは run）。sum の varpi は歩の和。合否の線は持たない。"""
import ast, functools, hashlib, inspect, json, os, re, resource, subprocess, sys, types
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")
HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
KEIKI = "499157c408c09299a1b79b223bd28df4e1316647"      # keiki.py・hat.py の版（main には無い）
BAN = {"theta.py": "521c204f", "fastA.py": "8e289adf", "r3r_d.py": "1655e5f9", "r3t.py": "d67a98b2", "r3o2.py": "1ff1ebe8", "r2space.py": "6e90fd31", "ts.py": "7ae70b15", "ts_gate.py": "aa627cf3", "stop.py": "fd91f0a4"}
TOL = "rtol=1e-13, atol=1e-14"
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
def versions(ns, ts_dir):
    import theta, fastA, r2space, stop
    s = {os.path.basename(m.__file__): sha(m.__file__) for m in (theta, fastA, ns["T3"], ns["T"], ns["D"], r2space, stop)}
    s.update({n: sha(os.path.join(ts_dir, n)) for n in ("ts.py", "ts_gate.py")}); return s
def trace_with(D, rtol, atol):
    """r3o2.trace の字の、許しの 2 つの数だけを替えた物"""
    s = inspect.getsource(D.trace); assert s.count(TOL) == 1; g = dict(D.__dict__); g.update(RTOL=rtol, ATOL=atol); exec(s.replace(TOL, "rtol=RTOL, atol=ATOL"), g); return g["trace"]
class Kumi:
    """元と組ごとの、荷重の呼び方。追う点 ZEX は組ごとに持つ"""
    def __init__(s, ns, rtol, atol, maru=False):
        D, np = ns["D"], ns["np"]; s.ns, s.D = ns, D; s.quad, s.trace = D.exact_quad, D.trace; z0 = ns["z0"]; assert len(z0) == 1024
        z2 = D.CTR[0] + 1j*D.CTR[1] + ns["R"]*np.exp(2j*np.pi*np.arange(2048)/2048); q12 = functools.partial(s.quad, ng=12); tg = trace_with(D, rtol, atol); Q, T = s.quad, s.trace
        s.k = {"base": (z0, Q, T), "g1": (z0, q12, T), "g2": (z2, Q, T), "g3": (z0, Q, tg), "g4": (z0, Q, T)}
        if maru: s.k["r"] = (np.roll(z0, 1), Q, T)
        s.z = {n: v[0] for n, v in s.k.items()}; s.done = 0
    def forces(s, Pm, k):
        """歩 k の荷重（時刻 (k−.5)τ）。歩は 1 から順に呼ぶ"""
        D, tau = s.D, s.ns["TAU"]; assert k == s.done + 1; t0 = (k - 1)*tau; o = {}
        for n, (first, quad, tr) in s.k.items():
            if k > 1: s.z[n] = tr(first, 0., t0) if n == "g4" else tr(s.z[n], (k - 2)*tau, t0)
            D.exact_quad, D.trace = quad, tr
            try: D.ZEX.update(z=s.z[n], t=t0); o[n] = D.force(Pm, (k - .5)*tau)
            finally: D.exact_quad, D.trace = s.quad, s.trace
        s.done = k; return o
def gate_norm(ns, cp, y0, cm):
    """段の空間と、残差 r の (eta, m) を門の字で読む関数"""
    g = dict(ns); RM = ns["RM"]; P0, Pm = RM.space(cp), RM.space(cm); g.update(cp=cp, y0=y0, cm=cm, S0=P0["S"], Sm=Pm["S"], Pm=Pm); exec(ns["_hako"], g)
    Z, Sm = Pm["Z"], Pm["S"]; g.update(Z=Z, Mm=g["q"].gram(g["Bm"]).toarray(), Mz=Z.T @ ns["own"](Sm) @ Z)
    def read(r): h = dict(g, o={}, r=r, rz=Z.T @ r); exec(ns["_norm"], h); return [h["o"]["eta"], h["o"]["m"]]
    return P0, Pm, read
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
    if len(rest) != 2 or not o["kyoyou"]: raise SystemExit(__doc__)
    rtol, atol = map(float, o["kyoyou"].split(","))
    if not (rtol >= 100*sys.float_info.epsilon and atol > 0): raise SystemExit("niban: rtol below 100 eps is raised by scipy without saying it in the value; NOT STARTED")
    if (rtol, atol) == (1e-13, 1e-14): raise SystemExit("niban: --kyoyou equals the base; NOT STARTED")
    if o["tameshi"] != bool(o["ts_dir"]) or o["tameshi"] == bool(o["hyo"]): raise SystemExit(__doc__)
    if o["tameshi"] and int(os.environ.get("N", 99)) >= 24: raise SystemExit("niban: --tameshi is for grids below 24 only")
    if o["hyo"] and not (re.fullmatch(r"[0-9a-f]{40}", o["hyo"]) and git("branch", "-r", "--contains", o["hyo"]).strip()): raise SystemExit("niban: --hyo must be a pushed commit (40 characters)")
    return rest[0], rest[1], o, rtol, atol
def main(a):
    out, state, o, rtol, atol = options(a)
    if any(os.environ.get(k) != "1" for k in THREADS) or "numpy" in sys.modules: raise SystemExit("niban: set " + ", ".join(THREADS) + " to 1; NOT STARTED")
    hard = resource.getrlimit(resource.RLIMIT_AS)[1]; lim = int(float(o["as_gb"])*2**30); lim = lim if hard == resource.RLIM_INFINITY else min(lim, hard)
    resource.setrlimit(resource.RLIMIT_AS, (lim, lim)); sys.dont_write_bytecode = True
    ts_dir = os.path.abspath(o["ts_dir"] or STOP); state = os.path.abspath(state); ns = load(ts_dir, state); np, D, stop = ns["np"], ns["D"], ns["stop"]; M, TAU = D.M, ns["TAU"]
    v = versions(ns, ts_dir)
    if not o["tameshi"]:
        bad = [n for n, h in BAN.items() if not v[n].startswith(h)]
        if bad: raise SystemExit("niban: not the version of the runs: " + " ".join(bad))
    look(state, M); os.makedirs(out, exist_ok=True); f = open(os.path.join(out, "niban.jsonl"), "x")
    def w(d): f.write(json.dumps(d, allow_nan=False) + "\n"); f.flush()
    K = Kumi(ns, rtol, atol, o["maru"]); w(dict(head=dict(N=D.N, M=M, tau=TAU, kumi=list(K.k), rtol=rtol, atol=atol, hyo=o["hyo"], tameshi=o["tameshi"], keiki=KEIKI, niban=sha(os.path.abspath(__file__)), sha256=v)))
    tot = {n: [0., 0.] for n in K.k if n != "base"}; vp = {"run": [0., 0.], "hat": [0., 0.]}
    for k in range(1, M + 1):
        stop.LOG.clear()
        with np.load(f"{state}/s_{k - 1:03d}.npz") as a_: cp, y0 = a_["c1"], a_["y1"]
        with np.load(f"{state}/st_{k:03d}.npz") as b_: cm = b_["cm"]
        P0, Pm, read = gate_norm(ns, cp, y0, cm); F = K.forces(Pm, k); L = {n: read(TAU/2*(F[n] - F["base"])) for n in tot}
        p = {"run": ns["varpi"](P0, y0, Pm["c"], TAU), "hat": ns["varpi"](P0, ns["hat"](P0["S"], y0), Pm["c"], TAU)}
        for n, (e, m) in L.items(): tot[n][0] += (2*e)**2/TAU; tot[n][1] += 2*m
        for n in vp: vp[n] = [vp[n][0] + p[n][0], vp[n][1] + p[n][1]]
        w(dict(k=k, L=L, varpi=p))
    w(dict(sum=dict(L={n: dict(eta_form=t[0]**.5, m_form=t[1]) for n, t in tot.items()}, varpi=vp), peak_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)); print("written")
if __name__ == "__main__": main(sys.argv[1:])
