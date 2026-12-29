"""#980：波 W（重い滴 12 本）と波 B（2 本）の 256 点の読みの台本 a・b が、同じ作った記録に同じ札と語を出すか（値の前の突き合わせ）。
  python3 -I awase_wh.py        引数は無い。結果は画面だけ。numpy・scipy・sympy が要る
本物の走りの記録・値は読まない。書くのは、この台本の横の out/ だけ（始めに空を確かめ、終わりに消す）。網の通信をしない。a・b は 1 字も替えない（版 VA・VB を git から out/ki に取り出して読み込む）。
割れの番号（割 n）は WARERU.md（この台本より先に commit した一覧）。割れは直さず、形の名を並べる。終わりの値：0 = 一覧の外の割れが無い、1 = 在る。"""
import sys, os, io, re, json, math, copy, time, types, random, shutil, atexit, hashlib, resource, subprocess, contextlib, collections, importlib.util
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_k] = "1"
sys.dont_write_bytecode = True; resource.setrlimit(resource.RLIMIT_AS, (3 << 30, 3 << 30)); T0 = time.time()
os.environ.update(GIT_ALLOW_PROTOCOL="none", GIT_TERMINAL_PROMPT="0", GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0")
import numpy as np
np.seterr(all="ignore")
VA, VB = "6fc0be5c29b43c87d8b07cb4d545c05b74eeebc3", "e052a9c383c7d3f7e67cbeb2b6f01db52b6a20da"      # 読みの台本 a・b
YV = "dc1ac14d45bfddfadbee065df0b060e88fd3ec45"                                                    # 流す版の足場（表の欄が全部入った版）
HYOU = "f02234a8672d408ecd2569a40c387ce7d24baaec"                                                  # 固定の表
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out")
if os.path.basename(HERE) != "980_wh_awase": raise SystemExit("止まる：置き場の名が違う")
if os.path.islink(OUT) or (os.path.exists(OUT) and os.listdir(OUT)): raise SystemExit("止まる：out が空でない（前の回が切れたなら、中身を見てから手で消す）")
os.makedirs(OUT, exist_ok=True); atexit.register(shutil.rmtree, OUT, True)

# ==================== 1. 版を取り出す・偽の門・2 本を読み込む ====================
def git(*a, d=HERE, inp=None, env=None):
    r = subprocess.run(["git", "-C", d, *a], input=inp, capture_output=True, env=env)
    if r.returncode: raise SystemExit(f"止まる：git {a[0]} が失敗：{r.stderr.decode(errors='replace')[-200:]}")
    return r.stdout
TOP = git("rev-parse", "--show-toplevel").decode().strip(); KI = OUT + "/ki"; os.makedirs(KI); D980 = "design/checks/980_dai"
for ver, paths in ((YV, [D980] + ["crest/step/" + f for f in ("curve.py", "ba.py", "a14.py", "t4.py")]), (VA, ["design/checks/980_wh_yomi_a"]), (VB, ["design/checks/980_wh_yomi_b"])):
    subprocess.run(["tar", "-x", "-C", KI], input=git("archive", "--format=tar", ver, "--", *paths, d=TOP), check=True)
assert not os.path.exists(KI + "/tools"), "本物の門が取り出した木に在る"
MON, KOTOWARU = [], [False]
def nise(han, kumi, repo=None):
    """偽の門：聞かれた (版, 組) を覚え、KOTOWARU なら断る。本物の許しの行は見ない"""
    MON.append((han, kumi))
    if KOTOWARU[0]: raise SystemExit("開かない：許しの行が無い（偽の門）")
    return "0"*40
for _n in ("tools", "tools.ops", "tools.ops.open_gate"): _m = types.ModuleType(_n); _m.__path__ = []; sys.modules[_n] = _m
sys.modules["tools"].ops = sys.modules["tools.ops"]; sys.modules["tools.ops"].open_gate = sys.modules["tools.ops.open_gate"]; sys.modules["tools.ops.open_gate"].require_open = nise
def _tashikameru():
    from tools.ops.open_gate import require_open
    assert require_open is nise and require_open("x", "y") == "0"*40 and MON.pop() == ("x", "y"), "門が偽物でない"
_tashikameru()
sys.path.insert(0, KI + "/design/checks/980_wh_yomi_a"); import yomu_wh as Z, yomu_wla as A
_s = importlib.util.spec_from_file_location("yomi", KI + "/design/checks/980_wh_yomi_b/yomi.py"); B = importlib.util.module_from_spec(_s); _s.loader.exec_module(B)
assert all(os.path.realpath(m.__file__).startswith(os.path.realpath(KI) + "/") for m in (Z, A, B)), "読み込んだ台本が、取り出した版でない"
for v, f, m in ((VA, "design/checks/980_wh_yomi_a/yomu_wh.py", Z), (VA, "design/checks/980_wh_yomi_a/yomu_wla.py", A), (VB, "design/checks/980_wh_yomi_b/yomi.py", B)): assert open(m.__file__, "rb").read() == git("show", f"{v}:{f}", d=TOP)
DAI, CREST = KI + "/" + D980, KI + "/crest/step"

OCHI, CHI, KAZU = [], [], collections.Counter()      # 落ちた所、一覧の外の違い（字）、数
def miru(what, ok, show=""):
    """1 つの照らし（割れの枠の外の物）"""
    KAZU["照らし"] += 1
    if not ok: CHI.append(what); print(f"  外れ：{what} {show}"[:600], flush=True)
print("# 1. 版"); miru("固定の表の版が同じ", Z.HYOU == B.TABLE == HYOU)
for s in ("Wh", "B"):
    miru(f"紙の SHA-256 が同じ（{s}）", Z.HYOU_SHA[s] == B.PAPER[s][1] == hashlib.sha256(git("show", f"{HYOU}:{B.PAPER[s][0]}", d=TOP)).hexdigest() and Z.KAMI[s] == B.PAPER[s][0]); miru(f"組の名が同じ（{s}）", Z.KUMI[s] == B.KUMI[s])
def tomaru(f, *a):
    """(戻り, 止まった字)"""
    try: return f(*a), None
    except SystemExit as e: return None, str(e.code)
    except Exception as e: return None, f"落ちた {type(e).__name__}: {str(e)[:200]}"
YS, e1 = tomaru(Z.han, YV, "Wh"); YSB, e2 = tomaru(Z.han, YV, "B"); vb, e3 = tomaru(B.version, KI, YV, "Wh", DAI, None); vb2, e4 = tomaru(B.version, KI, YV, "B", DAI, None)
if e1 or e2 or e3 or e4: raise SystemExit(f"止まる：流す版の足場 {YV[:8]} が、2 本の版の照らしを通らない：a {e1}・{e2}／b {e3}・{e4}")
EXP, EXPWB = vb; miru("頭に在るべき SHA-256 の一覧が同じ（17 と 3）", YS == YSB and vb == vb2 and {**EXP, **EXPWB} == {os.path.basename(f): YS[f] for f in Z.SHA17 + Z.SHA_WB} and (len(EXP), len(EXPWB)) == (17, 3))
Z.kariru(KI, YS); SH = B.shared(DAI, CREST); B.shared = lambda *a: SH      # b の main は毎回これを作り直す（重い）。同じ戻りを返すだけの包み。台本の字は替えていない
EV = SH[0]; ANSA = {d: np.asarray(Z.kotae(d), float) for d in "lh"}; ANSB = {d: np.asarray(SH[1][d], float) for d in "lh"}

# ==================== 2. 作った記録を書く側（a・b の関数を使わない。使うのは曲線の値 evalz だけ） ====================
R, GAM, T, TH0, N, NC = .26, .1, .375, .1, 48, 32; EPS = dict(l=.02, h=.025); RHO = dict(l=(1e-3, 1.), h=(1., 1e-3)); UB = complex(1.2, .6); ICHI = {"1": (0., 0.), "2": (.31, .17), "3": (.5, .23)}
WH = [f"W_h_48_{p}{s}" for p in "123" for s in ("_60", "_120", "_240", "")]; BL, BH = "B_l_48_1", "B_h_48_1"; BN = [BL, BH]; M6 = WH[0]; NAN, INF = float("nan"), float("inf"); WARU = {d: EPS[d]*math.sqrt(8*math.pi*GAM*R) for d in "lh"}; TJ = np.arange(16)/40.
def bunkai(name): q = name.split("_"); return q[0], q[1], q[3], int(q[4]) if len(q) == 5 else 480
def shin(p): return complex(.5 + ICHI[p][0]/N, .5 + ICHI[p][1]/N)
_g, _w = np.polynomial.legendre.leggauss(40)
def hakaru(c, z0, eps):
    """a を測る 3 つ目の書き方：Im(z'/z) で、片ごとに 40 点"""
    n = len(c); s = (np.arange(n)[:, None] + (_g + 1)/2).ravel(); w = np.tile(_w/2, n); z = EV(c, s) - z0; d = EV(c, s, 1)
    return float((w*np.abs(z)*np.cos(3*(np.angle(z) - TH0))*(d/z).imag).sum()/(math.pi*R*eps))
FUSHI = np.linalg.inv(np.stack([EV(np.eye(NC)[k], np.arange(NC)*1.) for k in range(NC)], 1)); _C, _D = {}, {}
def kyoku(a, drop):
    """原点が中心で、測ると a になる曲線の係数"""
    k = (drop, float(a))
    if k not in _C:
        th = 2*np.pi*np.arange(NC)/NC; x = float(a)
        for _ in range(14):
            c = FUSHI @ (np.sqrt(R*R*(1 + 2*EPS[drop]*x*np.cos(3*(th - TH0))))*np.exp(1j*th)); d = a - hakaru(c, 0., EPS[drop])
            if abs(d) < 2e-15: break
            x += d
        _C[k] = c
    return _C[k]
def cells_():
    """home と同じ決め：歩の始めに中心が 6 セル以上なら戻す"""
    o = [(0, 0)]; c = np.zeros(2, int)
    for k in range(1, 481):
        z = shin("1") + UB*((k - 1)*T/480) - complex(*c)/N; q = np.round((np.array([z.real, z.imag]) - .5)*N).astype(int)
        if np.abs(q).max() >= N//8: c = c + q
        o.append((int(c[0]), int(c[1])))
    return o
CELLS = cells_(); Y1 = np.r_[3., np.arange(4.)]; _kaz = [0]
def basho(): _kaz[0] += 1; d = f"{OUT}/r{_kaz[0]}"; os.makedirs(d); return d
def kesu(d): assert d.startswith(OUT + "/r") and os.path.dirname(d) == OUT; shutil.rmtree(d)
def joutai(name, a):
    """状態のファイルを 1 組だけ作る。戻り：(歩 -> 道, s_000 の曲線の SHA-256)"""
    kind, drop, p, M = bunkai(name); b = kind == "B"; key = (kind, drop, p, tuple(map(float, a)))
    if key not in _D:
        d = f"{OUT}/j{len(_D)}"; os.makedirs(d); cc = [kyoku(x, drop) for x in a]
        if b:
            for k in range(481):
                c = cc[15*k//480] + (shin(p) + UB*(k*T/480) - complex(*CELLS[k])/N); h = hashlib.sha256(c.tobytes()).hexdigest() if k == 0 else h; np.savez(f"{d}/{k:03d}.npz", c1=c, y1=Y1, cells=np.array(CELLS[k], int))
        else:
            for j in range(16): c = cc[j] + shin(p); h = hashlib.sha256(c.tobytes()).hexdigest() if j == 0 else h; np.savez(f"{d}/{j:03d}.npz", c1=c, y1=Y1, cells=np.zeros(2, int))
        _D[key] = d, h
    d, h = _D[key]; return (lambda k: f"{d}/{k if b else 15*k//M:03d}.npz"), h
def lines_(M): u = .01*(T/M)/N**4; return dict(curve=min(1e-13*R, u), solve=u, theta=u/(math.sqrt(2*math.pi*R)*2), map=min(8.9e-16, u))
def atama(name, kind, drop, p, M, n=N, ten=256, hyou="", **kw):
    rL, rH = RHO[drop]; z = complex(.5 + ICHI[p][0]/n, .5 + ICHI[p][1]/n); nc = 2*n//3
    return dict(dict(name=name, kind=kind, drop=drop, pos=p, kazu=None, hyou=hyou, notes=dict(wb980=dict(EXPWB)), ten=ten, kn=True, U=[1.2, .6] if kind == "B" else [0., 0.], N=n, Nc=nc, M=M, r=rH/rL, rL=rL, rH=rH, muL=.01, muH=.01, theta=.08, NTH=ten*nc, WT="mass", WL=rL/(rL + rH), SGM=GAM, R=R, center=[z.real, z.imag], T=T, tau=T/M, force=True, load=True, CQ=.01, DEEP=0, sha256=dict(EXP)), **kw)
def kiroku(name, h0, F):
    """run980.py の字の形の log。F：床の残りの和の分の目当て"""
    kind, drop, p, M = bunkai(name); b = kind == "B"; LI = lines_(M); ds = F*WARU[drop]/M/2.5; e = .1 if b else INF      # 流れの相手が 0 の W では、比の欄が毎歩 Infinity
    m = lambda k: dict(e_L=e, mass_L=.2123, e_H=e, mass_H=.7877, E=3e-4, area=math.pi*R*R*(1 + 1e-14*(k % 5)), umax_L=.01, umax_H=.01, u_rho=.004, kin_U=1e-5, dG=1e-7)
    L = [dict(head=atama(name, kind, drop, p, M, hyou=B.PAPER["B" if b else "Wh"][1], start_sha256=h0)), dict(lines=LI, CQ=.01), dict(rec=dict(k=0, **m(0)))]
    for k in range(1, M + 1):
        L.append(dict(rec=dict(k=k, cells=list(CELLS[k]) if b else [0, 0], stop=dict(map=4e-16, curve_it=[1e-9, 1e-15], solve=LI["solve"]*.3, curve=LI["curve"]*.2, theta_it=[[1e-9, 1e-17]], theta=LI["theta"]*1e-4), **m(k), st_L=e, st_H=e, st11_L=e, st11_H=e, kn=dict(work_s=1e-20, dual_s=ds, dual_e=ds/2, drop=1e-12, secs=.03), bad_w=0., E_step=dict(before=3e-4, after=3e-4, visc=1e-7*(480/M)), resid=1e-12, secs=40.*k)))
    return L + [dict(done=True, secs=1., cpu=1.)]
isrec = lambda q: isinstance(q, dict) and isinstance(q.get("rec"), dict)
def oku(root, name, a, F=1e-8, f=None, g=None, raw=None):
    """root/name を作る。f：行の並びを替える。g：{歩: None（消す）| 字（壊れた中身）| dict（上書き。DEL で欄を消す）}。raw：書く字を替える"""
    michi, h0 = joutai(name, a); M = bunkai(name)[3]; d = f"{root}/{name}"; os.makedirs(d); L = kiroku(name, h0, F); L = f(L) if f else L
    s = "".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in L); open(d + "/log", "w").write(raw(s) if raw else s)
    last = M if any(isinstance(q, dict) and "done" in q for q in L) else max((q["rec"]["k"] for q in L if isrec(q)), default=-1); g = g or {}
    for k in range(last + 1):
        v = g.get(k, True); o = f"{d}/s_{k:03d}.npz"
        if v is None: continue
        if v is True: os.symlink(michi(k), o)
        elif isinstance(v, bytes): open(o, "wb").write(v)
        else:
            with np.load(michi(k)) as z: x = {i: z[i] for i in z.files}
            x.update(v); np.savez(o, **{i: u for i, u in x.items() if u is not DEL})
    return d
DEL = object()

# ==================== 3. 2 本に読ませる・共通の名に写す ====================
NASHI = lambda name: yomu(OUT + "/nai", name)
def yomu(root, name):
    """同じ記録を 2 本に。入口（main が開くか）は、1 本ごとの形・札から導く（main との合いは 7 で確かめる）"""
    o = dict(name=name); (o["a"], x1), (o["b"], x2) = tomaru(Z.hashiri, root, name, True, YS), tomaru(B.load, f"{root}/{name}", name, EV, True)
    (ka, x3), (fa, x4), (qb, x5) = tomaru(Z.katachi, root, name), tomaru(Z.hashiri, root, name, False), tomaru(B.load, f"{root}/{name}", name, EV, False); o["ochi"] = [x for x in (x1, x2, x3, x4, x5) if x]
    if not o["ochi"]: o["ia"] = ("止まる（形）" if ka[0] else "番号が要る" if fa["fuda"] == "NOT RUN" or fa.get("kire_kake") else "開く", bool(ka[1]), ka[0]); o["ib"] = ("止まる（形）" if qb["rare"] else "番号が要る" if qb["state"] == "NOTRUN" else "開く", bool(qb["cand"]), qb["rare"])
    return o
tsuke = lambda s: "付けない" if s.startswith(("付けない", "語を付けない")) else s
def xa_wh(o):
    x = {}
    for m in WH: q = o["hashiri"][m]; x[m] = q["fuda"] if q["fuda"] != "読める" else "行 2" if q["gyou2"] else "行 5" if q.get("atehame") == "収束しない" else {"FAIL": "FAIL 行 4", "内": "内"}.get(q.get("sen11"), "記録")
    for u, q in o["tani"].items(): x[u] = {"合格": "内", "未達": "FAIL 行 6"}.get(q["go"], q["go"])
    x["組"] = tsuke(o["kumi"]); x["(イ)"] = "合わせ待ち" if o["i"].startswith("付けない（軽い滴") else tsuke(o["i"]); x["G4"] = tsuke(o["G4"]); return x
def xb_wh(o):
    x = {}; g = o["group"]; na = {"判定不能（行 2）": "行 2", "判定不能（行 5）": "行 5", "FAIL（行 4）": "FAIL 行 4", "線の内": "内", "記録（線は単位で）": "記録"}; nu = {"線の内": "内", "FAIL（行 6）": "FAIL 行 6", "判定不能（行 5）": "間", B.NOWORD: "付けない"}
    for m in WH: w = o["runs"][m]["label"]; x[m] = na.get(w, w)
    for p in "123":
        for i in (1, 2): w = o["units"][f"10t_pos{p}_d{i}d{i + 1}"]["label"]; x[f"{p}:{i}"] = nu.get(w, w)
    x["組"] = "未達" if g["i"] == "未達" else "付けない" if g["i"] == B.NOWORD else "線の内" if g["kono_kumi"] == "全部 線の内" else "判定不能"
    for k, v in (("(イ)", "i"), ("G4", "G4")): x[k] = "合わせ待ち" if g[v] == B.AWASE else tsuke(g[v])
    return x
def xa_b(o):
    x = {m: (lambda q: "FAIL 行 2" if q["fuda"] == "FAIL" else {"FAIL": "FAIL 行 5", "試しにならない": "行 3", "読めない": "行 8"}.get(q["go"], q["go"]))(o["hashiri"][m]) for m in BN}
    x["組"] = "線の内" if o["kumi"] == "2 本は線の内" else tsuke(o["kumi"]); x["G7"] = "合わせ待ち" if o["G7"].startswith("付けない（P の 14 本") else tsuke(o["G7"]); return x
def xb_b(o):
    g = o["group"]; x = {m: {"判定不能（行 3）": "行 3", "判定不能（行 8）": "行 8", "FAIL（行 2）": "FAIL 行 2", "FAIL（行 5）": "FAIL 行 5"}.get(o["runs"][m]["label"], o["runs"][m]["label"]) for m in BN}
    x["組"] = "未達" if g["G7"] == "未達" else "付けない" if g["G7"] == B.NOWORD else "線の内" if g["kono_kumi"] == "2 本とも線の内" else "判定不能"; x["G7"] = "合わせ待ち" if g["G7"] == B.AWASE else tsuke(g["G7"]); return x
HABA = {"a": 1e-10, "a_答": 1e-10, "Delta": 1e-9, "E": 1e-8, "外れ": 1e-7, "F_a": 1e-12, "a（B）": 1e-10, "E（B）": 1e-8, "外れ（B）": 1e-7}; SA = collections.defaultdict(float)
def sa(k, x, y):
    if x is None or y is None: return
    v = float(np.max(np.abs(np.asarray(x, float) - np.asarray(y, float)))); SA[k] = max(SA[k], v if v == v else INF)
YOMETA = ("内", "記録", "行 2", "行 5", "FAIL 行 4", "線の内", "FAIL 行 5", "行 3", "行 8")
def kazu_wh(oa, ob, x, y):
    for m in WH:
        q, w = oa["hashiri"][m], ob["runs"][m]
        if x[m] != y[m] or x[m] not in YOMETA: continue
        for k, u, v in (("a", q["a"], w["a"]), ("E", q["E"], w.get("E")), ("外れ", q.get("omega"), w.get("freq_off")), ("外れ", q.get("gensui"), w.get("decay_off")), ("a(0) の外れ", q["a0_hazure"], w["a0_off"]), ("F_a", q["F_a"], w.get("F_a")), ("F_a", q["F_a_nokori"], w.get("F_sum_part")), ("面積", q.get("menseki"), w.get("area_drift"))): sa(k, u, v)
    for p in "123":
        for i in (1, 2):
            q, w, k = oa["tani"][f"{p}:{i}"], ob["units"][f"10t_pos{p}_d{i}d{i + 1}"], f"{p}:{i}"
            if x[k] == y[k] and x[k] in ("内", "間", "FAIL 行 6", "付けない"):
                sa("Delta", [q["A"], q["B"]], w["delta"]); sa("F_a", q["F"], w["F"])
                if None not in (q["shita"], q["ue"], w["low"], w["high"]): sa("両端（比）", [q["shita"], q["ue"]], [w["low"], w["high"]])
def kazu_b(oa, ob, x, y):
    for m in BN:
        q, w = oa["hashiri"][m], ob["runs"][m]
        if x[m] != y[m] or x[m] not in YOMETA: continue
        for k, u, v in (("a（B）", q["a"], w["a"]), ("E（B）", q["E"], w.get("E")), ("外れ（B）", q.get("omega"), w.get("freq_off")), ("外れ（B）", q.get("gensui"), w.get("decay_off")), ("重心（B）", q.get("juushin_zure"), w.get("centroid_off")), ("面積", q.get("menseki"), w.get("area_drift"))): sa(k, u, v)
        for k, u, v in (("床 F_B の残りの分（割合。割 22）", q.get("F_B_nokori"), w.get("F_B_sum_part")), ("床 F_B の P0 の分（割合。割 22）", q.get("F_B_P0"), w.get("F_B_P0_part"))):
            if u is not None and v: sa(k, u/v, 1.)
        if q["cells_owari"] is not None and q["cells_owari"] != w["cells_end"] or q["home_kai"] != w["home_count"]: CHI.append(f"cells の終わりか home の回数が違う：{m}")
S0M = 1e-11
def hon(s, Q, s0=S0M):
    """12 本か 2 本の読みから組まで。戻り (a の形, b の形)"""
    cr = lambda: B.cross({m: copy.deepcopy(Q[m]["b"]) for m in (B.WH if s == "Wh" else B.BN)}, (EXP, EXPWB))
    if s == "Wh": oa, ob = Z.hantei_wh({m: Q[m]["a"] for m in WH}, ("S0_h_48_1", s0), ANSA["h"]), B.judge_wh(cr(), list(ANSB["h"]), s0); x, y = xa_wh(oa), xb_wh(ob); kazu_wh(oa, ob, x, y)
    else: oa, ob = Z.hantei_b({m: Q[m]["a"] for m in BN}, ANSA), B.judge_b(cr(), {d: list(ANSB[d]) for d in "lh"}, {}, {}); x, y = xa_b(oa), xb_b(ob); kazu_b(oa, ob, x, y)
    return x, y

# ==================== 4. 1 つの場合の記録 ====================
ROWS, ZEN = [], {}
def sentaku(s, x, y):
    """違い。割 0（Wh の G4：a 判定不能・b 合わせ待ち）は別に数える"""
    d = {k: (x[k], y[k]) for k in x if x[k] != y[k]}
    if s == "Wh" and d.get("G4") == ("判定不能", "合わせ待ち"): d.pop("G4"); KAZU["割 0"] += 1
    if s == "Wh" and x["G4"] == "判定不能": KAZU["Wh で FAIL も付けない訳も無い（割 0 の母数）"] += 1
    return d
def case(s, what, kw, kime="順", kaku="書", goi=(), iri=(), want=None, tan=True, s0=S0M, irimiru=True):
    """kw：{走り: yomu の戻り}。goi・iri：語・入口で割れると読んだ番号。want：表と決めの札（書いた物だけ照らす）。tan：1 つの形だけの場合（割れなければ「予想したが割れず」）"""
    KAZU["場合"] += 1; KAZU["場合 " + s] += 1; o = dict(s=s, what=what, kime=kime, kaku=kaku, goi=tuple(sorted(goi)), iri=tuple(sorted(iri)), tan=tan, d={}, e={}, za={}, zb={}, wake=""); ROWS.append(o); och = [f"{m}：{t}" for m, p in kw.items() for t in p["ochi"]]
    if not och:
        try: x, y = hon(s, {**ZEN[s], **kw}, s0)
        except (Exception, SystemExit) as ex: och = [f"組：{type(ex).__name__}: {str(ex)[:200]}"]
    if och: o["ochi"] = och; OCHI.append(f"[{s}] {what}：{'／'.join(och)[:400]}"); return None
    o["d"] = sentaku(s, x, y); o["x"], o["y"] = x, y
    if irimiru:
        for m, p in kw.items():
            if p["ia"][0] != p["ib"][0]: o["e"][f"{m} の入口"] = (p["ia"][0], p["ib"][0])
            if p["ia"][1] != p["ib"][1]: o["e"][f"{m} の候補"] = tuple("在り" if v else "無し" for v in (p["ia"][1], p["ib"][1]))
    o["akanai"] = any(p["ia"][0] == p["ib"][0] == "止まる（形）" for p in kw.values())      # どちらの main も開かない
    for k, v in (want or {}).items():
        if v is None: continue
        if x[k] != v: o["za"][k] = (x[k], v)
        if y[k] != v and not (k == "G4" and (y[k], v) == ("合わせ待ち", "判定不能")): o["zb"][k] = (y[k], v)
    if o["d"] or o["e"] or o["za"] or o["zb"]: o["wake"] = "".join(f"\n      {m}：a {p['a']['wake'][:2]}／b {p['b']['why'][:2]}"[:420] for m, p in list(kw.items())[:2])
    if any("FAIL" in v for v in x.values()) != (x["組"] == "未達") or (any("FAIL" in v for v in y.values()) != (y["組"] == "未達") and 2 not in goi): CHI.append(f"表の「FAIL が 1 つでも在れば未達」と違う：[{s}] {what}")
    return o

# ==================== 5. 形の一覧（1 つの走りの 1 つの崩れ × 終わり方） ====================
def rec(L, k): return next(q["rec"] for q in L if isrec(q) and q["rec"].get("k") == k)
def wo(k, p, v):
    """歩 k の欄 p（点つなぎ）を v に"""
    def f(L):
        q = rec(L, k); ks = p.split(".")
        for i in ks[:-1]: q = q[i]
        q.pop(ks[-1], None) if v is DEL else q.__setitem__(ks[-1], v)
        return L
    return f
def hd(**kw): return lambda L: [q["head"].update(kw) for q in L if "head" in q] and L
def hdel(*k): return lambda L: [q["head"].pop(i, None) for q in L if "head" in q for i in k] and L
def hs(f, v="0"*64):
    """頭の台本の SHA-256 を 1 つ替える（DEL で消す）"""
    def g(L):
        for q in L:
            if "head" in q: t = q["head"]["notes"]["wb980"] if f in EXPWB else q["head"]["sha256"]; t.pop(f, None) if v is DEL else t.__setitem__(f, v)
        return L
    return g
def li2(L):
    for q in L:
        if "lines" in q: q["lines"]["curve"] *= 2
    return L
def i_rec(L, k): return max(i for i, q in enumerate(L) if isrec(q) and q["rec"].get("k") == k)
def hajime(L): return next(i for i, q in enumerate(L) if isrec(q))
def owaru(o, c, L):
    if o == "D": return L
    L = L[:i_rec(L, c) + 1]; return L + [dict(died=c, why="x")] if o == "X" else L
def kowa(t):
    """壊れた行。終わった走りは途中に、止まった走りは終わりに、切れた走りは改行なしで終わりに"""
    return lambda L, o: L[:12] + [t + "\n"] + L[12:] if o == "D" else L + [t + "\n"] if o == "X" else L + [t]
def futa(henka=None, aida=0):
    """頭を 2 本に。henka：前の頭の違い。aida：間の歩の数"""
    def f(L):
        q = copy.deepcopy(L[:2])
        if henka: henka(q)
        return q + copy.deepcopy(L[2:2 + aida]) + L
    return f
CUT = dict(Wh=20, B=40); KU, KX = dict(Wh=8, B=32), dict(Wh=9, B=33); NC1 = dict(c1=np.full(NC, complex(NAN, 0.)))
def ijou(s):
    """s の群の崩れの一覧。r：表の類（hyou() が読む）。D・X・K：終わった・died・切れた時に割れると読んだ (語, 入口) の番号"""
    W = s == "Wh"; ku, kx = KU[s], KX[s]; o = []; n_ = ((), ())
    def add(n, r, f=None, g=None, st=None, post=None, raw=None, kime="順", kaku="書", D=n_, X=n_, K=n_, mix=True, os_="DXK"): o.append(dict(n=n, r=r, f=f, g=g, st=st, post=post, raw=raw, kime=kime, kaku=kaku, w=dict(D=D, X=X, K=K), mix=mix, os=os_))
    add("無傷", "無", mix=False); add("paused の行", "無", post=lambda L, e: L + [dict(paused=20)], os_="K", mix=False); add("resumed の行", "無", st=lambda L: L[:9] + [dict(resumed=6)] + L[9:], mix=False)
    nan = "使" if W else "nan"
    for p in ("stop.curve", "stop.solve", "stop.theta", "stop.map", "kn.dual_s", "kn.dual_e", "E_step.visc"): add(f"{p} が NaN", nan, wo(7, p, NAN), kime="順・6")
    add("kn.dual_s が Infinity", nan, wo(7, "kn.dual_s", INF), kime="順・6")
    add("area が NaN", "丑" if W else "nan", wo(5, "area", NAN), kime="5・6", **(dict(D=((), (6,)), K=((), (3, 6))) if W else dict(K=((), (3,)))))
    for p in ("E", "u_rho", "kin_U", "umax_L", "kn.drop"): add(f"{p} が NaN", "記" if W else "nan", wo(6, p, NAN), kime="6", **(dict(D=((), (6,)), K=((5,), (5, 6))) if W else {}))
    for p in ("dG", "mass_L", "kn.work_s"): add(f"{p} が NaN", "無" if W else "nan", wo(6, p, NAN), kime="6")
    add("bad_w が 1", "丑" if W else "外", wo(4, "bad_w", 1.), kime="5", K=((), (3,))); add("bad_w が NaN", "丑" if W else "nan", wo(4, "bad_w", NAN), kime="5・6", K=((), (3,)))
    for p in ("solve", "map"): add(f"停止の線の超え（{p}）", "超", wo(10, "stop." + p, 1e-3))
    add("記録の cells が違う", "cells", wo(11, "cells", [1, 0]), kime="7", K=n_ if W else ((), (21,)))
    add("状態の cells が違う", "cells", g={13: dict(cells=np.array([0, 1]))}, kime="7", kaku="不", K=((), (21,)))
    for t, f in (("ten が 64", hd(ten=64)), ("hyou が違う", hd(hyou="0"*64)), ("ten が無い", hdel("ten")), ("hyou が無い", hdel("hyou"))): add("頭の " + t, "頭", f, kaku="不", **({} if W else dict(D=((10,), ()), X=((10,), ()), K=((10,), ()))))
    add("頭の設定（粘性）が違う", "設", hd(muL=.02), kime="3", kaku="不")
    for f in ("run980.py", "wb980.py"): add(f"台本の SHA が違う（{f}）", "版", hs(f), kime="2")
    add("始めの曲線の SHA が違う", "始", hd(start_sha256="0"*64), kime="1" if W else "3")
    add("lines が式と違う", "線", li2, kime="7", kaku="不", D=((1,), ()), K=n_ if W else ((1,), (1,))); add("lines の行が無い", "欠", lambda L: [q for q in L if "lines" not in q], kaku="不", mix=False)
    for p in ("area", "stop.map", "bad_w", "cells") + (("u_rho", "kn.dual_s", "E_step.visc") if W else ()): add(f"欄 {p} が無い", "欠", wo(14, p, DEL), kaku="不")
    for p in () if W else ("kn.dual_s", "E_step.visc", "kin_U", "u_rho", "dG", "mass_L"): add(f"欄 {p} が無い", "床欠", wo(14, p, DEL), kaku="不", D=((8,), ()))
    add("歩の記録が 1 つ無い", "欠", st=lambda L: L[:i_rec(L, 16)] + L[i_rec(L, 16) + 1:], kime="6", kaku="不"); add("同じ歩が 2 度", "欠", st=lambda L: L[:i_rec(L, 15)] + [copy.deepcopy(L[i_rec(L, 15)])] + L[i_rec(L, 15):], kaku="不")
    add("歩が数を越える", "欠", st=lambda L: L[:-1] + [dict(rec=dict(copy.deepcopy(L[-2]["rec"]), k=bunkai(M6 if W else BL)[3] + 1))] + L[-1:], kaku="不", os_="D", mix=False)
    add("使う歩の状態が無い", "欠", g={ku: None}, kaku="不"); add("使う歩の状態が壊れている", "欠", g={ku: b"kowareta"}, kaku="不")
    add("使わない歩の状態が無い", "状欠", g={kx: None}, kaku="不", D=((9,), ())); add("使わない歩の状態が壊れている", "状欠", g={kx: b"kowareta"}, kaku="不", D=((9,), ()))
    add("使う歩の曲線が NaN", nan, g={ku: NC1}, kime="6", kaku="狭", D=((), (7,)), K=((), (7,))); add("使わない歩の曲線が NaN", "状N" if W else "nan", g={kx: NC1}, kime="6", kaku="狭", D=((7,), ()), K=((7,), ()))
    if W:
        add("y1 が 1e-12 だけ違う", "無", g={0: dict(y1=Y1 + 1e-12)}, kime="1"); add("y1 が 1e-6 違う", "始", g={0: dict(y1=Y1 + 1e-6)}, kime="1"); add("y1 が幅のすぐ内（2.9e-10／3）", "無", g={0: dict(y1=Y1 + 2.9e-10)}, kime="1", mix=False); add("y1 が幅のすぐ外（3.1e-10／3）", "始", g={0: dict(y1=Y1 + 3.1e-10)}, kime="1", mix=False)
        add("y1 の長さが違う", "始", g={0: dict(y1=np.r_[Y1, 0.])}, kime="1", kaku="不", mix=False); add("y1 が NaN", "始", g={0: dict(y1=Y1*NAN)}, kime="1", kaku="不", mix=False); add("始めの状態に y1 が無い", "欠", g={0: dict(y1=DEL)}, kaku="不", mix=False)
    else:
        add("状態の y1 が NaN（使わない歩）", "nan", g={kx: dict(y1=Y1*NAN)}, kime="6", kaku="狭", D=((7,), ()), K=((7,), ()))
        add("始めの状態に y1 が無い", "特", g={0: dict(y1=DEL)}, kaku="不", D=((20,), ()), mix=False); add("歩 0 の状態の cells が 0 でない", "特", g={0: dict(cells=np.array([1, 0]))}, kaku="不", D=((20,), ()), K=((20,), (20,)), mix=False)
    # --- 頭の形
    add("同じ頭 2 本・間に歩が無い", "欠" if W else "無", st=futa(), kime="10", mix=False, **({} if W else dict(D=((), (4,)), X=((), (4,)), K=((), (4,))))); add("同じ頭 3 本・間に歩が無い", "欠" if W else "無", st=lambda L: futa()(futa()(L)), kime="10", mix=False, **({} if W else dict(D=((), (4,)), X=((), (4,)), K=((), (4,)))))
    e11 = ((11,), ()); add("同じ頭 2 本・間に歩 0 と 1", "欠" if W else "頭二", st=futa(aida=2), kaku="狭", mix=False, **({} if W else dict(D=e11, K=e11)))
    add("前の頭だけ台本の SHA が違う", "頭二", st=futa(hs("run980.py", "1"*64)), kime="2", kaku="狭", mix=False, D=e11, K=e11, X=e11 if W else n_); add("前の頭だけ ten が違う", "頭二", st=futa(hd(ten=64)), kaku="狭", mix=False, K=e11, **({} if W else dict(D=e11, X=e11)))
    add("頭の行が無い", "頭無", st=lambda L: [q for q in L if "head" not in q], kaku="不", mix=False, K=((12,), ()), D=n_ if W else ((12,), ()))
    add("頭の行だけ壊れている", "頭無", st=lambda L: ['{"head": {"name": "x\n'] + L[1:], kaku="不", mix=False, D=n_ if W else ((12,), ()), K=((12,), ()))
    # --- 壊れた行
    add("壊れた行", "壊", post=kowa('{"rec": {"k'), kime="10", mix=False); add("壊れた行の中の kn.dual_s が NaN", nan, post=kowa('{"rec": {"k": 13, "kn": {"dual_s": NaN, "dual_e": 1e-1'), kime="6・10", mix=False)
    for p in ("area", "E"): add(f"壊れた行の中の {p} が NaN", "壊記" if W else "nan", post=kowa('{"rec": {"k": 13, "%s": NaN, "mass_H": .7' % p), kime="6・10", mix=False, **(dict(D=((), (6,)), K=((6,), (6,))) if W else {}))
    add("壊れた行の中の died", "止", post=kowa('{"died": 13, "wh'), kime="10", kaku="狭", mix=False); add("名の頭が無い切れ端の NaN", "特" if W else "nan", post=kowa(' "dual_s": NaN, "dual_e": 1e-13}}}'), kaku="不", mix=False, **(dict(D=((), (20,)), K=((20,), (20,))) if W else {}))
    add("終わりの改行だけが無い", "無", raw=lambda t: t.rstrip("\n"), kime="10", kaku="狭", mix=False, D=((), (17,)), X=((), (17,)), K=((), (17,)))
    add("done の後に行", "欠", post=lambda L, e: L + [dict(resumed=1)], kaku="不", mix=False, os_="D"); add("done が 2 つ", "欠", post=lambda L, e: L + [dict(done=True)], kaku="不", mix=False, os_="D")
    add("知らない行", "特", st=lambda L: L[:9] + [dict(x=1)] + L[9:], kaku="不", mix=False, D=((20,), ())); add("空白だけの行", "特", st=lambda L: L[:9] + ["\n"] + L[9:], kaku="不", mix=False, D=((20,), (20,)), X=((), (20,)), K=((), (20,)))
    # --- 頭の SHA の名の欠け・余り、頭の欄の欠け
    e19 = ((19,), ()); x19 = e19 if W else n_
    for n, f in (("頭の sha256 に run980.py の名が無い", hs("run980.py", DEL)), ("頭の sha256 に余りの名", hs("amari.py", "2"*64)), ("notes.wb980 に wb980.py の名が無い", hs("wb980.py", DEL)), ("頭に notes が無い", hdel("notes"))): add(n, "特", f, kime="2", kaku="不", mix=False, D=e19, X=x19, K=e19)
    add("頭の欄 muL が無い", "欠", hdel("muL"), kime="3", kaku="不", mix=False); add("頭に start_sha256 が無い", "欠", hdel("start_sha256"), kaku="不", mix=False)
    return o
def hyou(s, name, js, o):
    """固定の表と決め（8191437534・8190287283・8190009453・8191212943）の字だけから書いた、期待の札。字で決まらない所は None か書かない"""
    r = {j["r"] for j in js}; has = lambda *v: bool(r & set(v)); w = {}
    if has("特"): return w
    if s == "Wh":
        if has("頭", "頭無", "使", "丑", "cells", "版", "設", "始", "止") or o == "X": f = "INVALID"
        elif has("頭二"): f = "INVALID" if o == "D" else None
        elif has("記", "状N", "壊記"): f = "INVALID" if o == "D" and not has("状N") else None
        elif o == "D": f = "INVALID" if has("欠", "状欠", "線", "壊", "超") else "内" if bunkai(name)[3] == 480 else "記録"
        else: f = "NOT RUN"
        w[name] = f; p, M = bunkai(name)[2:]; u = None if f is None else "内" if f in ("内", "記録") else f
        if M == 60: w[f"{p}:1"] = u
        if has("始"):
            for m in WH:
                if bunkai(m)[2] == p: w[m] = "INVALID"
            w[f"{p}:1"] = w[f"{p}:2"] = "INVALID"
        if has("頭二"): return w
        g = "付けない" if has("版", "設", "始") else None; w["組"] = g or (None if f is None else "線の内" if f in ("内", "記録") else "判定不能"); w["(イ)"] = g or "合わせ待ち"; w["G4"] = g or "判定不能"; return w
    if has("頭"): return {name: "INVALID"}
    if o == "X" or has("nan", "止"): f = "FAIL 行 2"
    elif has("cells", "線", "頭無", "頭二", "版", "設", "始") or (o == "D" and has("欠", "状欠", "壊", "床欠")): f = "INVALID"
    elif has("超", "外"): f = "FAIL 行 2"
    else: f = "線の内" if o == "D" else "NOT RUN"
    if has("頭二") and o == "X": f = None      # 前の頭の ten の違いと died：字で決まらない（割 11）
    w[name] = f
    if f is not None: w["組"], w["G7"] = ("未達", "未達") if "FAIL" in f else ("付けない", "付けない") if has("版", "設", "始", "頭無", "頭二") else ("線の内" if f == "線の内" else "判定不能", "合わせ待ち")
    return w
def kuzusu(s, name, js, o, a=None, F=1e-8, root=None):
    """崩れの並び js を 1 本に入れて読む。順：値・頭 → 行の並び → 終わり方 → 後ろの行"""
    def f(L):
        for j in js: L = j["f"](L) if j["f"] else L
        for j in js: L = j["st"](L) if j["st"] else L
        L = owaru(o, CUT[s], L)
        for j in js: L = j["post"](L, o) if j["post"] else L
        return L
    g = {}
    for j in js:
        for k, v in (j["g"] or {}).items(): g[k] = {**g[k], **v} if isinstance(v, dict) and isinstance(g.get(k), dict) else v
    r = root or basho(); oku(r, name, MOTO[name] if a is None else a, F, f, g, next((j["raw"] for j in js if j["raw"]), None)); q = yomu(r, name); root or kesu(r); return q
def awase(js, o, i):
    """割れると読んだ番号の和。B では、台本の SHA か始めの状態の違いと、線 15 の外だけの組が割 2"""
    return {n for j in js for n in j["w"][o][i]}
def fukumu2(s, js, o): r = {j["r"] for j in js}; return s == "B" and o != "X" and bool(r & {"版", "始"}) and bool(r & {"超", "外"})
NA_O = dict(D="終わった", X="died", K="切れた")

# ---- 元の曲線
def au(x): return math.sqrt(np.mean(np.square(x)))
SK = {d: Z.atehame(ANSB[d][1:], TJ[1:], Z.S_HAJIME[d]) for d in "lh"}; assert SK["l"] is not None and SK["h"] is not None
def nami(d, om=0., ga=0.):
    """答えの波。歩 0 は答えそのもの（同じ位置の 4 本の始めをそろえる）。om・ga：角振動数・減衰率の外れ"""
    s = SK[d]; M = np.c_[np.exp(s*TJ[1:]).real, -np.exp(s*TJ[1:]).imag]; c = complex(*np.linalg.lstsq(M, ANSB[d][1:], rcond=None)[0]); a = (c*np.exp(complex(s.real*(1 + ga), s.imag*(1 + om))*TJ)).real; a[0] = ANSB[d][0]; return a
U1 = np.r_[0., np.cos(11*TJ[1:] + .4)]; U1 = U1/au(U1[1:])
def yon(d=(1.6e-4, 4e-5, 1e-5), b=None): b = nami("h") if b is None else b; x = {480: b, 240: b + d[2]*U1}; x[120] = x[240] + d[1]*U1; x[60] = x[120] + d[0]*U1; return x
MOTO = {**{m: yon()[bunkai(m)[3]] for m in WH}, BL: nami("l"), BH: nami("h")}; J0 = dict(n="無傷", r="無", f=None, g=None, st=None, post=None, raw=None, w=dict(D=((), ()), X=((), ()), K=((), ())))
def ichi(p, d=(1.6e-4, 4e-5, 1e-5), b=None, F=1e-8): x = yon(d, b); return {m: kuzusu("Wh", m, [J0], "D", x[bunkai(m)[3]], F) for m in WH if bunkai(m)[2] == p}

print(f"# 2. 無傷の 14 本を作って読む（{time.time() - T0:.0f} 秒）", flush=True)
ROOT = dict(Wh=basho(), B=basho())
for s, na in (("Wh", WH), ("B", BN)): ZEN[s] = {m: kuzusu(s, m, [J0], "D", root=ROOT[s]) for m in na}
for m in WH + BN: sa("作った a と読んだ a（a の側）", MOTO[m], (ZEN["B"] if m in BN else ZEN["Wh"])[m]["a"]["ryou"]["a"])
for d in "lh": sa("a_答", ANSA[d], ANSB[d])
case("Wh", "無傷の 12 本", {}, want={**{m: "内" if bunkai(m)[3] == 480 else "記録" for m in WH}, **{f"{p}:{i}": "内" for p in "123" for i in (1, 2)}, "組": "線の内", "(イ)": "合わせ待ち", "G4": "判定不能"}); case("B", "無傷の 2 本", {}, want={BL: "線の内", BH: "線の内", "組": "線の内", "G7": "合わせ待ち"})
miru("B の走りで home が 3 回", CELLS[-1] != (0, 0) and sum(a != b for a, b in zip(CELLS, CELLS[1:])) == 3, str(CELLS[-1]))

print(f"# 3. 1 つの崩れ × 終わり方（{time.time() - T0:.0f} 秒）", flush=True)
IJ = {s: ijou(s) for s in ("Wh", "B")}; POOL = {s: collections.defaultdict(list) for s in ("Wh", "B")}
def hitotsu(s, name, j, o, tame=True):
    q = kuzusu(s, name, [j], o); goi = awase([j], o, 0); case(s, f"{name}：{j['n']}（{NA_O[o]}）", {name: q}, j["kime"], j["kaku"], goi, awase([j], o, 1), hyou(s, name, [j], o))
    if tame and not q["ochi"]: POOL[s][name].append((f"{name} {j['n']}（{NA_O[o]}）", goi, q, j["r"]))
for s, name in (("Wh", M6), ("B", BH)):
    for j in IJ[s]:
        for o in j["os"]: hitotsu(s, name, j, o)
ERABU = ("無傷", "stop.theta が NaN", "dG が NaN", "bad_w が 1", "頭の ten が 64", "頭の設定（粘性）が違う", "台本の SHA が違う（run980.py）", "始めの曲線の SHA が違う", "y1 が 1e-6 違う", "記録の cells が違う", "lines が式と違う", "使う歩の状態が無い")
for s, name in (("Wh", "W_h_48_1_120"), ("Wh", "W_h_48_3"), ("B", BL)):      # ほかの走りにも、代わりの形を
    for j in IJ[s]:
        if j["n"] in ERABU and not (name == "W_h_48_3" and j["n"] == "使う歩の状態が無い"):      # 480 歩では歩 8 は使う歩でない
            for o in ("DXK" if name != "W_h_48_3" or j["n"] == "無傷" else "D"): hitotsu(s, name, j, o)
# 行の無い記録・頭だけ
def tada(s, name, what, L, kime, goi=(), iri=(), kaku="狭", want=None, n=None):
    """log の字を直に置く（L が None なら置き場も無い）"""
    r = basho()
    if L is not None: os.makedirs(f"{r}/{name}"); open(f"{r}/{name}/log", "w").write(L)
    q = yomu(r, name); kesu(r); case(s, f"{name}：{what}", {name: q}, kime, kaku, goi, iri, want); POOL[s][name].append((f"{name} {what}", set(goi), q, "特")); return q
KARA = {}
for s, name in (("Wh", M6), ("B", BH)):
    L = kiroku(name, joutai(name, MOTO[name])[1], 1e-8); g = {"(イ)": "合わせ待ち"} if s == "Wh" else {"G7": "合わせ待ち"}
    tada(s, name, "流していない（置き場が無い）", None, "順", kaku="書", want={name: "NOT RUN", "組": "判定不能", **g}); KARA[s] = tada(s, name, "log が空", "", "5・10", want={name: "NOT RUN", "組": "判定不能", **g})
    tada(s, name, "頭の行だけ", json.dumps(L[0]) + "\n", "順", want={name: "NOT RUN", "組": "判定不能", **g}); tada(s, name, "頭と lines だけ", "".join(json.dumps(q) + "\n" for q in L[:2]), "順", want={name: "NOT RUN", "組": "判定不能", **g})
    tada(s, name, "頭の書きかけだけ（改行なし）", json.dumps(L[0])[:60], "10", () if s == "Wh" else (12,), want={name: "INVALID"})
# 決め 5 の「子」：外れた位置の、log が空の走りと、流していない走り
y2 = next(q for t, _, q, _ in POOL["Wh"]["W_h_48_1_120"] if "y1 が 1e-6" in t and "終わった" in t); P1 = [m for m in WH if bunkai(m)[2] == "1"]
case("Wh", "子：外れた位置に log が空の走り", {M6: KARA["Wh"], "W_h_48_1_120": y2}, "1・5", "狭", want={**{m: "INVALID" for m in P1}, "1:1": "INVALID", "1:2": "INVALID", "2:1": "内", "組": "付けない", "(イ)": "付けない", "G4": "付けない"})
case("Wh", "外れた位置に流していない走り", {M6: NASHI(M6), "W_h_48_1_120": y2}, "1", "書", want={M6: "NOT RUN", P1[1]: "INVALID", P1[2]: "INVALID", P1[3]: "INVALID", "組": "付けない"})

print(f"# 4. 頭の全部の欄・SHA の全部の名（{time.time() - T0:.0f} 秒）", flush=True)
def kaeru(v): return "x" if v is None or isinstance(v, str) else (not v) if isinstance(v, bool) else [9., 9.] if isinstance(v, list) else v*2 if v else 1
for s, name in (("Wh", M6), ("B", BH)):
    h = kiroku(name, "", 1e-8)[0]["head"]
    for k in h:
        if k in ("sha256", "notes", "start_sha256", "ten", "hyou"): continue
        j = dict(J0, n=f"頭の {k} が違う", r="設", f=hd(**{k: kaeru(h[k])}), kime="3", kaku="不"); hitotsu(s, name, j, "K" if s == "B" else "D", False)
    for f in [*EXP, *EXPWB]: hitotsu(s, name, dict(J0, n=f"台本の SHA が違う（{f}）", r="版", f=hs(f), kime="2", kaku="書"), "K" if s == "B" else "D", False)

print(f"# 5. 線の内外（{time.time() - T0:.0f} 秒）", flush=True)
SEN = {}
def sen(p, what, want, goi=(), kime="順", s0=S0M, **k):
    kw = ichi(p, **k); SEN[what] = kw; case("Wh", f"位置 {p}：{what}", kw, kime, "正", goi, (), want, s0=s0)
def hi(x, y, d=1e-5): return (x*y*d, y*d, d)
g_ = {"組": "未達", "(イ)": "未達", "G4": "未達"}; n_h = {"組": "判定不能", "(イ)": "合わせ待ち", "G4": "判定不能"}
sen("2", "比 3.5・4", {"2:1": "内", "2:2": "内", "組": "線の内"}, d=hi(3.5, 4)); sen("2", "比 3.2・4", {"2:1": "FAIL 行 6", "2:2": "内", **g_}, d=hi(3.2, 4)); sen("3", "比 4・3.2", {"3:1": "内", "3:2": "FAIL 行 6", **g_}, d=hi(4, 3.2))
sen("2", "比 4・3.3（間）", {"2:2": "間", **n_h}, d=hi(4, 3.3)); sen("2", "比 4・3.32", {"2:2": "内"}, d=hi(4, 3.32)); sen("2", "比 4・3.28", {"2:2": "FAIL 行 6", **g_}, d=hi(4, 3.28)); sen("3", "比 3.2・3.3（1 つ間・1 つ未達）", {"3:1": "FAIL 行 6", "3:2": "間", **g_}, d=hi(3.2, 3.3))
sen("2", "床が大きい", {"2:1": "間", "2:2": "間", **n_h}, F=1e-4); sen("3", "S0 の分が大きい", {f"{p}:{i}": "間" for p in "123" for i in (1, 2)}, s0=1e-2)
for om, ga, w in ((.00069, 0, "内"), (.00071, 0, "FAIL 行 4"), (-.00071, 0, "FAIL 行 4"), (0, .0069, "内"), (0, -.0071, "FAIL 行 4")): sen("2", f"線 11：角振動数 {100*om:+.3f} %・減衰率 {100*ga:+.2f} %", {"W_h_48_2": w, **(g_ if "FAIL" in w else {"組": "線の内"})}, b=nami("h", om, ga))
def zure(x): b = nami("h"); b[0] += x; return b
sen("3", "a(0) の外れ 9e-4", {"W_h_48_3": "内", "組": "線の内"}, b=zure(9e-4)); sen("3", "a(0) の外れ 1.1e-3（行 2）", {"W_h_48_3": "行 2", "W_h_48_3_60": "行 2", **n_h}, b=zure(1.1e-3))
KAWARANU = np.abs(nami("h")) + .01; KAWARANU[0] = ANSB["h"][0] if ANSB["h"][0] > 0 else KAWARANU[0]; sen("2", "a の符号が替わらない（行 2）", {"W_h_48_2": "行 2", **n_h}, b=KAWARANU); sen("2", "a の符号が替わらず、比 3.2（行 2 と行 6）", {"W_h_48_2": "行 2", "2:1": "FAIL 行 6", **g_}, b=KAWARANU, d=hi(3.2, 4))
GIZA = next((a for a in [np.r_[ANSB["h"][0], v*(-1.)**np.arange(15)] for v in (.9, .6, .3)] + [np.r_[ANSB["h"][0], np.random.default_rng(i).uniform(-.9, .9, 15)] for i in range(200)] if a[1:].min() < 0 < a[1:].max() and Z.atehame(a[1:], TJ[1:], Z.S_HAJIME["h"]) is None and B.fit(a[1:], B.S_START["h"]) is None), None); assert GIZA is not None, "収束しない形が作れない"
sen("3", "当てはめが収束しない（行 5）", {"W_h_48_3": "行 5", **n_h}, b=GIZA)
# 決め 4：読めない走りの床で語が替わる単位
OKII = dict(J0, n="床が大きい", r="cells", f=lambda L: wo(7, "kn.dual_s", 1.5e-6)(wo(11, "cells", [1, 0])(L)), kime="4"); OKIK = dict(J0, n="床が大きい", r="無", f=wo(7, "kn.dual_s", 1.5e-6), kime="4")
for j, o, f, kk in ((OKII, "D", "INVALID", "書"), (OKIK, "K", "NOT RUN", "書"), (OKIK, "X", "INVALID", "書")): q = kuzusu("Wh", M6, [j], o); case("Wh", f"決め 4：読めない走り（{f}・{NA_O[o]}）の床で単位が替わる", {M6: q}, "4", kk, want={M6: f, "1:1": f, "1:2": "付けない", **n_h}); POOL["Wh"][M6].append((f"{M6} 床が大きい（{NA_O[o]}）", set(), q, "無"))
x = yon(hi(4, 3.2)); kw = {m: kuzusu("Wh", m, [J0], "D", x[bunkai(m)[3]]) for m in P1[1:]}; kw[M6] = kuzusu("Wh", M6, [OKIK], "X", x[60]); case("Wh", "決め 4：読めた床では未達、読めない走りの床を入れると間", kw, "4", want={"1:1": "INVALID", "1:2": "付けない", **n_h})
kw[M6] = kuzusu("Wh", M6, [J0], "X", x[60]); case("Wh", "決め 4：読めない走りの床が小さければ、未達のまま", kw, "4", want={"1:1": "INVALID", "1:2": "FAIL 行 6", **g_})
case("Wh", "位置 1 の 4 本とも died", {m: kuzusu("Wh", m, [J0], "X") for m in P1}, "4", want={**{m: "INVALID" for m in P1}, "1:1": "INVALID", "1:2": "INVALID", **n_h}); case("Wh", "位置 1 の 4 本とも切れた", {m: kuzusu("Wh", m, [J0], "K") for m in P1}, "4", want={**{m: "NOT RUN" for m in P1}, "1:1": "NOT RUN", "1:2": "NOT RUN", **n_h})
for d, name, t in (("l", BL, .00035), ("h", BH, .0007)):
    for om, ga, uchi in ((t - 1e-5, 0, 1), (t + 1e-5, 0, 0), (-t - 1e-5, 0, 0), (0, .0069, 1), (0, -.0071, 0)):
        q = kuzusu("B", name, [J0], "D", nami(d, om, ga)); w = "線の内" if uchi else "FAIL 行 5"; case("B", f"{name}：線 14：角振動数 {100*om:+.3f} %・減衰率 {100*ga:+.2f} %", {name: q}, "順", "正", want={name: w, "組": "線の内" if uchi else "未達", "G7": "合わせ待ち" if uchi else "未達"}); uchi or POOL["B"][name].append((f"{name} 線 14 の外", set(), q, "無"))
for what, a, w in (("a の符号が替わらない", KAWARANU, "行 3"), ("当てはめが収束しない", GIZA, "行 8")): q = kuzusu("B", BH, [J0], "D", a); case("B", f"{BH}：{what}", {BH: q}, "順", "正", want={BH: w, "組": "判定不能", "G7": "合わせ待ち"}); POOL["B"][BH].append((f"{BH} {what}", set(), q, "無"))
CHO = next(j for j in IJ["B"] if j["n"] == "停止の線の超え（solve）"); q = kuzusu("B", BH, [CHO], "D", KAWARANU); case("B", f"{BH}：符号が替わらず、線 15 の外", {BH: q}, "順", "正", want={BH: "FAIL 行 2", "G7": "未達"})

print(f"# 6. 混ぜる（{time.time() - T0:.0f} 秒）", flush=True)
rng = random.Random(980)
def majiru(s, name, kai):
    """1 本に 2〜3 の崩れ：読みの順（どれが先か）"""
    ko = [j for j in IJ[s] if j["mix"]]
    for _ in range(kai):
        js = rng.sample(ko, rng.choice((2, 2, 3))); o = rng.choice("DXK") if s == "Wh" else rng.choice("DXXKK")
        if len({j["n"].split()[0] for j in js}) < len(js) or sum(bool(j["g"]) for j in js) > 1 and len({k for j in js for k in (j["g"] or {})}) < sum(len(j["g"] or {}) for j in js): continue      # 同じ物を 2 度は替えない
        goi = awase(js, o, 0) | ({2} if fukumu2(s, js, o) else set()); case(s, f"{name}：{' ＋ '.join(j['n'] for j in js)}（{NA_O[o]}）", {name: kuzusu(s, name, js, o)}, "順", "不" if any(j["kaku"] == "不" for j in js) else "狭", goi, awase(js, o, 1), hyou(s, name, js, o), tan=False)
majiru("Wh", M6, 260); majiru("B", BH, 140)
g2 = next(j for j in IJ["B"] if j["n"].startswith("台本の SHA")), next(j for j in IJ["B"] if j["n"].startswith("始めの曲線")), next(j for j in IJ["B"] if j["n"] == "bad_w が 1")
for j, t, o in ((g2[0], CHO, "D"), (g2[0], g2[2], "D"), (g2[1], CHO, "D"), (g2[0], CHO, "K"), (g2[0], g2[2], "K")): case("B", f"{BH}：{j['n']} ＋ {t['n']}（{NA_O[o]}）", {BH: kuzusu("B", BH, [j, t], o)}, "2・3", "狭", {2}, awase([j, t], o, 1), hyou("B", BH, [j, t], o))
KUMI2 = {p: [(k, v) for k, v in SEN.items() if v and bunkai(next(iter(v)))[2] == p and k != "S0 の分が大きい"] for p in "23"}      # 位置 2・3 の、線の内外の組
def kasaneru(kai_w, kai_b):
    """読んだ走りを、組の中で混ぜる：表が先（FAIL）と、付けない訳・INVALID・NOT RUN の取り合わせ"""
    for _ in range(kai_w):
        kw, goi, na = {}, set(), []
        for name in (M6, "W_h_48_1_120", "W_h_48_3"):
            if rng.random() < .55 and POOL["Wh"][name]: t, g, q, _r = rng.choice(POOL["Wh"][name]); kw[name] = q; goi |= g; na.append(t)
        for p in "23":
            if rng.random() < .45 and not (p == "3" and "W_h_48_3" in kw): k, v = rng.choice(KUMI2[p]); kw.update(v); na.append(f"位置 {p} {k}")
        if len(kw) > 1: case("Wh", "組：" + "／".join(na), kw, "表が先", "不", goi, (), tan=False, irimiru=False)
    for _ in range(kai_b):
        (t1, g1, q1, _r), (t2, g2_, q2, _r) = rng.choice(POOL["B"][BL]), rng.choice(POOL["B"][BH]); case("B", f"組：{t1}／{t2}", {BL: q1, BH: q2}, "表が先", "不", g1 | g2_, (), tan=False, irimiru=False)
kasaneru(700, 500)
# 当てはめと両端の式を、数だけで
c = collections.Counter()
for _ in range(20000):
    F = 10**rng.uniform(-9, -4); b = rng.choice((2*F, 10**rng.uniform(-6, -3))); a = b*rng.choice((3.3, rng.uniform(2.5, 4.5), 3.3*(1 + rng.uniform(-1e-3, 1e-3)))); c["両端の語が違う"] += A.ryoutan(a, b, F)[0] != B.two_ends(a, b, F)[0]; c["両端"] += 1
for i in range(500):
    d = rng.choice("lh"); r = np.random.default_rng(i); y = nami(d, rng.uniform(-.2, .2), rng.uniform(-.2, .2))[1:] + 10**rng.uniform(-6, -1.3)*r.standard_normal(15); p, q = Z.atehame(y, TJ[1:], Z.S_HAJIME[d]), B.fit(y, B.S_START[d]); c["当てはめ"] += 1; c["当てはめの、収束する・しないが違う"] += (p is None) != (q is None)
    if p is not None and q is not None: c["当てはめの数が 1e-7（割合）より違う"] += abs(p - q) > 1e-7*abs(q); c["当てはめ、どちらも収束"] += 1
print("  数だけの照らし：" + "、".join(f"{k} {v}" for k, v in c.items())); miru("両端の式の語が 2 万組で同じ", c["両端の語が違う"] == 0); miru("当てはめの収束と数が 500 組で同じ", c["当てはめの、収束する・しないが違う"] == 0 and c["当てはめの数が 1e-7（割合）より違う"] == 0)

print(f"# 7. 入口（main を端から端まで）、床の S0・P0、版の欄（{time.time() - T0:.0f} 秒）", flush=True)
def s0_(name="S0_h_48_1", f=None, owari=None, **h):
    n = int(name.split("_")[2]); tau = 1.8/n**2; d = f"{basho()}/{name}"; os.makedirs(d); K = round(T/tau); L = [dict(head=dict(atama(name, "S0", "h", "1", round(1/tau), n, 64, A.SM_SHA, T=1., tau=tau, force=False, load=False, center=[.5, .5], start_sha256="0"*64), **h)), dict(lines={}, CQ=.01)] + [dict(rec=dict(k=k, u_rho=(1e-11 if k == K else 5e-12) if k <= K else 9e-11, e_L=INF)) for k in range(round(1/tau) + 1)] + [dict(done=True)]; L = f(L) if f else L; open(d + "/log", "w").write("".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in L)); return d
def p0_(root, drop, f=None, **h):
    name = f"P0_{drop}_36_1"; d = f"{root}/{name}"; os.makedirs(d); L = [dict(head=dict(atama(name, "P0", drop, "1", 720, 36, 256, Z.G7_SHA, T=1., tau=1/720, force=False, load=False, start_sha256="0"*64), **h))] + [dict(rec=dict(k=k, kin_U=2e-20 if k == 270 else 1e-20 if k < 270 else 1.)) for k in range(300)]; L = f(L) if f else L; open(d + "/log", "w").write("".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in L)); return d
def kr(k): return lambda L: [q for q in L if not isrec(q) or q["rec"]["k"] < k]
def yuka(what, x, y, iri):
    """床の読み：(名, 最大) か 止まる"""
    a, b = "止まる" if x is None else "読む", "止まる" if y is None else "読む"; KAZU["床の場合"] += 1
    if a == b == "読む" and not (x[0] == y[0] and abs(x[1]/y[1] - 1) < 1e-12): CHI.append(f"床の数が違う：{what}")
    ROWS.append(dict(s="床", what=what, kime="8" if "P0" in what else "順", kaku="書" if "died" in what else "不", goi=(), iri=tuple(iri), tan=True, d={}, e={} if a == b else {"床": (a, b)}, za={}, zb={}, wake=""))
for what, f, h, iri in (("無傷", None, {}, ()), (".375 に届かない", kr(300), {}, ()), (".375 の前の died", lambda L: kr(300)(L) + [dict(died=300)], {}, ()), (".375 の後の died", lambda L: L + [dict(died=520)], {}, (13,)), (".375 の後の歩の欠け", lambda L: L[:-5] + L[-4:], {}, (13,)), ("u_rho が NaN", wo(7, "u_rho", NAN), {}, ()), ("歩が 2 度", lambda L: L[:9] + [L[8]] + L[9:], {}, ()), ("頭の ten が 256", None, dict(ten=256), (13,)), ("頭の hyou が違う", None, dict(hyou="0"*64), (13,)), ("粘性が違う", None, dict(muL=.02), (13,)), ("頭の滴が l", None, dict(drop="l"), ()), ("終わりの書きかけ", lambda L: L + ['{"rec": {"k'], {}, ())):
    d = s0_("S0_h_48_1", f, **h); yuka("S0：" + what, tomaru(Z.yomu_s0, d)[0], tomaru(B.load_s0, d)[0], iri)
d = s0_("S0_h_24_1"); yuka("S0：格子 24", tomaru(Z.yomu_s0, d)[0], tomaru(B.load_s0, d)[0], ()); os.rename(d, os.path.dirname(d) + "/S0_l_48_1"); S0L = d = os.path.dirname(d) + "/S0_l_48_1"; yuka("S0：S0_l の名", tomaru(Z.yomu_s0, d)[0], tomaru(B.load_s0, d)[0], ())
for what, f, h, iri in (("無傷", None, {}, ()), (".375 に届かない", kr(200), {}, ()), (".375 の後の died", lambda L: L + [dict(died=300)], {}, (14,)), ("kin_U が NaN", wo(7, "kin_U", NAN), {}, ()), ("kin_U が負", wo(7, "kin_U", -1e-20), {}, ()), ("頭の hyou が違う", None, dict(hyou="0"*64), (14,)), ("頭の ten が 64", None, dict(ten=64), (14,))):
    r = basho(); d = p0_(r, "h", f, **h); v = tomaru(Z.yomu_p0, r, "h")[0]; yuka("P0：" + what, None if v is None or v[0] is None else (v[1], v[0]), tomaru(B.load_p0, d, "h")[0], iri)
S0D, P0D = s0_(), basho(); p0_(P0D, "l"); p0_(P0D, "h")
def main_a(root, s, *ex, hiraku=True):
    b = io.StringIO(); f = f"{OUT}/a.json"; os.path.exists(f) and os.remove(f); n = len(MON)
    with contextlib.redirect_stdout(b): _, e = tomaru(Z.main, [root, "--shu", s, *(("--hiraku", "--ki", KI, "--y", YV, "--out", f) if hiraku else ()), *ex])
    return dict(aita=e is None and hiraku, tomari=e, ji=b.getvalue() + (e or ""), o=json.load(open(f)) if os.path.exists(f) else None, mon=MON[n:])
def main_b(root, s, *ex, hiraku=True):
    b = io.StringIO(); n = len(MON)
    with contextlib.redirect_stdout(b): rc, e = tomaru(B.main, [s, root, "--y", YV, "--dai", DAI, "--crest", CREST, *(("--open", B.PAPER[s][1], "--kumi", B.KUMI[s]) if hiraku else ()), *ex])
    j = tomaru(json.loads, b.getvalue())[0]; return dict(aita=rc == 0 and hiraku, tomari=e, rc=rc, ji=b.getvalue() + (e or ""), o=j, mon=MON[n:])
MORE = re.compile(r"\d(\.\d+)?e[-+]\d+(?![0-9a-f])")
def morenai(ji): t = ji.replace("1e-10", ""); return not MORE.search(t) and "| " not in t and '"a"' not in t and "F_a" not in t and "F_B" not in t and '"E"' not in t
def iriguchi(what, s, kae=None, kime=False, kime8=True, s0=S0D, p0=P0D, iri=(), goi=(), kotowaru=False, michibiki=True, k10="10", kaku="書"):
    """kae：{走り: (崩れの並び, 終わり方) | None（流していない）| 字（log の中身）}"""
    r = basho(); Q = {}
    for m in WH if s == "Wh" else BN:
        if m not in (kae or {}): os.symlink(f"{ROOT[s]}/{m}", f"{r}/{m}"); continue
        v = kae[m]
        if v is None: Q[m] = yomu(r, m)
        elif isinstance(v, str): os.makedirs(f"{r}/{m}"); open(f"{r}/{m}/log", "w").write(v); Q[m] = yomu(r, m)
        else: Q[m] = kuzusu(s, m, [J0 if n is None else next(j for j in IJ[s] if j["n"] == n) for n in v[0]], v[1], root=r)
    mada = [m for m, q in Q.items() if not q["ochi"] and q["b"]["state"] == "NOTRUN"]; KOTOWARU[0] = kotowaru; KAZU["入口の場合"] += 1
    ax = (("--s0", s0) if s == "Wh" and s0 else ()) + (("--p0", p0) if s == "B" and p0 else ()) + (("--g7yomi", "8190000000") if s == "B" and kime8 else ()) + (("--kime", "8190000000") if kime else ())
    bx = (("--s0", s0) if s == "Wh" and s0 else ()) + (("--p0l", p0 + "/P0_l_36_1", "--p0h", p0 + "/P0_h_36_1") if s == "B" and p0 else ()) + (("--g7d2", "8190000000") if s == "B" and kime8 else ()) + (("--notrun", *mada) if kime and mada else ())
    a, b = main_a(r, s, *ax), main_b(r, s, *bx); KOTOWARU[0] = False; o = dict(s=s, what="入口：" + what, kime=k10, kaku=kaku, goi=tuple(goi), iri=tuple(iri), tan=True, d={}, e={}, za={}, zb={}, wake=""); ROWS.append(o)
    for t, q in (("a", a), ("b", b)):
        if q["tomari"] and ("落ちた" in q["tomari"]): OCHI.append(f"{t} の main：[{s}] {what}：{q['tomari']}")
        if not q["aita"] and not morenai(q["ji"]): CHI.append(f"{t} が、開かないのに値の形の字を出した：[{s}] {what}")
        if any(v != (HYOU, B.KUMI[s]) for v in q["mon"]) or (q["aita"] and len(q["mon"]) != 1): CHI.append(f"{t} が門に聞いた版か組が違う：[{s}] {what} {q['mon']}")
    if a["aita"] != b["aita"]: o["e"]["main が開くか"] = tuple("開く" if q["aita"] else "止まる" for q in (a, b)); o["wake"] = f"\n      a {(a['tomari'] or '')[:160]}／b {b['ji'][:160] if not b['aita'] else ''}"
    elif a["aita"] and a["o"] and b["o"]: x, y = (xa_wh(a["o"]), xb_wh(b["o"])) if s == "Wh" else (xa_b(a["o"]), xb_b(b["o"])); (kazu_wh if s == "Wh" else kazu_b)(a["o"], b["o"], x, y); o["d"] = sentaku(s, x, y); o["x"], o["y"] = x, y
    if michibiki:
        for t, q, i in (("a", a, "ia"), ("b", b, "ib")):
            v = all(p[i][0] == "開く" or (p[i][0] == "番号が要る" and kime) for p in Q.values() if not p["ochi"])
            if v != q["aita"]: CHI.append(f"入口の導き（1 本ごとの形）と {t} の main が違う：[{s}] {what}：導き {v}、main {q['aita']} {q['ji'][-200:]}")
            for m, p in Q.items():      # 止まった時は、走りの名と形の名、候補の字
                if not q["aita"] and p[i][0] == "止まる（形）" and not (m in q["ji"] and all(k in q["ji"] for k in p[i][2])): CHI.append(f"{t} が、止まった走りの名か形の名を書かない：[{s}] {what}")
                if not q["aita"] and p[i][0] == "止まる（形）" and p[i][1] and f"「{'判定不能' if s == 'Wh' else '未達'}」の候補" not in q["ji"]: CHI.append(f"{t} が、候補の字を書かない：[{s}] {what}")
    kesu(r); return a, b
iriguchi("無傷", "Wh"); iriguchi("無傷", "B"); iriguchi("門が断る", "Wh", kotowaru=True, michibiki=False, k10="9"); iriguchi("門が断る", "B", kotowaru=True, michibiki=False, k10="9")
iriguchi("S0 を渡さない", "Wh", s0=None, michibiki=False, k10="順"); iriguchi("S0_l を渡す", "Wh", s0=S0L, michibiki=False, k10="順")
iriguchi("G7 の段 2 の番号を渡さない", "B", kime8=False, michibiki=False, k10="8"); iriguchi("P0 の置き場を渡さない", "B", p0=None, michibiki=False, iri=(15,), k10="8")
for s, m in (("Wh", M6), ("B", BH)):
    iriguchi("died", s, {m: ([None], "X")}); iriguchi("切れた、番号なし", s, {m: ([None], "K")}); iriguchi("切れた、番号在り", s, {m: ([None], "K")}, kime=True); iriguchi("流していない、番号なし", s, {m: None}); iriguchi("流していない、番号在り", s, {m: None}, kime=True)
    iriguchi("log が空、番号在り", s, {m: ""}, kime=True, kaku="狭"); iriguchi("died と壊れた行（候補）", s, {m: (["壊れた行"], "X")}); iriguchi("終わった走りの壊れた行", s, {m: (["壊れた行"], "D")}); iriguchi("書きかけの行、番号在り", s, {m: (["壊れた行"], "K")}, kime=True)
    iriguchi("使う欄の NaN で終わった", s, {m: (["stop.theta が NaN"], "D")}); iriguchi("bad_w の後に切れた（丑）、番号在り", s, {m: (["bad_w が 1"], "K")}, kime=True, iri=(3,), kaku="狭"); iriguchi("頭の台本の SHA の違い", s, {m: (["台本の SHA が違う（run980.py）"], "D")}, k10="2")
    iriguchi("同じ頭 2 本・間に歩が無い", s, {m: (["同じ頭 2 本・間に歩が無い"], "D")}, iri=() if s == "Wh" else (4,))
iriguchi("E の NaN の後に切れた、番号なし", "Wh", {M6: (["E が NaN"], "K")}, iri=(5,), kaku="狭"); iriguchi("E の NaN の後に切れた、番号在り", "Wh", {M6: (["E が NaN"], "K")}, kime=True, goi=(5,), kaku="狭")
iriguchi("lines の違い", "B", {BH: (["lines が式と違う"], "D")}, goi=(1,), kaku="不", k10="7"); iriguchi("使う歩の曲線の NaN の後に切れた、番号なし", "B", {BH: (["使う歩の曲線が NaN"], "K")}, iri=(7,), kaku="狭")
# B と W の差（記録だけ。割 18）
w_, s_ = MOTO[BH] + np.r_[0., np.full(15, 1e-3)], [SK["h"].real - .01, SK["h"].imag + .02]
u, v = Z.hantei_b({m: ZEN["B"][m]["a"] for m in BN}, ANSA, None, {"W_h_48_1": dict(a=w_.tolist(), s=s_)})["hashiri"][BH]["W_sa"], B.judge_b(B.cross({m: copy.deepcopy(ZEN["B"][m]["b"]) for m in B.BN}, (EXP, EXPWB)), {d: list(ANSB[d]) for d in "lh"}, {}, {"h": dict(a=w_.tolist(), s=s_)})["runs"][BH]["W_diff"]
x = {k: (f"{p:.6e}", f"{q:.6e}") for k, p, q in (("a の差の根", u["a_rms"], v["a_rms"]), ("角振動数の差", u["omega"], v["freq"]), ("減衰率の差", u["gensui"], v["decay"])) if abs(p - q) > 1e-9}
ROWS.append(dict(s="B", what="W との差（作った差 1e-3、s の差 -.01・.02）", kime="順", kaku="書", goi=(18,), iri=(), tan=True, d=x, e={}, za={}, zb={}, wake="")); miru("W との差の大きさは、符号と点の数のほかは同じ", abs(abs(u["omega"]) - v["freq"]) < 1e-9 and abs(abs(u["gensui"]) - v["decay"]) < 1e-9 and abs(u["a_rms"]*math.sqrt(16/15) - v["a_rms"]) < 1e-9)
# 値を開かない呼び方・段 1
for s, m in (("Wh", M6), ("B", BH)):
    r = basho(); [os.symlink(f"{ROOT[s]}/{x}", f"{r}/{x}") for x in (WH if s == "Wh" else BN) if x != m]; kuzusu(s, m, [next(j for j in IJ[s] if j["n"] == "壊れた行")], "X", root=r)
    for t, q in (("a", main_a(r, s, hiraku=False)), ("b", main_b(r, s, hiraku=False))): miru(f"開かない呼び方：{t}（{s}）が、値の形の字を出さず、門を呼ばず、候補を書く", not q["tomari"] and not q["mon"] and morenai(q["ji"]) and f"「{'判定不能' if s == 'Wh' else '未達'}」の候補" in q["ji"], (q["tomari"] or "") + q["ji"][:300])
a, b = main_a(ROOT["Wh"], "Wh", "--dan", "1", hiraku=False), main_b(ROOT["Wh"], "Wh", "--dan", "1", hiraku=False); miru("段 1 は、4 本の札だけ", not a["tomari"] and b["rc"] == 0 and a["ji"].count("：読める（") == 4 and sorted(b["o"] or {}) == sorted(P1) and morenai(a["ji"]) and morenai(b["ji"]))
a, b = main_a(ROOT["Wh"], "Wh", "--dan", "1", "--s0", S0D), main_b(ROOT["Wh"], "Wh", "--dan", "1", "--s0", S0D); miru("段 1 は、開く呼び方を断る", bool(a["tomari"]) and not a["aita"] and not b["aita"] and morenai(a["ji"]) and morenai(b["ji"]) and not a["mon"] + b["mon"])
# 版の欄：out の中の偽の git（本物の中身は alternates で読むだけ。書くのは out の中だけ）
YG = OUT + "/ygit"; os.makedirs(YG); EN = dict(os.environ, GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1", GIT_AUTHOR_NAME="shiken", GIT_AUTHOR_EMAIL="shiken@invalid", GIT_COMMITTER_NAME="shiken", GIT_COMMITTER_EMAIL="shiken@invalid", GIT_INDEX_FILE=YG + "/.git/index980")
yg = lambda *a, inp=None: git(*a, d=YG, inp=inp, env=EN).decode().strip(); yg("init", "-q"); assert os.path.realpath(yg("rev-parse", "--show-toplevel")) == os.path.realpath(YG) and os.path.realpath(yg("rev-parse", "--absolute-git-dir")) == os.path.realpath(YG + "/.git"), "偽の git でない"
os.makedirs(YG + "/.git/objects/info", exist_ok=True); open(YG + "/.git/objects/info/alternates", "w").write(os.path.join(os.path.abspath(os.path.join(TOP, git("rev-parse", "--git-common-dir", d=TOP).decode().strip())), "objects") + "\n")
def yv(f=None, crest=False):
    """欄を 1 つ崩した流す版。戻り (commit, その 980_dai の写し)"""
    d = f"{basho()}/dai"; shutil.copytree(DAI, d); yg("read-tree", YV)
    k, w = (json.load(open(f"{d}/{n}.json")) for n in ("kotei980", "kotei_wb980")); f and f(k, w)
    for n, j in (("kotei980", k), ("kotei_wb980", w)):
        if f: t = json.dumps(j, ensure_ascii=False, indent=1).encode(); open(f"{d}/{n}.json", "wb").write(t); yg("update-index", "--add", "--cacheinfo", f"100644,{yg('hash-object', '-w', '--stdin', inp=t)},{D980}/{n}.json")
    if crest: yg("update-index", "--add", "--cacheinfo", f"100644,{yg('hash-object', '-w', '--stdin', inp=b'x')},crest/step/x980.txt")
    return yg("commit-tree", yg("write-tree"), "-m", "y"), d
def st(*p):
    v = p[-1]
    def f(k, w):
        q = dict(k=k, w=w)[p[0]]
        for i in p[1:-1]: q = q[i]
        q["v"] = v
    return f
Z.REPO = YG
for s, t in (("Wh", "W"), ("B", "B")):
    for what, f, crest, num, w, iri in (("そのまま", None, False, None, "通る", ()), ("hyou が空", st("w", "hyou", s, None), False, None, "断る", ()), ("hyou が違う", st("w", "hyou", s, "0"*64), False, None, "断る", ()), ("ten が 64", st("k", "ten", t, 64), False, None, "断る", ()), ("ten.V が空", st("k", "ten", "V", None), False, None, "断る", ()),
                                        ("hyou_han が別の紙", st("k", "hyou_han", s, f"{HYOU}:{B.PAPER['B' if s == 'Wh' else 'Wh'][0]}"), False, None, "断る", ()), ("hyou_han が空", st("k", "hyou_han", s, None), False, None, "断る", ()), ("crest/step の木が違い、番号なし", None, True, None, "断る", ()), ("crest/step の木が違い、番号在り", None, True, 8190000000, "通る", ()), ("軽い滴の ε が違う", st("k", "W", "eps", .03), False, None, None, (21,))):
        y, dd = yv(f, crest); (x1, u1), (x2, u2) = tomaru(Z.han, y, s, str(num) if num else None), tomaru(B.version, YG, y, s, dd, num); a, b = ("断る" if v is None else "通る" for v in (x1, x2)); KAZU["版の場合"] += 1
        ROWS.append(dict(s=s, what=f"流す版の欄：{what}", kime="順", kaku="不", goi=(), iri=iri, tan=True, d={}, e={} if a == b else {"版の照らし": (a, b)}, za={"版": (a, w)} if w and a != w else {}, zb={"版": (b, w)} if w and b != w else {}, wake=f"\n      a {u1}／b {u2}"[:400]))
Z.REPO = Z.HERE

# ==================== 8. 結果 ====================
print(f"\n# 8. 結果（{time.time() - T0:.0f} 秒）")
def shurui(k): return "走り" if k in WH + BN else "単位" if re.fullmatch(r"\d:\d", k) else "入口" if k.endswith("入口") else "候補" if k.endswith("候補") else k
def kata_(d): return "、".join(sorted({f"{shurui(k)} a {v[0]}／b {v[1]}" for k, v in d.items()}))
ban = lambda v: "・".join(map(str, v)) or "無し"
print("## 8.1 割れた形（番号は WARERU.md。語＝札・単位・組の語、入口＝開くか・番号が要るか・候補の字）")
G = collections.OrderedDict()
for r in ROWS:
    for w, d, y in (("語", r["d"], r["goi"]), ("入口", r["e"], r["iri"])):
        if d and y and r["tan"]: G.setdefault((w, r["s"], y, kata_(d)), []).append(r)
for (w, s, y, k), v in sorted(G.items(), key=lambda q: (q[0][0], q[0][2], q[0][1])):
    print(f"割 {ban(y)}・{w}・{s}：{k}：{len(v)}（書き得るか {'・'.join(sorted({r['kaku'] for r in v}))}。決め {'・'.join(sorted({r['kime'] for r in v}))}" + (f"。どちらの main も開かない形 {sum(bool(r.get('akanai')) for r in v)}" if w == "語" else "") + "）：" + "／".join(r["what"] for r in v[:5]) + (f" ほか {len(v) - 5}" if len(v) > 5 else ""))
print(f"割 0（Wh の G4。a 判定不能／b 合わせ待ち）：{KAZU['割 0']} 場合（FAIL も付けない訳も無い {KAZU['Wh で FAIL も付けない訳も無い（割 0 の母数）']} 場合のうち）")
mz = [r for r in ROWS if not r["tan"]]; print(f"混ぜた場合 {len(mz)}：語の割れ {sum(bool(r['d']) for r in mz)}（一覧の番号の在る形 {sum(bool(r['d'] and r['goi']) for r in mz)}）、入口の割れ {sum(bool(r['e']) for r in mz)}（同じく {sum(bool(r['e'] and r['iri']) for r in mz)}）")
print("## 8.2 一覧の外の割れ"); soto = [(w, r, d) for r in ROWS for w, d, y in (("語", r["d"], r["goi"]), ("入口", r["e"], r["iri"])) if d and not y]
GG = collections.OrderedDict()
for w, r, d in soto: GG.setdefault((w, r["s"], kata_(d), r["kaku"]), []).append(r)
for (w, s, k, kk), v in sorted(GG.items(), key=lambda q: -len(q[1])): print(f"外・{w}・{s}・{kk}：{k}：{len(v)}（混ぜた物 {sum(not r['tan'] for r in v)}）：" + "／".join(r["what"] for r in ([r for r in v if r["tan"]] or v)[:6]))
print(f"一覧の外の割れ {len(soto)}")
print("## 8.3 割れると読んだが、割れなかった形"); nai = [(w, r, y) for r in ROWS if r["tan"] and not r.get("ochi") for w, d, y in (("語", r["d"], r["goi"]), ("入口", r["e"], r["iri"])) if y and not d]
for w, r, y in nai: print(f"割れず 割 {ban(y)}・{w}・{r['s']}：{r['what']}")
print(f"割れると読んだが割れず {len(nai)}")
print("## 8.4 表と決めの字から書いた期待と違う札（期待は、この台本の hyou()。割れの寄せ先の手がかり）")
for t, z in (("a", "za"), ("b", "zb")):
    H = collections.OrderedDict()
    for r in ROWS:
        if r[z]: H.setdefault((r["s"], tuple(sorted(set(r["goi"]) | set(r["iri"]))), "、".join(sorted({f"{shurui(k)} {v[0]}（期待 {v[1]}）" for k, v in r[z].items()}))), []).append(r)
    for (s, y, k), v in sorted(H.items(), key=lambda q: (q[0][1], q[0][0])): print(f"{t}・{s}・割 {ban(y)}：{k}：{len(v)}：" + "／".join(r["what"] for r in v[:3]) + (f" ほか {len(v) - 3}" if len(v) > 3 else ""))
    print(f"{t} が期待と違う場合 {sum(len(v) for v in H.values())}、うち一覧の番号の無い形 {sum(len(v) for q, v in H.items() if not q[1])}")
mg = [(r["s"], r["what"]) for r in ROWS if (r["za"] or r["zb"]) and not r["goi"] and not r["iri"]]
print("## 8.5 決めごとの数（場合・語の割れ・入口の割れ。1 つの場合が 2 つの決めに入る物は両方で数える）")
for k in ["1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "順", "表が先"]:
    v = [r for r in ROWS if k in r["kime"].split("・")]; print(f"決め {k}：{len(v)}・{sum(bool(r['d']) for r in v)}・{sum(bool(r['e']) for r in v)}" if k.isdigit() else f"{'読みの順' if k == '順' else 'FAIL と付けない訳の取り合わせ'}：{len(v)}・{sum(bool(r['d']) for r in v)}・{sum(bool(r['e']) for r in v)}")
print("決め 11：全部の場合で (イ)・G7・G4 を見た")
print("## 8.6 数の差の最大（読めた走りと単位。幅は元の表の 4.2 節）"); hz = []
for k, v in sorted(SA.items()):
    print(f"  {k}：{v:.2e}" + (f"（幅 {HABA[k]:.0e}）" if k in HABA else "（幅の定めは無い）")); k in HABA and v > HABA[k] and hz.append(k)
print("## 8.7 まとめ"); print("、".join(f"{k} {v}" for k, v in KAZU.items()))
for x in OCHI[:20]: print("落ちた：" + x)
for x in list(dict.fromkeys(CHI))[:40]: print("外れ：" + x)
dame = bool(soto or OCHI or CHI or hz or mg)
print(f"場合 {len(ROWS)}：一覧の中の割れ（1 つの形）{sum(len(v) for v in G.values())}、一覧の外の割れ {len(soto)}、割れると読んだが割れず {len(nai)}、番号が無いのに期待と違う {len(mg)}、読む台本が落ちた {len(OCHI)}、照らしの外れ {len(set(CHI))}、幅を超えた数 {hz or '無し'}。偽の門が聞かれた回数 {len(MON)}")
print(f"{time.time() - T0:.0f} 秒、メモリの最大 {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f} MB。終わりの値 {int(dame)}"); sys.exit(int(dame))
