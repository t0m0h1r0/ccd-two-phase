"""own fakes (keys of the real records) -> the two reading scripts -> compare. No function of either reading script's own examples is used.
   TREE=<tree of f052327b with 145_teki_read2.py of 83f54efd in design/checks> fake2.py WORK [SWBPX]   WORK must be an empty or new folder; nothing of the real runs is read.
   from V_919_awase2/fake2.py (351b1c55): modules loaded in the order of the runs, cases Y for the second repairs (#919 8113595529). Environment: source crest/step/env.sh theoremA 24 1
   from V_919_awase/fake.py (ca9aa059). Changed: waves of the right size that begin with the true start curve, scipy is the real one, states can be read with "with", the end curve of step 1 can be bent (P), decisions 8113217175 / 8113302196 and rows below a missing run (X)."""
import sys, time, os, io, json, math, copy, shutil, hashlib, contextlib, re
import numpy as np
W = os.path.dirname(os.path.abspath(__file__)); T = os.environ["TREE"]; D = T + "/design/checks"; sys.path[:0] = [T + "/crest/step", D + "/145_teki_run", D]
import read145 as A, importlib      # the order of the real mouth: read145 (t4, curve), then fastA and r3t, then start145
import fastA, r3t, t4, curve, start145 as ST
B = importlib.import_module("145_teki_read2")
FIX = "0d58186b88c16c7b39c51faf5c5d936c2bb22adccf11999ac07c41f066eb7bda"; LINES = D + "/145_teki_LINES.md"
assert hashlib.sha256(open(LINES, "rb").read()).hexdigest() == FIX
_ld = np.load; MEM = {}
class Z(dict):
    def __enter__(o): return o
    def __exit__(o, *a): return False
def cload(f, *a, **k):
    q = MEM.get(os.path.realpath(f))
    return q if q is not None and os.path.getsize(f) == 0 else _ld(f, *a, **k)
np.load = cload
RUNS = dict(S0_24=("S0", 24, 80, .25), S1_24=("S1", 24, 80, .25), S2_24=("S2", 24, 80, .25), W_24=("W", 24, 120, .375), Wp_24=("Wp", 24, 120, .375), S1_36=("S1", 36, 180, .25), S2_36=("S2", 36, 180, .25), W_36=("W", 36, 270, .375), W_48=("W", 48, 480, .375))
R, Z0, TH0, GAM = .26, .5473 + .5119j, .1, .1; SANS = -3.51323226 + 9.73412177j; EPS = dict(W=.002, Wp=.01); BN = {24: 3.694e-6, 36: 2.767e-7}
REF = json.load(open(D + "/145_teki_run/record145.json"))
FILES = {f: D + "/145_teki_run/" + f for f in ("run145.py", "start145.py")} | {f: T + "/crest/step/" + f for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "theta.py")} | {"stop.py": T + "/crest/step/setups/stop_tau_h4/stop.py"}
VERS = {f: hashlib.sha256(open(p, "rb").read()).hexdigest() for f, p in FILES.items()}
# ---- curves (basis of the writing side: t4 / curve / start145)
_g, _w = np.polynomial.legendre.leggauss(16)
def quad(c):
    s = (np.arange(len(c))[:, None] + (_g + 1)/2).ravel(); w = np.tile(_w/2, len(c)); return w, curve.evalz(c, s), curve.evalz(c, s, 1)
def area(c): w, z, p = quad(c - c.mean()); return float(.5*(w @ (np.conj(z)*p).imag))
def swing(c, eps):
    w, z, p = quad(c); z = z - Z0; r = np.abs(z); v = (w*r*(np.conj(z)*p).imag/r**2) @ np.exp(3j*(np.angle(z) - TH0))/(math.pi*R*eps); return v.real, v.imag
def wavebase(n):
    th = 2*np.pi*np.arange(n)/n; cir = ST.even(n); d = [ST.interp(R*f(3*(th - TH0))*np.exp(1j*th)) for f in (np.cos, np.sin)]
    d = [x/swing(cir + .002*x, .002)[i] for i, x in enumerate(d)]; return cir, d[0], d[1]
def ex(t): return np.exp(-1j*math.pi/4 + SANS*np.asarray(t, float)).real
def wv(dw=0., dd=0.): return lambda t: np.exp(-1j*math.pi/4 + complex(SANS.real*(1 + dd), SANS.imag*(1 + dw))*np.asarray(t, float)).real
rms = lambda x: float(np.sqrt(np.mean(np.asarray(x)**2))); T30 = np.arange(1, 31)/80
def bump(t): f = lambda t: np.sin(SANS.imag*np.asarray(t))*np.exp(SANS.real*np.asarray(t)); return f(t)/rms(f(T30))*rms(ex(T30))
def waves(d48=(.001, .004), ratio=4., V=1e-6, r36=None):
    f = lambda r: wv(d48[0]*r, d48[1]*r); a = f(ratio); return {"W_24": a, "Wp_24": lambda t: a(t) + 24*V*bump(t), "W_36": f(ratio**.585 if r36 is None else r36), "W_48": f(1)}
CUR = {}
def curves(name, amp=None, side=None):
    kind, N, M, TE = RUNS[name]; n = 2*N//3
    if kind[0] == "S":
        if (kind, n) not in CUR: CUR[kind, n] = dict(S0=ST.even, S2=ST.uneven, S1=lambda n: ST.equil(ST.uneven(n)))[kind](n)
        return [CUR[kind, n]]*(M + 1)
    cir, dc, ds = wavebase(n); e = EPS[kind]; t = np.arange(M + 1)*TE/M; a = (amp or waves()[name])(t); b = side(t) if side else 0*t
    if (kind, n) not in CUR: CUR[kind, n] = ST.start(kind, n)[0]
    return [CUR[kind, n]] + [cir + e*(x*dc + y*ds) for x, y in zip(a[1:], b[1:])]
def bent0(name, x):
    """start curve whose a(0) is moved by x"""
    kind, N, M, TE = RUNS[name]; n = 2*N//3; return base(name)["s"][0][0] + EPS[kind]*x*wavebase(n)[1]
def zeros_like_ref(o):
    if isinstance(o, dict): return {k: zeros_like_ref(v) for k, v in o.items()}
    if isinstance(o, list): return [zeros_like_ref(v) for v in o]
    return o
def fake(name, amp=None, side=None):
    kind, N, M, TE = RUNS[name]; tau = TE/M; u4 = tau/N**4; lines = dict(curve=min(1e-13*R, .01*u4), solve=.01*u4, theta=.01*u4/(math.sqrt(2*math.pi*R)*2), map=min(8.9e-16, .01*u4))
    cs = curves(name, amp, side); S = kind[0] == "S"; u = {"S2": .5*BN.get(N, 0)}.get(kind, 3e-12 if S else 1e-3); um = 50*u if kind == "S2" or not S else 2e-10
    head = dict(name=name, drop="light inside", N=N, Nc=2*N//3, M=M, r=1000., rL=1e-3, rH=1., muL=.01, muH=.01, theta=.08, NTH=128*N//3, WT="mass", WL=1e-3/1.001, SGM=GAM, R=R, center=[Z0.real, Z0.imag], T=TE, tau=tau, force=0, load=0, CQ=.01, DEEP=0, lines_sha256=FIX, start_sha256=hashlib.sha256(np.asarray(cs[0]).tobytes()).hexdigest(), sha256=dict(VERS))
    assert set(head) == set(REF["head"])
    ar = {}; As = [ar.setdefault(id(c), area(c)) for c in cs]; rec = []
    for k in range(M + 1):
        r = copy.deepcopy(REF["rec" if k else "rec0"]); uu = (0. if S else math.sqrt(2e-6)) if k == 0 else u; vv = 0. if k == 0 else um
        r.update(k=k, u_rho=uu, E=uu**2/2, umax_L=vv, umax_H=vv/3, area=As[k], mass_L=As[k], e_L=math.nan, e_H=math.nan, sat=math.nan)
        if k: r.update(st_L=math.inf, st_H=math.inf, st11_L=math.nan, st11_H=math.inf)
        if k:
            r.update(q_mid=2.5e-16, q_end=5e-16, bad_w=0, curve=[cs[k].real.tolist(), cs[k].imag.tolist()])
            r["stop"] = dict(curve_it=[1e-9, 1e-17], theta_it=[[1e-6, 0.]], **{q: .5*x for q, x in lines.items()})
        rec.append(r)
    y0 = np.zeros(8) if S else np.ones(8)
    return dict(name=name, head=head, lines=dict(lines=lines, CQ=.01), rec=rec, end=[dict(done=True, secs=1.5, cpu=1.4, peak_GB=1.0)], gate=[dict(copy.deepcopy(REF["gate"]), k=k) for k in [1, *range(10, M + 1, 10)]],
                s={k: (c, y0 if k == 0 else np.ones(8)) for k, c in enumerate(cs)}, st={k: cs[k - 1] for k in range(1, M + 1)}, raw={}, drop=set(), loglines=None)
BASE = {}; SEEN = {}; TAGS = {}; SKIPPED = []; ERR = []; GROUP = [""]; CPU_STOP = 1000
def base(n, **kw):
    if kw: return fake(n, **kw)
    if n not in BASE: BASE[n] = fake(n)
    return BASE[n]
def clone(b): return dict(b, head=copy.deepcopy(b["head"]), lines=copy.deepcopy(b["lines"]), rec=copy.deepcopy(b["rec"]), end=copy.deepcopy(b["end"]), gate=copy.deepcopy(b["gate"]), s=dict(b["s"]), st=dict(b["st"]), raw={}, drop=set())
def put_npz(d, k, b, pre):
    f = d + "/%s_%03d.npz" % (pre, k); open(f, "w").close()
    MEM[os.path.realpath(f)] = Z(c1=b["s"][k][0], y1=b["s"][k][1]) if pre == "s" else Z(cm=b["st"][k], ym=b["raw"].get(("ym", k), np.zeros(8)), t=np.float64(0.))
def write(d, b, basedir=None, bb=None):
    os.makedirs(d)
    L = [dict(head=b["head"]), b["lines"]] + [dict(rec=r) for r in b["rec"]] + b["end"]
    L = [json.dumps(x) for x in L if x is not None]
    if b.get("loglines"): L = b["loglines"](L)
    open(d + "/log", "w").write("".join(x + "\n" for x in L))
    if b["gate"] is not None: open(d + "/gate.jsonl", "w").write("".join((x if isinstance(x, str) else json.dumps(x)) + "\n" for x in b["gate"]))
    for pre, key in (("s", "s"), ("st", "st")):
        for k in b[key]:
            f = "/%s_%03d.npz" % (pre, k)
            put_npz(d, k, b, pre)
    for f, txt in b["raw"].items():
        if isinstance(f, str):
            if os.path.exists(d + "/" + f): os.unlink(d + "/" + f)
            if txt is not None: open(d + "/" + f, "w").write(txt)
def run(fn):
    o = io.StringIO()
    try:
        with contextlib.redirect_stdout(o), np.errstate(all="ignore"): rc = fn()
        return rc, o.getvalue(), None
    except BaseException as e: return None, o.getvalue(), type(e).__name__ + ": " + str(e)[:100]
def case(label, *a, **k):
    try: case_(label, *a, **k)
    except Exception as e: ERR.append(label); print(f"道具の誤り | {label} | {type(e).__name__}: {str(e)[:120]}", flush=True)
def case_(label, mod=None, fresh=None, extra=None, nogate=(), gateover=False, pre=None, shaarg=FIX, start=None):
    keep = A.start_curve
    if start: A.start_curve = lambda kind, n: start.get((kind, n), None) if (kind, n) in start else keep(kind, n)
    try: case__(label, mod, fresh, extra, nogate, gateover, shaarg)
    finally: A.start_curve = keep
def case__(label, mod, fresh, extra, nogate, gateover, shaarg):
    """mod: {run: f(book)}; fresh: {run: kwargs of fake}"""
    if time.process_time() > CPU_STOP: SKIPPED.append(label); return
    root = WORK + "/case"; shutil.rmtree(root, ignore_errors=True); os.makedirs(root)
    for k in [k for k in MEM if k.startswith(os.path.realpath(root) + "/")]: del MEM[k]
    for n in RUNS:
        bd = WORK + "/base/" + n
        if n in (mod or {}) or n in (fresh or {}):
            b = clone(fake(n, **fresh[n]) if n in (fresh or {}) else BASE[n])
            if n in (mod or {}):
                if mod[n] is None: continue
                mod[n](b)
            write(root + "/" + n, b, bd, BASE[n])
        else: os.symlink(bd, root + "/" + n)
    for n in RUNS: open(root + f"/{n}.out", "w").close()
    if extra: extra(root)
    ng = ["--no-gate", *nogate] if nogate else []
    _, ob, eb = run(lambda: A.main([root])); blind1 = eb or ob.strip().splitlines()[-1].split(":")[-1].strip()
    _, ob2, eb2 = run(lambda: B.blind(root))
    r1 = run(lambda: A.main([root, "--open", shaarg, *ng])); j1 = json.load(open(root + "/read145.json")) if r1[0] == 0 else None
    r2 = run(lambda: B.opening(root, LINES, shaarg, root + "/read2.json", gateover)); j2 = json.load(open(root + "/read2.json")) if r2[0] == 0 else None
    def head(r, j, one):
        rc, out, err = r
        if err: return "例外 " + err
        if rc != 0: return "開かない[" + " ".join(out.split())[:170] + "]"
        if one: return "S%d(%s) W%d" % (j["S"]["row"], ",".join(map(str, j["S"]["also"])), j["W"]["row"])
        return "S%d(%s) W%d(%s)" % (j["S"]["rows"][0][0], ",".join(str(x[0]) for x in j["S"]["rows"][1:]), j["W"]["rows"][0][0], ",".join(str(x[0]) for x in j["W"]["rows"][1:]))
    a, b = head(r1, j1, True), head(r2, j2, False); note = []
    if j1 and j2:
        same = (j1["S"]["row"], j1["W"]["row"]) == (j2["S"]["rows"][0][0], j2["W"]["rows"][0][0]); tag = "一致" if same else "違う:行"
        if same:
            w1, w2 = j1["S"]["word"], j2["S"]["rows"][0][1]
            if not (w1 == w2 or (j1["S"]["row"] == 1 and w1.startswith(w2))): note.append(f"S の語の字が違う {w1} | {w2}")
            w1, w2 = j1["W"]["word"], j2["W"]["rows"][0][1]
            if not (w1 == w2 or w1.startswith(w2)): note.append(f"W の語の字が違う {w1} | {w2}")
            if j1["S"]["also"] != [x[0] for x in j2["S"]["rows"][1:]]: tag = "違う:下の行"
        note += numbers(j1, j2); v1, v2 = set(j1["S"]["values"]), set(j2["S"]["q"])
        if v1 != v2: note.append(f"S の値を出す本が違う 1人目 {sorted(v1)} 2人目 {sorted(v2)}")
    else:
        rc1, rc2 = (r1[0] == 0), (r2[0] == 0); tag = "どちらも開かない" if not rc1 and not rc2 else "違う:片方だけ開く"
    TAGS.setdefault((GROUP[0], tag), []).append(label)
    print(f"{tag:10s} | {label} | 1人目 {a} | 2人目 {b} | 値を出さない口1: {blind1}" + ("".join("\n      " + x for x in note[:6])), flush=True)
def numbers(j1, j2):
    """largest relative difference of the numbers both give, on runs both read"""
    out = []; rel = lambda x, y: 0. if x == y else abs(x - y)/max(abs(x), abs(y))
    def cmp(name, x, y, atol):
        if x is None or y is None or (isinstance(x, float) and math.isnan(x)):
            if not ((x is None or math.isnan(x)) and (y is None or math.isnan(y))): out.append(f"数の有無 {name} {x} {y}")
        elif abs(x - y) > atol and rel(x, y) > 1e-6: out.append(f"数の差 {name} {x:.8g} {y:.8g}")
    s2 = j2["S"]["q"]
    for n, q in j1["S"]["values"].items():
        if n not in s2: out.append(f"S の本 {n} は 1 人目だけが値を出す"); continue
        z = s2[n]; cmp(n + " u", q["u"], max(z["u"]), 0); cmp(n + " area", q["area"], z["area"], 2e-14); cmp(n + " Q", q["Q"], z["Q"][-1], 0); cmp(n + " umax", max(q["umax"]), max(z["v"]), 0)
        if "p" in q:
            for i in (0, 1): cmp(n + " press%d" % i, abs(q["p"][i]), z["press"][i], 2e-9); cmp(n + " form%d" % i, q["shape"][i], z["form"][i], 2e-9)
    wq = j2["W"]["q"]; v = j1["W"]["values"]
    for n, r in j1["W"]["runs"].items():
        if n not in wq: continue
        z = wq[n]; cmp(n + " a(0)", r["a"][0], z["a0"], 1e-10); d = max(abs(x - y) for x, y in zip(r["a"][1:], z["a"])); e = max(abs(x - y) for x, y in zip(r["b"][1:], z["b"])); SEEN["振れの差"] = max(SEEN.get("振れの差", 0), d); SEEN["sin の側の差"] = max(SEEN.get("sin の側の差", 0), e)
        if d > 1e-9 or e > 1e-9: out.append(f"振れの差 {n} {d:.1e} {e:.1e}")
        if "turn" in v: cmp(n + " 符号の替わり", v["turn"][n], z["zero"], 1e-9)
    if "E" in v:
        SEEN["波の数を比べた件"] = SEEN.get("波の数を比べた件", 0) + 1
        for n, z in wq.items():
            if n.startswith("W_"):
                N = n[2:]; cmp(n + " E", v["E"][N], z["E"], 0); s = z["s"]; cmp(n + " 減衰", v["s"][N][0], None if s is None else -s[0], 0); cmp(n + " 角振動数", v["s"][N][1], None if s is None else s[1], 0)
        cmp("V", v["V"], j2["W"]["derived"]["V"], 0)
        for k in ("24-48", "24-36", "36-48"): cmp("傾き " + k, v["slope"][k], j2["W"]["derived"][k.replace("-", "→")], 1e-9)
    return out
def memo():
    st, stl, wv_, ld, fl, lk, qs, qw = A.status, A.still, A.wave, B.load, B.faults, B.lacks, B.quant_S, B.quant_W
    M = {}; BOOKS = {}
    def link(root, name): return os.path.islink(root + "/" + name)
    def once(key, f):
        if key not in M: M[key] = f()
        return M[key]
    A.status = lambda root, name: once(("st", name), lambda: st(root, name)) if link(root, name) else st(root, name)
    A.still = lambda root, name, rec, control=False: once(("still", name, control), lambda: stl(root, name, rec, control)) if link(root, name) else stl(root, name, rec, control)
    A.wave = lambda root, name: once(("wave", name), lambda: wv_(root, name)) if link(root, name) else wv_(root, name)
    def load(root, name):
        if not link(root, name): return ld(root, name)
        b = once(("ld", name), lambda: ld(root, name)); BOOKS[id(b)] = name; return b
    B.load = load
    B.faults = lambda b, S2=None: list(once(("fl", BOOKS[id(b)], None if S2 is None else S2.tobytes()), lambda: fl(b, S2))) if id(b) in BOOKS else fl(b, S2)
    B.lacks = lambda b: dict(once(("lk", BOOKS[id(b)]), lambda: lk(b))) if id(b) in BOOKS else lk(b)
    B.quant_S = lambda b: once(("qs", BOOKS[id(b)]), lambda: qs(b)) if id(b) in BOOKS else qs(b)
    B.quant_W = lambda b: once(("qw", BOOKS[id(b)]), lambda: qw(b)) if id(b) in BOOKS else qw(b)
# ---------- cases ----------
def rec(k, **kw):
    def f(b):
        for i in np.atleast_1d(k):
            b["rec"][i].update(kw)
            if "u_rho" in kw and "E" not in kw: b["rec"][i]["E"] = kw["u_rho"]**2/2
    return f
def every(**kw): return lambda b: rec(range(1, len(b["rec"])), **kw)(b)
def chain(*fs): return lambda b: [f(b) for f in fs]
def set_curve(b, k, c, area_too=True):
    b["s"][k] = (c, b["s"][k][1])
    if k: b["rec"][k]["curve"] = [c.real.tolist(), c.imag.tolist()]
    if area_too: b["rec"][k]["area"] = b["rec"][k]["mass_L"] = area(c)
    if k == 0: b["head"]["start_sha256"] = hashlib.sha256(c.tobytes()).hexdigest()
def grow(k, d):
    def f(b): c = b["s"][k][0]; set_curve(b, k, c.mean() + (c - c.mean())*math.sqrt(1 + d))
    return f
def ovalc(c, a):
    n = len(c); th = 2*np.pi*np.arange(n)/n; z = c + ST.interp(R*a*np.cos(2*th)*np.exp(1j*th)); return z.mean() + (z - z.mean())*math.sqrt(area(c)/area(z))
def oval(k, a): return lambda b: set_curve(b, k, ovalc(b["s"][k][0], a))
def stage(k, a): return lambda b: b["st"].__setitem__(k, ovalc(b["st"][k], a))
def press_at(n, i, a):
    """i = 0: end curve of step 1; i = 1: start curve of the last step; (first script's own number is only used to choose a)"""
    b = base(n); M = RUNS[n][2]; k = (1, M - 1)[i]; c = b["s"][k][0]; z = ovalc(c, a); return A.pressure(b["s"][0][0], b["st"][1], z) if i == 0 else A.pressure(z, b["st"][M], b["s"][M][0])
def solve_a(fn, target, lo, hi):
    for _ in range(60):
        m = (lo + hi)/2; lo, hi = (m, hi) if fn(m) < target else (lo, m)
    return lo
def shape_at(a): b = base("S1_24"); return A.shape(ovalc(b["s"][80][0], a))
def S_cases():
    case("基準（全部内）")
    for n in ("S0_24", "S1_24", "S1_36"):
        K = 17
        case(f"{n} ‖u‖ 線の上ちょうど 1e-11", {n: rec(K, u_rho=1e-11)}); case(f"{n} ‖u‖ 1e-11×1.001、Q 小", {n: rec(K, u_rho=1.001e-11)}); case(f"{n} ‖u‖ 超え・全部 ≤Q", {n: chain(every(q_mid=1e-10), rec(K, u_rho=2e-11))})
        case(f"{n} 速さ 中 1e-9 ちょうど", {n: rec(K, umax_L=1e-9)}); case(f"{n} 速さ 外 1.001e-9、‖u‖>Q", {n: rec(K, umax_H=1.001e-9)}); case(f"{n} 速さ超え・‖u‖≤Q", {n: chain(every(q_mid=1e-10), rec(K, umax_L=2e-9))})
        case(f"{n} 超え 2 歩、片方 >Q", {n: chain(rec(1, u_rho=2e-11), rec(range(40, 81), q_mid=1e-10), rec(60, u_rho=2e-11))})
        case(f"{n} 超えた歩は ≤Q・超えない歩が >Q", {n: chain(rec(range(10, len(base(n)['rec'])), q_mid=1e-10), rec(60, u_rho=2e-11))})
    case("S1_24 は行6の型・S1_36 は行7の型", {"S1_24": rec(5, u_rho=2e-11), "S1_36": chain(every(q_mid=1e-10), rec(5, u_rho=2e-11))})
    case("S1_24 は行7の型・S1_36 は行6の型", {"S1_36": rec(5, u_rho=2e-11), "S1_24": chain(every(q_mid=1e-10), rec(5, u_rho=2e-11))})
    for n, N in (("S2_24", 24), ("S2_36", 36)):
        for lab, f in (("ちょうど", 1.), ("少し内", 1 - 1e-6), ("少し外", 1 + 1e-6)): case(f"{n} ‖u‖ = 1.02 B {lab}", {n: rec(33, u_rho=1.02*BN[N]*f)})
    for lab, v in (("ちょうど 1e-9", 1e-9), ("0.999e-9", .999e-9), ("1.001e-9", 1.001e-9), ("0", 0.)): case(f"S2_24 全部の歩 ‖u‖ {lab}", {"S2_24": every(u_rho=v)})
    case("S2_36 全部の歩 ‖u‖ 0（下の側は 24 だけ）", {"S2_36": every(u_rho=0.)})
    for n in ("S0_24", "S2_36"):
        for d in (.9e-12, 1.1e-12, -1.1e-12, 1e-9): case(f"{n} 面積 {d:g}", {n: grow(40, d)})
    case("W_48 面積 1e-9（波の本）", {"W_48": grow(400, 1e-9)})
    for n in ("S1_24", "S2_24", "S1_36"):
        M = RUNS[n][2]
        for a in (1e-4, 1e-3): case(f"{n} 終わりの形を楕円 {a:g}", {n: oval(M, a)}); case(f"{n} 1 歩目の段の曲線 楕円 {a:g}", {n: stage(1, a)}); case(f"{n} 終わりの段の曲線 楕円 {a:g}", {n: stage(M, a)})
    case("S0_24 終わりの形を楕円 1e-3（行 8 は S1・S2 だけ）", {"S0_24": oval(80, 1e-3)})
    for f in (.995, 1.005):
        a = solve_a(shape_at, 1e-5*f, 0, 1e-3); case(f"S1_24 形の外れ = 1e-5×{f}", {"S1_24": oval(80, a)})
    case("行4と行5・6・8が同時", {"S0_24": rec(5, u_rho=2e-11), "S2_24": rec(5, u_rho=1e-5), "S1_24": rec(5, u_rho=2e-11), "S1_36": oval(180, 1e-3)})
    case("行3と行5・8", {"S0_24": chain(every(q_mid=1e-10), rec(5, u_rho=2e-11)), "S2_36": rec(5, u_rho=1e-6), "S1_36": oval(180, 1e-3)})
    case("行2と行4", {"S0_24": rec(5, u_rho=2e-11), "S2_24": grow(9, 1e-9)})
    case("行5・6・8・9", {"S2_36": rec(5, u_rho=1e-6), "S1_24": rec(5, u_rho=2e-11), "S1_36": oval(180, 1e-3), "S2_24": every(u_rho=1e-10)})
    case("歩0 の S0 の ‖u‖ が 2e-11（始め）", {"S0_24": rec(0, u_rho=2e-11)})
def W_cases():
    def wcase(label, w, sides=None):
        case(label, fresh={n: dict(amp=w[n]) for n in w} if not sides else {n: dict(amp=w[n], side=sides) for n in w})
    wcase("W 次数2・大きさ内（行6）", waves()); wcase("W sin の側あり", waves(), lambda t: .3*ex(t))
    wcase("W 次数2・大きさ外（行7）", waves(d48=(.003, .012))); wcase("W 次数低・内（行8）", waves(ratio=1.5)); wcase("W 次数低・外（行9）", waves(d48=(.003, .012), ratio=1.5))
    wcase("W V 大・内（行4）", waves(V=1e-2)); wcase("W V 大・外（行5）", waves(d48=(.003, .012), V=1e-2)); wcase("W 床（行4）", waves(d48=(0, 0))); wcase("W 床と V 大", waves(d48=(0, 0), V=1e-3))
    for f in (.99, 1.01):
        wcase(f"W 角振動数 .16%×{f}", waves(d48=(.0016*f, 0))); wcase(f"W 角振動数 −.16%×{f}", waves(d48=(-.0016*f, 0))); wcase(f"W 減衰率 .7%×{f}", waves(d48=(0, .007*f))); wcase(f"W 減衰率 −.7%×{f}", waves(d48=(0, -.007*f)))
    for r in (3.3, 3.4, 3.45, 3.48, 3.5, 3.55, 3.65): wcase(f"W 傾きの境の辺り ratio {r}", waves(ratio=r))
    for d in (2e-5, 3e-5, 4e-5, 5e-5, 7e-5): wcase(f"W 床の境の辺り d48 {d}", waves(d48=(d/6, d)))
    for v in (1e-4, 2e-4, 3e-4, 4e-4, 6e-4, 1e-3): wcase(f"W V の境の辺り {v}", waves(V=v))
    wcase("W 24→48 は低いが 36→48 は高い", waves(ratio=1.5, r36=6.)); wcase("W_36 だけ大きく外れ（値だけ）", waves(r36=20.))
    def a0(ns, x): return {n: (lambda b, n=n: set_curve(b, 0, bent0(n, x))) for n in ns}, {(RUNS[n][0], 2*RUNS[n][1]//3): bent0(n, x) for n in ns}
    for ns in (("W_48",), ("W_36",), ("W_24", "Wp_24")):
        for x in (.0006, .0009, .0015, -.0006, -.0009, -.0015, .01): m, st = a0(ns, x); case(f"{'・'.join(ns)} の a(0) に {x:+g}（1 人目の始めの形の検査は、この形を正とした）", m, start=st)
    case("W_48 の a(0) に +.01（1 人目の始めの形の検査はそのまま）", a0(("W_48",), .01)[0])
    for n in ("W_24", "W_36", "W_48", "Wp_24"):
        wcase(f"{n} 角振動数 1.45 倍（替わりが窓の外）", dict(waves(), **{n: wv(.45)})); wcase(f"{n} 角振動数 .7 倍", dict(waves(), **{n: wv(-.3)}))
    wcase("W_48 替わり無し", dict(waves(), W_48=lambda t: .7071068*np.exp(-t)))
    wcase("W_48 早い替わりが .1 と .24 の 2 つ", dict(waves(), W_48=lambda t: ex(t) if False else np.where(np.abs(t - .11) < .02, -.1, ex(t))))
    wcase("W_48 替わりの後は大きい雑音（当てはめ）", dict(waves(), W_48=lambda t: np.where(t < .28, ex(t), ex(t) + .5*np.sin(400*t))))
    wcase("W_48 1 点おきの符号（当てはめ）", dict(waves(), W_48=lambda t: np.where(t < .28, ex(t), (-1.)**np.round(t*80))))
    wcase("W_48 後ろが増える", dict(waves(), W_48=lambda t: np.where(t < .28, ex(t), -.3*np.exp(30*(t - .28)))))
    wcase("W_48 段の形", dict(waves(), W_48=lambda t: np.where(t < .25, .7071068, -.7071068)))
    wcase("W_24 当てはめだけ崩れる", dict(waves(), W_24=lambda t: np.where(t < .28, ex(t), (-1.)**np.round(t*80)*3)))
    wcase("W_48 の振れが 全部 0", dict(waves(), W_48=lambda t: 0*t))
    case("W 行1と行2・3が同時（W_24 が止まる・W_48 の a(0) 外）", {"W_24": die(50), **a0(("W_48",), .01)[0]}, start=a0(("W_48",), .01)[1])
def die(k, why="RuntimeError: stop line not reached: solve 7.77e-07 > 5.43e-11"):
    def f(b):
        b["rec"] = b["rec"][:k]; b["end"] = [dict(died=k, why=why)]; b["gate"] = None; b["s"] = {i: v for i, v in b["s"].items() if i < k}; b["st"] = {i: v for i, v in b["st"].items() if i <= k}
    return f
def drop_key(k, *path):
    def f(b):
        for i in np.atleast_1d(k):
            o = b["rec"][i]
            for p in path[:-1]: o = o[p]
            del o[path[-1]]
    return f
def set_path(k, val, *path):
    def f(b):
        o = b["rec"][k]
        for p in path[:-1]: o = o[p]
        o[path[-1]] = val
    return f
def B_cases():
    for n in ("S1_24", "W_48"):
        K = 7
        for path in (("u_rho",), ("umax_L",), ("umax_H",), ("area",), ("q_mid",), ("q_end",), ("bad_w",), ("E",), ("mass_L",), ("mass_H",), ("e_G",), ("st_E",), ("E_step", "after"), ("work",), ("dsurf",), ("stop", "curve"), ("mom",), ("secs",), ("e_L",)):
            nan = [math.nan, 0] if path == ("mom",) else math.nan
            case(f"{n} 歩{K} {'.'.join(path)} = NaN", {n: set_path(K, nan, *path)}); case(f"{n} 歩{K} {'.'.join(path)} の欠け", {n: drop_key(K, *path)})
        for path in (("u_rho",), ("area",), ("E",), ("mass_L",), ("umax_L",)):
            case(f"{n} 歩0 {path[0]} = NaN", {n: set_path(0, math.nan, *path)}); case(f"{n} 歩0 {path[0]} の欠け", {n: drop_key(0, *path)})
        case(f"{n} 歩7 u_rho = inf", {n: set_path(7, math.inf, "u_rho")}); case(f"{n} 歩7 u_rho が字", {n: set_path(7, "3e-12", "u_rho")}); case(f"{n} 歩7 u_rho が null", {n: set_path(7, None, "u_rho")})
        case(f"{n} 歩7 bad_w = 1", {n: set_path(7, 1, "bad_w")}); case(f"{n} 歩7 bad_w = .5", {n: set_path(7, .5, "bad_w")})
        case(f"{n} 歩7 stop の欠け", {n: drop_key(7, "stop")})
        for q in ("curve", "solve", "theta", "map"):
            case(f"{n} 歩7 stop.{q} が線の 3 倍", {n: lambda b, q=q: b["rec"][7]["stop"].__setitem__(q, max(3*b["lines"]["lines"][q], 3e-15))})
        case(f"{n} lines の行が無い", {n: lambda b: b.update(lines=None)}); case(f"{n} lines の値違い（10 倍）", {n: lambda b: b["lines"]["lines"].update(solve=10*b["lines"]["lines"]["solve"])})
        M = RUNS[n][2]
        case(f"{n} 歩 7 の抜け", {n: lambda b: b["rec"].pop(7)}); case(f"{n} 歩 7 が 2 度", {n: lambda b: b["rec"].insert(7, copy.deepcopy(b["rec"][7]))}); case(f"{n} 順の入れ替え", {n: lambda b: b["rec"].__setitem__(slice(7, 9), b["rec"][7:9][::-1])})
        case(f"{n} 歩 0 が無い", {n: lambda b: b["rec"].pop(0)}); case(f"{n} 最後の歩が無いのに done", {n: lambda b: b["rec"].pop()}); case(f"{n} M を越える歩", {n: lambda b: b["rec"].append(dict(copy.deepcopy(b["rec"][-1]), k=len(b["rec"])))})
        case(f"{n} 自分で止まった（died）", {n: die(M//2)}); case(f"{n} 自分で止まった（why に数なし、曲線は全部）", {n: lambda b: b.update(end=[dict(died=7, why="ValueError")])})
        case(f"{n} 終わりの行が無い（走っている）", {n: lambda b: b.update(end=[])}); case(f"{n} 途中（半分まで、終わりの行なし）", {n: chain(die(M//2), lambda b: b.update(end=[]))})
        case(f"{n} paused で終わる", {n: chain(die(M//2), lambda b: b.update(end=[dict(paused=M//2 - 1, secs=1.)]))})
        def pr(b): b["loglines"] = lambda L: L[:12] + [json.dumps(dict(paused=9, secs=1.)), json.dumps(dict(resumed=9))] + L[12:]
        case(f"{n} paused・resumed の行が途中に在って done（正しい走り）", {n: pr})
        case(f"{n} done の後にもう 1 行 resumed", {n: lambda b: b["end"].append(dict(resumed=M))})
        case(f"{n} done: false", {n: lambda b: b.update(end=[dict(done=False)])})
        def br(b): b["loglines"] = lambda L: L[:9] + ["{broken"] + L[9:]
        case(f"{n} 途中に読めない行（done）", {n: br})
        def br2(b): b["loglines"] = lambda L: L + ['{"rec":']
        case(f"{n} 終わりの行の後に読めない行", {n: br2})
        def twohead(b): b["loglines"] = lambda L: L[:1] + [json.dumps(dict(head=dict(json.loads(L[0])["head"], R=.27)))] + L[1:]
        case(f"{n} 頭が 2 つ（後のが違う）", {n: twohead})
        case(f"{n} 門の行が 1 つ足りない", {n: lambda b: b["gate"].pop(3)}); case(f"{n} 門の行が 1 つ足りない・印あり", {n: lambda b: b["gate"].pop(3)}, nogate=[n], gateover=True)
        case(f"{n} 門の 1 歩目が足りない・印あり", {n: lambda b: b["gate"].pop(0)}, nogate=[n], gateover=True)
        case(f"{n} 門のファイル無し", {n: lambda b: b.update(gate=None)}); case(f"{n} 門のファイル無し・印あり", {n: lambda b: b.update(gate=None)}, nogate=[n], gateover=True)
        case(f"{n} 門がそろうのに印", nogate=[n], gateover=True)
        case(f"{n} 門の値 NaN", {n: lambda b: b["gate"][2].update(grad=math.nan)}); case(f"{n} 門の列の中 NaN", {n: lambda b: b["gate"][2].update(kappa=[0, math.nan])}); case(f"{n} 門の値が null", {n: lambda b: b["gate"][2].update(grad=None)})
        case(f"{n} 門に読めない行が足し", {n: lambda b: b["gate"].append("{brok")}); case(f"{n} 門の行が 2 度", {n: lambda b: b["gate"].append(dict(b["gate"][2]))})
        mid = 13
        case(f"{n} s_013 が無い", {n: lambda b: b["s"].pop(mid)}); case(f"{n} st_013 が無い", {n: lambda b: b["st"].pop(mid)}); case(f"{n} 最後の段 st が無い", {n: lambda b: b["st"].pop(M)})
        case(f"{n} s_013 が壊れている", {n: lambda b: b["raw"].update({"s_013.npz": "x"})}); case(f"{n} st_013 が壊れている", {n: lambda b: b["raw"].update({"st_013.npz": "x"})}); case(f"{n} s_000 が壊れている", {n: lambda b: b["raw"].update({"s_000.npz": "x"})})
        case(f"{n} s の書きかけの .tmp.npz が残る", {n: lambda b: b["raw"].update({"s_014.npz.tmp.npz": "x"})})
        nanc = lambda c: np.r_[np.nan + 0j, c[1:]]
        case(f"{n} s_013 の曲線 NaN", {n: lambda b: b["s"].__setitem__(mid, (nanc(b["s"][mid][0]), b["s"][mid][1]))}); case(f"{n} st_013 の曲線 NaN", {n: lambda b: b["st"].__setitem__(mid, nanc(b["st"][mid]))})
        case(f"{n} s_013 の速度 NaN", {n: lambda b: b["s"].__setitem__(mid, (b["s"][mid][0], np.full(8, np.nan)))}); case(f"{n} st_013 の ym NaN", {n: lambda b: b["raw"].update({("ym", mid): np.full(8, np.nan)})})
        case(f"{n} s_013 の曲線が記録と違う", {n: lambda b: b["s"].__setitem__(mid, (b["s"][mid][0]*(1 + 1e-9), b["s"][mid][1]))})
        case(f"{n} 記録の area が曲線と違う（1e-10）", {n: lambda b: b["rec"][13].update(area=b["rec"][13]["area"]*(1 + 1e-13*5))}); case(f"{n} 記録の E と u_rho が違う", {n: lambda b: b["rec"][13].update(E=2*b["rec"][13]["E"])})
    for k, v in (("name", "x"), ("drop", "heavy inside"), ("N", 36), ("Nc", 24), ("M", 81), ("r", 100.), ("rL", 1e-2), ("rH", 2.), ("muL", .02), ("muH", .02), ("theta", .1), ("NTH", 512), ("WT", "none"), ("WL", .5), ("SGM", .2), ("R", .25), ("center", [.5, .5]), ("T", .3), ("tau", .001), ("force", 1), ("load", 1), ("CQ", .1), ("DEEP", 1), ("lines_sha256", "0"*64), ("start_sha256", "0"*64)):
        case(f"S2_24 頭の {k} 違い", {"S2_24": lambda b, k=k, v=v: b["head"].__setitem__(k, v)})
    for f in ("run145.py", "stop.py", "theta.py"):
        case(f"S2_24 だけ {f} の版違い", {"S2_24": lambda b, f=f: b["head"]["sha256"].__setitem__(f, "0"*64)})
        case(f"9 本全部 {f} の版違い", {n: (lambda b, f=f: b["head"]["sha256"].__setitem__(f, "0"*64)) for n in RUNS})
    case("9 本全部 sha256 に余分", {n: lambda b: b["head"]["sha256"].__setitem__("zz.py", "0"*64) for n in RUNS})
    case("S0_24 の始めが半径違い（印は合う）", {"S0_24": lambda b: [set_curve(b, k, Z0 + (b["s"][k][0] - Z0)*1.001) for k in range(81)]})
    case("S1_24 の始めが停留点でない（S2 の形）", {"S1_24": lambda b: [set_curve(b, k, base("S2_24")["s"][0][0]) for k in range(81)]})
    case("S2_24 の始めの速度が 0 でない", {"S2_24": lambda b: b["s"].__setitem__(0, (b["s"][0][0], np.ones(8)))}); case("W_36 の始めの速度が 0", {"W_36": lambda b: b["s"].__setitem__(0, (b["s"][0][0], np.zeros(8)))})
    case("Wp_24 の中身が W_24（取り違え）", {"Wp_24": lambda b: b.update({k: v for k, v in clone(BASE["W_24"]).items() if k != "name"}, head=dict(BASE["W_24"]["head"], name="Wp_24"))})
    case("S1_36 の置き場に S2_36 の中身（頭の名だけ直し）", {"S1_36": lambda b: b.update({k: v for k, v in clone(BASE["S2_36"]).items() if k != "name"}, head=dict(BASE["S2_36"]["head"], name="S1_36"))})
    case("W_36 の置き場が無い", {"W_36": None}); case("表に無い置き場 S1_48", extra=lambda r: os.symlink(WORK + "/base/S1_36", r + "/S1_48")); case("表に無い置き場 W_48_old", extra=lambda r: os.symlink(WORK + "/base/W_48", r + "/W_48_old"))
    case("control145.json と env の記録が在る", extra=lambda r: [open(r + "/control145.json", "w").write('{"rows": []}'), open(r + "/S0_24.run145.env.json", "w").write("{}")])
    case("表の SHA-256 の引数が違う", shaarg="0"*64)
    case("read145.json が在る（1 人目だけの印）", extra=lambda r: open(r + "/read145.json", "w").write("{}"))
    case("read2.json が在る（2 人目だけの印）", extra=lambda r: open(r + "/read2.json", "w").write("{}"))
def P_cases():
    for n in ("S1_24", "S2_24", "S1_36", "S2_36"):
        M = RUNS[n][2]
        for i, k in ((0, 1), (1, M - 1)):
            f0 = abs(press_at(n, i, 0.)); top = abs(press_at(n, i, 3e-2)); print(f"  {n} {('1 歩目の終わり', '最後の歩の始め')[i]} の曲線：楕円 0 で {f0:.1e}、.03 で {top:.1e}")
            for f in (.99, .999, 1.001, 1.01, 3.):
                a = solve_a(lambda x: abs(press_at(n, i, x)), 1e-6*f, 0, 3e-2); case(f"{n} 歩 {k} の終わりの曲線 楕円 {a:.3e}：圧力の外れ 1e-6×{f}", {n: oval(k, a)})
            case(f"{n} 歩 {k} の終わりの曲線 楕円 1e-2 と、その歩の段の曲線 楕円 2e-2", {n: chain(oval(k, 1e-2), stage((1, M)[i], 2e-2))})
    case("S0_24 歩 1 の終わりの曲線 楕円 1e-2（行 8 は S1・S2 だけ）", {"S0_24": oval(1, 1e-2)})
    case("圧力（S1_24）と形（S2_36）と下の側（S2_24）が同時", {"S1_24": oval(1, 1e-2), "S2_36": oval(180, 1e-3), "S2_24": every(u_rho=1e-10)})
def nonfinite_end(k):
    """what run145.py writes when a number of the record is not finite: the record, then died"""
    def f(b):
        die(k + 1)(b); b["rec"] = b["rec"][:k + 1]; r = b["rec"][k]; r.update({q: math.nan for q in ("u_rho", "E", "umax_L", "umax_H", "e_G", "work", "dsurf")}); b["end"] = [dict(died=k, why="points outside, phase area, or a number that is not finite")]
    return f
def outside_end(k):
    def f(b): die(k + 1)(b); b["rec"][k]["bad_w"] = 3; b["end"] = [dict(died=k, why="points outside, phase area, or a number that is not finite")]
    return f
def swap_states(i, j, rec_too=False):
    def f(b): b["s"][i], b["s"][j] = b["s"][j], b["s"][i]
    return f
def X_cases():
    over5, over6, over8 = rec(5, u_rho=1e-5), rec(5, u_rho=2e-11), oval(80, 1e-3); nan = rec(9, umax_L=math.nan); four = rec(5, u_rho=2e-11); three = chain(every(q_mid=1e-10), rec(5, u_rho=2e-11))
    case("決め：S0 が欠け（止まった）、S2_24 が限りの外", {"S0_24": die(40), "S2_24": over5}); case("決め：S0 が欠け（NaN）、S1_24 が行 6・S1_36 が形", {"S0_24": nan, "S1_24": over6, "S1_36": oval(180, 1e-3)})
    case("決め：S0 が欠け（門の行・印あり）、S2_24 が下の側に届かない", {"S0_24": lambda b: b["gate"].pop(3), "S2_24": every(u_rho=1e-10)}, nogate=["S0_24"], gateover=True); case("決め：S0 が欠け、S2_24 の面積が外", {"S0_24": die(40), "S2_24": grow(9, 1e-9)}); case("決め：S0 が欠け、ほかは全部内", {"S0_24": die(40)})
    case("S1_36 が欠け、S2_24 が限りの外", {"S1_36": die(90), "S2_24": over5}); case("S1_36 が欠け、S2_36 の面積が外", {"S1_36": die(90), "S2_36": grow(9, 1e-9)}); case("S1_36 が欠け、S0 が行 4", {"S1_36": die(90), "S0_24": four}); case("S1_36 が欠け、S0 が行 3", {"S1_36": die(90), "S0_24": three}); case("S2_24 が欠け、S1_24 が行 6・形", {"S2_24": die(40), "S1_24": chain(over6, over8)})
    case("行4 と S1 の面積（行2）", {"S0_24": four, "S1_24": grow(9, 1e-9), "S2_24": over5}); case("行4 と S0 の面積（行2）", {"S0_24": chain(four, grow(9, 1e-9))}); case("行3 と行6・9", {"S0_24": three, "S1_24": over6, "S2_24": every(u_rho=1e-10)}); case("行4 と行9", {"S0_24": four, "S2_24": every(u_rho=1e-10)})
    case("W_36 が欠け", {"W_36": die(90)}); case("Wp_24 が欠け", {"Wp_24": die(90)}); case("W_48 が欠け", {"W_48": die(90)}); case("S と W の両方が欠け", {"W_36": die(90), "S1_24": die(9)}); case("9 本全部が歩 1 で止まった", {n: die(1) for n in RUNS})
    for n in ("S1_24", "W_48"):
        case(f"{n} 数でない値で自分で止まった（走りの台本の形：NaN の記録、その後に died）", {n: nonfinite_end(20)}); case(f"{n} 点が外で自分で止まった（走りの台本の形）", {n: outside_end(20)})
        case(f"{n} 途中で止まり、終わりの行の後に resumed", {n: chain(die(20), lambda b: b["end"].append(dict(resumed=19)))}); case(f"{n} done: true が 2 度", {n: lambda b: b["end"].append(dict(done=True))}); case(f"{n} done: null", {n: lambda b: b.update(end=[dict(done=None)])}); case(f"{n} 終わりの行の後に、もう 1 つの記録（k = M）", {n: lambda b: b["end"].append(dict(rec=copy.deepcopy(b["rec"][-1])))})
        case(f"{n} 終わりの行の後に空の行", {n: lambda b: b.update(loglines=lambda L: L + [""])}) if False else None
    case("W_48 読む歩 160 と 176 の曲線ファイルが入れ替わる（記録はそのまま、面積は同じ）", {"W_48": swap_states(160, 176)}); case("W_24 読む歩 40 と 44 の曲線ファイルが入れ替わる", {"W_24": swap_states(40, 44)}); case("S1_24 の終わりの曲線ファイルだけ楕円 1e-3（記録はそのまま、面積は同じ）", {"S1_24": lambda b: b["s"].__setitem__(80, (ovalc(b["s"][80][0], 1e-3), b["s"][80][1]))})
    for d in (5e-13, 5e-12, 5e-10, 5e-9): case(f"S2_24 歩 13 の記録の面積だけ {d:g} 外れる（曲線はそのまま）", {"S2_24": lambda b, d=d: b["rec"][13].update(area=b["rec"][13]["area"]*(1 + d))})
    case("S1_24 歩 13 の u_rho だけ 1/10（E はそのまま）", {"S1_24": lambda b: b["rec"][13].update(u_rho=b["rec"][13]["u_rho"]/10)})
    case("始めの形の印だけ同じで、Wp_24 の速度が 0", {"Wp_24": lambda b: b["s"].__setitem__(0, (b["s"][0][0], np.zeros(8)))}); case("9 本全部の版が別の木（stop.py）で、9 本は同じ", {n: (lambda b: b["head"]["sha256"].__setitem__("stop.py", "1"*64)) for n in RUNS})
def nan_stop(k, *names, stopnan=False, at=None):
    """record k with NaN in the named entries, then died at k (or at another step)"""
    def f(b):
        nonfinite_end(k)(b); r, o = b["rec"][k], REF["rec"]
        for q in ("u_rho", "E", "umax_L", "umax_H", "e_G", "work", "dsurf"):
            if q not in names: r[q] = b["rec"][k - 1][q]
        for q in names: r[q] = math.nan
        if stopnan: r["stop"]["solve"] = math.nan
        if at is not None: b["end"][0]["died"] = at
    return f
def Y_cases():
    for n in ("S0_24", "S2_36", "S1_36", "W_24", "W_36", "W_48"): case(f"C：{n} 歩 20 で数でない値、自分で止まった", {n: nonfinite_end(20)})
    for q in ("u_rho", "E", "umax_H", "area", "mass_L"): case(f"C：S2_36 歩 20 の {q} だけ NaN で止まった", {"S2_36": nan_stop(20, q)}); case(f"C：W_48 歩 20 の {q} だけ NaN で止まった", {"W_48": nan_stop(20, q)})
    case("C：W_48 歩 1 で数でない値", {"W_48": nonfinite_end(1)}); case("C：W_48 最後の歩 480 で数でない値", {"W_48": nonfinite_end(480)}); case("C：W_48 E と停止の記録も NaN", {"W_48": nan_stop(20, "E", stopnan=True)})
    case("C：W_48 と S2_36 の両方", {"W_48": nonfinite_end(20), "S2_36": nonfinite_end(20)}); case("C：S2_36 が数でない値で止まり、S0 が行 4", {"S2_36": nonfinite_end(20), "S0_24": rec(5, u_rho=2e-11)})
    case("C の外：W_48 歩 20 が NaN、died は 21（記録と印がずれる）", {"W_48": nan_stop(20, "E", "e_G", at=21)}); case("C の外：止まる前の歩 9 の、使わない欄 e_G も NaN", {"W_48": chain(nonfinite_end(20), lambda b: b["rec"][9].update(e_G=math.nan))}); case("C の外：止まる前の歩 9 の停止の線の超え", {"W_48": chain(nonfinite_end(20), lambda b: b["rec"][9]["stop"].update(solve=1.))}); case("C の外：始めの形も違う", {"S1_36": chain(nonfinite_end(20), lambda b: set_curve(b, 0, base("S2_36")["s"][0][0]))})
    case("B：S0 と S1_36 の両方が欠け、S2_24 が限りの外", {"S0_24": die(40), "S1_36": die(90), "S2_24": rec(5, u_rho=1e-5)}); case("B：S0 と W_48 が欠け", {"S0_24": die(40), "W_48": die(90)}); case("B：S0 の速度のファイルが NaN、S1_24 が行 6", {"S0_24": lambda b: b["s"].__setitem__(13, (b["s"][13][0], np.full(8, np.nan))), "S1_24": rec(5, u_rho=2e-11)}); case("B：S0 が欠け、S2_24 の下の側も届かない", {"S0_24": rec(9, u_rho=math.nan), "S2_24": every(u_rho=1e-10)})
    case("B の外：S0 が行 3、S1・S2 は読む", {"S0_24": chain(every(q_mid=1e-10), rec(5, u_rho=2e-11)), "S1_24": rec(5, u_rho=2e-11)})
    for x in (1e-12, 1e-9, 1e-6): case(f"A：S1_36 の全部の曲線を {x:g} ずらす（始めの形の検査は緩んでいないか）", {"S1_36": lambda b, x=x: [set_curve(b, k, b["s"][k][0] + x) for k in range(181)]})
if __name__ == "__main__":
    WORK = sys.argv[1]; which = sys.argv[2] if len(sys.argv) > 2 else "YPXSWB"
    shutil.rmtree(WORK + "/base", ignore_errors=True)
    for n in RUNS: write(WORK + "/base/" + n, base(n))
    print("作り物の版の一覧と 2 人目の版の一覧：", "同じ" if VERS == B.VERS else "違う %s" % [f for f in VERS if VERS[f] != B.VERS.get(f)], flush=True)
    memo()
    case("基準（全部内）"); print("  組 S の行・W の行の作り物の、実の始めの形からの a(0)：", [round(float(swing(base(n)["s"][0][0], EPS[RUNS[n][0]])[0]), 6) for n in RUNS if n[0] == "W"])
    if not any(t == "一致" for _, t in TAGS) or ERR: print("基準で 2 本が開かない：ここで止める"); sys.exit(1)
    for c in which:
        GROUP[0] = c
        print(f"=== 組 {c}（CPU {time.process_time():.0f} s）", flush=True)
        try: {"S": S_cases, "W": W_cases, "B": B_cases, "P": P_cases, "X": X_cases, "Y": Y_cases}[c]()
        except Exception as e: print(f"道具の誤り（組 {c} の途中で止まる） {type(e).__name__}: {str(e)[:200]}", flush=True)
    print(f"終わり（CPU {time.process_time():.0f} s、道具の誤り {len(ERR)}、流さなかった件 {len(SKIPPED)}）")
    for x in SKIPPED: print("  流さず:", x)
    print("件数", {f"{g} {t}": len(v) for (g, t), v in TAGS.items()}); print("数の差の最大", SEEN)
