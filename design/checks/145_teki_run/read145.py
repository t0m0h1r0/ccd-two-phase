"""reading of the nine runs of 145_teki_LINES.md (light drop: density 1/1000 inside, 1 outside). ROOT = the folder that holds S0_24, S1_24, ...
read145.py ROOT                 no values: ended or not, steps, gate lines, missing or not finite entries, setting, seconds, GB
read145.py ROOT --control SHA   runs 1-5 ended: one word, 'the controls can be read' or not (rows 1-4, 9 of S and 1-3 of W on grid 24), once
read145.py ROOT --open SHA      all nine ended: words, table, ROOT/read145.json, once
  ... --no-gate NAME [NAME ...] these runs have ended and their gate will never be complete: read as row 1. Without it a gate with lines missing is "not yet" and nothing is opened
SHA = SHA-256 of 145_teki_LINES.md: it has to be the one below, the one of the file here, and the one in the head of every run. Another setting or a run that has not ended: nothing is opened (exit 3).
Nothing is opened either when a run is not the run of the table: stop lines, scripts, start shape or velocity, record against curve, a record entry missing or not finite outside the fields of row 1, a run folder the table does not have."""
import sys, os, json, math, hashlib, numpy as np
import t4
from curve import evalz, area_quad
FIX = "0d58186b88c16c7b39c51faf5c5d936c2bb22adccf11999ac07c41f066eb7bda"; HERE = os.path.dirname(os.path.abspath(__file__)); LINES = HERE + "/../145_teki_LINES.md"
RUNS = dict(S0_24=("S0", 24, 80), S1_24=("S1", 24, 80), S2_24=("S2", 24, 80), W_24=("W", 24, 120), Wp_24=("Wp", 24, 120), S1_36=("S1", 36, 180), S2_36=("S2", 36, 180), W_36=("W", 36, 270), W_48=("W", 48, 480)); FIRST = ("S0_24", "S1_24", "S2_24", "W_24", "Wp_24")
R, Z0, SBOX, EPS, TH0 = .26, .5473 + .5119j, -3.51323226 + 9.73412177j, dict(W=.002, Wp=.01), .1; UL, UM, BN, LOW, PL, FL, AL = 1e-11, 1e-9, {24: 3.694e-6, 36: 2.767e-7}, 1e-9, 1e-6, 1e-5, 1e-12; SLOPE, WL, DL, FLOOR = 1.8, .0016, .007, 1.5e-5
USED = ("u_rho", "umax_L", "umax_H", "area", "E", "mass_L", "mass_H"); USED1 = ("q_mid", "q_end", "bad_w")
NOTE = "中が軽い滴（内の密度 1/1000・外 1）。どの語も「要件を満たした」ではない。1 人の読み"
rms = lambda x: float(np.sqrt(np.mean(np.asarray(x)**2))); amp = lambda t: np.exp(-1j*math.pi/4 + SBOX*np.asarray(t)).real
# ---------- the run folders ----------
def finite(x):
    """every number in x is finite; None, a string and the like are not numbers"""
    if isinstance(x, dict): return all(finite(v) for v in x.values())
    if isinstance(x, list): return all(finite(v) for v in x)
    return isinstance(x, (int, float)) and math.isfinite(x)
# entries that have no value by construction here (the exact velocity is 0, or the field is at rest): not looked at
NOVALUE = ("e_L", "e_H", "st_L", "st_H", "st11_L", "st11_H", "sat")
KEYS = {}; START = {}
def keys():
    """the entries of a record: those of the real record the scripts were built on"""
    if not KEYS: q = json.load(open(HERE + "/record145.json")); KEYS.update(first=tuple(q["rec0"]), step=tuple(q["rec"]))
    return KEYS
def scripts():
    """SHA-256 of the files that run145.py puts in the head of a run, as they are in this tree"""
    step = HERE + "/../../../crest/step"
    P = [HERE + "/run145.py", HERE + "/start145.py", step + "/setups/stop_tau_h4/stop.py"] + [f"{step}/{f}.py" for f in ("fastA", "fastpy", "r3t", "r3o2", "r3r_d", "r2space", "theta")]
    return {os.path.basename(p): hashlib.sha256(open(p, "rb").read()).hexdigest() for p in P}
def start_curve(kind, n):
    if (kind, n) not in START:
        import fastA, r3t      # first, as in run145.py: they replace functions of t4 and curve, and the last bits of the rest shape depend on it
        import start145; START[kind, n] = np.asarray(start145.start(kind, n)[0])
    return START[kind, n]
def stop_lines(N, M, kind):
    """the stop lines of the runs (crest/step/setups/stop_tau_h4/stop.py, CQ = .01)"""
    u = (.25 if kind[0] == "S" else .375)/M/N**4
    return dict(curve=min(1e-13*R, .01*u), solve=.01*u, theta=.01*u/(math.sqrt(2*math.pi*R)*2), map=min(8.9e-16, .01*u))
def check_states(d, name, rec, done):
    """(problems read as row 1, reasons not to open, saved start curve or None): the saved states of one run, alone and against the record"""
    kind, N, M = RUNS[name]; Nc = 2*N//3; bad, no, start = [], [], None; area = {r["k"]: r.get("area") for r in rec if isinstance(r.get("k"), int)}; lost, broken, apart = [], [], []
    for pre, ks, names in (("s", range(M + 1), ("c1", "y1")), ("st", range(1, M + 1), ("cm", "ym"))):
        for k in ks:
            f = f"{d}/{pre}_{k:03d}.npz"
            if not os.path.exists(f): lost.append(k); continue
            try:
                with np.load(f) as z: c, y = np.asarray(z[names[0]]), np.asarray(z[names[1]])
                if not (c.shape == (Nc,) and y.ndim == 1 and np.isfinite(c).all() and np.isfinite(y).all()): raise ValueError
            except Exception: broken.append(k); continue
            if pre != "s": continue
            if isinstance(area.get(k), (int, float)) and finite(area[k]):
                if not abs(area_quad(c) - area[k]) <= 1e-9*abs(area[k]): apart.append(k)
            if k == 0:
                if kind[0] == "S" and np.any(y): no.append("the start velocity is not the one of the table")
                start = c
    if done:
        lost and bad.append(f"{len(lost)} states missing")
        broken and bad.append(f"{len(broken)} states cannot be read or are not finite")
    apart and no.append(f"record and curve differ at {len(apart)} steps")
    return bad, no, start
def status(root, name):
    """(state, problems, records): state = done | died | running | absent | setting; x["refuse"]: reasons not to open"""
    kind, N, M = RUNS[name]; d = f"{root}/{name}"; bad, no = [], []
    if not os.path.exists(d + "/log"): return "absent", [], [], {}
    L = []
    for l in open(d + "/log", errors="replace"):
        try:
            q = json.loads(l)
            if not isinstance(q, dict) or ("rec" in q and not isinstance(q["rec"], dict)): raise ValueError
            L.append(q)
        except ValueError: bad.append("a broken line in the log")
    head = L[0].get("head", {}) if L else {}; head = head if isinstance(head, dict) else {}; want = dict(name=name, drop="light inside", N=N, Nc=2*N//3, M=M, r=1000., rL=1e-3, rH=1., muL=.01, muH=.01, theta=.08, NTH=128*N//3, WT="mass", SGM=.1, R=R, center=[Z0.real, Z0.imag], T=.25 if kind[0] == "S" else .375, force=0, load=0, CQ=.01, DEEP=0, lines_sha256=FIX); off = [k for k, v in want.items() if head.get(k) != v]
    off += [k for k, v in (("tau", want["T"]/M), ("WL", 1e-3/1.001)) if not (finite(head.get(k)) and math.isclose(head[k], v, rel_tol=1e-12))]
    if off: return "setting", ["head: " + ", ".join(off)], [], {}
    rec = [q["rec"] for q in L if "rec" in q]; end = L[-1]; state = "done" if end.get("done") else "died" if "died" in end else "running"
    if head.get("sha256") != scripts(): no.append("the scripts of the run are not the ones of this tree")
    if [r.get("k") for r in rec] != list(range(M + 1)): bad.append(f"records {len(rec)} of {M + 1}, or not in order")
    lines = stop_lines(N, M, kind); LL = [q for q in L if "lines" in q]
    if not LL or not all(q.get("CQ") == .01 and isinstance(q["lines"], dict) and set(q["lines"]) == set(lines) and all(finite(q["lines"][k]) and math.isclose(q["lines"][k], v, rel_tol=1e-9) for k, v in lines.items()) for q in LL): no.append("the stop lines are not there, or not the ones of the table")
    gone, odd, over = [], [], []
    for r in rec:
        k = r.get("k")
        if not all(finite(r.get(q)) and not isinstance(r.get(q), (dict, list)) for q in USED + (USED1 if k else ())): bad.append(f"step {k}: an entry is missing or not finite")
        elif k and r["bad_w"]: bad.append(f"step {k}: points outside")
        own = USED + USED1 + NOVALUE      # USED, USED1 are row 1 (above), NOVALUE has no value
        nanstop = state == "died" and k == end.get("died") and not all(finite(v) for q, v in r.items() if q not in NOVALUE)      # the run stopped itself at this record, a number not finite: row 1, not a reason to stay closed
        if any(q not in r for q in keys()["step" if k else "first"] if q not in USED + USED1): gone.append(k)
        if not nanstop and not all(finite(v) for q, v in r.items() if q not in own): odd.append(k)
        if k and not nanstop:
            st = r.get("stop") if isinstance(r.get("stop"), dict) else {}
            if not all(finite(st.get(q)) and not isinstance(st.get(q), (dict, list)) and st[q] <= v*(1 + 1e-9) for q, v in lines.items()): over.append(k)
    gone and no.append(f"record entries missing at {len(gone)} steps")
    odd and no.append(f"record entries not finite at {len(odd)} steps")
    over and no.append(f"a stop line missing or passed at {len(over)} steps")
    b, n, c = check_states(d, name, rec, state == "done"); bad += b; no += n
    if c is not None:
        if head.get("start_sha256") != hashlib.sha256(c.tobytes()).hexdigest(): no.append("start_sha256 of the head is not the one of the saved start")
        try: same = bool(np.abs(c - start_curve(kind, 2*N//3)).max() <= 1e-10)
        except Exception: same = False
        if not same: no.append("the start shape is not the one of the table (or could not be made)")
    if state == "done":
        g = {}
        for l in open(d + "/gate.jsonl", errors="replace") if os.path.exists(d + "/gate.jsonl") else ():
            try: q = json.loads(l); g[q["k"]] = q
            except (ValueError, KeyError, TypeError): pass
        late = [k for k in [1, *range(10, M + 1, 10)] if k not in g]; n = [k for k in g if not finite(g[k])]; late and bad.append(f"gate: {len(late)} of {M//10 + 1} lines missing"); n and bad.append(f"gate: {len(n)} lines not finite")
    if state == "died": bad.append(f"stopped by itself at step {end['died']}: {str(end.get('why', ''))[:60]}")
    return state, bad, rec, dict(head=head, end=end, late=len(late) if state == "done" else 0, refuse=no)
def curve(root, name, k, key="c1", pre="s"): c = np.load(f"{root}/{name}/{pre}_{k:03d}.npz")[key]; assert np.isfinite(c).all(); return np.asarray(c)
# ---------- quantities ----------
TAB = {}
class Op:
    """the points of the curve operators (t4.Op: Gauss 25 per half interval), only what is read here; the basis tables are kept per number of nodes"""
    def __init__(o, c):
        n = len(c)
        if n not in TAB: q = t4.Op(np.asarray(c)); TAB[n] = q.W, q.P, q.dP
        o.W, o.P, o.dP = TAB[n]; c = np.asarray(c); o.X, o.Xp = (np.c_[A @ c.real, A @ c.imag] for A in (o.P, o.dP)); o.Nv = np.c_[o.Xp[:, 1], -o.Xp[:, 0]]; o.sp = np.hypot(*o.Xp.T)
def area(c): o = Op(c); return .5*float(o.W @ (o.X*o.Nv).sum(1))
def shape(c):
    """largest distance of the curve from the circle of the same area about its centre of area, over R"""
    o = Op(c); A = area(c); x, y = o.X.T; cx, cy = .5*float(o.W @ (x*x*o.Nv[:, 0]))/A, .5*float(o.W @ (y*y*o.Nv[:, 1]))/A; return float(np.abs(np.abs(evalz(c, np.arange(0, len(c), 1/64)) - cx - 1j*cy) - math.sqrt(A/math.pi)).max())/R
def pressure(c0, cm, c1):
    """(d . gbar)/(n . d) sqrt(A/pi) - 1: gbar the discrete gradient of the length between c0 and c1, n = grad A at their mean, d = M^-1 grad A of the stage curve cm (190, 5 and 7)"""
    o, a, m, e = Op(c0), Op(c1), Op(cm), Op((c0 + c1)/2); den = o.sp + a.sp; g, n, d = (np.zeros(2*len(c0)) for _ in range(3)); Mg = (m.P*(m.W*m.sp)[:, None]).T @ m.P
    for q in (0, 1): g[q::2] = (o.W*(o.Xp[:, q] + a.Xp[:, q])/den) @ o.dP; n[q::2] = (e.W*e.Nv[:, q]) @ e.P; d[q::2] = np.linalg.solve(Mg, (m.W*m.Nv[:, q]) @ m.P)
    return float((d @ g)/(n @ d)*math.sqrt(area(c0)/math.pi) - 1)
def crest(c, eps):
    """(1/(pi R eps)) times the integral of r cos 3(theta - TH0), and with sin, over the angle about the first centre"""
    o = Op(c); z = o.X[:, 0] + 1j*o.X[:, 1] - Z0; r = np.abs(z); dt = (np.conj(z)*(o.Xp[:, 0] + 1j*o.Xp[:, 1])).imag/r**2; w = (z/r*np.exp(-1j*TH0))**3; q = (o.W*r*dt) @ w/(math.pi*R*eps); return float(q.real), float(q.imag)
def fit(y, t):
    """s of Re(C e^{st}) by least squares, Gauss-Newton from the answer; nan when it does not settle"""
    q = np.array([math.sqrt(.5), -math.sqrt(.5), SBOX.real, SBOX.imag])
    for _ in range(60):
        E = np.exp((q[2] + 1j*q[3])*t); C = q[0] + 1j*q[1]; J = np.stack([E.real, -E.imag, (C*t*E).real, -(C*t*E).imag], 1); dq = np.linalg.lstsq(J, y - (C*E).real, rcond=None)[0]; q = q + dq
        if not np.isfinite(q).all() or abs(q[2]) > 1e3 or abs(q[3]) > 1e3: return complex(math.nan, math.nan)
        if np.abs(dq).max() < 1e-12*max(1, np.abs(q).max()): return complex(q[2], q[3])
    return complex(math.nan, math.nan)
def still(root, name, rec, control=False):
    kind, N, M = RUNS[name]; u, a = np.array([r["u_rho"] for r in rec[1:]]), np.array([r["area"] for r in rec]); um = np.array([[r["umax_L"], r["umax_H"]] for r in rec[1:]]); Q = np.cumsum([2*r["q_mid"] + r["q_end"] for r in rec[1:]]); over = (u > UL) | (um.max(1) > UM); o = dict(u=float(u.max()), umax=um.max(0).tolist(), k_u=int(u.argmax()) + 1, area=float(np.abs(a/a[0] - 1).max()), Q=float(Q[-1]), over=int(over.sum()), first_over=int(np.nonzero(over)[0][0]) + 1 if over.any() else None, rest=bool((u[over] <= Q[over]).all()))
    if not control and kind != "S0": c = [curve(root, name, k) for k in (0, 1, M - 1, M)]; o.update(p=[pressure(c[0], curve(root, name, 1, "cm", "st"), c[1]), pressure(c[2], curve(root, name, M, "cm", "st"), c[3])], shape=[shape(c[0]), shape(c[3])])
    return o
def wave(root, name): kind, N, M = RUNS[name]; a = np.array([crest(curve(root, name, k), EPS[kind]) for k in range(0, M + 1, M//30)]); return dict(a=a[:, 0].tolist(), b=a[:, 1].tolist())
# ---------- the two tables ----------
def stopped(v):
    """S0 is row 1 (no value of S0_24) or row 4 holds: S1 and S2 are not read"""
    q = v.get("S0_24"); return q is None or bool(q["over"] and not q["rest"])
def judge_S(bad, v):
    """bad: {run: problems}; v: {run: still(...)} of the runs without problems -> (row, word, rows met further down, detail)"""
    if any(bad.values()): return 1, "読めない（欠け）：" + "、".join(k for k, b in bad.items() if b), [], ""
    if stopped(v):
        more = [4] if any(not q["area"] <= AL for q in v.values()) else []
        return (2, "読めない（面積の直しが働いていない）", more, "") if more else (4, "読めない（台本を疑う）", [], "")
    s0 = v["S0_24"]; s1 = {k: q for k, q in v.items() if k.startswith("S1")}; s2 = {k: q for k, q in v.items() if k.startswith("S2")}; far = {k: q["u"] for k, q in s2.items() if not q["u"] <= 1.02*BN[RUNS[k][1]]}; sh = [f"{k} の{n}" for k, q in {**s1, **s2}.items() if "p" in q for n, x, l in (("圧力の跳び", q["p"], PL), ("形", q["shape"], FL)) if not max(abs(t) for t in x) <= l]
    rows = [(2, any(not q["area"] <= AL for q in v.values()), "読めない（面積の直しが働いていない）"), (3, s0["over"] and s0["rest"], "読めない（解きの残り）"), (4, s0["over"] and not s0["rest"], "読めない（台本を疑う）"), (5, bool(far), "エネルギーの限りを超えた"), (6, any(q["over"] and not q["rest"] for q in s1.values()), "釣り合いが丸めで成らない"), (7, any(q["over"] and q["rest"] for q in s1.values()), "読めない（解きの残り）"), (8, bool(sh), "流れは出ないが、釣り合った形か圧力が円の物でない"), (9, not s2["S2_24"]["u"] >= LOW, "読めない（測りが何もしなかった）"), (10, True, "この設定・T = .25 までで、偽の流れは丸めか、先に計算した限りの内。圧力の跳びと形も線の内（長い時間・安定は言わない）")]
    hit = [(n, w) for n, t, w in rows if t]; return hit[0][0], hit[0][1], [n for n, _ in hit[1:] if n != 10], "、".join([*far, *sh]) if hit[0][0] in (5, 8) else ""
def turn(a):
    """time of the first change of sign (straight line between neighbours), nan if none"""
    for j in range(len(a) - 1):
        if a[j]*a[j + 1] <= 0 and a[j] != a[j + 1]: return (j + a[j]/(a[j] - a[j + 1]))/80
    return math.nan
def judge_W(bad, v, control=False):
    if any(bad.values()): return 1, "読めない（欠け）：" + "、".join(k for k, b in bad.items() if b), {}
    t = np.arange(1, 31)/80; ex = amp(t); o = dict(start={k: q["a"][0] for k, q in v.items()}, turn={k: turn(q["a"]) for k, q in v.items()})
    if not all(abs(x - math.sqrt(.5)) <= 1e-3 for x in o["start"].values()): return 2, "読めない（始めの置き方）", o
    if not all(.2 <= x <= .3 for x in o["turn"].values()): return 3, "読めない（波が立っていない）", o
    if control: return 0, "", o
    y = {k: np.array(q["a"][1:]) for k, q in v.items()}; E = {n: rms(y[f"W_{n}"] - ex)/rms(ex) for n in (24, 36, 48)}; sl = lambda a, b: math.log(E[a]/E[b])/math.log(b/a) if min(E[a], E[b]) > 0 else math.nan; V = rms(y["Wp_24"] - y["W_24"])/rms(ex)/24; s = {n: fit(y[f"W_{n}"], t) for n in (24, 36, 48)}; dw, dd = s[48].imag/SBOX.imag - 1, s[48].real/SBOX.real - 1
    o.update(E=E, slope={"24-48": sl(24, 48), "24-36": sl(24, 36), "36-48": sl(36, 48)}, V=V, s={n: [-q.real, q.imag] for n, q in s.items()}, off_frequency=dw, off_decay=dd, sine={k: rms(q["b"][1:])/rms(ex) for k, q in v.items()}); size = abs(dw) <= WL and abs(dd) <= DL; blind = [w for t_, w in ((V > E[48]/3, "式の側の誤りが見える"), (E[48] < FLOOR, "床に近い")) if t_]
    if not all(math.isfinite(x) for x in (*E.values(), V, dw, dd)): return 10, "読めない", o
    out = "" if size else "。外れたのは" + "と".join(n for n, x, l in (("角振動数", dw, WL), ("減衰率", dd, DL)) if abs(x) > l); one = "（置き方 1 つ。誤差の定数の揺れと分けられない）"
    if blind: return (4, f"次数は読めない（{'・'.join(blind)}）、答えに届いた", o) if size else (5, f"次数は読めない（{'・'.join(blind)}）、格子 48 では届いていない{out}", o)
    if not math.isfinite(o["slope"]["24-48"]): return 10, "読めない", o
    if o["slope"]["24-48"] >= SLOPE: return (6, "2 次以上と合い、答えに届いた", o) if size else (7, f"2 次以上と合うが、格子 48 では届いていない{out}", o)
    return (8, f"2 次以上と合わない{one}。答えには届いた", o) if size else (9, f"2 次以上と合わず{one}、格子 48 では届いていない{out}", o)
# ---------- entries ----------
def guard(sha, st, nogate=(), root=None):
    have = hashlib.sha256(open(LINES, "rb").read()).hexdigest()
    if not sha == have == FIX: return "the table of lines is not the fixed one"
    w = [k for k, q in st.items() if q[0] == "setting"]; r = [k for k, q in st.items() if q[0] in ("running", "absent")]; h = {json.dumps(q[3]["head"].get("sha256"), sort_keys=True) for q in st.values() if q[3]}; late = [k for k, q in st.items() if q[3].get("late") and k not in nogate]; odd = [k for k in nogate if not st.get(k, ("",) * 4)[3] or not st[k][3].get("late")]
    no = {k: q[3]["refuse"] for k, q in st.items() if q[3].get("refuse")}; extra = sorted(x for x in os.listdir(root) if x not in RUNS and os.path.isfile(f"{root}/{x}/log")) if root and os.path.isdir(root) else []
    return f"another setting: {w}" if w else f"run folders that the table does not have: {extra}" if extra else f"not the runs of the table: {no}" if no else f"not ended: {r}" if r else "the runs were made by different scripts" if len(h) > 1 else f"named without need after --no-gate: {odd}" if odd else f"the gate is not there yet: {late}" if late else ""
def values(root, st, f):
    """f of every run without problems; a file that cannot be read counts as missing"""
    bad, v = {k: list(q[1]) for k, q in st.items()}, {}
    for k, q in st.items():
        if not bad[k]:
            try: v[k] = f(k, q)
            except (OSError, ValueError, KeyError, AssertionError, EOFError) as e: bad[k].append("a state cannot be read")
            if k in v and not all(finite(v[k][n]) for n in ("p", "shape", "a", "b") if n in v[k]): bad[k].append("a quantity is not finite"); del v[k]
    return bad, v
def main(a):
    root = a[0]; how = a[1] if len(a) > 1 else ""; sha = a[2] if len(a) > 2 else ""; nogate = a[a.index("--no-gate") + 1:] if "--no-gate" in a else []; st = {k: status(root, k) for k in (FIRST if how == "--control" else RUNS)}
    if not how:
        for k, (s, b, rec, x) in st.items(): e = x.get("end", {}); n = len(rec) - 1 if rec else 0; print(f"{k:6s} {s:8s} steps {n}/{RUNS[k][2]}" + (f"  {rec[-1]['secs']/max(n, 1):.1f} s/step" if n and finite(rec[-1].get("secs")) else "") + (f"  {e['peak_GB']:.2f} GB" if finite(e.get("peak_GB")) else "") + ("  problems: " + "; ".join(b[:4]) + (f" ... ({len(b)})" if len(b) > 4 else "") if b else "  no problem found" if s == "done" else "") + ("  would not be opened: " + "; ".join(x["refuse"]) if x.get("refuse") else ""))
        print("ended and complete:", sum(s == "done" and not b and not x.get("refuse") for s, b, _, x in st.values()), "of", len(st)); return 0
    if how not in ("--control", "--open"): print(__doc__); return 2
    no = guard(sha, st, nogate, root); f = f"{root}/{'control145' if how == '--control' else 'read145'}.json"
    if no or os.path.exists(f): print("NOT OPENED:", no or "it was opened before"); return 3
    S = {k: q for k, q in st.items() if k[0] == "S"}; W = {k: q for k, q in st.items() if k[0] == "W"}; ctl = how == "--control"
    bs, vs = values(root, S, lambda k, q: still(root, k, q[2], ctl)); bw, vw = values(root, W, lambda k, q: wave(root, k)); rw = judge_W(bw, vw, ctl)
    if ctl:
        r, _, more, _ = judge_S(bs, vs); hit = [n for n in (r, *more) if n in (1, 2, 3, 4, 9)]; no = [f"S{n}" for n in hit] + ([f"W{rw[0]}"] if rw[0] else []); json.dump(dict(rows=no), open(f, "w")); print("対照は読めない（行 " + "、".join(no) + "）：6〜9 を流さない" if no else "対照は読める：6〜9 を流してよい"); return 1 if no else 0
    rs = judge_S(bs, vs); vs = {k: q for k, q in vs.items() if k == "S0_24"} if stopped(vs) else vs; out = dict(note=NOTE, lines=FIX, S=dict(row=rs[0], word=rs[1], also=rs[2], where=rs[3], problems=bs, values=vs), W=dict(row=rw[0], word=rw[1], problems=bw, values=rw[2], runs=vw)); json.dump(out, open(f, "w"), indent=1, ensure_ascii=False); g = lambda x: "—" if x is None else f"{x:.3e}" if isinstance(x, float) else str(x)
    print(NOTE); print(f"止まった形（行 {rs[0]}）：{rs[1]}" + (f"（{rs[3]}）" if rs[3] else "") + (f"。下の行にも当たる：{rs[2]}" if rs[2] else "")); print("| 走り | ‖u‖_ρ の最大 | 速さの最大（中・外） | 残りの和 | 面積 | 圧力の跳び（始め・終わり） | 形（始め・終わり） |\n| --- | --- | --- | --- | --- | --- | --- |")
    for k, q in vs.items(): print(f"| {k} | {g(q['u'])}（{q['k_u']} 歩） | {g(q['umax'][0])}・{g(q['umax'][1])} | {g(q['Q'])} | {g(q['area'])} | " + (f"{g(q['p'][0])}・{g(q['p'][1])} | {g(q['shape'][0])}・{g(q['shape'][1])} |" if "p" in q else "— | — |"))
    print(f"表面の波（行 {rw[0]}）：{rw[1]}")
    if "E" in rw[2]:
        o = rw[2]; print("| 格子 | E | 減衰率 | 角振動数 |\n| --- | --- | --- | --- |"); [print(f"| {n} | {o['E'][n]:.3e} | {o['s'][n][0]:.5f} | {o['s'][n][1]:.5f} |") for n in o["E"]]; print("傾き", {k: round(x, 3) for k, x in o["slope"].items()}, f"V {o['V']:.2e}、格子 48 の外れ：角振動数 {100*o['off_frequency']:+.3f} %・減衰率 {100*o['off_decay']:+.3f} %、sin の側 {({k: float(f'{x:.1e}') for k, x in o['sine'].items()})}")
    return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
