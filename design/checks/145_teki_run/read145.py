"""reading of the nine runs of 145_teki_LINES.md (light drop: density 1/1000 inside, 1 outside). ROOT = the folder that holds S0_24, S1_24, ...
read145.py ROOT                 no values: ended or not, steps, gate lines, missing or not finite entries, setting, seconds, GB
read145.py ROOT --control SHA   runs 1-5 ended: one word, 'the controls can be read' or not (rows 1-4, 9 of S and 1-3 of W on grid 24), once
read145.py ROOT --open SHA      all nine ended: words, table, ROOT/read145.json, once
  ... --no-gate NAME [NAME ...] these runs have ended and their gate will never be complete: read as row 1. Without it a gate with lines missing is "not yet" and nothing is opened
SHA = SHA-256 of 145_teki_LINES.md: it has to be the one below, the one of the file here, and the one in the head of every run. Another setting or a run that has not ended: nothing is opened (exit 3)."""
import sys, os, json, math, hashlib, numpy as np
import t4
from curve import evalz
FIX = "0d58186b88c16c7b39c51faf5c5d936c2bb22adccf11999ac07c41f066eb7bda"; HERE = os.path.dirname(os.path.abspath(__file__)); LINES = HERE + "/../145_teki_LINES.md"
RUNS = dict(S0_24=("S0", 24, 80), S1_24=("S1", 24, 80), S2_24=("S2", 24, 80), W_24=("W", 24, 120), Wp_24=("Wp", 24, 120), S1_36=("S1", 36, 180), S2_36=("S2", 36, 180), W_36=("W", 36, 270), W_48=("W", 48, 480)); FIRST = ("S0_24", "S1_24", "S2_24", "W_24", "Wp_24")
R, Z0, SBOX, EPS, TH0 = .26, .5473 + .5119j, -3.51323226 + 9.73412177j, dict(W=.002, Wp=.01), .1; UL, UM, BN, LOW, PL, FL, AL = 1e-11, 1e-9, {24: 3.694e-6, 36: 2.767e-7}, 1e-9, 1e-6, 1e-5, 1e-12; SLOPE, WL, DL, FLOOR = 1.8, .0016, .007, 1.5e-5
USED = ("u_rho", "umax_L", "umax_H", "area"); USED1 = ("q_mid", "q_end", "bad_w")
NOTE = "中が軽い滴（内の密度 1/1000・外 1）。どの語も「要件を満たした」ではない。1 人の読み"
rms = lambda x: float(np.sqrt(np.mean(np.asarray(x)**2))); amp = lambda t: np.exp(-1j*math.pi/4 + SBOX*np.asarray(t)).real
# ---------- the run folders ----------
def status(root, name):
    """(state, problems, records): state = done | died | running | absent | setting"""
    kind, N, M = RUNS[name]; d = f"{root}/{name}"; bad = []
    if not os.path.exists(d + "/log"): return "absent", [], [], {}
    L = []
    for l in open(d + "/log"):
        try: L.append(json.loads(l))
        except ValueError: bad.append("a broken line in the log")
    head = L[0].get("head", {}) if L else {}; want = dict(name=name, drop="light inside", N=N, Nc=2*N//3, M=M, r=1000., rL=1e-3, rH=1., muL=.01, muH=.01, theta=.08, NTH=128*N//3, WT="mass", SGM=.1, R=R, center=[Z0.real, Z0.imag], T=.25 if kind[0] == "S" else .375, force=0, load=0, CQ=.01, DEEP=0, lines_sha256=FIX); off = [k for k, v in want.items() if head.get(k) != v]
    if off: return "setting", ["head: " + ", ".join(off)], [], {}
    rec = [q["rec"] for q in L if "rec" in q]; end = L[-1]; state = "done" if end.get("done") else "died" if "died" in end else "running"
    if [r["k"] for r in rec] != list(range(M + 1)): bad.append(f"records {len(rec)} of {M + 1}, or not in order")
    for r in rec:
        if not all(isinstance(r.get(k), (int, float)) and math.isfinite(r[k]) for k in USED + (USED1 if r["k"] else ())): bad.append(f"step {r['k']}: an entry is missing or not finite")
        elif r["k"] and r["bad_w"]: bad.append(f"step {r['k']}: points outside")
    if state == "done":
        lost = [k for k in range(M + 1) if not os.path.exists(f"{d}/s_{k:03d}.npz")]; lost and bad.append(f"{len(lost)} states missing")
        g = {}
        for l in open(d + "/gate.jsonl") if os.path.exists(d + "/gate.jsonl") else ():
            try: q = json.loads(l); g[q["k"]] = q
            except ValueError: pass
        late = [k for k in [1, *range(10, M + 1, 10)] if k not in g]; n = [k for k in g if not all(math.isfinite(x) for v in g[k].values() for x in (v if isinstance(v, list) else [v]))]; late and bad.append(f"gate: {len(late)} of {M//10 + 1} lines missing"); n and bad.append(f"gate: {len(n)} lines not finite")
    if state == "died": bad.append(f"stopped by itself at step {end['died']}: {end.get('why', '')[:60]}")
    return state, bad, rec, dict(head=head, end=end, late=len(late) if state == "done" else 0)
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
    kind, N, M = RUNS[name]; u, a = np.array([r["u_rho"] for r in rec]), np.array([r["area"] for r in rec]); um = np.array([[r["umax_L"], r["umax_H"]] for r in rec]); Q = np.r_[0., np.cumsum([2*r["q_mid"] + r["q_end"] for r in rec[1:]])]; over = (u > UL) | (um.max(1) > UM); o = dict(u=float(u.max()), umax=um.max(0).tolist(), k_u=int(u.argmax()), area=float(np.abs(a/a[0] - 1).max()), Q=float(Q[-1]), over=int(over.sum()), first_over=int(np.nonzero(over)[0][0]) if over.any() else None, rest=bool((u[over] <= Q[over]).all()))
    if not control and kind != "S0": c = [curve(root, name, k) for k in (0, 1, M - 1, M)]; o.update(p=[pressure(c[0], curve(root, name, 1, "cm", "st"), c[1]), pressure(c[2], curve(root, name, M, "cm", "st"), c[3])], shape=[shape(c[0]), shape(c[3])])
    return o
def wave(root, name): kind, N, M = RUNS[name]; a = np.array([crest(curve(root, name, k), EPS[kind]) for k in range(0, M + 1, M//30)]); return dict(a=a[:, 0].tolist(), b=a[:, 1].tolist())
# ---------- the two tables ----------
def judge_S(bad, v):
    """bad: {run: problems}; v: {run: still(...)} of the runs without problems -> (row, word, rows met further down, detail)"""
    if any(bad.values()): return 1, "読めない（欠け）：" + "、".join(k for k, b in bad.items() if b), [], ""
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
def guard(sha, st, nogate=()):
    have = hashlib.sha256(open(LINES, "rb").read()).hexdigest()
    if not sha == have == FIX: return "the table of lines is not the fixed one"
    w = [k for k, q in st.items() if q[0] == "setting"]; r = [k for k, q in st.items() if q[0] in ("running", "absent")]; h = {json.dumps(q[3]["head"]["sha256"], sort_keys=True) for q in st.values() if q[3]}; late = [k for k, q in st.items() if q[3].get("late") and k not in nogate]; odd = [k for k in nogate if not st.get(k, ("",) * 4)[3] or not st[k][3].get("late")]
    return f"another setting: {w}" if w else f"not ended: {r}" if r else "the runs were made by different scripts" if len(h) > 1 else f"named without need after --no-gate: {odd}" if odd else f"the gate is not there yet: {late}" if late else ""
def values(root, st, f):
    """f of every run without problems; a file that cannot be read counts as missing"""
    bad, v = {k: list(q[1]) for k, q in st.items()}, {}
    for k, q in st.items():
        if not bad[k]:
            try: v[k] = f(k, q)
            except (OSError, ValueError, KeyError, AssertionError, EOFError) as e: bad[k].append("a state cannot be read")
    return bad, v
def main(a):
    root = a[0]; how = a[1] if len(a) > 1 else ""; sha = a[2] if len(a) > 2 else ""; nogate = a[a.index("--no-gate") + 1:] if "--no-gate" in a else []; st = {k: status(root, k) for k in (FIRST if how == "--control" else RUNS)}
    if not how:
        for k, (s, b, rec, x) in st.items(): e = x.get("end", {}); n = len(rec) - 1 if rec else 0; print(f"{k:6s} {s:8s} steps {n}/{RUNS[k][2]}" + (f"  {rec[-1].get('secs', 0)/max(n, 1):.1f} s/step" if n else "") + (f"  {e['peak_GB']:.2f} GB" if "peak_GB" in e else "") + ("  problems: " + "; ".join(b[:4]) + (f" ... ({len(b)})" if len(b) > 4 else "") if b else "  no problem found" if s == "done" else ""))
        print("ended and complete:", sum(s == "done" and not b for s, b, *_ in st.values()), "of", len(st)); return 0
    if how not in ("--control", "--open"): print(__doc__); return 2
    no = guard(sha, st, nogate); f = f"{root}/{'control145' if how == '--control' else 'read145'}.json"
    if no or os.path.exists(f): print("NOT OPENED:", no or "it was opened before"); return 3
    S = {k: q for k, q in st.items() if k[0] == "S"}; W = {k: q for k, q in st.items() if k[0] == "W"}; ctl = how == "--control"
    bs, vs = values(root, S, lambda k, q: still(root, k, q[2], ctl)); bw, vw = values(root, W, lambda k, q: wave(root, k)); rw = judge_W(bw, vw, ctl)
    if ctl:
        r, _, more, _ = judge_S(bs, vs); hit = [n for n in (r, *more) if n in (1, 2, 3, 4, 9)]; no = [f"S{n}" for n in hit] + ([f"W{rw[0]}"] if rw[0] else []); json.dump(dict(rows=no), open(f, "w")); print("対照は読めない（行 " + "、".join(no) + "）：6〜9 を流さない" if no else "対照は読める：6〜9 を流してよい"); return 1 if no else 0
    rs = judge_S(bs, vs); out = dict(note=NOTE, lines=FIX, S=dict(row=rs[0], word=rs[1], also=rs[2], where=rs[3], problems=bs, values=vs), W=dict(row=rw[0], word=rw[1], problems=bw, values=rw[2], runs=vw)); json.dump(out, open(f, "w"), indent=1, ensure_ascii=False); g = lambda x: "—" if x is None else f"{x:.3e}" if isinstance(x, float) else str(x)
    print(NOTE); print(f"止まった形（行 {rs[0]}）：{rs[1]}" + (f"（{rs[3]}）" if rs[3] else "") + (f"。下の行にも当たる：{rs[2]}" if rs[2] else "")); print("| 走り | ‖u‖_ρ の最大 | 速さの最大（中・外） | 残りの和 | 面積 | 圧力の跳び（始め・終わり） | 形（始め・終わり） |\n| --- | --- | --- | --- | --- | --- | --- |")
    for k, q in vs.items(): print(f"| {k} | {g(q['u'])}（{q['k_u']} 歩） | {g(q['umax'][0])}・{g(q['umax'][1])} | {g(q['Q'])} | {g(q['area'])} | " + (f"{g(q['p'][0])}・{g(q['p'][1])} | {g(q['shape'][0])}・{g(q['shape'][1])} |" if "p" in q else "— | — |"))
    print(f"表面の波（行 {rw[0]}）：{rw[1]}")
    if "E" in rw[2]:
        o = rw[2]; print("| 格子 | E | 減衰率 | 角振動数 |\n| --- | --- | --- | --- |"); [print(f"| {n} | {o['E'][n]:.3e} | {o['s'][n][0]:.5f} | {o['s'][n][1]:.5f} |") for n in o["E"]]; print("傾き", {k: round(x, 3) for k, x in o["slope"].items()}, f"V {o['V']:.2e}、格子 48 の外れ：角振動数 {100*o['off_frequency']:+.3f} %・減衰率 {100*o['off_decay']:+.3f} %、sin の側 {({k: float(f'{x:.1e}') for k, x in o['sine'].items()})}")
    return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
