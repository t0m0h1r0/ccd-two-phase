"""2 人目の読みの台本（145 G4：止まった形と表面の波。中が軽い滴、内の密度 1/1000・外 1）。固定の表 145_teki_LINES.md（SHA-256 = LINES）の字だけから書いた。1 人目の台本は見ていない。
  read2.py DIR                      値を出さない口（既定）。設定・行の数・欠け・NaN・版・終わりだけを出す
  read2.py DIR --open --lines FILE --lines-sha HEX --out FILE.json [--gate-over]
                                    語と表。表の SHA-256・組・設定・版・本数・終わりが合う時だけ。--gate-over ＝「門の台本はもう動いていない」と人が言う印（門の行が足りないまま、表の行 1 を言う時だけ）
  read2.py --tools                  答えの分かる例。1 つでも外れれば終わりの番号 1
  read2.py --mutants [a b]          台本をわざと壊して、例が気づく事を見る（番号 a から b の手前まで）
DIR の下に、表の 9 本の名の置き場が在る。決めの訳と対応表は 145_teki_read2.md。"""
import sys, os, json, math, re, hashlib, copy
from fractions import Fraction as Fr
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
LINES = "0d58186b88c16c7b39c51faf5c5d936c2bb22adccf11999ac07c41f066eb7bda"
VERS = {"run145.py": "a409b93aa83f18e0be045ed0eaa0f07bbcdd6d2822821ebc5f65d0ca804fa882", "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
        "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709", "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380", "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6",
        "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0", "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b",
        "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb", "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412", "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a"}
# ---- 1 節・2 節：問題と組
R, CX, CY, GAM, RHO_IN, RHO_OUT, MU = .26, .5473, .5119, .1, 1/1000, 1., .01
ZC = CX + 1j*CY
SANS, PHASE, TH0 = -3.51323226 + 9.73412177j, -math.pi/4, .1
EPS = {"W": .002, "Wp": .01}
RUNS = {"S0_24": ("S0", 24, 80, .25), "S1_24": ("S1", 24, 80, .25), "S2_24": ("S2", 24, 80, .25), "W_24": ("W", 24, 120, .375), "Wp_24": ("Wp", 24, 120, .375),
        "S1_36": ("S1", 36, 180, .25), "S2_36": ("S2", 36, 180, .25), "W_36": ("W", 36, 270, .375), "W_48": ("W", 48, 480, .375)}
SB = [n for n in RUNS if n[0] == "S"]; WB = [n for n in RUNS if n[0] == "W"]
# ---- 3 節・4 節：線
U_LINE, V_LINE, FAC, BN, LOW, P_LINE, F_LINE, A_LINE = 1e-11, 1e-9, 1.02, {24: 3.694e-6, 36: 2.767e-7}, 1e-9, 1e-6, 1e-5, 1e-12
SLOPE, OM_LINE, DE_LINE, A00, A0_TOL, ZWIN, E_FLOOR = 1.8, .0016, .007, .70711, 1e-3, (.2, .3), 1.5e-5
DROP = "中が軽い滴（内の密度 1/1000・外 1）"
# ---- 曲線の道具（基底は φ̃ = B + B″/60、B = 5 次の B スプライン、から自分で作る）
def _pieces():
    F = np.zeros((6, 6))                                     # F[p, a]：区間の中の座標 ξ の p 乗の係数、節点のずれ a − 2
    for a in range(6):
        c = [Fr(0)]*6
        for i in range(0, 6 - a):
            m = 5 - a - i; s = (-1)**i*math.comb(6, i)
            for p in range(6): c[p] += Fr(s*math.comb(5, p)*m**(5 - p), 120)
            for p in range(4): c[p] += Fr(s*math.comb(3, p)*m**(3 - p), 360)
        F[:, a] = [float(x) for x in c]
    return F
BAS = _pieces()
def basis(s, n, d=0):
    """行 = 点、列 = 節点 0..n−1 の φ̃^(d)（周期）"""
    s = np.asarray(s, float); j = np.floor(s).astype(int); x = s - j; o = np.zeros((len(s), n))
    for a in range(6):
        v = sum(math.perm(p, d)*BAS[p, a]*x**(p - d) for p in range(d, 6)); np.add.at(o, (np.arange(len(s)), (j + a - 2) % n), v)
    return o
_C = {}
def grid(n, kind):
    """(点での値・1 階の行列, 重み)。kind = ("g", 区間ごとの点の数, 区間の割り) または ("e", 1 区間の等間隔の点の数)"""
    if (n, kind) not in _C:
        if kind[0] == "g": g, w = np.polynomial.legendre.leggauss(kind[1]); m = kind[2]; s = (np.arange(m*n)[:, None]/m + (g + 1)/2/m).ravel(); W = np.tile(w/2/m, m*n)
        else: s = np.arange(n*kind[1])/kind[1]; W = np.full(len(s), 1/kind[1])
        _C[n, kind] = (basis(s, n), basis(s, n, 1), W, s)
    return _C[n, kind]
def area(c):
    z0 = c.mean(); P, D, W, _ = grid(len(c), ("g", 8, 1)); return .5*float(W @ (np.conj(P @ (c - z0))*(D @ c)).imag)
def centroid(c):
    """囲む面の重心（周の重心ではない）"""
    z0 = c.mean(); P, D, W, _ = grid(len(c), ("g", 8, 1)); z, p = P @ (c - z0), D @ c; A = .5*float(W @ (np.conj(z)*p).imag); return z0 + (W @ (z.real**2*p.imag) - 1j*(W @ (z.imag**2*p.real)))/(2*A)
def shape_off(c):
    """形の外れ：面積の重心から測った半径と √(A/π) の差の最大 ÷ R、節点の区間ごとに 64 点"""
    P = grid(len(c), ("e", 64))[0]; return float(np.abs(np.abs(P @ c - centroid(c)) - math.sqrt(area(c)/math.pi)).max())/R
def grad_area(c):
    P, D, W, _ = grid(len(c), ("g", 25, 2)); p = D @ c; return P.T @ (W*(-1j*p))                 # N = (y′, −x′) = −i z′
def gbar(c0, c1):
    P, D, W, _ = grid(len(c0), ("g", 25, 2)); a, b = D @ c0, D @ c1; return D.T @ (W*(a + b)/(np.abs(a) + np.abs(b)))
def direction(c):
    P, D, W, _ = grid(len(c), ("g", 25, 2)); return np.linalg.solve(P.T @ ((W*np.abs(D @ c))[:, None]*P), grad_area(c))
dot = lambda a, b: float((np.conj(a)*b).real.sum())
def pjump(c0, cm, c1):
    """p̂ = γ(d·ḡ)/(n·d)：d は段の曲線 cm、n は (c0 + c1)/2 の面積の勾配（190 の 7 節の 4）"""
    d = direction(cm); return GAM*dot(d, gbar(c0, c1))/dot(grad_area((c0 + c1)/2), d)
def press_off(c0, cm, c1): return abs(pjump(c0, cm, c1)*math.sqrt(area(c1)/math.pi)/GAM - 1)
def swing(c, eps, q=16):
    """(1/(πRε))∮ r cos 3(θ − θ₀) dθ と sin の側。r・θ は始めの中心から"""
    P, D, W, _ = grid(len(c), ("g", q, 1)); z = P @ (c - ZC); dth = (np.conj(z)*(D @ c)).imag/np.abs(z)**2; e = np.exp(3j*(np.angle(z) - TH0)); v = (W*np.abs(z)*dth) @ e/(math.pi*R*eps); return float(v.real), float(v.imag)
def answer(t): return np.exp(1j*PHASE + SANS*np.asarray(t, float)).real
rms = lambda v: float(np.sqrt(np.mean(np.asarray(v)**2)))
def fit(t, a, s=SANS):
    """Re(C e^{st}) の最小二乗、Gauss–Newton（C と s の 4 つの実数を一緒に）。収まらなければ None"""
    t, a = np.asarray(t, float), np.asarray(a, float)
    if not np.isfinite(a).all() or not np.abs(a).max() > 0: return None
    e = np.exp(s*t); x = np.linalg.lstsq(np.stack([e.real, -e.imag], 1), a, rcond=None)[0]; C = complex(*x)
    with np.errstate(all="ignore"):
        for _ in range(60):
            e = np.exp(s*t); f = C*e; J = np.stack([e.real, -e.imag, (t*f).real, -(t*f).imag], 1)
            if not np.isfinite(J).all(): return None
            dx = np.linalg.lstsq(J, a - f.real, rcond=None)[0]; C += complex(dx[0], dx[1]); ds = complex(dx[2], dx[3]); s += ds
            if abs(ds) <= 1e-10*abs(SANS) and abs(complex(dx[0], dx[1])) <= 1e-10*abs(C): return complex(s)
    return None
# ---- 記録を読む
COLS = ("E", "u_rho", "umax_L", "umax_H", "area", "mass_L"); STEPCOLS = ("q_mid", "q_end", "bad_w")
def npz(f): return dict(np.load(f))
def load(root, name):
    """1 本。壊れた行・無いファイルは印だけ残す"""
    d = os.path.join(root, name); b = dict(name=name, head=None, lines=None, rec=[], gate=[], end=None, broken=0, gbroken=0, c={}, cm={}, y={}, bad_files=0)
    if not os.path.isfile(d + "/log"): return b
    ended = odd = False      # odd：done が false の行、または終わりの行の後の行。止まった本と同じ扱い（表の 3 節の行 1）
    for l in open(d + "/log"):
        odd = odd or ended
        try: q = json.loads(l)
        except ValueError: b["broken"] += 1; continue
        if "head" in q: b["head"] = q["head"]
        elif "lines" in q: b["lines"] = q["lines"]
        elif "rec" in q: b["rec"].append(q["rec"])
        elif "died" in q: b["end"] = ("died", q["died"]); ended = True
        elif "done" in q: b["end"] = ("done", None); ended = True; odd = odd or q["done"] is False
    if odd: b["end"] = ("died", None)
    if os.path.isfile(d + "/gate.jsonl"):
        for l in open(d + "/gate.jsonl"):
            try: b["gate"].append(json.loads(l))
            except ValueError: b["gbroken"] += 1
    for f in sorted(os.listdir(d)):
        m = re.fullmatch(r"(s|st)_(\d{3})\.npz", f)
        if not m: continue
        try: q = npz(d + "/" + f)
        except Exception: b["bad_files"] += 1; continue
        k = int(m[2])
        if m[1] == "s": b["c"][k] = np.asarray(q["c1"]); b["y"][k] = (bool(np.isfinite(q["y1"]).all()), bool(np.any(q["y1"])))
        else: b["cm"][k] = np.asarray(q["cm"])
    return b
def finite(v):
    """数の全部（入れ子も）が有限か"""
    if isinstance(v, (list, tuple)): return all(finite(x) for x in v)
    if isinstance(v, dict): return all(finite(x) for x in v.values())
    return v is not None and not isinstance(v, str) and math.isfinite(v)
def gate_steps(M): return [1, *range(10, M + 1, 10)]
def lacks(b):
    """表の 3 節の行 1 に当たる物：{種類: 数}。空なら欠け無し"""
    kind, N, M, T = RUNS[b["name"]]; o = {}
    if b["end"] and b["end"][0] == "died": o["止まった"] = 1
    ks = [r.get("k") for r in b["rec"]]
    if ks != list(range(M + 1)): o["歩がそろわない"] = max(1, len(set(range(M + 1)) - set(ks)))
    n = len(set(range(M + 1)) - set(b["c"])) + len(set(range(1, M + 1)) - set(b["cm"])) + b["bad_files"]
    if n: o["曲線のファイルが足りない"] = n
    g = [q.get("k") for q in b["gate"]]; n = len(set(gate_steps(M)) - set(g))
    if n: o["門の行が足りない"] = n
    n = sum(not (isinstance(r.get("bad_w"), (int, float)) and r["bad_w"] == 0) for r in b["rec"] if r.get("k"))
    if n: o["点が空間の外"] = n
    for w, n in (("記録", sum(not finite(r.get(q)) for r in b["rec"] for q in COLS + (STEPCOLS if r.get("k") else ()))), ("門", sum(not finite(q) for q in b["gate"])), ("曲線・速度", sum(not np.isfinite(c).all() for c in [*b["c"].values(), *b["cm"].values()]) + sum(not y[0] for y in b["y"].values()))):
        if n: o["数でない値（%s）" % w] = n
    return o
def unused_nan(b):
    """読みに使わない欄の NaN（厳密解の速度が 0 なので、割り算の欄は必ず NaN か無限大になる）：欄の名だけ"""
    return sorted({k for r in b["rec"] for k, v in r.items() if k not in COLS + STEPCOLS and isinstance(v, (int, float)) and not math.isfinite(v)})
def want_head(name):
    kind, N, M, T = RUNS[name]
    return dict(name=name, drop="light inside", N=N, Nc=2*N//3, M=M, r=1000., rL=RHO_IN, rH=RHO_OUT, muL=MU, muH=MU, theta=.08, NTH=64*(2*N//3), WT="mass", WL=RHO_IN/(RHO_IN + RHO_OUT), SGM=GAM, R=R, center=[CX, CY], T=T, tau=1.8/N**2, force=0, load=0, CQ=.01, DEEP=0, lines_sha256=LINES)
def same(a, b):
    if isinstance(b, (list, tuple)): return isinstance(a, (list, tuple)) and len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(b, str): return a == b
    return isinstance(a, (int, float)) and not isinstance(a, bool) and abs(a - b) <= 1e-12*abs(b)
def mu_rows(c):
    """F_m = ½∮(μ_m − μ_{m+1})|X′|² と、その勾配（列 = 係数。実部が x、虚部が y）"""
    n = len(c); P, D, W, s = grid(n, ("g", 25, 2)); m = basis(s - .5, n); h = m - np.roll(m, -1, axis=1); p = D @ c; return .5*(W*np.abs(p)**2) @ h, ((h*(W*p)[:, None]).T @ D)
def start_bad(b, S2=None):
    """始めの形が 1 節の字と合わない所。S1 は S2 と比べる（S2 の始めの曲線を渡す）"""
    kind, N, M, T = RUNS[b["name"]]; n = 2*N//3; o = []
    if 0 not in b["c"] or len(b["c"][0]) != n or not np.isfinite(b["c"][0]).all(): return ["始めの曲線が無い"]
    c = b["c"][0]; th = 2*np.pi*np.arange(n)/n; X = basis(np.arange(n), n) @ c
    if (b["head"] or {}).get("start_sha256") != hashlib.sha256(c.tobytes()).hexdigest(): o.append("頭の印と始めの曲線")
    if kind == "S0" and np.abs(X - ZC - R*np.exp(1j*th)).max() > 1e-13: o.append("等間隔の円")
    if kind == "S2" and np.abs(X - ZC - R*np.exp(1j*(th + .02*np.sin(2*th + .7)))).max() > 1e-13: o.append("不等間隔の円")
    if kind[0] == "W" and np.abs(np.exp(1j*np.angle(X - ZC)) - np.exp(1j*th)).max() > 1e-12: o.append("等間隔の角度")
    if kind == "S1":
        if S2 is None or len(S2) != n: o.append("比べる S2 が無い")
        else:
            g = gbar(c, c); F, GF = mu_rows(c); rows = np.vstack([grad_area(c)[None], GF[:-1]]); J = np.hstack([rows.real, rows.imag]); v = np.r_[g.real, g.imag]
            if np.abs(v - J.T @ np.linalg.lstsq(J.T, v, rcond=None)[0]).max() > 1e-13: o.append("停留点")
            if abs(area(c)/area(S2) - 1) > 1e-13 or np.abs(F - mu_rows(S2)[0]).max() > 1e-13: o.append("面積か間隔の量")
            if abs(c.mean() - S2.mean()) > 1e-13: o.append("係数の平均")
    if 0 in b["y"] and b["y"][0][1] != (kind[0] == "W"): o.append("始めの速度")
    return o
def faults(b, S2=None):
    """開かない理由になる食い違い（設定・版・記録の中のつじつま）：短い名の一覧。値は書かない"""
    if b["head"] is None: return ["頭が無い"]
    h = b["head"]; w = want_head(b["name"]); o = ["設定:" + k for k in w if k not in h or not same(h[k], w[k])]
    o += ["版:" + f for f in VERS if h.get("sha256", {}).get(f) != VERS[f]] + ["版:余分" for f in h.get("sha256", {}) if f not in VERS]
    N = w["N"]; u = .01*w["tau"]/N**4; L = dict(curve=min(1e-13*R, u), solve=u, theta=u/(2*math.sqrt(2*math.pi*R)), map=min(8.9e-16, u))
    if not b["lines"] or any(not same(b["lines"].get(k), v) for k, v in L.items()): o.append("停止の線")
    if any(not (r.get("stop") or {}).get(k, math.nan) <= max(v, 8.9e-16 if k == "map" else 0) for r in b["rec"] if r.get("k") for k, v in L.items()): o.append("線の上で受け取った歩")
    o += ["始め:" + s for s in start_bad(b, S2)]; bad = 0
    for r in b["rec"]:
        k = r.get("k"); c = b["c"].get(k)
        if c is None or not finite([r.get(q) for q in COLS]) or not np.isfinite(c).all(): continue
        bad += abs(area(c)/r["area"] - 1) > 1e-13 or abs(r["u_rho"]**2 - 2*r["E"]) > 1e-12*2*r["E"] or (k > 0 and "curve" in r and not np.array_equal(np.array(r["curve"][0]) + 1j*np.array(r["curve"][1]), c))
    if bad: o.append("記録と曲線のファイル")
    if len(b["rec"]) != len({r.get("k") for r in b["rec"]}): o.append("同じ歩が 2 度")
    if b["broken"] and b["end"]: o.append("読めない行")
    return o
def pending(b):
    if b["head"] is None: return "まだ無い"
    if b["end"] is None: return "途中"
    if b["end"][0] == "done" and "門の行が足りない" in lacks(b): return "門がまだ"
    return ""
# ---- 量
def quant_S(b):
    kind, N, M, T = RUNS[b["name"]]; r = b["rec"]; f = lambda q: np.array([x[q] for x in r[1:]], float); A = f("area"); c = b["c"]
    q = dict(N=N, u=f("u_rho"), v=np.maximum(f("umax_L"), f("umax_H")), Q=np.cumsum(2*f("q_mid") + f("q_end")), area=float(np.abs(A/r[0]["area"] - 1).max()), form=[shape_off(c[0]), shape_off(c[M])], press=[press_off(c[0], b["cm"][1], c[1]), press_off(c[M - 1], b["cm"][M], c[M])])
    q["over"] = (q["u"] > U_LINE) | (q["v"] > V_LINE); return q
def quant_W(b):
    kind, N, M, T = RUNS[b["name"]]; e = EPS[kind]; m = M//30; t = np.arange(31)/80; ab = np.array([swing(b["c"][j*m], e) for j in range(31)]); A = np.array([x["area"] for x in b["rec"]]); a = ab[1:, 0]; s = fit(t[1:], a)
    return dict(N=N, a0=float(ab[0, 0]), a=a, b=ab[1:, 1], E=rms(a - answer(t[1:]))/rms(answer(t[1:])), s=s, om=None if s is None else abs(s.imag/SANS.imag - 1), de=None if s is None else abs(s.real/SANS.real - 1), zero=crossing(t, ab[:, 0]), area=float(np.abs(A[1:]/A[0] - 1).max()))
def crossing(t, a):
    """始めの符号の替わり（隣の点との直線の補間）。無ければ None"""
    for i in range(len(a) - 1):
        if a[i] == 0: return float(t[i])
        if a[i]*a[i + 1] < 0: return float(t[i] + (t[i + 1] - t[i])*a[i]/(a[i] - a[i + 1]))
    return float(t[-1]) if a[-1] == 0 else None
def nums(q): return all(np.isfinite(np.asarray(v, float)).all() for k, v in q.items() if k not in ("over", "s", "om", "de", "zero"))
# ---- 語。(行の番号, 語, 名指し) の一覧、上から
f3 = lambda x: "%.3e" % x
def rows_S(miss, q):
    """miss = {本: 欠け}、q = {本: 量}（欠けの無い本だけ）"""
    o = []; has = lambda k: [(n, q[n]) for n in SB if n in q and RUNS[n][0] == k]
    if miss: o.append((1, "読めない（欠け）", "; ".join(n + "：" + "・".join(v) for n, v in miss.items())))
    v = [n for n in SB if n in q and q[n]["area"] > A_LINE]
    if v: o.append((2, "読めない（面積の直しが働いていない）", "; ".join(n + " " + f3(q[n]["area"]) for n in v)))
    big = lambda n: "%s 最大 ‖u‖_ρ %s・速さ %s、線を超えた歩 %d" % (n, f3(q[n]["u"].max()), f3(q[n]["v"].max()), q[n]["over"].sum())
    for n, z in has("S0"):
        if z["over"].any():
            if (z["u"] <= z["Q"])[z["over"]].all(): o.append((3, "読めない（解きの残り）", big(n)))
            else: return o + [(4, "読めない（台本を疑う）", big(n) + "。S1・S2 は読まない")]
    v = [n for n, z in has("S2") if z["u"].max() > FAC*BN[z["N"]]]
    if v: o.append((5, "エネルギーの限りを超えた", "; ".join("%s 最大 %s、限り %s" % (n, f3(q[n]["u"].max()), f3(FAC*BN[q[n]["N"]])) for n in v)))
    v = [(n, z) for n, z in has("S1") if z["over"].any()]
    if v:
        if any((z["u"] > z["Q"])[z["over"]].any() for _, z in v): o.append((6, "釣り合いが丸めで成らない", "; ".join(big(n) for n, _ in v)))
        elif all((z["u"] <= z["Q"])[z["over"]].all() for _, z in v): o.append((7, "読めない（解きの残り）", "; ".join(big(n) for n, _ in v)))
    v = ["%s の%s（%s）" % (n, w, f3(max(z[k]))) for n, z in has("S1") + has("S2") for k, w, l in (("press", "圧力の跳び", P_LINE), ("form", "形", F_LINE)) if max(z[k]) > l]
    if v: o.append((8, "流れは出ないが、釣り合った形か圧力が円の物でない", "; ".join(v)))
    if "S2_24" in q and q["S2_24"]["u"].max() < LOW: o.append((9, "読めない（測りが何もしなかった）", "S2_24 最大 " + f3(q["S2_24"]["u"].max())))
    if o: return o
    inside = set(q) >= set(SB) and all(z["area"] <= A_LINE for z in q.values()) and all(z["u"].max() <= U_LINE and z["v"].max() <= V_LINE for k in ("S0", "S1") for _, z in has(k)) and all(z["u"].max() <= FAC*BN[z["N"]] for _, z in has("S2")) and q["S2_24"]["u"].max() >= LOW and all(max(z["press"]) <= P_LINE and max(z["form"]) <= F_LINE for k in ("S1", "S2") for _, z in has(k))
    return [(10, "この設定・T = .25 までで、偽の流れは丸めか、先に計算した限りの内。圧力の跳びと形も線の内（長い時間・安定は言わない）", "")] if inside else [(11, "読めない", "")]
def derived(q):
    o = {}; E = {q[n]["N"]: q[n]["E"] for n in q if RUNS[n][0] == "W"}
    for a, b in ((24, 48), (24, 36), (36, 48)): o["%d→%d" % (a, b)] = math.log(E[a]/E[b])/math.log(b/a) if a in E and b in E and E[a] > 0 and E[b] > 0 else None
    o["V"] = rms(q["Wp_24"]["a"] - q["W_24"]["a"])/rms(answer(np.arange(1, 31)/80))/24 if "Wp_24" in q and "W_24" in q else None; return o
def rows_W(miss, q):
    o = []
    if miss: o.append((1, "読めない（欠け）", "; ".join(n + "：" + "・".join(v) for n, v in miss.items())))
    v = [n for n in WB if n in q and not abs(q[n]["a0"] - A00) <= A0_TOL]
    if v: o.append((2, "読めない（始めの置き方）", "; ".join("%s a(0) = %.6f" % (n, q[n]["a0"]) for n in v)))
    v = [n for n in WB if n in q and not (q[n]["zero"] is not None and ZWIN[0] <= q[n]["zero"] <= ZWIN[1])]
    if v: o.append((3, "読めない（波が立っていない）", "; ".join("%s 符号の替わり %s" % (n, "無し" if q[n]["zero"] is None else "%.5f" % q[n]["zero"]) for n in v)))
    if {"W_24", "Wp_24", "W_48"} <= set(q) and q["W_48"]["s"] is not None:
        d = derived(q); z = q["W_48"]; E = z["E"]; why = (["式の側の誤りが見える"] if d["V"] > E/3 else []) + (["床に近い"] if E < E_FLOOR else []); size = z["om"] <= OM_LINE and z["de"] <= DE_LINE; p = d["24→48"]
        note = "角振動数の外れ %.4f %%・減衰率の外れ %.4f %%・傾き %s・E_48 %s・V %s" % (100*z["om"], 100*z["de"], "無し" if p is None else "%.3f" % p, f3(E), f3(d["V"])); out = "・".join((["角振動数"] if z["om"] > OM_LINE else []) + (["減衰率"] if z["de"] > DE_LINE else []))
        if out: note += "。外は " + out
        if why: o.append((4, "次数は読めない（式の側の誤りが見える／床に近い）、答えに届いた", "当たった方：" + "・".join(why) + "。" + note) if size else (5, "次数は読めない（式の側の誤りが見える／床に近い）、格子 48 では届いていない", "当たった方：" + "・".join(why) + "。" + note))
        elif p is not None and p >= SLOPE: o.append((6, "2 次以上と合い、答えに届いた", note) if size else (7, "2 次以上と合うが、格子 48 では届いていない", note))
        elif p is not None: o.append((8, "2 次以上と合わない（置き方 1 つ。誤差の定数の揺れと分けられない）。答えには届いた", note) if size else (9, "2 次以上と合わず（置き方 1 つ。誤差の定数の揺れと分けられない）、格子 48 では届いていない", note))
    return o or [(10, "読めない", "当てはめが収まらない、など")]
def judge(books):
    """全部の本 → 語と量"""
    o = {}
    for key, names, qf, rf in (("S", SB, quant_S, rows_S), ("W", WB, quant_W, rows_W)):
        miss = {n: m for n in names if (m := lacks(books[n]))}; q = {}
        for n in names:
            if n in miss: continue
            if key == "S" and "S0_24" in miss: continue      # #919 の決め：S0 が行 1 なら S1・S2 の値は読まない（S0_24 は SB の先頭）
            z = qf(books[n])
            if nums(z): q[n] = z
            else: miss[n] = {"数でない値（量）": 1}
        o[key] = dict(rows=rf(miss, q), q=q)
    if any(r[0] == 4 for r in o["S"]["rows"]): o["S"]["q"] = {n: z for n, z in o["S"]["q"].items() if n == "S0_24"}
    return o
LIMITS = ["言わない事：要件を満たした、4 次、収束の定理のとおり、長い時間、安定、大きい振幅、動きながらの釣り合い、水と空気の値、粘性の跳び、中が重い滴、2 つ以上の曲線、3 次元。", "波の大きさの線は、密度比 185 以上を区別しない。周期の箱の影響も区別しない。", "置き方は 1 つ、向きは 1 つ、波は格子 3 つ・止まった形は格子 2 つ。", "波の始めは、収束の定理の両立条件を、振幅の 1 乗の余りを除いて満たす（ちょうどは満たさない）。", "この読みは 1 人の読み（2 人目の台本）。どの語も「要件を満たした」ではない。"]
def report(j):
    p = []
    for key, ttl in (("S", "止まった形"), ("W", "表面の波")):
        r = j[key]["rows"]; p.append("【%s・%s】行 %d：%s%s" % (ttl, DROP, r[0][0], r[0][1], "。" + r[0][2] if r[0][2] else "")); p += ["  下の行にも当たる：行 %d（%s）%s" % (x[0], x[1], x[2]) for x in r[1:]]
    p.append("| 本 | 最大 ‖u‖_ρ | 速さの最大 | 線を超えた歩 | Q（終わり） | 面積 | 形（始め・終わり） | 圧力（1 歩目・終わり） |\n| --- | --- | --- | --- | --- | --- | --- | --- |")
    for n, z in j["S"]["q"].items(): p.append("| %s | %s | %s | %s | %s | %s | %s・%s | %s・%s |" % (n, f3(z["u"].max()), f3(z["v"].max()), z["over"].sum() if n[1] != "2" else "—", f3(z["Q"][-1]), f3(z["area"]), *map(f3, z["form"]), *map(f3, z["press"])))
    p.append("| 本 | a(0) | 符号の替わり | E | 角振動数の外れ % | 減衰率の外れ % | sin の側の最大 | 面積（語に使わない） |\n| --- | --- | --- | --- | --- | --- | --- | --- |"); pc = lambda x: "—" if x is None else "%.4f" % (100*x)
    for n, z in j["W"]["q"].items(): p.append("| %s | %.6f | %s | %s | %s | %s | %s | %s |" % (n, z["a0"], "無し" if z["zero"] is None else "%.5f" % z["zero"], f3(z["E"]), pc(z["om"]), pc(z["de"]), f3(np.abs(z["b"]).max()), f3(z["area"])))
    p.append("傾きと V：" + "、".join("%s %s" % (k, "—" if v is None else "%.4g" % v) for k, v in derived(j["W"]["q"]).items())); return "\n".join(p + LIMITS)
# ---- 口
def names_in(root): return sorted(f for f in os.listdir(root) if re.fullmatch(r"(S0|S1|S2|W|Wp)_\d+.*", f) and os.path.isdir(os.path.join(root, f))) if os.path.isdir(root) else []
def survey(books):
    """値を出さない表：{本: (食い違い, 欠け, 終わり, 使わない欄の NaN)}"""
    o = {}
    for n, b in books.items():
        s2 = books.get(n.replace("S1", "S2"), {}).get("c", {}).get(0) if n[:2] == "S1" else None; o[n] = (faults(b, s2) if b["head"] else [], lacks(b) if b["head"] else {}, pending(b) or {"done": "済み", "died": "止まった"}[b["end"][0]], unused_nan(b))
    w, p = (books[n]["c"].get(0) if n in books else None for n in ("W_24", "Wp_24"))
    if w is not None and p is not None and len(w) == len(p) == 16 and np.isfinite(w).all() and np.isfinite(p).all():
        r = [np.abs(basis(np.arange(16), 16) @ c - ZC) - R for c in (w, p)]
        if np.abs(r[1] - 5*r[0]).max() > 1e-12: o["Wp_24"][0].append("始め:W の 5 倍")
    return o
def blind(root):
    ex = [n for n in names_in(root) if n not in RUNS]; books = {n: load(root, n) for n in RUNS}; s = survey(books); print("値を出さない口：表の 9 本のうち、在る %d 本。表に無い名 %s" % (sum(b["head"] is not None for b in books.values()), ex or "無し")); print("この台本の SHA-256", hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest())
    for n, (f, m, e, u) in s.items():
        b = books[n]; M = RUNS[n][2]; print("%-6s %s | 歩の行 %d/%d | 門の行 %d/%d | 食い違い %s | 欠け %s | 使わない欄の NaN %s" % (n, e, len(b["rec"]), M + 1, len(b["gate"]), len(gate_steps(M)), "、".join(f) or "無し", "、".join("%s %d" % x for x in m.items()) if b["head"] and b["end"] and m else "無し" if b["end"] else "まだ数えない", "、".join(u) or "無し"))
def refuse(root, books, sv, gate_over):
    o = ["表に無い本 " + n for n in names_in(root) if n not in RUNS]
    for n, (f, m, e, u) in sv.items():
        if e in ("まだ無い", "途中") or (e == "門がまだ" and not gate_over): o.append(n + "：" + e)
        o += [n + "：" + x for x in f]
    return o
def opening(root, lines, sha, out, gate_over):
    if sha != LINES or hashlib.sha256(open(lines, "rb").read()).hexdigest() != LINES: print("開かない：表の SHA-256 が合わない"); return 3
    if os.path.exists(out): print("開かない：結果のファイルがもう在る（開くのは 1 度）"); return 3
    books = {n: load(root, n) for n in RUNS}; r = refuse(root, books, survey(books), gate_over)
    if r: print("開かない：\n  " + "\n  ".join(r)); return 3
    j = judge(books); d = lambda x: x.tolist() if isinstance(x, np.ndarray) else [x.real, x.imag] if isinstance(x, complex) else x.item() if isinstance(x, np.generic) else x
    with open(out, "x") as f: json.dump(dict(drop=DROP, lines=LINES, S=dict(rows=j["S"]["rows"], q={n: {k: d(v) for k, v in z.items()} for n, z in j["S"]["q"].items()}), W=dict(rows=j["W"]["rows"], q={n: {k: d(v) for k, v in z.items()} for n, z in j["W"]["q"].items()}, derived=derived(j["W"]["q"]))), f, ensure_ascii=False)
    print(report(j)); return 0
# ---- 答えの分かる例（作り物。方式の歩は 1 つも流さない）
def through(X): n = len(X); return np.linalg.solve(basis(np.arange(n), n), X)
def circle(n, th=None, r=1.): t = 2*np.pi*np.arange(n)/n; return through(ZC + R*r*np.exp(1j*(t if th is None else th(t))))
UNEVEN = lambda t: t + .02*np.sin(2*t + .7)
def rest(c0):
    """作り物の S1：面積と F_m を固定した、長さの停留点（Newton、傾きは差分）"""
    n = len(c0); F0, A0 = mu_rows(c0)[0], area(c0); com = lambda v: v[:n] + 1j*v[n:]; vec = lambda c: np.r_[c.real, c.imag]
    def J(c): r = np.vstack([grad_area(c)[None], mu_rows(c)[1][:-1]]); return np.hstack([r.real, r.imag])
    def res(x): c = com(x[:2*n]); d = c - c0; return np.r_[vec(gbar(c, c)) - J(c).T @ x[2*n:], area(c) - A0, (mu_rows(c)[0] - F0)[:-1], d.real.sum(), d.imag.sum()]
    x = np.r_[vec(c0), np.linalg.lstsq(J(c0).T, vec(gbar(c0, c0)), rcond=None)[0]]
    for _ in range(7): K = np.stack([(res(x + 1e-6*e) - res(x - 1e-6*e))/2e-6 for e in np.eye(len(x))], 1); x = x - np.linalg.lstsq(K, res(x), rcond=1e-11)[0]
    return com(x[:2*n])
_S1 = {}
def fake(name, u=None, v=None, q=None, amp=None, side=None, cs=None):
    """作り物の 1 本（書く側 run145.py と同じ欄の名）。amp(t)：波の振れ、side(t)：sin の側、cs：曲線の全部の歩"""
    kind, N, M, T = RUNS[name]; n = 2*N//3; h = want_head(name); u4 = .01*h["tau"]/N**4; SL = dict(curve=min(1e-13*R, u4), solve=u4, theta=u4/(2*math.sqrt(2*math.pi*R)), map=min(8.9e-16, u4)); t = np.arange(M + 1)*T/M
    if cs is None:
        if kind[0] == "S":
            c0 = circle(n, UNEVEN if kind != "S0" else None)
            if kind == "S1":
                if n not in _S1: _S1[n] = rest(c0)
                c0 = _S1[n]
            cs = [c0]*(M + 1)
        else:
            th = 2*np.pi*np.arange(n)/n; e = EPS[kind]; L = lambda f: through(R*f*np.exp(1j*th)); D3, S3, D5 = L(np.cos(3*(th - TH0))), L(np.sin(3*(th - TH0))), L(np.cos(5*th)); g = lambda D, i: D/(swing(circle(n) + .002*D, .002)[i]); D3, S3 = g(D3, 0), g(S3, 1)
            cs = [circle(n) + e*(a*D3 + b*S3 + .3*a*D5) for a, b in zip((amp or answer)(t), (side or (lambda t: 0*t))(t))]
    f = lambda x, d: np.broadcast_to(np.asarray(d if x is None else x, float), (M,)); B = {"S2": .5*BN.get(N, 0)}.get(kind, 3e-12 if kind[0] == "S" else 1e-3); u, v, q = f(u, B), f(v, 50*B if kind != "S1" and kind != "S0" else 2e-10), f(q, 1e-15); ar = {}
    A = [ar.setdefault(id(c), area(c)) for c in cs]; rec = [dict(k=0, e_L=math.nan, e_H=math.nan, sat=math.nan, E=0. if kind[0] == "S" else 1e-6, u_rho=0. if kind[0] == "S" else math.sqrt(2e-6), umax_L=0., umax_H=0., area=A[0], mass_L=A[0], mom=[0., 0.])]
    for k in range(1, M + 1): rec.append(dict(k=k, stop=dict(curve_it=[1e-9, 1e-17], theta_it=[[1e-6, 0.]], **{k_: .5*x for k_, x in SL.items()}), e_L=math.inf, E=u[k - 1]**2/2, u_rho=u[k - 1], umax_L=v[k - 1], umax_H=v[k - 1]/3, area=A[k], mass_L=A[k], bad_w=0., q_mid=q[k - 1]/4, q_end=q[k - 1]/2, curve=[cs[k].real.tolist(), cs[k].imag.tolist()]))
    h.update(start_sha256=hashlib.sha256(np.asarray(cs[0]).tobytes()).hexdigest(), sha256=dict(VERS))
    return dict(name=name, head=h, lines=SL, rec=rec, gate=[dict(k=k, grad=0., kappa=[0., 0.], omega=[0., 0.]) for k in gate_steps(M)], end=("done", None), broken=0, gbroken=0, bad_files=0, c=dict(enumerate(cs)), cm={k: cs[k - 1] for k in range(1, M + 1)}, y={k: (True, kind[0] == "W" or k > 0) for k in range(M + 1)})
def wave(d, g=1.): return lambda t: g*np.exp(1j*PHASE + complex(SANS.real*(1 + d[1]), SANS.imag*(1 + d[0]))*t).real
D48 = (.001, .004)
def extra(t): f = lambda t: np.sin(SANS.imag*t)*np.exp(SANS.real*t); x = np.arange(1, 31)/80; return f(t)*rms(answer(x))/rms(f(x))      # 始めに 0 で、30 点の rms が答えと同じ
def waves(d48=D48, ratio=4., V=1e-6):
    d = lambda r: (d48[0]*r, d48[1]*r); w = wave(d(ratio)); return {"W_24": dict(amp=w), "Wp_24": dict(amp=lambda t: w(t) + 24*V*extra(t)), "W_36": dict(amp=wave(d(ratio**.585))), "W_48": dict(amp=wave(d48))}
_B = {}
def base():
    if not _B: _B.update({n: fake(n, **waves().get(n, {})) for n in RUNS})
    return {n: dict(b, rec=[dict(r) for r in b["rec"]], gate=[dict(g) for g in b["gate"]], c=dict(b["c"]), cm=dict(b["cm"]), y=dict(b["y"]), head=dict(b["head"]), lines=dict(b["lines"])) for n, b in _B.items()}
def bump(n, at, val, ground):
    x = np.full(RUNS[n][2], float(ground)); x[np.atleast_1d(at)] = val; return x
def save(root, books):
    for n, b in books.items():
        d = os.path.join(root, n); os.makedirs(d); w = lambda f, L: open(d + "/" + f, "w").write("".join(json.dumps(x) + "\n" for x in L))
        w("log", [dict(head=b["head"]), dict(lines=b["lines"], CQ=.01)] + [dict(rec=r) for r in b["rec"]] + ([dict(done=True, secs=1.234)] if b["end"][0] == "done" else [dict(died=b["end"][1], why="RuntimeError: stop line not reached: solve 7.77e-07 > 5.43e-11")] if b["end"] else [])); w("gate.jsonl", b["gate"])
        for k, c in b["c"].items(): np.savez(d + "/s_%03d.npz" % k, c1=c, y1=np.full(3, float(b["y"][k][1])))
        for k, c in b["cm"].items(): np.savez(d + "/st_%03d.npz" % k, cm=c, ym=np.zeros(3), t=0.)
class Noticed(Exception): pass
def tools(quiet=False, disk=True):
    import tempfile, shutil, io, contextlib
    bad, cnt = [], [0]; t30 = np.arange(1, 31)/80
    def ok(name, cond, got=""):
        cnt[0] += 1
        if not cond: bad.append(name)
        if bad and quiet: raise Noticed(name)
        if not quiet: print(("  成り立つ  " if cond else "  外れ      ") + name + ("" if cond else "   得た物 %s" % (got,)))
    near = lambda name, x, y, tol: ok(name, abs(x - y) <= tol, (x, y))
    # A. 読む量
    F = basis(np.array([0., 1, 2, 3]), 16); near("基底：節点の値 8/15・2/9・1/90", np.abs(F[0, [0, 1, 2, 3]] - [8/15, 2/9, 1/90, 0]).max(), 0, 1e-15); near("基底：1 階 0・−2/5・−1/20（節点 0 から見た 0・1・2）", np.abs(basis(np.array([0., 1, 2]), 16, 1)[:, 0] - [0, -.4, -.05]).max(), 0, 1e-15); near("基底：2 階 −9/10・4/15・11/60", np.abs(basis(np.array([0., 1, 2]), 16, 2)[:, 0] - [-.9, 4/15, 11/60]).max(), 0, 1e-14)
    n = 64; th = 2*np.pi*np.arange(n)/n; near("面積：円", area(circle(n))/(math.pi*R*R), 1, 1e-8); dl = .2; z = through(ZC + R*(1 + dl*np.cos(th))*np.exp(1j*th)); near("重心：r = R(1 + δcosθ) の、囲む面の重心", (centroid(z) - ZC).real/R, (dl + dl**3/4)/(1 + dl**2/2), 1e-7); near("重心：もう 1 つの向き", (centroid(1j*z) - 1j*centroid(z)).real, 0, 1e-15)
    z = through(ZC + R*(1 + 1e-3*np.cos(2*th))*np.exp(1j*th)); near("形の外れ：r = R(1 + 10⁻³cos 2θ)", shape_off(z), 1e-3 + math.sqrt(1 + 5e-7) - 1, 1e-8); near("形の外れ：重心は曲線から測る（ずらしても同じ）", shape_off(z + .01 - .02j), shape_off(z), 1e-14)
    near("形の外れ：節点の間も見る（不等間隔の円、格子 24）", shape_off(circle(16, UNEVEN)), 2.31e-6, 5e-8)
    c = circle(16); g = grid(16, ("g", 25, 2)); Lh = float(g[2] @ np.abs(g[1] @ c)); near("圧力：等間隔の円は L/(2√(πA))（対称から）", pjump(c, c, c)*math.sqrt(area(c)/math.pi)/GAM, Lh/(2*math.sqrt(math.pi*area(c))), 1e-14)
    big = ZC + 1.2*(c - ZC); near("圧力：大きさの違う 2 つの円の間（始めと終わりの真ん中の曲線で割る）", pjump(c, c, big), GAM*Lh/(2*area(c)*1.1), 1e-13); near("圧力：段の曲線の置き場と大きさによらない（等間隔の円）", pjump(c, big + .1, c), pjump(c, c, c), 1e-13)
    e2 = through(ZC + R*(1 + .1*np.cos(2*th) + .05*np.cos(3*th))*np.exp(1j*(th + .2*np.sin(th)))); el = through(ZC + R*np.exp(1j*(th + .2*np.sin(th)))); d = direction(el); ds = 1e-5; Lf = lambda c: float(grid(n, ("g", 25, 2))[2] @ np.abs(grid(n, ("g", 25, 2))[1] @ c)); dv = direction(e2); near("圧力：d の向きの、長さの傾き ÷ 面積の傾き（差分）", pjump(e2, e2, e2)/GAM, (Lf(e2 + ds*dv) - Lf(e2 - ds*dv))/(area(e2 + ds*dv) - area(e2 - ds*dv)), 1e-7)
    w_ = abs(pjump(e2, el, e2)/pjump(e2, e2, e2) - 1); ok("圧力：段の曲線を取り違えると、線（10⁻⁶）より大きく変わる例", w_ > 3e-6, w_)
    z = through(ZC + R*(1 + .002*(.4*np.cos(3*(th - TH0)) - .3*np.sin(3*(th - TH0)) + .7*np.cos(5*th) + .5*np.cos(th)))*np.exp(1j*th)); s = swing(z, .002); near("振れ：3 つ山の分だけ .4", s[0], .4, 1e-6); near("振れ：sin の側 −.3", s[1], -.3, 1e-6); near("振れ：点を 2 倍にしても同じ", swing(z, .002, 32)[0], s[0], 1e-11); near("振れ：不等間隔の節点でも、角度の積分", swing(through(ZC + R*(1 + .002*.4*np.cos(3*(UNEVEN(th) - TH0)))*np.exp(1j*UNEVEN(th))), .002)[0], .4, 1e-6)
    s = swing(through(.5473 + .5119j + .26*(1 + .002*.4*np.cos(3*th - .3))*np.exp(1j*th)), .002); near("振れ：向き .1 と中心を、字のまま入れた例", s[0], .4, 1e-6); near("　その sin の側は 0", s[1], 0, 1e-6); near("d：不等間隔の円で、曲線の上の値が外向きの長さ 1 の法線", np.abs(grid(n, ("g", 16, 1))[0] @ d - (lambda z: (z - ZC)/R)(grid(n, ("g", 16, 1))[0] @ el)).max(), 0, 1e-5); ok("門の歩：1 と 10 の倍数", gate_steps(80) == [1, 10, 20, 30, 40, 50, 60, 70, 80] and len(gate_steps(480)) == 49)
    near("答え：a(0) = cos(π/4)", float(answer(0.)), math.sqrt(.5), 1e-15); near("答え：a(.1)（手で：e^{−.3513}cos(.9734 − π/4)）", float(answer(.1)), math.exp(-.351323226)*math.cos(.973412177 - math.pi/4), 1e-15); near("答え：始めの零点 (3π/4)/ω", crossing(np.arange(301)/800, answer(np.arange(301)/800)), .75*math.pi/9.73412177, 1e-5)
    near("当てはめ：作った s", abs(fit(t30, (.9*np.exp(.3j + (-3.4 + 9.9j)*t30)).real) - (-3.4 + 9.9j)), 0, 1e-9); r_ = np.random.default_rng(1).normal(size=30)*1e-3; s = fit(t30, answer(t30) + r_); fs = lambda s: np.linalg.lstsq(np.stack([np.exp(s*t30).real, -np.exp(s*t30).imag], 1), answer(t30) + r_, rcond=None)[1][0]; ok("当てはめ：残りの 2 乗和が、まわりの 4 つより小さい", all(fs(s) < fs(s + d) for d in (1e-3, -1e-3, 1e-3j, -1e-3j))); ok("当てはめ：0 の列・NaN の列は「収まらない」", fit(t30, 0*t30) is None and fit(t30, np.r_[np.nan, t30[1:]]) is None); ok("当てはめ：波でない列（符号が 1 点おきに替わる）で、答えの s に戻らない", (lambda s: s is None or abs(s - SANS) > .1)(fit(t30, (-1.)**np.arange(30))))
    ok("零点：始めの物、直線の補間", crossing([0, 1, 2, 3], [3., -1, 1, -1]) == .75 and crossing([0, 1], [1., 2]) is None and crossing([0, 1, 2], [1., 0, -1]) == 1.)
    # B. 語の全部の行（曲線と記録から、台本の全部を通す）
    def row(name, S, W, mod=None, names=(), keep=None, **new):
        b = base(); b.update({n: fake(n, **{**waves().get(n, {}), **k}) for n, k in new.items()})
        if mod: mod(b)
        j = judge(b); got = [[r[0] for r in j[k]["rows"]] for k in "SW"]; txt = report(j); ok("行 S%s W%s：%s" % (S, W, name), got == [S, W] and all(x in txt for x in names) and txt.count(DROP) == 2 and (keep is None or set(j["S"]["q"]) == set(keep)), (got, [x for x in names if x not in txt])); return j
    j = row("全部が線の内", [10], [6], names=("行 10", "2 次以上と合い、答えに届いた")); q = j["W"]["q"]; near("　傾き（s の外れを 4 分の 1 にした）", derived(q)["24→48"], 2, .03); near("　V は作った値", derived(q)["V"], 1e-6, 3e-8); near("　角振動数の外れ .1 %", q["W_48"]["om"], .001, 2e-7); near("　減衰率の外れ .4 %", q["W_48"]["de"], .004, 2e-7); near("　E：作った波との直の差", q["W_48"]["E"], rms(wave(D48)(t30) - answer(t30))/rms(answer(t30)), 1e-6)
    j = judge(dict(base(), S0_24=fake("S0_24", q=np.arange(1, 81.)))); near("　Q_n = Σ(2q_mid + q_end)", np.abs(j["S"]["q"]["S0_24"]["Q"] - np.cumsum(np.arange(1, 81.))).max(), 0, 1e-9)
    row("S0 が 1 歩だけ超え、Q より小さい", [3], [6], S0_24=dict(u=bump("S0_24", 40, 2e-11, 3e-12), q=1e-12)); row("S0 が 1 歩だけ超え、Q より大きい", [4], [6], names=("S1・S2 は読まない",), keep=["S0_24"], S0_24=dict(u=bump("S0_24", 40, 2e-11, 3e-12)))
    row("S0：2 歩が超え、早い方だけ Q より大きい", [4], [6], S0_24=dict(u=bump("S0_24", [3, 60], 2e-11, 3e-12), q=1e-12)); row("S0：速さだけ超え、‖u‖ ≤ Q", [3], [6], S0_24=dict(v=bump("S0_24", 79, 2e-9, 1e-10), q=1e-12)); row("S0：速さだけ超え、‖u‖ > Q", [4], [6], S0_24=dict(v=bump("S0_24", 79, 2e-9, 1e-10)))
    row("S0 が行 4 の時、S2 の超えは言わない", [4], [6], S0_24=dict(u=2e-11), S2_24=dict(u=1e-5)); row("S0 が行 3 の時、S2 の超えも並べる", [3, 5], [6], S0_24=dict(u=bump("S0_24", 70, 2e-11, 3e-12), q=1e-12), S2_24=dict(u=1e-5))
    row("S0・S1 が線の上にちょうど", [10], [6], S0_24=dict(u=1e-11, v=1e-9), S1_24=dict(u=1e-11, v=1e-9)); row("S2_24 が限りの上にちょうど", [10], [6], S2_24=dict(u=1.02*3.694e-6)); row("S2_24 が限りを少し超える", [5], [6], names=("S2_24 最大",), S2_24=dict(u=bump("S2_24", 79, 1.021*3.694e-6, 1e-6)))
    row("S2_36 は自分の限りで見る", [5], [6], names=("S2_36 最大",), S2_36=dict(u=bump("S2_36", 0, 3e-7, 1e-8))); row("S1_36 が超え、Q より大きい", [6], [6], names=("S1_36 最大",), S1_36=dict(u=bump("S1_36", 179, 2e-11, 1e-12))); row("S1_24 が超え、Q より小さい", [7], [6], S1_24=dict(u=bump("S1_24", 79, 2e-11, 1e-12), q=1e-12))
    row("S1_24 は Q の内、S1_36 は Q の外", [6], [6], S1_24=dict(u=bump("S1_24", 79, 2e-11, 1e-12), q=1e-12), S1_36=dict(u=2e-11)); row("S1：速さだけ超え", [7], [6], S1_24=dict(v=bump("S1_24", 79, 1.1e-9, 1e-10), q=1e-12)); row("S2_24 が動かない", [9], [6], S2_24=dict(u=5e-10)); row("S2_24 の下の側にちょうど", [10], [6], S2_24=dict(u=1e-9)); row("S2_36 が小さいのは構わない", [10], [6], S2_36=dict(u=5e-10))
    def oval(n, k, a, cm=False):
        def m(b): c = b[n]["c"][k]; t = 2*np.pi*np.arange(len(c))/len(c); z = c + through(R*a*np.cos(2*t)*np.exp(1j*t)); z = z.mean() + (z - z.mean())*math.sqrt(area(c)/area(z)); b[n]["c"][k] = z; b[n]["rec"][k]["area"] = area(z)
        return m
    row("S1_24 の終わりの形が 2×10⁻⁵ 外れる", [8], [6], oval("S1_24", 80, 2e-5), names=("S1_24 の形",)); row("S2_36 の始めの形が外れる", [8], [6], oval("S2_36", 0, 2e-5), names=("S2_36 の形",)); row("途中の歩の形は見ない", [10], [6], oval("S1_24", 40, 2e-5)); row("S0 の形は語に使わない", [10], [6], oval("S0_24", 80, 2e-5)); row("形の外れ 6×10⁻⁶ は線の内", [10], [6], oval("S1_36", 180, 6e-6))
    j = judge(base()); q = {n: dict(z) for n, z in j["S"]["q"].items()}; q["S2_24"]["press"] = [0., 1.1e-6]; r = rows_S({}, q); ok("行 S8：圧力だけが外（終わりの歩）", r[0][0] == 8 and "S2_24 の圧力" in r[0][2] and "形（" not in r[0][2], r); q["S2_24"]["press"] = [1e-6, 0.]; ok("行 S10：圧力が線の上にちょうど", rows_S({}, q)[0][0] == 10); q["S1_36"]["form"] = [math.nan, 0.]; ok("行 S11：どれにも当たらない（作った量）", rows_S({}, q)[0][0] == 11)
    def grow(n, k, a):
        def m(b): c = b[n]["c"][k]; z = c.mean() + (c - c.mean())*(1 + a/2); b[n]["c"][k] = z; b[n]["rec"][k]["area"] = area(z)
        return m
    row("S2_36 の途中の歩で面積が 2×10⁻¹² 外れる", [2], [6], grow("S2_36", 90, 2e-12), names=("S2_36",)); row("面積の外れ 5×10⁻¹³ は線の内", [10], [6], grow("S2_36", 90, 5e-13)); row("波の本の面積は、止まった形の語に入れない", [10], [6], grow("W_36", 100, 2e-12))
    def die(n, k):
        def m(b): x = b[n]; x["end"] = ("died", k); x["rec"] = x["rec"][:k]; x["gate"] = []; x["c"] = {i: c for i, c in x["c"].items() if i < k}; x["cm"] = {i: c for i, c in x["cm"].items() if i <= k}
        return m
    row("S1_36 が途中で止まった", [1], [6], die("S1_36", 90), names=("S1_36：止まった",)); row("S1_36 が止まり、S2_24 も限りの外", [1, 5], [6], die("S1_36", 90), S2_24=dict(u=1e-5)); row("W_36 が止まった（24→48 は読めるので並べる）", [10], [1, 6], die("W_36", 90), names=("W_36：止まった",)); row("W_48 が止まった", [10], [1], die("W_48", 90)); row("Wp_24 が止まった（V が無い）", [10], [1], die("Wp_24", 1))
    row("歩の行が 1 つ無い", [1], [6], lambda b: b["S1_24"]["rec"].pop(33), names=("歩がそろわない",)); row("門の行が 1 つ無い", [1], [6], lambda b: b["S2_24"]["gate"].pop(0), names=("門の行が足りない",)); row("段の曲線のファイルが無い", [1], [6], lambda b: b["S0_24"]["cm"].pop(5), names=("曲線のファイル",)); row("点が空間の外", [1], [6], lambda b: b["S0_24"]["rec"][7].update(bad_w=1e-9), names=("点が空間の外",))
    row("速さが NaN", [1], [6], lambda b: b["S2_36"]["rec"][7].update(umax_H=math.nan), names=("数でない値（記録）",)); row("解きの残りが無限大", [1], [6], lambda b: b["S1_36"]["rec"][7].update(q_end=math.inf)); row("門の中の NaN（入れ子）", [10], [1, 6], lambda b: b["W_36"]["gate"][2].update(kappa=[0., math.nan]), names=("数でない値（門）",)); row("曲線の NaN", [10], [1], lambda b: b["W_48"]["c"].update({7: b["W_48"]["c"][7]*math.nan})); row("欄が無い", [1], [6], lambda b: b["S1_24"]["rec"][5].pop("q_mid"))
    def a0(n, x):
        def m(b): b[n]["c"][0] = fake(n, amp=lambda t: answer(t) + x)["c"][0]
        return m
    row("W_36 の始めの振れが 2×10⁻³ 外れる", [10], [2, 6], a0("W_36", 2e-3), names=("W_36 a(0)",)); row("Wp_24 の始めの振れが −2×10⁻³ 外れる", [10], [2, 6], a0("Wp_24", -2e-3)); row("始めの振れの外れ 9×10⁻⁴ は線の内", [10], [6], a0("W_48", 9e-4))
    row("W_36 の符号の替わりが .3 の後", [10], [3, 6], W_36=dict(amp=wave((-.25, 0)))); row("W_36 の符号の替わりが .2 の前", [10], [3, 6], W_36=dict(amp=wave((.3, 0)))); row("W_36 が速く振れる（2 度目の符号の替わりだけ .2〜.3 の内）", [10], [3, 6], names=("W_36 符号の替わり 0.107",), W_36=dict(amp=wave((22/9.73412177 - 1, 0)))); row("W_36 が振れない", [10], [3, 6], names=("符号の替わり 無し",), W_36=dict(amp=lambda t: math.sqrt(.5) + 0*t)); row("波の本の全部が振れない（当てはめは収まらず、行 4〜9 は言わない）", [10], [3], **{n: dict(amp=lambda t: math.sqrt(.5) + 0*t + 1e-9*answer(t)) for n in ("W_24", "W_36", "W_48", "Wp_24")})
    w = lambda name, W, names=(), **k: row(name, [10], W, names=names, **waves(**k)); E1 = rms(wave(D48)(t30) - answer(t30))/rms(answer(t30))
    w("床に近い（E_48 = 1.4×10⁻⁵）、大きさは内", [4], ("当たった方：床に近い。",), d48=tuple(x*1.4e-5/E1 for x in D48), V=1e-7); w("E_48 = 1.6×10⁻⁵ は読む", [6], d48=tuple(x*1.6e-5/E1 for x in D48), V=1e-7); w("V が E_48/3 を少し超える、大きさは内", [4], ("当たった方：式の側の誤りが見える。",), V=1.03*E1/3); w("V が E_48/3 の少し内", [6], V=.97*E1/3); w("V が大きく、角振動数が外", [5], ("外は 角振動数",), d48=(.0017, .004), V=.0075)
    w("傾きは内、角振動数が外", [7], ("外は 角振動数",), d48=(.0017, .001)); w("傾きは内、減衰率が外", [7], ("外は 減衰率",), d48=(.0001, .0071)); w("傾きは内、両方が外", [7], ("外は 角振動数・減衰率",), d48=(.0017, .0071)); w("大きさが線の少し内", [6], d48=(.00159, .0069)); w("負の側の外れも同じ", [7], d48=(-.0017, -.001)); w("傾き 1.75、大きさは内", [8], ratio=2**1.75); w("傾き 1.85", [6], ratio=2**1.85); w("傾き 1、大きさは外", [9], ("外は 角振動数",), d48=(.003, .001), ratio=2.); w("格子 48 で悪くなる（傾きが負）", [8], ratio=.5)
    q = dict(judge(base())["W"]["q"]); q["W_48"] = dict(q["W_48"], s=None, om=None, de=None); ok("行 W10：当てはめが収まらない（作った量）", [r[0] for r in rows_W({}, q)] == [10] and "—" in report(dict(S=dict(rows=[(10, "", "")], q={}), W=dict(rows=rows_W({}, q), q=q))))
    # C. 開かない理由（似た間違い）
    def no(name, want, mod=None, **new):
        b = base(); b.update({n: fake(n, **{**waves().get(n, {}), **k}) for n, k in new.items()})
        if mod: mod(b)
        s = survey(b); r = refuse("/nonexistent", b, s, False); ok("開かない：" + name if want else name, (any(want in x for x in r) if want else not r), r)
    no("そろった 9 本は開ける", ""); swap = lambda x, y: (lambda b: b.update({x: dict(b[y], name=x), y: dict(b[x], name=y)})); no("W と W′ の取り違え", "W_24：設定:name", swap("W_24", "Wp_24")); no("S1 と S2 の取り違え", "S1_24：設定:name", swap("S1_24", "S2_24")); no("格子の違う本", "S1_24：設定:N", lambda b: b.update(S1_24=dict(b["S1_36"], name="S1_24")))
    for k, v in dict(rL=1., r=1/1000, muH=.1, SGM=1., R=.25, center=[.6, .55], tau=1/640, T=.375, theta=.1, NTH=1024*2, CQ=.001, DEEP=1, load=1, force=1, WT="half", drop="heavy inside", lines_sha256="0"*64).items(): no("設定違い " + k, "S0_24：設定:" + k, lambda b: b["S0_24"]["head"].update({k: v}))
    no("設定の欄が無い", "設定:WL", lambda b: b["W_36"]["head"].pop("WL")); no("版の違い", "版:r3r_d.py", lambda b: b["W_36"]["head"].update(sha256=dict(VERS, **{"r3r_d.py": "1"}))); no("停止の線の違い", "停止の線", lambda b: b["W_36"]["lines"].update(solve=1e-9)); no("線の上で受け取った歩", "線の上で", lambda b: b["W_36"]["rec"][9].update(stop=dict(b["W_36"]["rec"][9]["stop"], theta=1e-6)))
    no("S0 が不等間隔", "始め:等間隔の円", S0_24=dict(cs=[circle(16, UNEVEN)]*81)); no("S2 の向きの違い", "始め:不等間隔の円", S2_24=dict(cs=[circle(16, lambda t: t + .02*np.sin(2*t))]*81)); no("S1 が S2 のまま（停留点でない）", "始め:停留点", S1_24=dict(cs=[circle(16, UNEVEN)]*81)); no("S1 が等間隔の円（間隔の量が違う）", "始め:面積か間隔の量", S1_36=dict(cs=[circle(24)]*181)); no("S1 の置き場がずれている", "始め:係数の平均", lambda b: b["S1_24"].update(c={k: c + 1e-9 for k, c in b["S1_24"]["c"].items()})); no("波の節点が不等間隔", "始め:等間隔の角度", W_36=dict(cs=[circle(24, UNEVEN)]*271)); no("W′ が W の 5 倍でない", "始め:W の 5 倍", Wp_24=dict(cs=list(fake("W_24")["c"].values()))); no("止まった形が動いて始まる", "始め:始めの速度", lambda b: b["S1_36"]["y"].update({0: (True, True)})); no("始めの曲線の印の違い", "始め:頭の印", lambda b: b["W_48"]["head"].update(start_sha256="0"))
    no("記録の面積と曲線の面積が違う", "記録と曲線", lambda b: b["S1_36"]["rec"][9].update(area=b["S1_36"]["rec"][9]["area"]*(1 + 1e-12))); no("‖u‖_ρ と E が違う", "記録と曲線", lambda b: b["S1_36"]["rec"][9].update(E=1.)); no("記録の曲線とファイルの曲線が違う", "記録と曲線", lambda b: b["W_24"]["rec"][9].update(curve=b["W_24"]["rec"][10]["curve"])); no("同じ歩が 2 度", "同じ歩が 2 度", lambda b: b["S0_24"]["rec"].append(b["S0_24"]["rec"][3])); no("途中の本", "W_48：途中", lambda b: b["W_48"].update(end=None)); no("門がまだの本", "W_48：門がまだ", lambda b: b["W_48"]["gate"].pop()); no("無い本", "S2_36：まだ無い", lambda b: b["S2_36"].update(head=None)); no("止まった本が在っても開ける", "", die("S1_36", 90))
    # D. ファイルから：口の全部
    if disk:
        top = tempfile.mkdtemp(prefix="read2_")
        def run(*a):
            f = io.StringIO()
            with contextlib.redirect_stdout(f): c = main([str(x) for x in a])
            return c, f.getvalue()
        try:
            d = top + "/runs"; b = base(); save(d, b); open(top + "/T.md", "w").write("別の表"); op = lambda out="o.json", *x: run(d, "--open", "--lines", top + "/T.md", "--lines-sha", LINES, "--out", top + "/" + out, *x)
            ok("口：表の中身が違えば開かない", op()[0] == 3 and not os.path.exists(top + "/o.json")); real = hashlib.sha256; H = type("H", (), {"hexdigest": lambda s: LINES}); hashlib.sha256 = lambda x=b"": H() if x == "別の表".encode() else real(x)      # 表の本物は同じ枝に無いので、作り物の表に本物の印を持たせる
            try:
                ok("口：引数の印が違えば開かない", run(d, "--open", "--lines", top + "/T.md", "--lines-sha", "0"*64, "--out", top + "/o.json")[0] == 3); ok("口：印の引数が無ければ開かない", run(d, "--open")[0] == 3); c, t = op(); ok("口：開く（ファイルから。行 S10・W6）", c == 0 and "行 10：" in t and "行 6：" in t and all(x in t for x in LIMITS), t[:300]); ok("口：結果のファイルが NaN 無しで読める", json.load(open(top + "/o.json"))["W"]["rows"][0][0] == 6); ok("口：2 度目は開かない", op()[0] == 3)
                c, t = run(d); num = lambda t: re.findall(r"\d\.\d|\de[-+]\d", t); ok("値を出さない口：小数・指数の数が 1 つも出ない、9 本とも済み", c == 0 and not num(t) and t.count("済み") == 9 and t.count("食い違い 無し") == 9, num(t)); ok("値を出さない口：使わない欄の NaN は名だけ", "e_L" in t)
                os.makedirs(d + "/S1_48"); ok("口：表に無い本が在れば開かない", op("p.json")[0] == 3 and "S1_48" in run(d)[1]); os.rmdir(d + "/S1_48"); open(d + "/S0_24.run145.env.json", "w").write("{}"); ok("口：横のファイル（環境の印）は本と数えない", op("p.json")[0] == 0)
                L = open(d + "/W_48/log").read(); open(d + "/W_48/log", "w").write(L[:-60]); c, t = run(d); ok("口：最後の行が書きかけなら「途中」、開かない", "W_48   途中" in t and op("q.json")[0] == 3, t); open(d + "/W_48/log", "w").write(L)
                L = open(d + "/S2_36/gate.jsonl").read(); open(d + "/S2_36/gate.jsonl", "w").write("".join(L.splitlines(True)[:-1])); ok("口：門がまだなら開かない", op("q.json")[0] == 3); c, t = op("q.json", "--gate-over"); ok("口：門がもう動かないと言えば、行 1 として開く", c == 0 and "行 1：読めない（欠け）。S2_36：門の行が足りない" in t, t[:200]); open(d + "/S2_36/gate.jsonl", "w").write(L)
                os.remove(d + "/S1_24/s_041.npz"); open(d + "/S1_24/st_007.npz", "w").write("x"); ok("口：曲線のファイルが無い・壊れている", "S1_24：曲線のファイルが足りない" in op("r.json")[1])
                shutil.rmtree(d + "/S1_36"); x = base(); die("S1_36", 90)(x); save(d, {"S1_36": x["S1_36"]}); c, t = run(d); ok("値を出さない口：止まった訳の中の数も出さない", not num(t) and "S1_36  止まった" in t, num(t)); ok("口：止まった本を名指して開く", "S1_36：止まった" in op("s.json")[1])
            finally: hashlib.sha256 = real
        finally: shutil.rmtree(top)
    print("例 %d、外れ %d%s" % (cnt[0], len(bad), "" if not bad else "：" + " / ".join(bad[:4]))); return 1 if bad else 0
MUT = [("U_LINE, V_LINE, FAC", "V_LINE, U_LINE, FAC"), ("1.02, {24", "1.2, {24"), ("24: 3.694e-6, 36: 2.767e-7", "24: 3.694e-6, 36: 3.694e-6"), ("SLOPE, OM_LINE, DE_LINE, A00", "SLOPE, DE_LINE, OM_LINE, A00"), (".002, \"Wp\": .01}", ".01, \"Wp\": .002}"), ("-math.pi/4, .1\nEPS", "math.pi/4, .1\nEPS"), ("-math.pi/4, .1\nEPS", "-math.pi/4, .0\nEPS"), ("-3.51323226 + 9.73412177j", "-3.51323226 + 9.7634j"),
    ("np.cumsum(2*f(\"q_mid\") + f(\"q_end\"))", "np.cumsum(f(\"q_mid\") + 2*f(\"q_end\"))"), ("np.cumsum(2*f(\"q_mid\") + f(\"q_end\"))", "(2*f(\"q_mid\") + f(\"q_end\"))"), ("np.maximum(f(\"umax_L\"), f(\"umax_H\"))", "f(\"umax_H\")"), ("(q[\"u\"] > U_LINE) | (q[\"v\"] > V_LINE)", "(q[\"u\"] > U_LINE)"), ("(z[\"u\"] <= z[\"Q\"])[z[\"over\"]].all(): o.append((3", "(z[\"u\"] <= z[\"Q\"])[z[\"over\"]].any(): o.append((3"), ("(z[\"u\"] <= z[\"Q\"])[z[\"over\"]].all(): o.append((3", "(z[\"u\"] <= z[\"Q\"]).all(): o.append((3"),
    ("if any((z[\"u\"] > z[\"Q\"])", "if all((z[\"u\"] > z[\"Q\"])"), ("FAC*BN[z[\"N\"]]]", "FAC*BN[24]]"), ("shape_off(c[0]), shape_off(c[M])", "shape_off(c[1]), shape_off(c[M])"), ("shape_off(c[0]), shape_off(c[M])", "shape_off(c[0]), shape_off(c[M//2])"), ("P = grid(len(c), (\"e\", 64))[0]", "P = grid(len(c), (\"e\", 1))[0]"), ("P @ c - centroid(c)", "P @ c - ZC"), ("- math.sqrt(area(c)/math.pi)).max())/R", "- R).max())/R"), ("dot(grad_area((c0 + c1)/2), d)", "dot(grad_area(c0), d)"), ("d = direction(cm);", "d = direction(c0);"), ("W*np.abs(D @ c))[:, None]", "W*0 + W)[:, None]"),
    ("np.exp(3j*(np.angle(z) - TH0))", "np.exp(3j*np.angle(z))"), ("(W*np.abs(z)*dth)", "(W*np.abs(z)/len(c)*2*math.pi)"), ("a = ab[1:, 0]", "a = ab[:-1, 0]"), ("swing(b[\"c\"][j*m], e)", "swing(b[\"c\"][min(j*m + 1, M)], e)"), ("/rms(answer(np.arange(1, 31)/80))/24", "/rms(answer(np.arange(1, 31)/80))/25"), ("d[\"V\"] > E/3", "d[\"V\"] > E"), ("E < E_FLOOR", "E > E_FLOOR"), ("p = d[\"24→48\"]", "p = d[\"24→36\"]"), ("/math.log(b/a)", "/math.log(b*b/a/a)"), ("z[\"om\"] <= OM_LINE and z[\"de\"] <= DE_LINE; p", "z[\"om\"] <= OM_LINE or z[\"de\"] <= DE_LINE; p"), ("abs(s.imag/SANS.imag - 1)", "(s.imag/SANS.imag - 1)"),
    ("crossing(t, ab[:, 0])", "crossing(t[::-1], ab[::-1, 0])"), ("if v: o.append((2, \"読めない（面積", "if 0: o.append((2, \"読めない（面積"), ("return o + [(4,", "o += [(4,"), ("q[\"S2_24\"][\"u\"].max() < LOW", "q[\"S2_24\"][\"u\"].min() < 0*LOW"), ("if n in miss: continue", "if n in miss and len(books[n][\"rec\"]) < 2: continue"), ("[1, *range(10, M + 1, 10)]", "[*range(10, M + 1, 10)]"), ("r[\"bad_w\"] == 0", "r[\"bad_w\"] < 1"), ("for q in COLS + (STEPCOLS if r.get(\"k\") else ()))), (\"門\"", "for q in COLS)), (\"門\""), ("sum(not finite(q) for q in b[\"gate\"])", "0"),
    ("e in (\"まだ無い\", \"途中\")", "e in (\"まだ無い\",)"), ("(e == \"門がまだ\" and not gate_over)", "False"), ("if os.path.exists(out)", "if 0"), ("hashlib.sha256(open(lines, \"rb\").read()).hexdigest() != LINES", "False"), ("o = [\"表に無い本 \" + n for n in names_in(root) if n not in RUNS]", "o = []")]
def mutants(a=0, b=None):
    src = open(os.path.abspath(__file__)).read(); live = []; b = min(b or len(MUT), len(MUT)); head = src.index("# ---- 答えの分かる例"); tail = src.index("\ndef main(a):")
    for i in range(a, b):
        x, y = MUT[i]; body = src[:head]; assert body.count(x) == 1, (i, x, body.count(x)); ns = {"__file__": os.path.abspath(__file__), "__name__": "mutant"}
        exec(compile(body.replace(x, y) + src[head:], "mutant", "exec"), ns)
        try: ns["tools"](quiet=True); live.append(i); print("気づかない %d：%s → %s" % (i, x[:60], y[:60]), flush=True)
        except ns["Noticed"] as e: print("気づく %d：%s" % (i, e), flush=True)
        except Exception as e: print("気づく %d：止まる（%s）" % (i, type(e).__name__), flush=True)
    print("壊した物 %d〜%d、気づかない %d" % (a, b - 1, len(live))); return 1 if live else 0
def main(a):
    if "--tools" in a: return tools()
    if "--mutants" in a: return mutants(*[int(x) for x in a[a.index("--mutants") + 1:][:2]])
    v = lambda k: a[a.index(k) + 1] if k in a and a.index(k) + 1 < len(a) else None
    if not a or a[0].startswith("--"): print(__doc__); return 2
    if "--open" in a:
        if not (v("--lines") and v("--lines-sha") and v("--out")): print("開かない：--lines・--lines-sha・--out が要る"); return 3
        return opening(a[0], v("--lines"), v("--lines-sha"), v("--out"), "--gate-over" in a)
    blind(a[0]); return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
