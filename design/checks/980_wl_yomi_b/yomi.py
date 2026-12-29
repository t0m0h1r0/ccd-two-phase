"""#980 波 W（中が軽い滴、W1・W2 の 14 本、256 点）を読む台本 b。読みと 2 通りの所は README.md。
yomi.py ROOT --dai DIR [--crest DIR]                                   札と欠けだけ（値を出さない。許しの行は見ない）
yomi.py ROOT --dai DIR --dan 1 --open 紙のSHA256 [--notrun 名 …]        段 1（格子 24・36）の行 1・2・5 と記録。S0 は要らない
yomi.py ROOT --dai DIR --dan 2 --s0 S0の走りの場所 --open 紙のSHA256 [--notrun 名 …]   14 本の値と語
--open の時は、値を読む前に main の docs/now.md の許しの行を tools/ops/open_gate.py で照らす。
ROOT：走りの名のフォルダが並ぶ所。DIR：流した版の design/checks/980_dai。"""
import sys, os, re, json, math, argparse, hashlib, collections, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
HYOU = "83315623e1bacb302e98a7389a23c9032ab8a17041d5d7c87a89b3b8f728d5ae"      # ec57618c の表の SHA-256
VERSION = "ec57618c49f8af9b0fc9b3236569455dbcfa151c"      # 許しの行に書く表の版
Y1_WIDTH = 1e-10     # 始めの速度の「同じ」の幅（8189024269）
GROUP = {1: "980-Wl-256-dan1", 2: "980-Wl-256-dan2"}
# 流す版 Y の台本。走りの頭の sha256（run980 が書く 17 個）は、これと丸ごと同じでなければならない
Y_COMMIT = "f14db4ffaba82f4ad487ba5900d69b877bec9f41"
Y_SHA = {
    "run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a",
    "kotei980.json": "659f77c9fe956a4fc5e6aaa59a4fa364881da031166818e624dd71ffe3b62eb1",
    "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
    "kotei980.py": "3d531e0a4b3bfc33f1c2c62d5593898a467bc53403cd3d5065494d920a63d8d6",
    "mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",
    "nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd",
    "kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",
    "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709",
    "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",
    "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6",
    "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",
    "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b",
    "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",
    "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412",
    "r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",
    "r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536",
    "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a",
}
R, EPS, TH0, GAM, T, TEN = .26, .02, .1, .1, .375, 256
SHIFT = {"1": (0., 0.), "2": (.31, .17), "3": (.5, .23)}
P48 = [f"W_l_48_{p}{s}" for s in ("_60", "_120", "_240", "") for p in "123"]
NAMES = ["W_l_24_1", "W_l_36_1"] + P48
THICK = ["W_l_24_1", "W_l_36_1", "W_l_48_1", "W_l_48_2", "W_l_48_3"]
LINE11 = THICK[2:]
TJ = np.arange(16)/40.
S_START = complex(-3.51323226, 9.73412177)          # read145.py の始めの値
FREQ_MAX, DECAY_MAX, A0_MAX, RATIO = .00035, .007, 1e-3, 3.3
def msteps(name):
    q = name.split("_"); n = int(q[2]); return n, q[3], int(q[4]) if len(q) == 5 else round(T*n*n/1.8)
rms = lambda x: float(np.sqrt(np.mean(np.square(x))))

# ---- 量 ----
_G, _W = np.polynomial.legendre.leggauss(16)
def crest(c, center, evalz):
    """(1/(pi R eps)) 回り積分 r cos3(th - TH0) dth。曲線の片（sigma の単位区間）ごとに Gauss 16 点。r dth = Im(conj(z) z')/r dsigma"""
    n = len(c); sig = (np.arange(n)[:, None] + (_G + 1)/2).ravel(); w = np.tile(_W/2, n)
    z = evalz(c, sig) - complex(*center); dz = evalz(c, sig, 1); r = np.abs(z)
    return float(np.sum(w*((z/r*np.exp(-1j*TH0))**3).real*(np.conj(z)*dz).imag/r)/(math.pi*R*EPS))
def fit(y, t=TJ[1:]):
    """Re(C e^{st}) の最小二乗（Gauss-Newton、60 回まで）。収束しなければ None"""
    y = np.asarray(y, float)
    if not np.isfinite(y).all(): return None
    p = np.array([math.cos(math.pi/4), -math.sin(math.pi/4), S_START.real, S_START.imag])
    for _ in range(60):
        C, s = complex(p[0], p[1]), complex(p[2], p[3]); e = np.exp(s*t); m = C*t*e
        J = np.column_stack([e.real, -e.imag, m.real, -m.imag])
        if not np.isfinite(J).all(): return None
        d = np.linalg.lstsq(J, y - (C*e).real, rcond=None)[0]; p = p + d
        if not np.isfinite(p).all() or max(abs(p[2]), abs(p[3])) > 1e3: return None
        if np.max(np.abs(d)) < 1e-12*max(1., np.max(np.abs(p))): return complex(p[2], p[3])
    return None
def two_ends(d0, d1, F):
    """線 10t の 1 つの比。d1 <= 2F は間（補いの 1 節）"""
    if d1 <= 2*F: return "間", None, None
    lo, hi = (d0 - 2*F)/(d1 + 2*F), (d0 + 2*F)/(d1 - 2*F)
    return ("合格" if lo >= RATIO else "未達" if hi < RATIO else "間"), lo, hi
def e_n(q, h):
    k = q["kn"]; g = math.sqrt(max(h["rL"], h["rH"])*max(q["E_step"]["visc"], 0.)/(h["tau"]*min(h["muL"], h["muH"])))
    return 2*k["dual_s"] + k["dual_e"] + g*(q["stop"]["theta"] + q["stop"]["map"])

# ---- 記録 ----
USED = ("area", "kn.dual_s", "kn.dual_e", "stop.theta", "stop.map", "stop.curve", "stop.solve", "E_step.visc")   # ここの有限でない数は INVALID。ほかの欄は並べるだけ
USED2 = ("E", "kin_U", "umax_L", "umax_H", "u_rho", "drop", "kn.drop")     # 段 2 で足す欄（8190287283、8172514032 の 5 の字）
STOPS = ("curve", "solve", "theta", "map")
def nonfinite(v, path=""):
    if isinstance(v, dict):
        for k, x in v.items(): yield from nonfinite(x, f"{path}.{k}" if path else k)
    elif isinstance(v, list):
        for x in v: yield from nonfinite(x, path)
    elif isinstance(v, float) and not math.isfinite(v): yield path
TOKEN = re.compile(r'"(?:[^"\\]|\\.)*"|[{}\[\]:,]|[^\s{}\[\]:,"]+')
def broken_nonfinite(line):
    """壊れた行の中の、有限でない数の欄の道（rec. は落とす）。欄が字で決まらない切れ端は出さない"""
    stack, key, last, out = [], None, None, []
    for t in TOKEN.findall(line):
        if t in "{[": stack.append((t, key)); key = last = None
        elif t in "}]":
            if stack: stack.pop()
            key = last = None
        elif t == ":": key = last
        elif t == ",": key = last = None
        elif t.startswith('"'): last = t[1:-1]
        else:
            k = key if key is not None else (stack[-1][1] if stack and stack[-1][0] == "[" else None)
            if t in ("NaN", "Infinity", "-Infinity") and k is not None:
                path = [s[1] for s in stack if s[1] is not None] + ([key] if key is not None else [])
                out.append(".".join(path[1:] if path[:1] == ["rec"] else path))
    return out
def read_log(d):
    """行の並び、壊れた行、最初の done の後に在る行の数"""
    L, broken, after, done = [], [], 0, False
    f = os.path.join(d, "log")
    if not os.path.isfile(f): return None, None, 0
    for l in open(f, errors="replace"):
        after += done
        try:
            q = json.loads(l); assert isinstance(q, dict); L.append(q); done = done or bool(q.get("done"))
        except (ValueError, AssertionError): broken.append(l)
    return L, broken, after
def head_diff(h, name):
    """ten・hyou のほかの頭の設定の違い（欄の名）と、無い欄"""
    n, p, M = msteps(name); nc = 2*n//3
    want = dict(name=name, kind="W", drop="l", pos=p, kazu=None, kn=True, U=[0., 0.], N=n, Nc=nc, M=M, r=1000., rL=.001, rH=1., muL=.01, muH=.01,
                theta=.08, NTH=TEN*nc, WT="mass", WL=.001/1.001, SGM=GAM, R=R, center=[.5 + x/n for x in SHIFT[p]], T=T, tau=T/M, force=True, load=True, CQ=.01, DEEP=0)
    def same(a, b):
        if isinstance(b, list): return isinstance(a, list) and len(a) == len(b) and all(map(same, a, b))
        if isinstance(b, float): return isinstance(a, (int, float)) and abs(a - b) <= 1e-12*max(1., abs(b))
        return a == b
    return [k for k, v in want.items() if k in h and not same(h[k], v)], [k for k in [*want, "sha256", "start_sha256"] if k not in h]
def load(d, name, evalz, dan=2):
    """1 本を読む。state: OK / INVALID / NOTRUN。why は訳の並び（1 つめが札の訳）"""
    o = dict(state="NOTRUN", why=[], note=[], tenhyou=[], setting=[], a=None, a0=None, esum=None, epart=None, area=None, sha=None, start=None, start0=None, vel0=None, y1=None, y1_diff={}, log=False)
    L, broken, after = read_log(d)
    if L is None: o["why"] = ["記録が無い"]; return o
    o["log"] = True
    n, p, M = msteps(name); inv = []; used_keys = USED + (USED2 if dan == 2 else ())
    h = next((q["head"] for q in L if isinstance(q.get("head"), dict)), None)
    recs = [q["rec"] for q in L if isinstance(q.get("rec"), dict)]
    ndone = sum(bool(q.get("done")) for q in L); done = ndone > 0
    if h is not None:
        o["tenhyou"] = [f"頭の {k} が違う" for k, v in (("ten", TEN), ("hyou", HYOU)) if k in h and h[k] != v] + [f"頭の {k} が無い" for k in ("ten", "hyou") if k not in h]
        inv += o["tenhyou"]
    died = [q for q in L if "died" in q]
    if died: inv.append(f"止まった：歩 {died[0]['died']}、{str(died[0].get('why', ''))[:120]}")
    elif any('"died"' in l for l in broken): inv.append("止まった（壊れた行に died）")
    bad, listed = {}, {}
    for r in recs:
        for k in nonfinite(r): (bad if k in used_keys else listed).setdefault(k, []).append(r.get("k"))
    for l in broken:
        for k in broken_nonfinite(l): (bad if k in used_keys else listed).setdefault(k, []).append("壊れた行")
    inv += [f"有限でない数：{k}（歩 {v[0]} ほか {len(v)} 所）" for k, v in bad.items()]
    o["note"] += [f"線に使わない欄の有限でない数：{k}（{len(v)} 所）" for k, v in listed.items()]
    if ndone > 1: inv.append("done が 2 つ以上")
    if after: inv.append(f"done の後の行 {after}")
    if h is None:
        if done: inv.append("頭の行が無い（done あり）")
        o.update(state="INVALID" if inv else "NOTRUN", why=inv or ["頭が無い"]); return o
    o["sha"] = json.dumps(h.get("sha256"), sort_keys=True); o["start"] = h.get("start_sha256")
    diff, miss = head_diff(h, name)
    if diff: o["setting"].append("頭の設定が違う：" + "・".join(diff))
    lines = next((q["lines"] for q in L if isinstance(q.get("lines"), dict)), None)
    over = []; part = []
    for r in recs:
        k = r.get("k")
        if not k: continue
        c = r.get("cells")
        if isinstance(c, list) and any(c): inv.append(f"歩 {k}：cells が 0 でない")
        if r.get("bad_w"): inv.append(f"歩 {k}：点が外")
        if lines:
            try:
                if any(r["stop"][x] > lines[x] for x in STOPS): over.append(k)
            except (KeyError, TypeError): pass
        try:
            e = e_n(r, h)
            if math.isfinite(e): part.append(e)
        except (KeyError, TypeError, ValueError, ZeroDivisionError): pass
    o["epart"] = sum(part) if part else None
    if over:
        t = f"stop が線を超えた：歩 {over[0]} ほか {len(over)} 所"
        (inv if done else o["note"]).append(t)
    if done:
        if miss: inv.append("頭の欄が無い：" + "・".join(miss))
        if broken: inv.append(f"壊れた行 {len(broken)}")
        if [r.get("k") for r in recs] != list(range(M + 1)): inv.append(f"歩の記録が 0〜{M} の順でない（{len(recs)} 行）")
        if sum("head" in q for q in L) != 1: inv.append("頭が 1 つでない")
        if lines is None: inv.append("lines の行が無い")
        lack = []
        for r in recs:
            try:
                need = [r["area"], r["u_rho"]] + list(r["cells"] if r.get("k") else [])
                if r.get("k"):
                    need += [r["kn"]["dual_s"], r["kn"]["dual_e"], r["E_step"]["visc"], r["bad_w"]] + [r["stop"][x] for x in STOPS]
                assert all(isinstance(x, (int, float)) for x in need)
            except (KeyError, TypeError, AssertionError): lack.append(r.get("k"))
        if lack: inv.append(f"欄が欠けた：歩 {lack[0]} ほか {len(lack)} 所")
    # 状態：done が無くても、在る物の cells を記録と照らす。a を読むのは 16 個
    cur = {}; lost = []; missing = 0; differ = []
    used = [M*j//15 for j in range(16)]; at = {r.get("k"): r.get("cells") for r in recs}
    for k in range(M + 1):
        f = f"{d}/s_{k:03d}.npz"
        if not os.path.exists(f):
            missing += 1
            if k in used: lost.append(f"s_{k:03d}")
            continue
        try:
            with np.load(f) as z: c, cells = np.array(z["c1"], complex), np.array(z["cells"]); y1 = np.array(z["y1"], float) if k == 0 and "y1" in z.files else None
        except Exception as e:
            (lost if k in used else o["note"]).append(f"s_{k:03d}（{type(e).__name__}）"); continue
        if cells.any() or (k and at.get(k) is not None and list(cells) != at[k]): differ.append(k)
        if k == 0: o["start0"] = hashlib.sha256(np.asarray(c).tobytes()).hexdigest()
        if y1 is not None: o["vel0"] = hashlib.sha256(y1.tobytes()).hexdigest(); o["y1"] = y1
        elif k == 0 and done: inv.append("状態 s_000 に始めの速度 y1 が無い")
        if k not in used: continue
        if not np.isfinite(c).all(): inv.append(f"状態 s_{k:03d} の曲線が有限でない"); continue
        if c.shape != (2*n//3,): inv.append(f"状態 s_{k:03d} の点の数が違う"); continue
        cur[k] = c
    if differ: inv.append(f"状態の cells が 0 でないか記録と違う：歩 {differ[0]} ほか {len(differ)} 所")
    if done and lost: inv.append("状態が欠けた：" + "・".join(lost[:3]) + f"（{len(lost)}）")
    if done and missing > len(lost): o["note"].append(f"読みに使わない状態の欠け {missing - len(lost)}")
    g = os.path.join(d, "gate.jsonl"); got = set()
    for l in open(g, errors="replace") if os.path.isfile(g) else ():
        try: got.add(json.loads(l)["k"])
        except (ValueError, KeyError, TypeError): pass
    end = M if done else max([r["k"] for r in recs if isinstance(r.get("k"), int)], default=0)
    late = [k for k in [1, *range(10, M + 1, 10)] if k <= end and k not in got]
    if late: o["note"].append(f"門の行の欠け {len(late)}（語に使わない）")
    inv += o["setting"]
    o["why"] = list(dict.fromkeys(inv))
    o["state"] = "INVALID" if inv else "OK" if done else "NOTRUN"
    if not done and not inv: o["why"] = ["done も died も無い"]
    # 量（INVALID でも、そろって読める物は並べる）
    if o["state"] != "NOTRUN" and len(cur) == 16:
        ctr = h.get("center")
        if isinstance(ctr, list) and len(ctr) == 2:
            a = [crest(cur[M*j//15], ctr, evalz) for j in range(16)]
            if np.isfinite(a).all(): o["a"], o["a0"] = a, a[0]
    if [r.get("k") for r in recs] == list(range(M + 1)) and len(part) == M:
        o["esum"] = o["epart"]
    if [r.get("k") for r in recs] == list(range(M + 1)):
        try: o["area"] = max(abs(r["area"]/recs[0]["area"] - 1) for r in recs)
        except (KeyError, TypeError, ZeroDivisionError): pass
    return o
def y1_diff(a, b):
    """max|Δy1| / max(max|y1|, 1)。バイトが同じなら 0。形が違えば無限大。max|y1| は対の小さい方（厳しい側）"""
    if a.shape != b.shape: return math.inf
    if a.tobytes() == b.tobytes(): return 0.
    return float(np.max(np.abs(a - b))/max(min(np.max(np.abs(a)), np.max(np.abs(b))), 1.))
def cross(runs, show=True):
    """台本の SHA は Y の定数と照らす。始めの状態の SHA（頭の値と s_000 の中身）は同じ格子・位置で全部同じ（8184284558）。始めの速度（s_000 の y1）は幅の内（8189024269）。
    違えばどれも選ばない：当たる走りは、途中で切れた物（paused も）も INVALID、sha_differs が在れば組の語を付けない。記録の無い走りは NOT RUN のまま"""
    def mark(nm, t):
        r = runs[nm]; r["setting"].append(t); r.setdefault("sha_differs", []).append(t)
        if r["state"] != "INVALID": r["why"] = []
        r["why"].append(t); r["state"] = "INVALID"
    groups = collections.defaultdict(list)
    for nm, r in runs.items():
        n, p, _ = msteps(nm)
        if r["sha"] is not None:
            got = json.loads(r["sha"]); got = got if isinstance(got, dict) else {}
            off = sorted(k for k in set(got) | set(Y_SHA) if got.get(k) != Y_SHA.get(k))
            if off: mark(nm, f"台本の SHA が Y と違う：{'・'.join(off[:4])}（{len(off)}）")
        if r["log"]: groups[n, p].append(nm)
    for (n, p), v in groups.items():
        seen = collections.defaultdict(list)                       # 始めの曲線の SHA の値 -> 走りと出どころ
        for nm in v:
            for where, key in (("頭", "start"), ("s_000", "start0")):
                if runs[nm][key] is not None: seen[runs[nm][key]].append(f"{nm} の{where}")
        if len(seen) > 1:
            t = f"始めの状態の SHA が格子 {n}・位置 {p} で違う：" + "／".join(f"{x} = {'、'.join(who)}" for x, who in sorted(seen.items(), key=lambda q: str(q[0])))
            for nm in v: mark(nm, t)
        have = [nm for nm in v if runs[nm]["y1"] is not None]; over = []
        for nm in have: runs[nm]["y1_diff"] = {}
        for i, a in enumerate(have):                               # 全部の対。差は超えなくても並べる
            for b in have[i + 1:]:
                d = y1_diff(runs[a]["y1"], runs[b]["y1"]); runs[a]["y1_diff"][b] = d
                if not d <= Y1_WIDTH: over.append(f"{a}・{b} = {d:.3e}" if show else f"{a}・{b}")     # 開かない呼び方は show=False
        if over:
            t = f"始めの速度の差が格子 {n}・位置 {p} で {Y1_WIDTH:g} を超える：" + "、".join(over)
            for nm in v: mark(nm, t)
    return runs
def load_s0(d):
    """床の S0：頭の ten・hyou は見ない。時刻 .375 までの u_rho の最大。読めなければ例外"""
    name = os.path.basename(d.rstrip("/")); assert name in ("S0_l_48_1", "S0_l_24_1"), "S0 の走りの名でない"
    L, broken, _ = read_log(d); assert L is not None, "S0 の記録が無い"
    h = next(q["head"] for q in L if "head" in q); assert h["name"] == name and h["drop"] == "l", "S0 の頭が名と合わない"
    recs = [q["rec"] for q in L if "rec" in q]; assert [r["k"] for r in recs] == list(range(len(recs))), "S0 の歩が順でない"
    need = math.floor(T/h["tau"]*(1 + 1e-12)); assert len(recs) > need, "S0 が時刻 .375 に届いていない"
    u = [r["u_rho"] for r in recs if r["k"]*h["tau"] <= T*(1 + 1e-12)]; assert all(math.isfinite(x) for x in u), "S0 の u_rho が有限でない"
    return name, max(u)
def floor(esum, s0max): return (esum + 10*s0max)/(EPS*math.sqrt(8*math.pi*GAM*R))

# ---- 読み ----
WORD = {"合格": "線の内", "未達": "FAIL（行 6）", "間": "判定不能（行 5）"}
def judge(runs, a_ans, s0max, dan=2):
    """runs: 名 -> load() の形。a_ans: j = 0..15 の答え。dan=1：格子 24・36 の行 1・2・5 と記録だけ（S0 は使わない）"""
    a_ans = np.asarray(a_ans, float); s_ans = fit(a_ans[1:]); out = {}
    for nm in (NAMES if dan == 2 else NAMES[:2]):
        r = runs[nm]; q = dict(state=r["state"], why=r["why"], note=r["note"], rows=[])
        if dan == 2 and r["esum"] is not None: q["F_a"] = floor(r["esum"], s0max); q["F_sum_part"] = floor(r["esum"], 0.); q["F_S0_part"] = floor(0., s0max)
        if r["area"] is not None: q["area_drift"] = r["area"]
        if r.get("sha") is not None: q["sha256"] = json.loads(r["sha"]); q["start_sha256"] = r.get("start"); q["y1_sha256"] = r.get("vel0")
        row2 = []
        if r["a"] is not None:
            a = np.array(r["a"]); q["a"] = r["a"]; q["a0_off"] = float(abs(r["a0"] - a_ans[0]))
            if not ((a > 0).any() and (a < 0).any()): row2.append("a の符号が替わらない")
            if q["a0_off"] > A0_MAX: row2.append("a(0) の外れが 1e-3 を超える")
            if nm in THICK:
                q["E"] = rms(a[1:] - a_ans[1:])/rms(a_ans[1:]); s = fit(a[1:])
                if s is None or s_ans is None: q["fit"] = "収束しない"
                else:
                    q.update(s=[s.real, s.imag], freq_off=abs(s.imag/s_ans.imag - 1), decay_off=abs(s.real/s_ans.real - 1))
                    if nm in LINE11: q["line11"] = dict(freq="内" if q["freq_off"] <= FREQ_MAX else "外", decay="内" if q["decay_off"] <= DECAY_MAX else "外")
        if r["state"] == "OK":
            if row2: q["rows"].append(2); q["why"] = row2
            if q.get("fit"): q["rows"].append(5)
            if "外" in q.get("line11", {}).values() and not row2: q["rows"].append(4)
            q["label"] = "判定不能（行 2）" if row2 else "FAIL（行 4）" if 4 in q["rows"] else "判定不能（行 5）" if 5 in q["rows"] else "線の内" if nm in LINE11 else "記録（線は単位で）"
        else:
            q["label"] = "INVALID" if r["state"] == "INVALID" else "NOT RUN"
            if r["state"] == "INVALID": q["rows"].append(1)
        out[nm] = q
    setting = [k for k in out if runs[k]["setting"]]; tenhyou = [k for k in out if runs[k]["tenhyou"]]
    shad = {k: runs[k]["sha_differs"] for k in out if runs[k].get("sha_differs")}
    pairs = [[a, b, d] for a in out for b, d in runs[a].get("y1_diff", {}).items()]
    to_P = sorted(set(setting) | set(tenhyou) | {k for k, q in out.items() if q["state"] != "OK"})
    res = dict(runs=out, a_answer=a_ans.tolist(), s_answer=None if s_ans is None else [s_ans.real, s_ans.imag])
    if dan == 1:
        res["group"] = dict(stage=1, y1_diff=pairs, sha_differs=shad, setting_differs=setting, tenhyou_differs=tenhyou, to_P=to_P); return res
    units = {}
    for p in "123":
        four = [f"W_l_48_{p}{s}" for s in ("_60", "_120", "_240", "")]
        d = [rms(np.array(out[x]["a"][1:]) - np.array(out[y]["a"][1:])) if "a" in out[x] and "a" in out[y] else None for x, y in zip(four, four[1:])]
        have = [out[x]["F_a"] for x in four if out[x]["state"] == "OK" and "F_a" in out[x]]
        unread = [floor(runs[x]["epart"], s0max) for x in four if out[x]["state"] != "OK" and runs[x]["epart"] is not None]
        for i in (0, 1):
            need = four[i:i + 3]; u = dict(position=p, delta=[d[i], d[i + 1]], F_runs=len(have)); st = [out[x]["state"] for x in need]
            F = max(have) if have else max(unread) if unread else None; word = None
            if F is not None and d[i] is not None and d[i + 1] is not None:
                word, lo, hi = two_ends(d[i], d[i + 1], F); u.update(F=F, low=lo, high=hi, inout=word, ratio=d[i]/d[i + 1] if d[i + 1] else None)
            u["label"] = "INVALID" if "INVALID" in st else "NOT RUN" if "NOTRUN" in st else WORD[word]
            if word and unread:
                Fx = max([F, *unread]); wx, lx, hx = two_ends(d[i], d[i + 1], Fx)
                if wx != word:
                    u.update(F_with_unread=Fx, low_with_unread=lx, high_with_unread=hx, inout_with_unread=wx)
                    if u["label"] not in ("INVALID", "NOT RUN"): u["label"] = "語を付けない（P 統括へ）"
            if len(have) < 4: u["F_note"] = f"F は読める {len(have)} 本の最大（4 本でない）"
            two = [x for x in four if 2 in out[x]["rows"]]
            if two: u["row2_runs"] = two
            if u["label"].startswith("FAIL"): u["sentence"] = "格子 48 で、時間 2 次と合わない"
            units[f"10t_pos{p}_d{i + 1}d{i + 2}"] = u
    fails = [k for k, q in out.items() if q["label"].startswith("FAIL")] + [k for k, u in units.items() if u["label"].startswith("FAIL")]
    inside = all(q["label"] in ("線の内", "記録（線は単位で）") for q in out.values()) and all(u["label"] == "線の内" for u in units.values())
    g = dict(fails=fails, y1_diff=pairs, sha_differs=shad, setting_differs=setting, tenhyou_differs=tenhyou, to_P=to_P,
             row2_units={k: u["row2_runs"] for k, u in units.items() if "row2_runs" in u}, unworded_units=[k for k, u in units.items() if u["label"].startswith("語を付けない")])
    if shad: g.update(i="語を付けない（P 統括へ）", G4="語を付けない（P 統括へ）")     # SHA の違いは FAIL が在っても付けない（8174091878）
    elif fails: g.update(i="未達", G4="未達")
    elif setting: g.update(i="語を付けない（P 統括へ）", G4="語を付けない（P 統括へ）")
    else: g.update(i="判定不能", G4="判定不能")
    if inside: g["sentence"] = "中が軽い滴の 14 本は線の内。格子 48 で時間 2 次と合い、答えに届いた。空間の次数は、この格子の幅では読めない"
    g["koumoku16"] = "判定不能"     # 中が重い滴が無い間（元の表の 4.3 節）
    res.update(units=units, group=g); return res
# ---- 答えと曲線（使ってよい共有の物だけ）----
def shared(dai, crest_dir):
    sys.path[:0] = [crest_dir, dai]
    from curve import evalz
    import start145, nami980
    assert (nami980.S1.TH0, start145.R) == (TH0, R)
    assert json.load(open(os.path.join(dai, "kotei980.json")))["W"]["eps"]["v"] == EPS, "eps が違う"
    w = object.__new__(nami980.Nami)                  # zeta に要る欄だけ（場の表は作らない）
    w.R, w.eps = R, EPS; w.m = start145.Mode(rL=.001, rH=1., mL=.01, mH=.01, g=GAM, Rr=R); assert w.m.residual < 1e-10; w.s = w.m.s
    th = 2*np.pi*np.arange(1024)/1024
    ans = [float(np.mean(np.sqrt(R*R + 2*R*w.zeta(th, t))*np.cos(3*(th - TH0)))*2/(R*EPS)) for t in TJ]
    return evalz, ans, w

def main(argv, gate_repo=None):
    p = argparse.ArgumentParser(); p.add_argument("root"); p.add_argument("--dai", required=True); p.add_argument("--crest", default=os.path.join(HERE, "../../../crest/step"))
    p.add_argument("--dan", type=int, choices=(1, 2), default=2); p.add_argument("--s0"); p.add_argument("--open"); p.add_argument("--notrun", nargs="*", default=[]); o = p.parse_args(argv)
    if o.open is not None:
        if o.open != HYOU: print("紙の SHA-256 が違う：値を出さない"); return 3
        top = os.path.abspath(os.path.join(HERE, "../../.."))
        sys.path.append(top); from tools.ops.open_gate import require_open
        try: require_open(VERSION, GROUP[o.dan], **({} if gate_repo is None else dict(repo=gate_repo)))
        except SystemExit as e: print(f"許しの行の照らし：{e}"); return 3
    names = NAMES if o.dan == 2 else NAMES[:2]
    evalz, ans, _ = shared(os.path.abspath(o.dai), os.path.abspath(o.crest))
    runs = {n: load(os.path.join(o.root, n), n, evalz, o.dan) for n in names}
    unfinished = [n for n, r in runs.items() if r["state"] == "NOTRUN"]     # 違いで INVALID にする前の NOT RUN
    runs = cross(runs, show=o.open is not None)
    if o.open is None: print(json.dumps({n: dict(state=r["state"], why=r["why"], note=r["note"]) for n, r in runs.items()}, ensure_ascii=False, indent=1)); return 0
    wait = [n for n, r in runs.items() if (n in unfinished if o.dan == 2 else r["state"] == "NOTRUN") and n not in o.notrun]
    if wait: print("NOT RUN の走りが --notrun に無い：値を出さない " + " ".join(wait)); return 3
    extra = dict(paper_sha256=HYOU, table=VERSION, permit=GROUP[o.dan]); s0max = None
    if o.dan == 2:
        try: s0name, s0max = load_s0(o.s0)
        except Exception as e: print(f"床の S0 が読めない：値を出さない（{type(e).__name__}: {e}）"); return 3
        extra.update(s0=s0name, s0_u_rho_max=s0max)
    res = judge(runs, ans, s0max, o.dan); res.update(extra)
    print(json.dumps(res, ensure_ascii=False, indent=1)); return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
