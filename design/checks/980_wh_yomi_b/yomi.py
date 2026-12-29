"""#980 中が重い滴の波 W（W3・W4 の 12 本。Wh）と、流れに乗せた波 B（2 本）の 256 点の読みの台本 b。読みと、表の字で決まらない所は README.md。
yomi.py Wh|B ROOT --y 流す版40桁 --dai DIR [--dan 1]                          札と欠けだけ（値を出さない。許しの行は見ない）
yomi.py Wh ROOT --y … --dai DIR --s0 S0の場所 --open 紙のSHA256 --kumi 組 [--notrun 名 …]
yomi.py B  ROOT --y … --dai DIR --open 紙のSHA256 --kumi 組 --g7d2 投稿番号 [--p0l DIR] [--p0h DIR] [--wl 出力.json] [--wh 出力.json] [--notrun 名 …]
--open の時は、値を読む前に main の docs/now.md の許しの行を tools/ops/open_gate.py で照らす。
ROOT：走りの名のフォルダが並ぶ所。DIR：流した版（Y）の design/checks/980_dai。"""
import sys, os, re, json, math, argparse, hashlib, subprocess, collections, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.abspath(os.path.join(HERE, "../../.."))
TABLE = "f02234a8672d408ecd2569a40c387ce7d24baaec"      # 固定の表の版（許しの行に書く版）
PAPER = dict(Wh=("design/checks/980_LINES_Wh_256.md", "990679831d645f5b8c41eba543db4c34b245b45e0dd876845a51cf4426c2c36c"),
             B=("design/checks/980_LINES_B_256.md", "37aa935c1e42005f82bfc018f96a0b6ea1965eba562cef18e4ddb389a9f34115"))
KUMI = dict(Wh=r"980-Wh-256-dan2", B=r"980-B-256")     # 組の名（8173613033 の 6）。段 1 の組では値を開かない
CREST_TREE = "ac216ce456f7f2872295358e4b956b1b650b760e"
DAI = "design/checks/980_dai/"
FILES = {**{k: DAI + k for k in ("run980.py", "kotei980.json", "start145.py", "kotei980.py", "mondai980.py", "nami980.py", "kn980.py")}, "stop.py": "crest/step/setups/stop_tau_h4/stop.py",
         **{k: "crest/step/" + k for k in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "r2move.py", "r3g.py", "theta.py")}}
WB = ("wb980.py", "nami_omoi980.py", "kotei_wb980.json")      # 走りの頭の notes.wb980
R, TH0, GAM, T, TEN, U_B = .26, .1, .1, .375, 256, (1.2, .6)
EPS = dict(l=.02, h=.025)
SHIFT = {"1": (0., 0.), "2": (.31, .17), "3": (.5, .23)}
WH = [f"W_h_48_{p}{s}" for s in ("_60", "_120", "_240", "") for p in "123"]
WH1 = [f"W_h_48_1{s}" for s in ("_60", "_120", "_240", "")]
BN = ["B_l_48_1", "B_h_48_1"]
THICK = ["W_h_48_1", "W_h_48_2", "W_h_48_3"]
TJ = np.arange(16)/40.
S_START = dict(l=complex(-3.51323226, 9.73412177), h=complex(-2.572124, 10.969089))
LINE = {"W_h": (.0007, .007), "B_l": (.00035, .007), "B_h": (.0007, .007)}     # 角振動数、減衰率（割合）
A0_MAX, RATIO, Y1_WIDTH = 1e-3, 3.3, 1e-10
VERSIONS = dict(Wh={"元の表": "8ac8341019bfb706747d916b5d6772e36c19daa9", "軽い表の補い": "696c4238e110c44523dff289d501048652919d0b", "この紙": TABLE},     # 結果に書く版（各表の 4 節）
                B={"元の表": "2032a2a4d65e9ddea9ab43a7c0ca9e031ec6ff39", "この紙": TABLE})
def msteps(name):
    q = name.split("_"); n = int(q[2]); return n, q[3], int(q[4]) if len(q) == 5 else round(T*n*n/1.8)
rms = lambda x: float(np.sqrt(np.mean(np.square(x))))

# ---- 版の照らし ----
def version(repo, y, kind, dai, aru):
    """流す版 Y を git から読み、走りの頭に在るべき SHA-256 を返す。合わなければ SystemExit（値を出さない）"""
    def bad(t): raise SystemExit("版の照らし：" + t)
    def git(*a):
        r = subprocess.run(["git", "-C", repo, *a], capture_output=True)
        if r.returncode: bad(f"git {a[0]} が失敗（{a[-1][-60:]}）")
        return r.stdout
    sha = lambda b: hashlib.sha256(b).hexdigest()
    if not re.fullmatch("[0-9a-f]{40}", y or "") or git("cat-file", "-t", y).strip() != b"commit": bad("--y は 40 桁の commit")
    blob = lambda p: git("show", f"{y}:{p}")
    k = json.loads(blob(DAI + "kotei980.json")); kw = json.loads(blob(DAI + "kotei_wb980.json")); path, want = PAPER[kind]
    if kw["hyou"][kind]["v"] != want: bad(f"Y の hyou.{kind} が固定の表の SHA-256 でない")
    han = str(k["hyou_han"][kind]["v"]); m = re.fullmatch("([0-9a-f]{40}):(.+)", han)
    if not m or m[2] != path or sha(git("show", han)) != want: bad(f"Y の hyou_han.{kind} が固定の表の版でない")
    if k["ten"]["W" if kind == "Wh" else "B"]["v"] != TEN or not k["ten"]["V"]["v"]: bad("Y の ten の欄")
    if k["W"]["eps"]["v"] != EPS["l"] or kw["W"]["epsh"]["v"] != EPS["h"]: bad("Y の eps が違う")
    for f in ("nami980.py", "nami_omoi980.py", "start145.py", "kotei980.json", "kotei_wb980.json"):
        if open(os.path.join(dai, f), "rb").read() != blob(DAI + f): bad(f"--dai の {f} が Y と違う")
    if git("rev-parse", f"{y}:crest/step").decode().strip() != CREST_TREE and not aru: bad("Y の crest/step の木が (あ) の版と違う（(あ) と同じ形の 1 本が「合う」の投稿番号を --aru で渡す）")
    return {n: sha(blob(p)) for n, p in FILES.items()}, {f: sha(blob(DAI + f)) for f in WB}

# ---- 量 ----
_G, _W = np.polynomial.legendre.leggauss(16)
def _pts(c, evalz):
    n = len(c); sig = (np.arange(n)[:, None] + (_G + 1)/2).ravel(); w = np.tile(_W/2, n)
    return evalz(c, sig), evalz(c, sig, 1), w
def crest(c, center, evalz, eps):
    """(1/(pi R eps)) 回り積分 r cos3(th - TH0) dth。曲線の片ごとに Gauss 16 点"""
    z, dz, w = _pts(c, evalz); z = z - complex(*center); r = np.abs(z)
    return float(np.sum(w*((z/r*np.exp(-1j*TH0))**3).real*(np.conj(z)*dz).imag/r)/(math.pi*R*eps))
def centroid(c, center, evalz):
    """面積の重心 - center（横、縦）。center を原点にしてから Green の式"""
    z, dz, w = _pts(c, evalz); z = z - complex(*center)
    A = np.sum(w*(z.real*dz.imag - z.imag*dz.real))/2
    return [float(np.sum(w*z.real**2*dz.imag)/2/A), float(-np.sum(w*z.imag**2*dz.real)/2/A)]
def center_at(x0, drop_U, t, cells, n): return [x0[i] + drop_U[i]*t - cells[i]/n for i in (0, 1)]
def fit(y, start, t=TJ[1:]):
    """Re(C e^{st}) の最小二乗（Gauss-Newton、60 回まで）。収束しなければ None"""
    y = np.asarray(y, float)
    if not np.isfinite(y).all(): return None
    p = np.array([math.cos(math.pi/4), -math.sin(math.pi/4), start.real, start.imag])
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
USED = ("area", "kn.dual_s", "kn.dual_e", "stop.theta", "stop.map", "stop.curve", "stop.solve", "E_step.visc",     # 中が重い滴の W：ここの有限でない数は INVALID
        "E", "kin_U", "umax_L", "umax_H", "u_rho", "drop", "kn.drop")                                               # 8190287283。B は全部の欄
STOPS = ("curve", "solve", "theta", "map")
def stop_lines(name):
    """停止の線の式（crest/step/setups/stop_tau_h4/stop.py の line。CQ = .01、a = R、u = tau/N^4）"""
    n, _, M = msteps(name); q = .01*(T/M)/n**4
    return dict(curve=min(1e-13*R, q), solve=q, theta=q/(2*math.sqrt(2*math.pi*R)), map=min(8.9e-16, q))
def lines_diff(v, name):
    """式と違う欄の名（足りない欄、余りの欄、数でない欄も）。幅は割合 1e-12（丸めの分だけ）"""
    w = stop_lines(name)
    if not isinstance(v, dict): return ["lines"]
    return [k for k in sorted({*w, *v}) if k not in w or isinstance(v.get(k), bool) or not isinstance(v.get(k), (int, float)) or not abs(v[k] - w[k]) <= 1e-12*w[k]]
def nonfinite(v, path=""):
    if isinstance(v, dict):
        for k, x in v.items(): yield from nonfinite(x, f"{path}.{k}" if path else k)
    elif isinstance(v, list):
        for x in v: yield from nonfinite(x, path)
    elif isinstance(v, float) and not math.isfinite(v): yield path
TOKEN = re.compile(r'"(?:[^"\\]|\\.)*"|[{}\[\]:,]|[^\s{}\[\]:,"]+')
def broken_nonfinite(line):
    """壊れた行の中の、有限でない数の欄の道（rec. は落とす）。欄が字で決まらない切れ端は "?" """
    stack, key, last, out = [], None, None, []
    for t in TOKEN.findall(line):
        if t in "{[": stack.append((t, key)); key = last = None
        elif t in "}]":
            if stack: stack.pop()
            key = last = None
        elif t == ":": key = last
        elif t == ",": key = last = None
        elif t.startswith('"'): last = t[1:-1]
        elif t in ("NaN", "Infinity", "-Infinity"):
            k = key if key is not None else (stack[-1][1] if stack and stack[-1][0] == "[" else None)
            if k is None: out.append("?"); continue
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
    n, p, M = msteps(name); nc = 2*n//3; kind, drop = name.split("_")[:2]; rL, rH = (.001, 1.) if drop == "l" else (1., .001)
    want = dict(name=name, kind=kind, drop=drop, pos=p, kazu=None, kn=True, U=list(U_B) if kind == "B" else [0., 0.], N=n, Nc=nc, M=M, r=rH/rL, rL=rL, rH=rH, muL=.01, muH=.01,
                theta=.08, NTH=TEN*nc, WT="mass", WL=rL/(rL + rH), SGM=GAM, R=R, center=[.5 + x/n for x in SHIFT[p]], T=T, tau=T/M, force=True, load=True, CQ=.01, DEEP=0)
    def same(a, b):
        if isinstance(b, list): return isinstance(a, list) and len(a) == len(b) and all(map(same, a, b))
        if isinstance(b, float): return isinstance(a, (int, float)) and abs(a - b) <= 1e-12*max(1., abs(b))
        return a == b
    return [k for k, v in want.items() if k in h and not same(h[k], v)], [k for k in [*want, "sha256", "start_sha256", "notes"] if k not in h]
def load(d, name, evalz, values):
    """1 本を読む。state: OK / INVALID / FAIL（B の行 2）/ NOTRUN。why は訳の並び（1 つめが札の訳）。values=False は量を作らない"""
    o = dict(state="NOTRUN", why=[], note=[], tenhyou=[], setting=[], a=None, a0=None, epart=None, esum=None, area=None, sha=None, wb=None, start=None, start0=None,
             vel0=None, y1=None, y1_diff={}, log=False, g=None, cells_end=None, home=None, clean=True, rare=[], cand=False)
    L, broken, after = read_log(d)
    if L is None: o["why"] = ["記録が無い"]; return o
    o["log"] = True
    B = name.startswith("B_"); n, p, M = msteps(name); drop = name.split("_")[1]; inv = []; fail = []
    heads = [(i, q["head"]) for i, q in enumerate(L) if isinstance(q.get("head"), dict)]
    h = heads[-1][1] if heads else None
    recs = [q["rec"] for q in L if isinstance(q.get("rec"), dict)]
    ndone = sum(bool(q.get("done")) for q in L); done = ndone > 0
    if h is not None:
        o["tenhyou"] = [f"頭の {k} が違う" for k, v in (("ten", TEN), ("hyou", PAPER["B" if B else "Wh"][1])) if k in h and h[k] != v] + [f"頭の {k} が無い" for k in ("ten", "hyou") if k not in h]
        inv += o["tenhyou"]
    died = [q for q in L if "died" in q]
    if died: (fail if B else inv).append(f"止まった：歩 {died[0]['died']}、{str(died[0].get('why', ''))[:120]}")
    elif any('"died"' in l for l in broken): (fail if B else inv).append("止まった（壊れた行に died）")
    bad, listed = {}, {}
    for q in (L if B else recs):
        r = q.get("rec", q) if B else q
        for k in nonfinite(r): (bad if B or k in USED else listed).setdefault(k, []).append(r.get("k") if isinstance(r, dict) else None)
    for l in broken:
        for k in broken_nonfinite(l): (bad if B or k in USED else listed).setdefault(k, []).append("壊れた行")
    (fail if B else inv).extend(f"有限でない数：{k}（歩 {v[0]} ほか {len(v)} 所）" for k, v in bad.items())
    o["cand"] = bool(died or bad or any('"died"' in l for l in broken))      # 8191212943：died か有限でない数は「未達」の候補
    if broken: o["rare"].append("書きかけか壊れた行")
    # 決め 4：B の、頭が 2 本で、頭も lines も中身が全部同じで、最後の頭より前に歩の記録が無い時だけ、頭 1 本と同じに読む
    first_rec = next((i for i, q in enumerate(L) if "rec" in q), len(L)); lines_all = [q["lines"] for q in L if "lines" in q]
    twin = B and len(heads) == 2 and heads[0][1] == heads[1][1] and all(x == lines_all[0] for x in lines_all) and heads[1][0] < first_rec
    if twin: o["note"].append("頭が 2 本（中身も lines も同じ、間に歩の記録は無い）：頭 1 本と同じに読む")
    elif len(heads) > 1: o["rare"].append("頭の重なり")
    if not L and not broken: o["rare"].append("空の記録")
    if (L or broken) and not heads: o["rare"].append("頭が読めない")
    if broken and not L: inv.append("書きかけの行だけで、読める行が無い")      # 8191212943 の P2
    o["note"] += [f"線に使わない欄の有限でない数：{k}（{len(v)} 所）" for k, v in listed.items() if k != "?"]
    if ndone > 1: inv.append("done が 2 つ以上")
    if after: inv.append(f"done の後の行 {after}")
    if B and len(heads) > 1 and not twin: inv.append(f"頭が {len(heads)} 本：3 本以上か、頭か lines の中身が違うか、間に歩の記録が在る")
    used = [M*j//15 for j in range(16)]
    over, cur, cells_of, lost = [], {}, {}, []
    if h is None:
        if done or (B and (died or any('"head"' in l for l in broken))): inv.append("頭の行が読めない")
    else:
        o["sha"] = h.get("sha256"); o["wb"] = (h.get("notes") or {}).get("wb980") if isinstance(h.get("notes"), dict) else None; o["start"] = h.get("start_sha256")
        diff, miss = head_diff(h, name)
        if diff: o["setting"].append("頭の設定が違う：" + "・".join(diff))
    lines = next((q["lines"] for q in L if isinstance(q.get("lines"), dict)), None)
    off = list(dict.fromkeys(k for v in lines_all for k in lines_diff(v, name)))
    if off: inv.append("lines が停止の線の式と違う：" + "・".join(off))      # 決め 1
    part = []
    for r in recs:
        k = r.get("k")
        if not k: continue
        c = r.get("cells")
        if not B and isinstance(c, list) and any(c): inv.append(f"歩 {k}：cells が 0 でない")
        if r.get("bad_w"): (over if B else inv).append(f"歩 {k}：点が外")
        if lines:
            try:
                x = [s for s in STOPS if r["stop"][s] > lines[s]]
                if x: over.append(f"歩 {k}：停止の線を超えた（{'・'.join(x)}）")
            except (KeyError, TypeError): pass
        if h is not None:
            try:
                e = e_n(r, h)
                if math.isfinite(e): part.append(e)
            except (KeyError, TypeError, ValueError, ZeroDivisionError): pass
    o["epart"] = sum(part) if part else None
    if done and h is not None:
        if miss: inv.append("頭の欄が無い：" + "・".join(miss))
        if broken: inv.append(f"壊れた行 {len(broken)}")
        if [r.get("k") for r in recs] != list(range(M + 1)): inv.append(f"歩の記録が 0〜{M} の順でない（{len(recs)} 行）")
        if not B and len(heads) != 1: inv.append("頭が 1 つでない")
        if lines is None: inv.append("lines の行が無い")
        lack = []
        for r in recs:
            try:
                need = [r["area"], r["u_rho"]]
                if B: need += [r["dG"], r["mass_L"], r["kin_U"]]
                if r.get("k"):
                    need += list(r["cells"]) + [r["kn"]["dual_s"], r["kn"]["dual_e"], r["E_step"]["visc"], r["bad_w"]] + [r["stop"][x] for x in STOPS]
                    assert len(r["cells"]) == 2
                assert all(isinstance(x, (int, float)) for x in need)
            except (KeyError, TypeError, AssertionError): lack.append(r.get("k"))
        if lack: inv.append(f"欄が欠けた：歩 {lack[0]} ほか {len(lack)} 所")
    missing = 0; differ = []; nan_c, nan_y = [], []; at = {r.get("k"): r.get("cells") for r in recs}
    for k in range(M + 1):
        f = f"{d}/s_{k:03d}.npz"
        if not os.path.exists(f):
            missing += 1
            if k in used: lost.append(f"s_{k:03d}")
            continue
        try:
            with np.load(f) as z:
                c = np.array(z["c1"], complex)
                if not np.isfinite(c).all(): nan_c.append(k)                          # 決め 7：読みに使わない歩も見る
                y = np.array(z["y1"], float) if (B or k == 0) and "y1" in z.files else None
                if B and y is not None and not np.isfinite(y).all(): nan_y.append(k)
                cells = np.array(z["cells"]); y1 = y if k == 0 else None
            assert cells.shape == (2,)
        except Exception as e:
            (lost if k in used else o["note"]).append(f"s_{k:03d}（{type(e).__name__}）"); continue
        if (cells.any() and (not B or k == 0)) or (k and at.get(k) is not None and list(cells) != at[k]): differ.append(k)
        if k == 0: o["start0"] = hashlib.sha256(np.asarray(c).tobytes()).hexdigest()
        if y1 is not None: o["vel0"] = hashlib.sha256(y1.tobytes()).hexdigest(); o["y1"] = y1
        elif k == 0 and done and not B: inv.append("状態 s_000 に始めの速度 y1 が無い")
        cells_of[k] = [int(x) for x in cells]
        if k not in used or k in nan_c: continue
        if c.shape != (2*n//3,): inv.append(f"状態 s_{k:03d} の点の数が違う"); continue
        cur[k] = c
    for what, v in (("曲線", nan_c), ("y1", nan_y)):
        if v: (fail if B else inv).append(f"状態の{what}に有限でない数：歩 {v[0]} ほか {len(v)} 所"); o["cand"] = True
    if differ: inv.append(f"状態の cells が{'' if B else ' 0 でないか'}記録と違う：歩 {differ[0]} ほか {len(differ)} 所")
    if done and lost: inv.append("状態が欠けた：" + "・".join(lost[:3]) + f"（{len(lost)}）")
    if done and missing > len(lost): o["note"].append(f"読みに使わない状態の欠け {missing - len(lost)}")
    g = os.path.join(d, "gate.jsonl"); got = set()
    for l in open(g, errors="replace") if os.path.isfile(g) else ():
        try: got.add(json.loads(l)["k"])
        except (ValueError, KeyError, TypeError): pass
    end = M if done else max([r["k"] for r in recs if isinstance(r.get("k"), int)], default=0)
    late = [k for k in [1, *range(10, M + 1, 10)] if k <= end and k not in got]
    if late: o["note"].append(f"門の行の欠け {len(late)}（語に使わない）")
    if over:
        t = over[0] + f" ほか {len(over)} 所"
        if not B: (inv if done else o["note"]).append(t)
    inv += o["setting"]
    # 札。B の読みの順：頭の ten・hyou → died・有限でない数（行 2）→ 欠け・食い違い（行 1）→ 線 15（行 2）
    if B and o["tenhyou"]: o["state"], why = "INVALID", inv + fail
    elif B and fail: o["state"], why = "FAIL", fail + inv + over[:1]
    elif inv: o["state"], why = "INVALID", inv + over[:1] if B else inv
    elif B and over: o["state"], why = "FAIL", [over[0] + f" ほか {len(over)} 所（線 15 の外）"]
    elif done: o["state"], why = "OK", []
    else: o["state"], why = "NOTRUN", ["done も died も無い" if h is not None else "頭が無い"]
    o["why"] = list(dict.fromkeys(why)); o["clean"] = not (o["setting"] or o["tenhyou"])
    # 量（読めない走りでも、そろって読める物は並べる）
    if values and h is not None and o["state"] != "NOTRUN":
        ctr = h.get("center"); UU = U_B if B else (0., 0.)
        if isinstance(ctr, list) and len(ctr) == 2 and len(cur) == 16:
            C = [center_at(ctr, UU, j/40, cells_of[used[j]], n) for j in range(16)]
            a = [crest(cur[used[j]], C[j], evalz, EPS[drop]) for j in range(16)]
            if np.isfinite(a).all():
                o["a"], o["a0"] = a, a[0]
                if B: o["g"] = [centroid(cur[used[j]], C[j], evalz) for j in range(16)]
    full = [r.get("k") for r in recs] == list(range(M + 1))
    if full and len(part) == M: o["esum"] = o["epart"]
    if full:
        try: o["area"] = max(abs(r["area"]/recs[0]["area"] - 1) for r in recs)
        except (KeyError, TypeError, ZeroDivisionError): pass
    if B and cells_of:
        ks = sorted(cells_of); o["cells_end"] = cells_of[ks[-1]]; o["home"] = sum(cells_of[a] != cells_of[b] for a, b in zip(ks, ks[1:]))
    return o
def y1_diff(a, b):
    if a.shape != b.shape: return math.inf
    if a.tobytes() == b.tobytes(): return 0.
    return float(np.max(np.abs(a - b))/max(min(np.max(np.abs(a)), np.max(np.abs(b))), 1.))
def cross(runs, expect, show=True):
    """版の照らし（頭の sha256 と notes.wb980 を Y と丸ごと比べる）、始めの状態の SHA（同じ滴・格子・位置）、始めの速度の幅"""
    exp, expwb = expect
    def mark(nm, t):
        r = runs[nm]; r["setting"].append(t); r.setdefault("sha_differs", []).append(t); r["clean"] = False
        if r["state"] not in ("INVALID", "FAIL"): r["why"] = []; r["state"] = "INVALID"
        r["why"].append(t)
    groups = collections.defaultdict(list)
    for nm, r in runs.items():
        n, p, _ = msteps(nm)
        if r["sha"] is not None or r["wb"] is not None:
            off = [k for want, got in ((exp, r["sha"]), (expwb, r["wb"])) for got in [got if isinstance(got, dict) else {}] for k in sorted(set(got) | set(want)) if got.get(k) != want.get(k)]
            if off: mark(nm, f"台本の SHA が Y と違う：{'・'.join(off[:4])}（{len(off)}）")
        if r["log"]: groups[nm.split("_")[1], n, p].append(nm)
    for (drop, n, p), v in groups.items():
        seen = collections.defaultdict(list)
        for nm in v:
            for where, key in (("頭", "start"), ("s_000", "start0")):
                if runs[nm][key] is not None: seen[runs[nm][key]].append(f"{nm} の{where}")
        if len(seen) > 1:
            t = f"始めの状態の SHA が {drop}・格子 {n}・位置 {p} で違う：" + "／".join(f"{x} = {'、'.join(who)}" for x, who in sorted(seen.items(), key=lambda q: str(q[0])))
            for nm in v: mark(nm, t)
        have = [nm for nm in v if runs[nm]["y1"] is not None]; over = []
        for nm in have: runs[nm]["y1_diff"] = {}
        for i, a in enumerate(have):
            for b in have[i + 1:]:
                d = y1_diff(runs[a]["y1"], runs[b]["y1"]); runs[a]["y1_diff"][b] = d
                if not d <= Y1_WIDTH: over.append(f"{a}・{b} = {d:.3e}" if show else f"{a}・{b}")
        if over:
            t = f"始めの速度の差が格子 {n}・位置 {p} で {Y1_WIDTH:g} を超える：" + "、".join(over)
            for nm in v: mark(nm, t)
    return runs
def load_s0(d):
    """床の S0（中が重い滴の円、64 点）：頭の ten・hyou は見ない。時刻 .375 までの u_rho の最大"""
    name = os.path.basename(d.rstrip("/")); assert name in ("S0_h_48_1", "S0_h_24_1"), "S0 の走りの名でない"
    L, _, _ = read_log(d); assert L is not None, "S0 の記録が無い"
    h = next(q["head"] for q in L if "head" in q); assert h["name"] == name and h["drop"] == "h", "S0 の頭が名と合わない"
    assert not any("died" in q for q in L), "S0 が止まっている"
    recs = [q["rec"] for q in L if "rec" in q]; assert [r["k"] for r in recs] == list(range(len(recs))), "S0 の歩が順でない"
    need = math.floor(T/h["tau"]*(1 + 1e-12)); assert len(recs) > need, "S0 が時刻 .375 に届いていない"
    u = [r["u_rho"] for r in recs if r["k"]*h["tau"] <= T*(1 + 1e-12)]; assert all(math.isfinite(x) for x in u), "S0 の u_rho が有限でない"
    return name, max(u)
def load_p0(d, drop):
    """B の床の記録の P0（G7 の段 2 の走り）。時刻 .375 まで（格子 36 で歩 270）の max sqrt(2 kin_U)。W の S0 の規則も、この紙の頭の照らしも当てない"""
    name = os.path.basename(d.rstrip("/")); assert name == f"P0_{drop}_36_1", "P0 の走りの名でない"
    L, _, _ = read_log(d); assert L is not None, "P0 の記録が無い"
    h = next(q["head"] for q in L if "head" in q); assert h["name"] == name and h["drop"] == drop, "P0 の頭が名と合わない"
    recs = {q["rec"]["k"]: q["rec"] for q in L if "rec" in q}
    need = math.floor(T/h["tau"]*(1 + 1e-12)); assert all(k in recs for k in range(need + 1)), "P0 が時刻 .375 に届いていない"
    u = [recs[k]["kin_U"] for k in range(need + 1)]; assert all(isinstance(x, (int, float)) and math.isfinite(x) and x >= 0 for x in u), "P0 の kin_U が読めない"
    return name, max(math.sqrt(2*x) for x in u)
def floor(esum, s0max, eps=EPS["h"]): return (esum + 10*s0max)/(eps*math.sqrt(8*math.pi*GAM*R))     # 8189024269 の式
def floor_B(esum, p0, eps): return (esum + 10*p0)/(.80836*eps)                                       # B の表の 3.3 節の字

# ---- 読み ----
def measures(r, name, a_ans):
    """a が在る走りの量：a(0) の外れ、符号、E、当てはめ、外れ"""
    a = np.array(r["a"]); a_ans = np.asarray(a_ans); drop = name.split("_")[1]; q = dict(a=r["a"], a0_off=float(abs(r["a0"] - a_ans[0])), sign_changes=bool((a > 0).any() and (a < 0).any()))
    q["E"] = rms(a[1:] - a_ans[1:])/rms(a_ans[1:]); s, s0 = fit(a[1:], S_START[drop]), fit(a_ans[1:], S_START[drop])
    if s is None or s0 is None: q["fit"] = "収束しない"
    else: q.update(s=[s.real, s.imag], freq_off=abs(s.imag/s0.imag - 1), decay_off=abs(s.real/s0.real - 1))
    return q
def inout(q, name):
    fm, dm = LINE[name[:3]]; return dict(freq="内" if q["freq_off"] <= fm else "外", decay="内" if q["decay_off"] <= dm else "外")
def common(r, q):
    if r["area"] is not None: q["area_drift"] = r["area"]
    if r.get("sha") is not None: q.update(sha256=r["sha"], wb980=r["wb"], start_sha256=r["start"], y1_sha256=r["vel0"])
UNDIFF = lambda runs, key: [k for k, r in runs.items() if r[key]]
NOWORD = "語を付けない（P 統括へ）"
WORD = {"合格": "線の内", "未達": "FAIL（行 6）", "間": "判定不能（行 5）"}
AWASE = "この台本は合わせの語を付けない（両方の組を読んだ後に P 統括が合わせ、V 検証が照らす）"     # 8191451683 の 11
MINAI = {"発散": "表に定めが無いので見ていない"}                                                  # 8191451683 の 7
def judge_wh(runs, a_ans, s0max):
    out = {}
    for nm in WH:
        r = runs[nm]; q = dict(state=r["state"], why=r["why"], note=r["note"], rows=[])
        if r["esum"] is not None: q["F_a"] = floor(r["esum"], s0max); q["F_sum_part"] = floor(r["esum"], 0.); q["F_S0_part"] = floor(0., s0max)
        common(r, q); row2 = []
        if r["a"] is not None:
            m = measures(r, nm, a_ans); q.update(a=m["a"], a0_off=m["a0_off"])
            if not m["sign_changes"]: row2.append("a の符号が替わらない")
            if m["a0_off"] > A0_MAX: row2.append("a(0) の外れが 1e-3 を超える")
            if nm in THICK:
                q.update({k: m[k] for k in ("E", "fit", "s", "freq_off", "decay_off") if k in m})
                if "s" in m: q["line11"] = inout(m, nm)
        if r["state"] == "OK" and r["a"] is None: q.update(state="INVALID", why=["a が出ない"])
        if q["state"] == "OK":
            if row2: q["rows"].append(2); q["why"] = row2
            if q.get("fit"): q["rows"].append(5)
            if "外" in q.get("line11", {}).values() and not row2: q["rows"].append(4)
            q["label"] = "判定不能（行 2）" if row2 else "FAIL（行 4）" if 4 in q["rows"] else "判定不能（行 5）" if 5 in q["rows"] else "線の内" if nm in THICK else "記録（線は単位で）"
        else:
            q["label"] = "INVALID" if q["state"] == "INVALID" else "NOT RUN"
            if q["state"] == "INVALID": q["rows"].append(1)
        out[nm] = q
    units = {}
    for p in "123":
        four = [f"W_h_48_{p}{s}" for s in ("_60", "_120", "_240", "")]
        d = [rms(np.array(out[x]["a"][1:]) - np.array(out[y]["a"][1:])) if "a" in out[x] and "a" in out[y] else None for x, y in zip(four, four[1:])]
        have = [out[x]["F_a"] for x in four if out[x]["state"] == "OK" and "F_a" in out[x]]
        unread = [floor(runs[x]["epart"], s0max) for x in four if out[x]["state"] != "OK" and runs[x]["epart"] is not None]
        for i in (0, 1):
            need = four[i:i + 3]; u = dict(position=p, delta=[d[i], d[i + 1]], F_runs=len(have)); st = [out[x]["state"] for x in need]
            F = max(have) if have else max(unread) if unread else None; word = None
            if F is not None and d[i] is not None and d[i + 1] is not None:
                word, lo, hi = two_ends(d[i], d[i + 1], F); u.update(F=F, low=lo, high=hi, inout=word, ratio=d[i]/d[i + 1] if d[i + 1] else None)
            u["label"] = "INVALID" if "INVALID" in st else "NOT RUN" if "NOTRUN" in st else WORD[word] if word else "INVALID"
            if word and unread:
                Fx = max([F, *unread]); wx, lx, hx = two_ends(d[i], d[i + 1], Fx)
                if wx != word:
                    u.update(F_with_unread=Fx, low_with_unread=lx, high_with_unread=hx, inout_with_unread=wx)
                    if u["label"] not in ("INVALID", "NOT RUN"):
                        u["label"] = NOWORD; u["unread_floor_runs"] = [x for x in four if out[x]["state"] != "OK"]     # 8191451683 の 4
            if len(have) < 4: u["F_note"] = f"F は読める {len(have)} 本の最大（4 本でない）"
            two = [x for x in four if 2 in out[x]["rows"]]
            if two: u["row2_runs"] = two
            if u["label"].startswith("FAIL"): u["sentence"] = "格子 48 で、時間 2 次と合わない"
            units[f"10t_pos{p}_d{i + 1}d{i + 2}"] = u
    fails = [k for k, q in out.items() if q["label"].startswith("FAIL")] + [k for k, u in units.items() if u["label"].startswith("FAIL")]
    inside = all(q["label"] in ("線の内", "記録（線は単位で）") for q in out.values()) and all(u["label"] == "線の内" for u in units.values())
    setting, shad = UNDIFF(runs, "setting"), {k: runs[k]["sha_differs"] for k in out if runs[k].get("sha_differs")}
    g = dict(fails=fails, sha_differs=shad, setting_differs=setting, tenhyou_differs=UNDIFF(runs, "tenhyou"), y1_diff=[[a, b, d] for a in out for b, d in runs[a]["y1_diff"].items()],
             to_P=sorted(set(setting) | set(UNDIFF(runs, "tenhyou")) | {k for k, q in out.items() if q["state"] != "OK"}),
             row2_units={k: u["row2_runs"] for k, u in units.items() if "row2_runs" in u}, unworded_units=[k for k, u in units.items() if u["label"] == NOWORD],
             unread_floor_runs={k: u["unread_floor_runs"] for k, u in units.items() if "unread_floor_runs" in u})
    g["i"] = "未達" if fails else NOWORD if shad or setting else AWASE          # 固定の表の「読みの順」の「FAIL が 1 つでも在れば未達」が先
    g["G4"] = "未達" if fails else "判定不能"                                    # 決め 0：元の表 7ecab963 の 4.3 節
    g["kono_kumi"] = "全部 線の内" if inside else "FAIL が在る" if fails else "判定不能"
    if inside: g["sentence"] = "中が重い滴の 12 本は線の内。格子 48 で時間 2 次と合い、答えに届いた。空間の次数は、この格子の幅では読めない"; g["i_note"] = "(イ) は軽い滴の 14 本と合わせた 26 本で 1 つ"
    g["koumoku16"] = "この台本では動かさない"
    return dict(runs=out, units=units, group=g, a_answer=list(a_ans), not_checked=MINAI)
def judge_b(runs, ans, p0, w):
    """ans：滴 -> a_答。p0：滴 -> (名, max sqrt(2 kin_U)) か None。w：滴 -> W の読みの出力の runs.W_?_48_1 か None"""
    out = {}
    for nm in BN:
        r = runs[nm]; d = nm[2]; q = dict(state=r["state"], why=r["why"], note=r["note"], rows=[]); common(r, q)
        q.update(cells_end=r["cells_end"], home_count=r["home"])
        if r["a"] is not None:
            m = measures(r, nm, ans[d]); q.update(m)
            if "s" in m: q["line14"] = inout(m, nm)
            q["centroid_off"] = r["g"]
        if r["esum"] is not None:
            x = p0.get(d); q["F_B_sum_part"] = floor_B(r["esum"], 0., EPS[d])
            if x:
                q["F_B"] = floor_B(r["esum"], x[1], EPS[d]); q["F_B_P0_part"] = floor_B(0., x[1], EPS[d])
                q["F_B_note"] = f"{x[0]}（格子 36 の値で代えた）" + ("。密度が 1000 倍の走りの数で代えた" if d == "h" else "")
            else: q["F_B_note"] = "P0 の分は無い"
        v = w.get(d)
        if v and "a" in v and "a" in q:
            q["W_diff"] = dict(a_rms=rms(np.array(q["a"][1:]) - np.array(v["a"][1:])), freq=abs(q["s"][1] - v["s"][1]) if "s" in q and "s" in v else None, decay=abs(q["s"][0] - v["s"][0]) if "s" in q and "s" in v else None)
        if q["state"] == "OK" and "a" not in q: q.update(state="INVALID", why=["a が出ない"])
        st = q["state"]
        if st == "FAIL": q["rows"], q["label"] = [2], "FAIL（行 2）"
        elif st == "INVALID": q["rows"], q["label"] = [1], "INVALID"
        elif st == "NOTRUN": q["label"] = "NOT RUN"
        elif not q["sign_changes"]: q["rows"], q["label"], q["why"] = [3], "判定不能（行 3）", ["a の符号が替わらない"]
        elif "fit" in q: q["rows"], q["label"], q["why"] = [8], "判定不能（行 8）", ["当てはめが収束しない"]
        elif "外" in q["line14"].values(): q["rows"], q["label"] = [5], "FAIL（行 5）"
        else: q["rows"], q["label"] = [7], "線の内"
        out[nm] = q
    fails = [k for k, q in out.items() if q["label"].startswith("FAIL")]
    setting = UNDIFF(runs, "setting"); tenhyou = UNDIFF(runs, "tenhyou")
    g = dict(fails=fails, clean_fails=[k for k in fails if runs[k]["clean"]], sha_differs={k: runs[k]["sha_differs"] for k in out if runs[k].get("sha_differs")},
             setting_differs=setting, tenhyou_differs=tenhyou, to_P=sorted(set(setting) | set(tenhyou) | {k for k, q in out.items() if q["state"] != "OK"}))
    # died・有限でない数の FAIL は、版や設定が違っても「未達」のまま（8191451683 の 2・3・6）
    if g["clean_fails"] or any(runs[k]["cand"] for k in fails): g["G7"] = "未達"
    elif fails or setting or tenhyou: g["G7"] = NOWORD
    else: g["G7"] = AWASE
    g["kono_kumi"] = "2 本とも線の内" if all(q["label"] == "線の内" for q in out.values()) else "FAIL が在る" if fails else "判定不能"
    return dict(runs=out, group=g, a_answer={d: list(v) for d, v in ans.items()}, not_checked=MINAI)
# ---- 答えと曲線（使ってよい共有の物だけ）----
def shared(dai, crest_dir):
    sys.path[:0] = [crest_dir, dai]
    from curve import evalz
    import start145, nami980, nami_omoi980
    assert (nami980.S1.TH0, start145.R) == (TH0, R)
    ans = {}; waves = {}; th = 2*np.pi*np.arange(1024)/1024
    for d, m in (("l", start145.Mode(rL=.001, rH=1., mL=.01, mH=.01, g=GAM, Rr=R)), ("h", nami_omoi980.ModeO(sv=nami_omoi980.S0, rL=1., rH=.001, mL=.01, mH=.01, g=GAM, Rr=R))):
        w = object.__new__(nami980.Nami); w.R, w.eps, w.m = R, EPS[d], m; w.s = m.s; assert m.residual < 1e-10 and abs(m.s - S_START[d]) < 1e-5, "固有の値が表と違う"
        ans[d] = [float(np.mean(np.sqrt(R*R + 2*R*w.zeta(th, t))*np.cos(3*(th - TH0)))*2/(R*EPS[d])) for t in TJ]; waves[d] = w
    return evalz, ans, waves

def main(argv, gate_repo=None, ver_repo=None):
    p = argparse.ArgumentParser(); p.add_argument("kind", choices=("Wh", "B")); p.add_argument("root"); p.add_argument("--y", required=True); p.add_argument("--dai", required=True)
    p.add_argument("--crest", default=os.path.join(TOP, "crest/step")); p.add_argument("--dan", type=int, choices=(1, 2)); p.add_argument("--aru", type=int)
    p.add_argument("--open"); p.add_argument("--kumi"); p.add_argument("--notrun", nargs="*", default=[]); p.add_argument("--g7d2", type=int)
    for f in ("--s0", "--p0l", "--p0h", "--wl", "--wh"): p.add_argument(f)
    o = p.parse_args(argv); K = o.kind
    if K == "B" and o.dan: print("B に段は無い"); return 3
    if K == "Wh" and o.dan == 1 and o.open is not None: print("重い滴の段 1 は値を開かない（表の 5.4 節の 1）"); return 3
    try: expect = version(ver_repo or TOP, o.y, K, os.path.abspath(o.dai), o.aru)
    except SystemExit as e: print(f"{e}：値を出さない"); return 3
    except (KeyError, ValueError, OSError) as e: print(f"版の照らし：読めない（{type(e).__name__}）：値を出さない"); return 3
    if o.open is not None:
        if o.open != PAPER[K][1]: print("紙の SHA-256 が違う：値を出さない"); return 3
        if not o.kumi or not re.fullmatch(KUMI[K], o.kumi): print(f"--kumi は {KUMI[K]}：値を出さない"); return 3
        if K == "B" and not (o.g7d2 and o.g7d2 > 0): print("B は G7 の段 2 を読み終えた後にだけ開く（--g7d2 に読みの投稿番号）：値を出さない"); return 3     # 8191451683 の 8
        sys.path.append(TOP); from tools.ops.open_gate import require_open
        try: require_open(TABLE, o.kumi, **({} if gate_repo is None else dict(repo=gate_repo)))
        except SystemExit as e: print(f"許しの行の照らし：{e}"); return 3
    opened = o.open is not None
    names = BN if K == "B" else WH1 if o.dan == 1 else WH
    evalz, ans, _ = shared(os.path.abspath(o.dai), os.path.abspath(o.crest))
    runs = {n: load(os.path.join(o.root, n), n, evalz, False) for n in names}          # 先に、量を作らずに形を見る
    unfinished = [n for n, r in runs.items() if r["state"] == "NOTRUN"]
    runs = cross(runs, expect, show=False)
    cand = [n for n, r in runs.items() if r["cand"]]; held = {n: r["rare"] for n, r in runs.items() if r["rare"]}
    kouho = "「未達」の候補" if K == "B" else "「判定不能」の候補"                          # 8191451683 の 10
    if not opened: print(json.dumps({n: dict(state=r["state"], why=r["why"], note=r["note"], **({"中断の形": r["rare"]} if r["rare"] else {}), **({"candidate": kouho + "（died か有限でない数）"} if r["cand"] else {})) for n, r in runs.items()}, ensure_ascii=False, indent=1)); return 0
    if held:          # 8191212943：中断の際の珍しい形が実の走りに在れば、どの走りの値も出さず、走りの名と形の名だけを P 統括へ
        print(json.dumps({"to_P": "中断の形が在る：開かずに P 統括へ", "held": held, kouho: cand}, ensure_ascii=False, indent=1)); return 3
    wait = [n for n in unfinished if n not in o.notrun]
    if wait: print("NOT RUN の走りが --notrun に無い：値を出さない " + " ".join(wait)); return 3
    runs = cross({n: load(os.path.join(o.root, n), n, evalz, True) for n in names}, expect)
    extra = dict(paper_sha256=PAPER[K][1], table=TABLE, permit=o.kumi, y=o.y, aru=o.aru, g7d2=o.g7d2, versions=VERSIONS[K])
    if K == "Wh":
        try: s0name, s0max = load_s0(o.s0)
        except Exception as e: print(f"床の S0 が読めない：値を出さない（{type(e).__name__}: {e}）"); return 3
        res = judge_wh(runs, ans["h"], s0max); extra.update(s0=s0name, s0_u_rho_max=s0max)
    else:
        p0, w = {}, {}
        for d, pdir in (("l", o.p0l), ("h", o.p0h)):
            try: p0[d] = load_p0(pdir, d) if pdir else None
            except Exception as e: p0[d] = None; extra[f"p0_{d}_unread"] = f"{type(e).__name__}: {e}"
        for d, f in (("l", o.wl), ("h", o.wh)):
            if f: w[d] = json.load(open(f))["runs"].get(f"W_{d}_48_1")
        res = judge_b(runs, ans, p0, w)
    res.update(extra)
    print(json.dumps(res, ensure_ascii=False, indent=1)); return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
