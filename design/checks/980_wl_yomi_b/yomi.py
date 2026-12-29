"""#980 波 W（中が軽い滴、W1・W2 の 14 本、256 点）を読む台本 b。読みと 2 通りの所は README.md。
yomi.py ROOT --dai DIR [--crest DIR]                                   札と欠けだけ（値を出さない）
yomi.py ROOT --dai DIR --s0 S0の走りの場所 --open 紙のSHA256 [--notrun 名 …]   値と語を JSON で出す
ROOT：走りの名のフォルダが並ぶ所。DIR：流した版の design/checks/980_dai。"""
import sys, os, re, json, math, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
HYOU = "83315623e1bacb302e98a7389a23c9032ab8a17041d5d7c87a89b3b8f728d5ae"      # ec57618c の表の SHA-256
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
BAD_TOKEN = re.compile(r'"([A-Za-z_0-9]+)"\s*:\s*\[?[^"{}\]]*?(?:NaN|Infinity)')
RECORD_ONLY = ("e_L", "e_H", "sat")                 # 比の欄：有限でなくても名を並べるだけ
def nonfinite(v, path=""):
    if isinstance(v, dict):
        for k, x in v.items(): yield from nonfinite(x, f"{path}.{k}" if path else k)
    elif isinstance(v, list):
        for x in v: yield from nonfinite(x, path)
    elif isinstance(v, float) and not math.isfinite(v): yield path
def read_log(d):
    L, broken = [], []
    f = os.path.join(d, "log")
    if not os.path.isfile(f): return None, None
    for l in open(f, errors="replace"):
        try:
            q = json.loads(l); assert isinstance(q, dict); L.append(q)
        except (ValueError, AssertionError): broken.append(l)
    return L, broken
def head_diff(h, name):
    """ten・hyou のほかの頭の設定の違い（欄の名）"""
    n, p, M = msteps(name); nc = 2*n//3
    want = dict(name=name, kind="W", drop="l", pos=p, kazu=None, kn=True, U=[0., 0.], N=n, Nc=nc, M=M, r=1000., rL=.001, rH=1., muL=.01, muH=.01,
                theta=.08, NTH=TEN*nc, WT="mass", WL=.001/1.001, SGM=GAM, R=R, center=[.5 + x/n for x in SHIFT[p]], T=T, tau=T/M, force=True, load=True, CQ=.01, DEEP=0)
    def same(a, b):
        if isinstance(b, list): return isinstance(a, list) and len(a) == len(b) and all(map(same, a, b))
        if isinstance(b, float): return isinstance(a, (int, float)) and abs(a - b) <= 1e-12*max(1., abs(b))
        return a == b
    return [k for k, v in want.items() if k in h and not same(h[k], v)], [k for k in want if k not in h]
def load(d, name, evalz):
    """1 本を読む。state: OK / INVALID / NOTRUN。why は訳の並び（1 つめが札の訳）"""
    o = dict(state="NOTRUN", why=[], note=[], setting=[], a=None, a0=None, esum=None, area=None)
    L, broken = read_log(d)
    if L is None: o["why"] = ["記録が無い"]; return o
    n, p, M = msteps(name); inv = []
    h = next((q["head"] for q in L if isinstance(q.get("head"), dict)), None)
    recs = [q["rec"] for q in L if isinstance(q.get("rec"), dict)]
    if h is not None:
        t = [f"頭の {k} が違う" for k, v in (("ten", TEN), ("hyou", HYOU)) if k in h and h[k] != v]
        t += [f"頭の {k} が無い" for k in ("ten", "hyou") if k not in h]
        if t: inv += t; o["setting"] += t
    died = [q for q in L if "died" in q]
    if died: inv.append(f"止まった：歩 {died[0]['died']}、{str(died[0].get('why', ''))[:120]}")
    elif any('"died"' in l for l in broken): inv.append("止まった（壊れた行に died）")
    bad = {}
    for r in recs:
        for k in nonfinite(r):
            (o["note"] if k in RECORD_ONLY else bad.setdefault(k, [])).append(f"歩 {r.get('k')} の {k} が有限でない" if k in RECORD_ONLY else r.get("k"))
    inv += [f"有限でない数：{k}（歩 {v[0]} ほか {len(v)} 所）" for k, v in bad.items()]
    for l in broken:
        inv += [f"壊れた行に有限でない数：{k}" for k in BAD_TOKEN.findall(l)]
    if h is None:
        o.update(state="INVALID" if inv else "NOTRUN", why=inv or ["頭が無い"]); return o
    diff, miss = head_diff(h, name)
    if diff: t = "頭の設定が違う：" + "・".join(diff); inv.append(t); o["setting"].append(t)
    done = any(q.get("done") for q in L)
    if done:
        if miss: inv.append("頭の欄が無い：" + "・".join(miss))
        if broken: inv.append(f"壊れた行 {len(broken)}")
        if [r.get("k") for r in recs] != list(range(M + 1)): inv.append(f"歩の記録が 0〜{M} の順でない（{len(recs)} 行）")
        if sum("head" in q for q in L) != 1: inv.append("頭が 1 つでない")
        lines = next((q["lines"] for q in L if "lines" in q), None)
        if lines is None: inv.append("lines の行が無い")
        lack = []
        for r in recs:
            try:
                need = [r["area"], r["u_rho"]] + list(r["cells"] if r.get("k") else [])
                if r.get("k"):
                    need += [r["kn"]["dual_s"], r["kn"]["dual_e"], r["E_step"]["visc"], r["bad_w"]] + [r["stop"][x] for x in ("curve", "solve", "theta", "map")]
                assert all(isinstance(x, (int, float)) for x in need)
            except (KeyError, TypeError, AssertionError): lack.append(r.get("k")); continue
            if r.get("k"):
                if any(r["cells"]): inv.append(f"歩 {r['k']}：cells が 0 でない")
                if r["bad_w"]: inv.append(f"歩 {r['k']}：点が外")
                if lines and any(r["stop"][x] > lines.get(x, -1) for x in ("curve", "solve", "theta", "map")): inv.append(f"歩 {r['k']}：stop が線を超えた")
        if lack: inv.append(f"欄が欠けた：歩 {lack[0]} ほか {len(lack)} 所")
    # 状態（a を読む 16 個）
    cur = {}; lost = []
    for k in [M*j//15 for j in range(16)]:
        try:
            with np.load(f"{d}/s_{k:03d}.npz") as z: c, cells = np.array(z["c1"], complex), np.array(z["cells"])
            if not np.isfinite(c).all(): inv.append(f"状態 s_{k:03d} の曲線が有限でない"); continue
            if c.shape != (2*n//3,) or cells.any(): inv.append(f"状態 s_{k:03d} の点の数か cells が違う"); continue
            cur[k] = c
        except Exception as e: lost.append(f"s_{k:03d}（{type(e).__name__}）")
    if done and lost: inv.append("状態が欠けた：" + "・".join(lost[:3]) + f"（{len(lost)}）")
    others = sum(not os.path.exists(f"{d}/s_{k:03d}.npz") for k in range(M + 1))
    if done and others > len(lost): o["note"].append(f"読みに使わない状態の欠け {others - len(lost)}")
    g = os.path.join(d, "gate.jsonl"); got = set()
    for l in open(g, errors="replace") if os.path.isfile(g) else ():
        try: got.add(json.loads(l)["k"])
        except (ValueError, KeyError, TypeError): pass
    late = [k for k in [1, *range(10, M + 1, 10)] if k not in got]
    if done and late: o["note"].append(f"門の行の欠け {len(late)}（語に使わない）")
    o["why"] = list(dict.fromkeys(inv))
    o["state"] = "INVALID" if inv else "OK" if done else "NOTRUN"
    if not done and not inv: o["why"] = ["done も died も無い"]
    # 量（INVALID でも、そろって読める物は参考に出す）
    if done and len(cur) == 16:
        ctr = h.get("center")
        if isinstance(ctr, list) and len(ctr) == 2:
            o["a"] = [crest(cur[M*j//15], ctr, evalz) for j in range(16)]; o["a0"] = o["a"][0]
    if done and [r.get("k") for r in recs] == list(range(M + 1)):
        try:
            es = sum(e_n(r, h) for r in recs[1:])
            o["esum"] = es if math.isfinite(es) else None
            o["area"] = max(abs(r["area"]/recs[0]["area"] - 1) for r in recs)
        except (KeyError, TypeError, ValueError, ZeroDivisionError): pass
    return o
def load_s0(d):
    """床の S0：頭の ten・hyou は見ない。時刻 .375 までの u_rho の最大。読めなければ例外"""
    name = os.path.basename(d.rstrip("/")); assert name in ("S0_l_48_1", "S0_l_24_1"), "S0 の走りの名でない"
    L, broken = read_log(d); assert L is not None, "S0 の記録が無い"
    h = next(q["head"] for q in L if "head" in q); assert h["name"] == name and h["drop"] == "l", "S0 の頭が名と合わない"
    recs = [q["rec"] for q in L if "rec" in q]; assert [r["k"] for r in recs] == list(range(len(recs))), "S0 の歩が順でない"
    need = math.floor(T/h["tau"]*(1 + 1e-12)); assert len(recs) > need, "S0 が時刻 .375 に届いていない"
    u = [r["u_rho"] for r in recs if r["k"]*h["tau"] <= T*(1 + 1e-12)]; assert all(math.isfinite(x) for x in u), "S0 の u_rho が有限でない"
    return name, max(u)
def floor(esum, s0max): return (esum + 10*s0max)/(EPS*math.sqrt(8*math.pi*GAM*R))

# ---- 読み ----
def judge(runs, a_ans, s0max):
    """runs: 名 -> load() の形。a_ans: j = 0..15 の答え"""
    a_ans = np.asarray(a_ans, float); s_ans = fit(a_ans[1:]); out = {}
    for nm in NAMES:
        r = runs[nm]; q = dict(state=r["state"], why=r["why"], note=r["note"], rows=[])
        if r["esum"] is not None: q["F_a"] = floor(r["esum"], s0max); q["F_sum_part"] = floor(r["esum"], 0.); q["F_S0_part"] = floor(0., s0max)
        if r["area"] is not None: q["area_drift"] = r["area"]
        if r["a"] is not None:
            a = np.array(r["a"]); q["a"] = r["a"]; q["a0_off"] = float(abs(r["a0"] - a_ans[0]))
            row2 = []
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
    units = {}
    for p in "123":
        four = [f"W_l_48_{p}{s}" for s in ("_60", "_120", "_240", "")]
        d = [rms(np.array(out[x]["a"][1:]) - np.array(out[y]["a"][1:])) if "a" in out[x] and "a" in out[y] else None for x, y in zip(four, four[1:])]
        have = [out[x]["F_a"] for x in four if out[x]["state"] == "OK" and "F_a" in out[x]]
        for i in (0, 1):
            need = four[i:i + 3]; u = dict(position=p, delta=[d[i], d[i + 1]], F_runs=len(have)); st = [out[x]["state"] for x in need]
            F = max(have) if have else None
            if F is not None and d[i] is not None and d[i + 1] is not None:
                v, lo, hi = two_ends(d[i], d[i + 1], F); u.update(F=F, low=lo, high=hi, inout=v, ratio=d[i]/d[i + 1] if d[i + 1] else None)
            u["label"] = "INVALID" if "INVALID" in st else "NOT RUN" if "NOTRUN" in st else "判定不能（行 2）" if any(2 in out[x]["rows"] for x in need) else {"合格": "線の内", "未達": "FAIL（行 6）", "間": "判定不能（行 5）"}[u["inout"]]
            if len(have) < 4: u["F_note"] = f"F は読める {len(have)} 本の最大（4 本でない）"
            units[f"10t_pos{p}_d{i + 1}d{i + 2}"] = u
    fails = [k for k, q in out.items() if q["label"].startswith("FAIL")] + [k for k, u in units.items() if u["label"].startswith("FAIL")]
    setting = [k for k in NAMES if runs[k]["setting"]]
    inside = all(q["label"] in ("線の内", "記録（線は単位で）") for q in out.values()) and all(u["label"] == "線の内" for u in units.values())
    g = dict(fails=fails, setting_differs=setting, to_P=sorted(set(setting) | {k for k, q in out.items() if q["state"] != "OK"}))
    if fails: g.update(i="未達", G4="未達")
    elif setting: g.update(i="語を付けない（P 統括へ）", G4="語を付けない（P 統括へ）")
    else: g.update(i="判定不能", G4="判定不能")
    if inside: g["sentence"] = "中が軽い滴の 14 本は線の内。格子 48 で時間 2 次と合い、答えに届いた。空間の次数は、この格子の幅では読めない"
    return dict(runs=out, units=units, group=g, a_answer=a_ans.tolist(), s_answer=None if s_ans is None else [s_ans.real, s_ans.imag])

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

def main(argv):
    p = argparse.ArgumentParser(); p.add_argument("root"); p.add_argument("--dai", required=True); p.add_argument("--crest", default=os.path.join(HERE, "../../../crest/step"))
    p.add_argument("--s0"); p.add_argument("--open"); p.add_argument("--notrun", nargs="*", default=[]); o = p.parse_args(argv)
    evalz, ans, _ = shared(os.path.abspath(o.dai), os.path.abspath(o.crest))
    runs = {n: load(os.path.join(o.root, n), n, evalz) for n in NAMES}
    brief = {n: dict(state=r["state"], why=r["why"], note=r["note"]) for n, r in runs.items()}
    if o.open is None: print(json.dumps(brief, ensure_ascii=False, indent=1)); return 0
    if o.open != HYOU: print("紙の SHA-256 が違う：値を出さない"); return 3
    wait = [n for n, r in runs.items() if r["state"] == "NOTRUN" and n not in o.notrun]
    if wait: print("NOT RUN の走りが --notrun に無い：値を出さない " + " ".join(wait)); return 3
    try: s0name, s0max = load_s0(o.s0)
    except Exception as e: print(f"床の S0 が読めない：値を出さない（{type(e).__name__}: {e}）"); return 3
    res = judge(runs, ans, s0max); res.update(s0=s0name, s0_u_rho_max=s0max, paper_sha256=HYOU)
    print(json.dumps(res, ensure_ascii=False, indent=1)); return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
