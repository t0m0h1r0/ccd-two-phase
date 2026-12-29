"""#980 G7（256 点）の読みの台本 a・b の突き合わせ。場所と、作った記録が「壊れているか」の判じ（どちらの台本の字も使わない）。
場所は環境変数で替える：G7_A・G7_B（2 本の台本の置き場。既定はとなりの 980_g7_yomi_a・980_g7_yomi_b）、G7_REPO（crest/step の木を持つ git の場所）、G7_OUT（出力。空の置き場。要る）。
流す順（1 スレッド、台帳を通す）：1_atsumeru.py → 2_b.py → 3_a.py → 4_kuraberu.py。どれも引数は無い。本物の記録と本物の門は使わない。"""
import json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); e = os.environ.get
A, B, REPO = e("G7_A", HERE + "/../980_g7_yomi_a"), e("G7_B", HERE + "/../980_g7_yomi_b"), e("G7_REPO", os.path.abspath(HERE + "/../../..")); OUT = e("G7_OUT") or sys.exit("G7_OUT が要る")
KOTEI = "75b50249b7e13a89f4f613fb66127b79b756295645f6b77525c81019739d2007"; HYOU = "8c738eb8383bac42355b060465c7cc7af584dbc279668c63300b2e60e5d52bc7"; NZ = "nise_"
def katachi(f, name):
    """走り 1 本の記録と状態の形：外れの一覧（[] = 無傷。流す版 1ac5b366 の run980.py が書き得る形で、設定が表のとおり）。頭の鍵：設定＝ten・hyou・ほかの設定が表と違う、方式＝表に数の無い theta・WT・CQ・DEEP が流す版と違う、NaN＝読めた行の線の欄に有限でない数、壊れ＝それ以外"""
    import numpy as np
    k, d, n, _ = name.split("_"); n = int(n); M = {24: 320, 36: 720}[n]; o = []; su = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool); m = k.endswith("m")
    if not os.path.exists(f + "/log"): return o
    L = open(f + "/log").read().split("\n"); L = L[:-1] if L[-1] == "" else L; R = []; h = li = end = died = None; ima = "head"
    for i, l in enumerate(L):
        try: q = json.loads(l)
        except ValueError: o.append("壊れ：読めない行"); continue
        if "head" in q: (o.append("壊れ：頭が 2 度") if h or R else None); h = q["head"]
        elif "lines" in q: li = q["lines"]
        elif "rec" in q: R.append(q["rec"])
        elif "done" in q: end = q
        elif "died" in q: died = q
        elif not ("paused" in q or "resumed" in q): o.append("壊れ：知らない行")
    if h is None or li is None: o.append("壊れ：頭か lines が無い"); h = h or {}
    mu = {("l", False): (.01, .01), ("l", True): (1e-4, .01), ("h", False): (.01, .01), ("h", True): (1., .01)}[d, m]; rL = 1e-3 if d == "l" else 1e3
    for p, v in dict(theta=.08, WT="mass", CQ=.01, DEEP=0, WL=rL/(rL + 1), ten=256, hyou=HYOU, name=NZ + name, kind=k, drop=d, pos="1", kazu=None, kn=True, U=[1.2, .6], N=n, Nc=2*n//3, M=M, r=1/rL, rL=rL, rH=1, muL=mu[0], muH=mu[1], NTH=256*(2*n//3), SGM=.1, R=.26, center=[.5, .5], T=1, tau=1/M, force=False, load=False).items():
        if p not in h or h[p] is None and v is not None: o.append("壊れ：頭の欄が無い")
        elif not (all(abs(a - b) < 1e-9 for a, b in zip(h[p], v)) if isinstance(v, list) else type(h[p]) is type(v) and h[p] == v if isinstance(v, (str, bool, type(None))) else su(h[p]) and abs(h[p] - v) <= 1e-9*abs(v)): o.append(("方式：" if p in ("theta", "WT", "CQ", "DEEP") else "設定：") + ("ten・hyou" if p in ("ten", "hyou") else p))
    if [a.get("k") for a in R] != list(range(len(R))) or not end and not died and h and not R: o.append("壊れ：歩の行が続かない")
    if end and len(R) != M + 1: o.append("壊れ：done が在るのに歩が足りない")
    if end and died: o.append("壊れ：done と died")
    hoka = []
    def miru(v, na, sen=True):
        if not su(v): o.append(f"壊れ：欄 {na} が無い")
        elif not math.isfinite(v): o.append("NaN：線の欄" if sen else "壊れ：記録だけの欄が有限でない")
    for a in R:
        for p in ("surf_U", "dumax_L", "dumax_H"): miru(a.get(p), p)
        if a.get("k"):
            q, s = a.get("kn") or {}, a.get("stop") or {}; miru(a.get("dsurf"), "dsurf"); miru(a.get("bad_w"), "bad_w"); miru((a.get("E_step") or {}).get("visc"), "visc"); [miru(q.get(p), p) for p in ("before_U", "after_U", "work_s_U", "work_e_U", "sg", "mu", "dA", "n_pts", "n_curve")]; [miru(q.get(p), p, False) for p in ("L0", "L1", "dual_s", "dual_e")]; [miru(s.get(p), p) for p in ("curve", "solve", "theta", "map")]
            c = a.get("cells"); isinstance(c, list) and len(c) == 2 and all(type(v) is int for v in c) or o.append("壊れ：cells")
    for p in ("curve", "solve", "theta", "map"): miru((li or {}).get(p), "lines")
    if end: x = end.get("E_next"); miru(x[1] if isinstance(x, list) and len(x) > 1 else None, "E_next"); isinstance(x, list) and x and not math.isfinite(x[0]) and o.append("壊れ：記録だけの欄が有限でない")
    if end and not died:                                                    # 終わった走りの状態
        c = {a.get("k"): a.get("cells") for a in R}; nashi = object()
        for i in range(M + 1):
            z = STATE(f"{f}/s_{i:03d}.npz")
            if z is None: o.append("壊れ：状態が無いか読めない")
            elif not z[0]: o.append("壊れ：状態に有限でない数")
            elif i and z[1] != c.get(i): o.append("壊れ：状態の cells が記録と違う")
            elif z[2] != 2*n//3: o.append("壊れ：状態の長さ")
    return sorted(set(o))
_s = {}
def STATE(f):
    import numpy as np
    try: q = os.stat(f)
    except OSError: return None
    q = (q.st_ino, q.st_size, q.st_mtime_ns)
    if q not in _s:
        try: a = np.load(f); _s[q] = (all(bool(np.isfinite(a[p]).all()) for p in ("c1", "y1", "cells")), [int(v) for v in a["cells"]], len(a["c1"]))
        except Exception: _s[q] = None
    return _s[q]
