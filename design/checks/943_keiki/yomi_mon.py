"""値を開く前の門の手順（線の紙 943_sen.md の版 592ea463 の 1 節と 5b の門の表）。yomi_z.py と yomi.py が、値を開く前に呼ぶ。外れは名だけを出し、値は出さない。
  yomi_mon.py --nashi 段A出力 --place 24:出力 --place 36:出力 --place 48:出力 [--place 60:出力] [--gate] [--b3 tau:出力 --ts 写し | --b3 line:出力] [--err 止まりの知らせ ...]
順（始めに当たった 1 行で決まる）：①字の照らし ②段 A の比べ（格子 24 の停止の線の知らせが在れば「読めない（停止の線）」） ③停止の線の知らせ「読めない（停止の線）」 ④ほかの外れ「開かない」（mon.py の出口 1、r・SGM の食い違い）。
B2（--gate）と B3 の照らしは、その後。外れたら、その段の値を開かない。
--err：走りの標準の誤りの出力。字 "stop line not reached"（stop.py）を探すだけ。渡さなければ、線で止まった走りは「開かない」になる。
--tameshi 設定.json：試しだけ。{格子: mon.setting の引数}。格子は 24 未満だけ。
出口 0＝通った／1＝外れ"""
import json, math, os, sys, types
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import numpy as np, terashi, kurabe, mon
NOTICE = "stop line not reached"; STEPS = {24: 24, 36: 54, 48: 96, 60: 150}
# ---- 計器の記録の無い状態（前の走り）から z だけを読む道。門は足しの紙 943_sen_z.md（版 09c62dd4）の 2 節の G1〜G4
HEAD9 = ("ta.py", "stop.py", "fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "theta.py")      # 記録の頭の版。欄 ta.py は tac.py
LOADED = ("tac.py", "stop.py", "fastA.py", "fastpy.py", "r2space.py", "r3t.py", "r3o2.py", "r3r_d.py", "theta.py", "ba.py", "curve.py", "cut.py", "dsolve.py", "r2move.py", "r2step.py", "r3fast.py", "r3g.py", "ref_c.py", "t4.py")      # 走りが読み込む 19
SAME = ("r", "mmu", "theta", "CASE", "WT", "WL", "SGM", "R", "center", "shift", "T")      # 格子に依らない欄
AT_REST = ("sat", "E", "mom", "mass_L", "mass_H"); AT_MID = ("grad_L", "grad_H", "leak_K", "leak_mean")      # 状態の照らしに使う rec の欄（k ≥ 1 の s_k には curve も）
where = lambda f: os.path.join(terashi.STOP if f in ("tac.py", "stop.py") else terashi.STEP, f)
def manifest():
    o = {}
    for d in (terashi.STEP, terashi.STOP): o.update(json.loads(terashi.read(os.path.join(d, "MANIFEST.json"))))
    return o
def log_rows(d):
    with open(os.path.join(d, "log")) as f: return [json.loads(l) for l in f]
def head_of(d): return log_rows(d)[0]["head"]
def finite(v): return (len(v) > 0 and all(map(finite, v))) if isinstance(v, list) else isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
def stop_lines(w):
    """同じ版の stop.py の line を、その格子で呼んだ 4 つ（関数の字をそのまま実行する。stop.py を読み込むと走りの部品を書き替えるので読み込まない）"""
    src = terashi.read(where("stop.py")); g = dict(math=math, D=types.SimpleNamespace(TAU=w["tau"], N=w["N"]), T3=types.SimpleNamespace(a=w["R"]), CQ=w["CQ"])
    for f in ("u", "line"): exec(terashi.function(src, f), g)
    return {k: g["line"](k) for k in ("curve", "solve", "theta", "map")}
def g1(h, w):
    want = dict(N=w["N"], Nc=w["Nc"], M=w["steps"], NTH=64*w["Nc"], r=w["r"], mmu=w["mmu"], theta=w["THETA_W"], CASE=w["CASE"], WT=w["WT"], SGM=.1, R=w["R"], center=w["center"], shift=w["shift"], T=w["tend"], tau=w["tend"]/w["steps"])
    return [f"G1 log head: {k}" for k, v in want.items() if h.get(k) != v]
def g2a(h, w, tameshi):
    """記録の版：走りの時の字（sha256_used）。試しは、今の木の字（台本は試しの ts.py）"""
    m = manifest(); name = lambda f: "tac.py" if f == "ta.py" else f
    want = {f: (terashi.sha(w["ts"]) if f == "ta.py" else terashi.sha(where(f))) if tameshi else m[name(f)]["sha256_used"] for f in HEAD9}; got = h.get("sha256", {})
    return [f"G2a log head: version of {f}" for f in HEAD9 if got.get(f) != want[f]] + (["G2a log head: names of the versions"] if set(got) != set(HEAD9) else [])
def g2b():
    """今読み込む 19 のファイル：写しの字（sha256_copy）"""
    m = manifest(); return [f"G2b file: {f}" for f in LOADED if terashi.sha(where(f)) != m[f]["sha256_copy"]]
def g3(d, L, w):
    M, tau = w["steps"], w["tau"]; rec = [q["rec"] for q in L if "rec" in q]; bad = []
    if [r.get("k") for r in rec] != list(range(M + 1)): return ["G3 log: the steps of rec"]
    if L[-1].get("done") is not True: bad.append("G3 log: not done")
    if any("stopped" in q for q in L): bad.append("G3 log: a stopped line")
    for r in rec:
        bad += [f"G3 log step {r['k']}: {n} not finite" for n in (*AT_REST, *(("curve", *AT_MID) if r["k"] else ())) if not finite(r.get(n))]
    for f, names in [(f"s_{k:03d}.npz", ("c1", "y1")) for k in range(M + 1)] + [(f"st_{k:03d}.npz", ("cm", "ym", "t")) for k in range(1, M + 1)]:
        try:
            q = np.load(os.path.join(d, f)); a = {n: q[n] for n in names}
        except Exception: bad.append(f"G3 {f}: missing or cannot be read"); continue
        bad += [f"G3 {f}: {n} not finite or empty" for n, v in a.items() if v.size == 0 or not np.isfinite(v).all()]
        if "t" in a and not (a["t"].size == 1 and float(a["t"]) == (int(f[3:6]) - .5)*tau): bad.append(f"G3 {f}: time")
    return bad
def g4(L, w):
    q = [x for x in L if "lines" in x]
    if len(q) != 1: return ["G4 log: the line of the stop lines"]
    return ([] if q[0].get("CQ") == w["CQ"] else ["G4 log: CQ"]) + ([] if q[0]["lines"] == stop_lines(w) else ["G4 log: lines"])
def states_gate(places, w, tameshi=False):
    """G1〜G4（3 格子の全部。名だけを返す）。1 つでも外れたら 3 格子とも開かない。状態の照らし（照らし①の替わり）はここに入れず、yomi_z.py が格子ごとに当てる"""
    bad = g2b(); heads = {}
    for N, d in sorted(places.items()):
        try: L = log_rows(d); h = L[0]["head"]; heads[N] = h; q = g1(h, w[N]) + g2a(h, w[N], tameshi) + g3(d, L, w[N]) + g4(L, w[N])
        except Exception as e: q = [f"G3 log: cannot be read ({type(e).__name__})"]
        bad += [f"grid {N}: {v}" for v in q]
    bad += [f"G1 {k} differs between the grids" for k in SAME if len({json.dumps(h.get(k)) for h in heads.values()}) > 1] + (["G2a the versions differ between the grids"] if not tameshi and len({json.dumps(h.get("sha256"), sort_keys=True) for h in heads.values()}) > 1 else [])
    return bad
def states_run(places, tameshi):
    """{格子: 場所} の全部に門。外れは名を出して出口 1"""
    if tameshi is None and set(places) != {24, 36, 48}: raise SystemExit("yomi: --states is for the grids 24, 36, 48")
    w = settings(places, tameshi); q = states_gate(places, w, tameshi is not None)
    if q: print("開かない", *q, sep=" | "); raise SystemExit(1)
    return w
def settings(places, tameshi):
    if tameshi is None:
        if not {24, 36, 48} <= set(places) <= set(STEPS): raise SystemExit("yomi: the places must be of the grids 24, 36, 48 (and 60)")
        w = {N: mon.setting(N) for N in places}
        if any(w[N]["steps"] != STEPS[N] for N in w): raise SystemExit("yomi: the table of steps differs from the paper")
        return w
    t = {int(k): v for k, v in tameshi.items()}
    if any(N >= 24 for N in [*t, *places]) or set(t) != set(places): raise SystemExit("yomi: --tameshi is for grids below 24 only")
    return {N: mon.setting(N, **v) for N, v in t.items()}
def b3_setting(kind, base, ts, tameshi):
    if kind not in ("tau", "line") or (kind == "tau") != bool(ts): raise SystemExit("yomi: --b3 is tau:PLACE (with --ts) or line:PLACE")
    N = base["N"]
    if tameshi is not None: return {**base, **({"steps": 2*base["steps"], "tau": base["tau"]/2, "ts": ts} if kind == "tau" else {"CQ": base["CQ"]/10})}
    return mon.setting(N, steps=48, ts=ts) if kind == "tau" else mon.setting(N, CQ=.001)
def same_heads(places):
    """走りの記録の頭の r・SGM が、格子で同じか"""
    h = [json.loads(open(os.path.join(d, "log")).readline())["head"] for d in places.values()]
    return [f"log head: {k} differs between the grids" for k in ("r", "SGM") if len({json.dumps(q.get(k)) for q in h}) != 1]
def gates(nashi, places, w, errs=(), with_gate=False, b3=None):
    """(語 or None, 外れの名, ⑧ の当たり {鍵: {量: 歩}})。places：{格子: 場所}。b3：(場所, 設定) or None。鍵は格子か "b3" """
    off = {}
    q = [f"terashi: {n}" for n, _, bad in terashi.all_pairs() if bad]
    if q: return "開かない", q, off
    stopped = [os.path.basename(e) for e in errs if NOTICE in open(e, errors="replace").read()]; base = min(places)
    q = kurabe.compare(nashi, places[base], w[base])[2]
    if q: return ("読めない（停止の線）" if stopped else "開かない"), [f"stage A: {v}" for v in q], off
    if stopped: return "読めない（停止の線）", [f"stop notice in {v}" for v in stopped], off
    q = []
    for N, d in sorted(places.items()):
        bad, off[N] = mon.look(d, w[N]); q += [f"grid {N}: {v}" for v in bad]
    q += [] if q else same_heads(places)
    if q: return "開かない", q, off
    if with_gate:
        q = [f"B2 grid {N}: {v}" for N, d in sorted(places.items()) for v in mon.look(d, w[N], True, True)[0]]
        if q: return "開かない（B2）", q, off
    if b3:
        bad, off["b3"] = mon.look(b3[0], b3[1], True, with_gate)
        if bad: return "開かない（B3）", [f"B3: {v}" for v in bad], off
    return None, [], off
def args(a, more=()):
    """共通の字を読む。知らない字・余った字は止まる"""
    o = dict(places={}, z={}, states={}, sz=False, err=[], gate=False, nashi=None, b3=None, ts=None, tameshi=None, b3z=None, out=None, only=None, site=None); a = list(a)
    while a:
        k = a.pop(0)
        if k == "--gate": o["gate"] = True; continue
        if k == "--sz-only" and k in more: o["sz"] = True; continue
        if k not in ("--nashi", "--place", "--err", "--b3", "--ts", "--tameshi", "--states", *more) or not a: raise SystemExit("unknown word " + k)
        v = a.pop(0)
        if k in ("--place", "--z", "--states"):
            n, d = v.split(":", 1); q = o[{"--place": "places", "--z": "z", "--states": "states"}[k]]
            if int(n) in q: raise SystemExit(f"yomi: {k} {n} twice")
            q[int(n)] = os.path.abspath(d)
        elif k == "--err": o["err"].append(v)
        elif k == "--b3": kind, d = v.split(":", 1); o["b3"] = (kind, os.path.abspath(d))
        elif k == "--tameshi": o["tameshi"] = json.load(open(v))
        elif k == "--only": o["only"] = v
        else: o[{"--nashi": "nashi", "--ts": "ts", "--b3-z": "b3z", "--out": "out", "--site": "site"}[k]] = os.path.abspath(v)
    if o["states"]:
        if o["nashi"] or o["places"] or o["b3"] or o["gate"] or o["err"]: raise SystemExit("yomi: --states is a way of its own (no --nashi, --place, --b3, --gate, --err)")
    elif not o["nashi"] or not o["places"]: raise SystemExit("yomi: --nashi and --place (or --states) are required")
    return o
def run(o):
    """門を呼ぶ。外れは名を出して出口 1"""
    w = settings(o["places"], o["tameshi"]); b3 = (o["b3"][1], b3_setting(o["b3"][0], w[min(w)], o["ts"], o["tameshi"])) if o["b3"] else None
    word, names, off = gates(o["nashi"], o["places"], w, o["err"], o["gate"], b3)
    if word: print(word, *names, sep=" | "); raise SystemExit(1)
    return w, b3, off
if __name__ == "__main__": run(args(sys.argv[1:])); print("ok")
