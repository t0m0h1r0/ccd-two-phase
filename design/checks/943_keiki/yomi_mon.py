"""値を開く前の門の手順（線の紙 943_sen.md の版 592ea463 の 1 節と 5b の門の表）。yomi_z.py と yomi.py が、値を開く前に呼ぶ。外れは名だけを出し、値は出さない。
  yomi_mon.py --nashi 段A出力 --place 24:出力 --place 36:出力 --place 48:出力 [--place 60:出力] [--gate] [--b3 tau:出力 --ts 写し | --b3 line:出力] [--err 止まりの知らせ ...]
順（始めに当たった 1 行で決まる）：①字の照らし ②段 A の比べ（格子 24 の停止の線の知らせが在れば「読めない（停止の線）」） ③停止の線の知らせ「読めない（停止の線）」 ④ほかの外れ「開かない」（mon.py の出口 1、r・SGM の食い違い）。
B2（--gate）と B3 の照らしは、その後。外れたら、その段の値を開かない。
--err：走りの標準の誤りの出力。字 "stop line not reached"（stop.py）を探すだけ。渡さなければ、線で止まった走りは「開かない」になる。
--tameshi 設定.json：試しだけ。{格子: mon.setting の引数}。格子は 24 未満だけ。
出口 0＝通った／1＝外れ"""
import json, os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import terashi, kurabe, mon
NOTICE = "stop line not reached"; STEPS = {24: 24, 36: 54, 48: 96, 60: 150}
# ---- 計器の記録の無い状態（前の走り）から z だけを読む道
CODE = ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "theta.py", "stop.py"); SCRIPTS = ("ts.py", "tac.py")
def head_of(d):
    with open(os.path.join(d, "log")) as f: return json.loads(f.readline())["head"]
def states_check(d, w, tameshi=False):
    """状態と記録の頭だけの照らし（外れの名の一覧）：版（走りの台本は ts.py か tac.py。ほかの台本・部品は今の木と同じ）、格子の数と刻み、状態のファイルがそろう事（mon.states）。値は出さない"""
    h = head_of(d); s = h.get("sha256", {}); path = lambda f: os.path.join(terashi.STOP if f == "stop.py" else terashi.STEP, f)
    ok = {terashi.sha(os.path.join(terashi.STOP, f)) for f in SCRIPTS} | ({terashi.sha(w["ts"])} if tameshi else set())
    bad = [f"log head: version of {f}" for f in CODE if s.get(f) != terashi.sha(path(f))] + ([] if s.get("ta.py") in ok else ["log head: version of the run script (neither ts.py nor tac.py)"])
    bad += [f"log head: {k}" for k, v in (("N", w["N"]), ("Nc", w["Nc"]), ("M", w["steps"]), ("NTH", w["NTH"]), ("tau", w["tau"])) if not mon.near_eq(h.get(k), v)]
    return bad + mon.states(d, w)
def states_gate(d, tameshi=False):
    """替わりの門の差し込み口（外れの名の一覧を返す）。計器の z とのビットの照らし（紙の 7 節の①）は前の走りには当てられない。替わりは V の足しの紙が定める。定まるまでは、試しの他は通さない"""
    return [] if tameshi else ["the gate for states without the instrument is not fixed yet (V): nothing is opened"]
def states_run(places, tameshi):
    """{格子: 場所} の全部に states_check と states_gate。外れは名を出して出口 1"""
    w = settings(places, tameshi); q = [f"grid {N}: {v}" for N, d in sorted(places.items()) for v in states_check(d, w[N], tameshi is not None) + states_gate(d, tameshi is not None)]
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
    o = dict(places={}, z={}, states={}, sz=False, err=[], gate=False, nashi=None, b3=None, ts=None, tameshi=None, b3z=None, out=None, only=None); a = list(a)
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
        else: o[{"--nashi": "nashi", "--ts": "ts", "--b3-z": "b3z", "--out": "out"}[k]] = os.path.abspath(v)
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
