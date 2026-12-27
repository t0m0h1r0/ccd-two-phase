"""値を開く前の照らし（段 A と B1・B2 の前に通す）：出力が最後の歩までそろい、全部の数が有限で、停止の線と反復の印がそろうか。値は出さず、外れの名だけを出す。
期待する歩の数・刻み・線は設定から決める（格子ごとの歩の数は crest/step/envgate.py の表）。出力からは読まない。
記録の頭の shift・center・CASE・WT・mmu は基の値を求める。状態の ym・y1 の長さは計器の記録の ndof と合わせる（--nashi では見られない。kurabe.py が形を比べる）。
門の行の ratio・W_kappa は、その歩の終わりの曲線 c1 から計算し直して合わせる（別の歩の行を落とす。曲線の形が同じ 2 つの歩は分けられない）。
  mon.py --N 24 [--steps 48] [--CQ .001] [--ts 台本] [--nashi] [--gate] 場所
     旗は場所の前に書く。場所はちょうど 1 つ（後ろに何か在れば止まる）
     --steps：B3-τ。--CQ：B3-線。--nashi：計器なしの出力。--gate：門の gate*.jsonl も見る
出口 0＝全部よい／1＝外れ（値を開かない）／3＝そろっているが、紙の ⑧ で「読めない」量が在る（その名と歩を出す）
⑧：one・offset が 1 度でも届かない歩、または near の最後の変化が NEAR を超える歩が在れば、Θ の中の量 THETA を「読めない」とする。near が 1e-15 に届かない事だけでは「読めない」としない。"""
import glob, json, math, os, re, sys
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hitotsu; hitotsu.fix(); import numpy as np, terashi
sys.path.append(terashi.STEP); from curve import evalz
NEAR = 1e-13      # 案（紙の ⑧。固定するのは V 検証）
THETA = ("theta_pts", "theta_curve", "eps", "eps_last", "j_stop"); LIMITS = dict(one=[40, 1e-15], offset=[20, 1e-13], near=[8, 1e-15])
COLUMNS = {"k", "t", "half", "full", "gamma", *THETA, "it", "trial", "z_mid", "z_end", "varpi", "len", "secs", "ndof"}
GATE = {"k", "grad", "grad_y0", "q", "m", "eta", "kappa", "s", "st", "area", "gap", "gapmax", "omega", "qend", "W_kappa", "ratio", "q_a", "m_a", "eta_a", "kappa_a", "qend_a", "trial_eta", "trial_eta_a", "trial_qend", "trial_qend_a"}
def table():
    """格子 → 歩の数（crest/step/envgate.py の STEPS の字から）"""
    q = re.findall(r"^STEPS = (\{[0-9:, ]+\})", terashi.read(os.path.join(terashi.STEP, "envgate.py")), re.M)
    if len(q) != 1: raise RuntimeError("mon: the table of steps is not found")
    return {int(a): int(b) for a, b in (p.split(":") for p in q[0].strip("{}").split(","))}
def setting(N, steps=None, tend=.075, R=.26, Nc=None, NTH=None, r=100., CQ=.01, ts=None, shift=0., center=(.5473, .5119), CASE="tgs", WT="mass", mmu=1., THETA_W=.08):
    Nc = Nc or 2*N//3; steps = steps or table()[N]; return dict(N=N, steps=steps, tau=tend/steps, tend=tend, R=R, Nc=Nc, NTH=NTH or 64*Nc, r=r, CQ=CQ, ts=ts or os.path.join(terashi.STOP, "ts.py"), shift=shift, center=[c + shift/N for c in center], CASE=CASE, WT=WT, mmu=mmu, THETA_W=THETA_W)
def lines(w): u = w["CQ"]*w["tau"]/w["N"]**4; return dict(curve=min(1e-13*w["R"], u), solve=u, theta=u/(2*math.sqrt(2*math.pi*w["R"])), map=min(8.9e-16, u))
near_eq = lambda a, b: isinstance(a, (int, float)) and abs(a - b) <= 1e-12*abs(b)
def holes(d, at=""):
    """有限の数でない葉の名（None・NaN・無限大・字・空の列や表）"""
    if isinstance(d, (dict, list)): q = d.items() if isinstance(d, dict) else enumerate(d); return [p for k, v in q for p in holes(v, f"{at}.{k}")] if len(d) else [at + " (empty)"]
    return [] if isinstance(d, bool) or (isinstance(d, (int, float)) and math.isfinite(d)) else [at]
def rows(p):
    """json の行の一覧。読めない行は None"""
    o = []
    for l in open(p):
        try: o.append(json.loads(l))
        except ValueError: o.append(None)
    return o
def states(d, w):
    M = w["steps"]; want = {**{f"s_{k:03d}.npz": ("c1", "y1") for k in range(M + 1)}, **{f"st_{k:03d}.npz": ("cm", "t", "ym") for k in range(1, M + 1)}}; have = {os.path.basename(p) for p in glob.glob(os.path.join(d, "*.npz"))}; bad = [f"{f}: missing" for f in sorted(want.keys() - have)] + [f"{f}: not expected" for f in sorted(have - want.keys())]
    for f in sorted(want.keys() & have):
        try: q = dict(np.load(os.path.join(d, f)))
        except Exception: bad.append(f + ": cannot be read"); continue
        if tuple(sorted(q)) != want[f]: bad.append(f + ": names of the arrays"); continue
        bad += [f"{f}: {k} not finite or empty" for k, v in q.items() if v.size == 0 or not np.isfinite(v).all()]
        if f[:2] == "s_": bad += [f"{f}: shapes"] if q["c1"].shape != (w["Nc"],) or q["y1"].ndim != 1 else []
        else: bad += ([f"{f}: shapes"] if q["cm"].shape != (w["Nc"],) or q["ym"].ndim != 1 else []) + ([] if near_eq(float(q["t"]), (int(f[3:6]) - .5)*w["tau"]) else [f"{f}: time"])
    return bad
def runlog(d, w):
    """(走りの記録の外れ, 歩 → 相 → Θ の max|e| の列)"""
    M, p = w["steps"], os.path.join(d, "log")
    if not os.path.exists(p): return ["log: missing"], {}
    L = rows(p); bad = []; th = {}; ln = lines(w)
    if len(L) != M + 4: return [f"log: {len(L)} lines, {M + 4} expected"], {}
    if None in L: return ["log: a line cannot be read"], {}
    if [next(iter(q), "") for q in L] != ["head", "rec", "lines"] + ["rec"]*M + ["done"]: return ["log: order of the lines"], {}
    h = L[0]["head"]; bare = {"head": {k: v for k, v in h.items() if k not in ("CASE", "WT", "sha256")}}      # 字の 3 つは下で値を照らす
    bad += [f"log line {i + 1}: {q} not finite" for i, l in enumerate([bare, *L[1:]]) for q in holes(l)]; bad += [f"log head: {k}" for k in ("CASE", "WT") if h.get(k) != w[k]] + [f"log head: {k}" for k in ("shift", "mmu") if not near_eq(h.get(k), w[k])] + ([] if isinstance(h.get("center"), list) and len(h["center"]) == 2 and all(map(near_eq, h["center"], w["center"])) else ["log head: center"]); rec = [L[1]["rec"]] + [q["rec"] for q in L[3:-1]]
    bad += [f"log head: {k}" for k, v in (("N", w["N"]), ("Nc", w["Nc"]), ("M", M), ("NTH", w["NTH"]), ("R", w["R"]), ("r", w["r"]), ("T", w["tend"]), ("tau", w["tau"])) if not near_eq(h.get(k), v)]
    files = {**{f: os.path.join(terashi.STEP, f) for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "theta.py")}, "stop.py": os.path.join(terashi.STOP, "stop.py"), "ta.py": w["ts"]}; bad += [f"log head: version of {f}" for f, q in files.items() if h.get("sha256", {}).get(f) != terashi.sha(q)]
    if [q.get("k") for q in rec] != list(range(M + 1)): bad.append("log: step numbers")
    if not near_eq(L[2].get("CQ"), w["CQ"]) or any(not near_eq(L[2]["lines"].get(k), v) for k, v in ln.items()): bad.append("log: stop lines")
    if L[-1]["done"] is not True: bad.append("log: not finished")
    for q in rec[1:]:
        s = q.get("stop", {}); bad += [f"log step {q.get('k')}: stop line {k} not reached" for k, v in ln.items() if not (isinstance(s.get(k), (int, float)) and s[k] <= max(v*(1 + 1e-12), 8.9e-16 if k == "map" else 0.))]
        if q.get("bad_w") != 0: bad.append(f"log step {q.get('k')}: bad_w")
        t = q.get("theta"); th[q.get("k")] = t if isinstance(t, dict) and set(t) == {"L", "H"} and all(t.values()) else None
        if th[q.get("k")] is None: bad.append(f"log step {q.get('k')}: theta")
    return bad, th
def pairs(d, n=None): return isinstance(d, list) and (len(d) == 2 if n is None else len(d) == n and all(pairs(q) for q in d))
def lengths(d, k, q, n):
    """状態の ym・y1 の長さが、走りの空間の自由度の数（計器の ndof）と合うか。ndof は [中の空間, 終わりの空間]、ndof_0 は始めの空間"""
    want = [(f"st_{k:03d}.npz", "ym", 0), (f"s_{k:03d}.npz", "y1", 1)]; nd = q["ndof"]
    if not (isinstance(nd, list) and len(nd) == 2): return [n + ": shape of the columns"]
    want = [(f, a, nd[i]) for f, a, i in want] + ([("s_000.npz", "y1", q["ndof_0"])] if k == 1 else []); bad = []
    for f, a, m in want:
        try: size = np.load(os.path.join(d, f))[a].shape
        except Exception: continue      # 無い・読めないは states が言う
        if size != (m,): bad.append(f"{f}: {a} length differs from the record of the instrument")
    return bad
def instrument(d, w, th):
    """(計器の記録の外れ, 量 → 読めない歩)"""
    M, p = w["steps"], os.path.join(d, "keiki.jsonl")
    if not os.path.exists(p): return ["keiki.jsonl: missing"], {}
    L = rows(p); bad = []; off = {}
    if len(L) != M + 1: return [f"keiki.jsonl: {len(L)} lines, {M + 1} expected"], {}
    if None in L or "head" not in L[0]: return ["keiki.jsonl: a line cannot be read"], {}
    h = L[0]["head"]; bad += [f"keiki head: {k}" for k, v in (("N", w["N"]), ("Nc", w["Nc"]), ("NTH", w["NTH"]), ("tau", w["tau"]), ("CQ", w["CQ"])) if not near_eq(h.get(k), v)] + ([] if h.get("DEEP") == 0 and h.get("limits") == LIMITS else ["keiki head: limits"])
    bad += [f"keiki head: version of {f}" for f in ("keiki.py", "utsushi.py", "hat.py", "terashi.py") if h.get("sha256", {}).get(f) != terashi.sha(os.path.join(terashi.HERE, f))]
    for k, q in enumerate(L[1:], 1):
        n = f"keiki step {k}"
        if q.get("k") != k or not near_eq(q.get("t"), k*w["tau"]): bad.append(n + ": number or time")
        if set(q) != COLUMNS | ({"z_0", "ndof_0"} if k == 1 else set()): bad.append(n + ": columns"); continue
        bad += lengths(d, k, q, n)
        t = th.get(k)
        if t is None: bad.append(n + ": no Theta record of the run to compare with"); continue
        try:
            good = all(set(q[c]) == {"run", "hat"} and all(set(v) == {"L", "H"} and all(pairs(x) for x in v.values()) for v in q[c].values()) for c in ("half", "full", "gamma")) and all(pairs(q[c]) for c in ("z_mid", "z_end") + (("z_0",) if k == 1 else ())) and all(pairs(q["varpi"][f]) for f in ("run", "hat")) and all(pairs(q["trial"][a][b]) for a in ("mid", "end") for b in "EC"); hole = []
            for p_ in "LH":
                K = len(t[p_]) - 1; i = q["it"][p_]; good = good and all(pairs(q[c][p_], K) for c in ("theta_pts", "theta_curve", "eps")) and all(pairs(q[c][p_]) for c in ("eps_last", "j_stop")) and [len(i[c]) for c in ("one_pts", "one_curve", "offset")] == [K, K, K + 1]
                if q["j_stop"][p_][1] != t[p_][-1]: bad.append(f"{n}: j_stop {p_} is not the last gap of the run")
                marks = [("one", v) for c in ("one_pts", "one_curve") for v in i[c]] + [("offset", v) for v in i["offset"]]; nr = i["near"]
                if any(not (len(v) == 3 and v[0] is bool(v[2] < LIMITS[c][1]) and 1 <= v[1] <= LIMITS[c][0]) for c, v in marks): bad.append(f"{n}: marks {p_} contradict their own numbers")
                if nr["calls"] < sum(v[1] for v in i["one_curve"]): bad.append(f"{n}: near {p_} was called less often than the iterations need")
                if nr["calls"] and not (isinstance(nr["last_max"], float) and math.isfinite(nr["last_max"]) and 1 <= nr["it_max"] <= LIMITS["near"][0] and 0 <= nr["missed"] <= nr["calls"]): bad.append(f"{n}: near {p_} not finite or out of range")
                if K == 0 and nr["calls"] == 0: hole += [f".it.{p_}.near.{c}" for c in ("it_max", "missed", "last_max")]; hole += [f".{c}.{p_} (empty)" for c in ("theta_pts", "theta_curve", "eps")] + [f".it.{p_}.{c} (empty)" for c in ("one_pts", "one_curve")]
                if not all(v[0] for _, v in marks) or (nr["calls"] and not nr["last_max"] <= NEAR): [off.setdefault(c, set()).add(k) for c in THETA]
            if not good: bad.append(n + ": shape of the columns")
        except (KeyError, TypeError, IndexError): bad.append(n + ": shape of the columns"); hole = []
        bad += [f"{n}: {v} not finite" for v in holes(q) if v not in hole]
    return bad, {c: sorted(v) for c, v in off.items()}
def of_its_curve(d, w, q):
    """門の行の ratio・W_kappa が、その行の歩の終わりの曲線の物か。式は ts_gate.py の one の終わりと同じ"""
    k = q.get("k")
    if not (isinstance(k, int) and 1 <= k <= w["steps"]): return []      # 歩の外れは gate: steps が言う
    try: c1 = np.load(os.path.join(d, f"s_{k:03d}.npz"))["c1"]
    except Exception: return []      # 無い・読めないは states が言う
    s = np.arange(0, w["Nc"], 1/64); a, b = evalz(c1, s, 1), evalz(c1, s, 2); rr = np.abs(a)*w["N"]; W_ = float(w["THETA_W"]*np.abs((np.conj(a)*b).imag/np.abs(a)**3).max()); r = q.get("ratio")
    good = isinstance(r, list) and len(r) == 2 and near_eq(r[0], float(rr.min())) and near_eq(r[1], float(rr.max())) and near_eq(q.get("W_kappa"), W_)
    return [] if good else [f"gate step {k}: ratio or W_kappa is not that of the curve of this step"]
def gate(d, w):
    """門の gate*.jsonl（歩を分けて流した物も）：歩 1〜M が 1 度ずつ、欄がそろい、有限"""
    L = [q for p in sorted(glob.glob(os.path.join(d, "gate*.jsonl"))) for q in rows(p)]
    if None in L: return ["gate: a line cannot be read"]
    bad = [] if sorted(q.get("k", -1) for q in L) == list(range(1, w["steps"] + 1)) else ["gate: steps"]
    for q in L: bad += ([f"gate step {q.get('k')}: columns"] if set(q) != GATE else []) + [f"gate step {q.get('k')}: {v} not finite" for v in holes(q)] + of_its_curve(d, w, q)
    return bad
def look(d, w, keiki=True, with_gate=False):
    """(外れの一覧, ⑧ で読めない量 → 歩)"""
    bad = states(d, w); b, th = runlog(d, w); bad += b; off = {}
    if keiki: b, off = instrument(d, w, th); bad += b
    elif os.path.exists(os.path.join(d, "keiki.jsonl")): bad.append("keiki.jsonl: present in a run without the instrument")
    return bad + (gate(d, w) if with_gate else []), off
code = lambda bad, off: 1 if bad else 3 if off else 0
def options(a):
    """命令の行 → (設定, 残りの引数, 旗)"""
    k = {}; f = set(); a = list(a)
    while a and a[0].startswith("--"):
        if a[0] in ("--nashi", "--gate"): f.add(a.pop(0)[2:])
        elif a[0] in ("--N", "--steps", "--CQ", "--ts") and len(a) > 1: n = a.pop(0)[2:]; v = a.pop(0); k[n] = v if n == "ts" else float(v) if n == "CQ" else int(v)
        else: raise SystemExit("unknown option " + a[0])
    if "N" not in k: raise SystemExit("--N is required")
    return setting(**k), a, f
if __name__ == "__main__":
    w, rest, f = options(sys.argv[1:])
    if len(rest) != 1: raise SystemExit(f"mon: exactly one place is expected, after all the options; {len(rest)} words are left")
    bad, off = look(rest[0], w, "nashi" not in f, "gate" in f); print("NG" if bad else "UNREADABLE" if off else "ok", f"{w['steps']} steps expected", *bad, *[f"unreadable: {c}, steps {v}" for c, v in off.items()], sep=" | "); sys.exit(code(bad, off))
