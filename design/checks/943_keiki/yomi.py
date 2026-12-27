"""#943 の読み（線の紙 943_sen.md の版 592ea463 の 2〜5b・7 節 (ロ)）。数はその紙から写し、引数にしない。始めに yomi_mon.py の門を通り、外れなら名だけを出して止まる。
  yomi.py --sz-only --out 読み.json --states 24:場所 --states 36:場所 --states 48:場所 --z 24:… --z 36:… --z 48:…（計器の記録の無い状態。S_z の行だけ）
  yomi.py --out 読み.json --nashi 段A出力 --place 24:出力 --place 36:出力 --place 48:出力 [--place 60:出力] --z 24:z_24.jsonl --z 36:… --z 48:… [--z 60:…] [--gate] [--b3 tau:出力 --ts 写し | --b3 line:出力] [--b3-z z_b3.jsonl] [--err 知らせ ...]
出力（JSON）：rows（行・格子・場）、power（4b）、marks（4d）、sums（和の行）、b3（4e）、grid60（4c）、next（5b の値の表）、trial（4f）。端末には値を出さない。"""
import json, math, os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import yomi_mon
# --- 紙の数（2 節・4b・4c・参考の目安）
UR = 2.0**-53; F1 = 4*UR; TIMES = 20; WIDTH = {"ω′": .5, "ε": .5, "ε_K": .5, "S_z": 2.5}; PRED = {"ω′": -2, "ε": -2, "ε_K": -2, "S_z": -3.5}; WIDTH60 = {**WIDTH, "S_z": 3.5}; B3Q = .5
GUIDE = {24: 5.7e-13, 36: 1.3e-12, 48: 2.3e-12, 60: 3.5e-12}
line01 = lambda N: .1/N**4
THETA_ROWS = ("ωΘ", "ω′", "ε", "ε_K", "j"); K_ROWS = ("ωΘ", "ω′", "ε")
ITER, ROUND, OVER, IN = "読めない（反復）", "読めない（評価の丸め）", ".1h⁴ を超えた", ".1h⁴ の内"
# --- 語（4a〜4e・5b）
def size_word(S, F, N, hit8=False, no_ld=False, no_K=False):
    if hit8: return ITER
    if no_ld: return ROUND
    if no_K: return "値が無い"
    if S > line01(N): return OVER
    if F is not None and S <= TIMES*F: return "丸めの大きさ（.1h⁴ の内）"
    return IN
def slope(S1, S2, N1, N2): return math.log(S1/S2)/math.log(N2/N1)
def blocked(hit8, no_K, no_ld, rounded):
    """4b の 1〜4。当たらなければ None"""
    return ITER if hit8 else "値が無い" if no_K else ROUND if no_ld else "読めない（丸めの大きさ）" if rounded else None
def power_word(row, s1, s2):
    below = [s < PRED[row] - WIDTH[row] for s in (s1, s2)]
    return "予測と両立しない" if all(below) else "判別不能" if any(below) else "この 3 格子と両立する"
def word60(row, s24, s36, s48):
    """4c：s24＝24→36、s36＝36→48、s48＝48→60"""
    new = PRED[row] - WIDTH60[row]; old = PRED[row] - WIDTH[row]; below = [s36 < new, s48 < new]
    if all(below): return "予測と両立しない"
    if any(below): return "判別不能のまま"
    under = [n for n, s in (("24→36", s24), ("36→48", s36), ("48→60", s48)) if s < old]
    if not under: return "4 格子（24・36・48・60）と両立する"
    return f"36・48・60 と両立する（24→36 は{'線の下' if s24 < old else '下でない'}。始めの幅で下の対：{'・'.join(under)}）"
def b3_word(q): return "増える" if q >= B3Q else "減る" if q <= -B3Q else "動かない"
def sum_word(terms, N):
    """和の行。terms：[(値 or None, 理由 or None)]。理由は "反復"・"評価の丸め" """
    others = sum(v for v, r in terms if r is None)
    if others > line01(N): return OVER
    why = [r for r in ("反復", "評価の丸め") if any(t == r for _, t in terms)]
    return f"読めない（{'・'.join(why)}）" if why else IN
def note_double(total, N): return f"（倍精度の和は .1h⁴ を{'超える' if total > line01(N) else '超えない'}。信じる値ではない）"
NEXT = {("超", "超"): "決め 1a で「S_z を R に足す」を選ぶと、超えた格子で足した和が目安を超える。1a の前の材料。定理の仮定の C ではない。ω′・ε・ε_K はこの判断に入れない",
        ("内", "超"): "1a の材料にしない。ω′・ε・ε_K が大きい事として、その調べの票。S_z の内は下の行と同じ範囲の限り",
        ("内", "内"): "「基の問題・格子 24・36・48・この置き方では、3 項の和は .1h⁴ の内」と測った範囲で言う（ω′・ε が丸めの大きさなら添える）。冪と細かい格子は言わない",
        ("内", "読めない"): "S_z の内は同じ範囲の限りで言う。3 項の和は言わない",
        ("読めない", "超"): "評価の台本の直し。S_z の内・超えたは言わない。T3 の超は 1a の材料にせず、ω′・ε・ε_K の調べの票。倍精度の和が超える添え書きの時は、評価の直しが先",
        ("読めない", "読めない"): "評価の台本の直し。S_z の内・超えたは言わず、3 項の和も言わない。倍精度の和が超える添え書きの時は、評価の直しが先"}
NEXT_SZ = {"超": "決め 1b の (乙)（S_z を R に足す）を選ぶと、超えた格子で足した分だけで目安を超える。1b の前の材料。(甲) なら S_z の比だけでは R の内外を言わず、作り直した場で R を測る。「仮定に当たらない」とは書かない",
           "内": "「基の問題・格子 24・36・48・この置き方の前の走り（事後の読み）で、S_z は .1h⁴ の内」とその範囲で言う。(乙) でも R の今の分との和の内外は言わない。(甲) なら S_z の比だけでは R の内外を言わず、作り直した場で R を測る",
           "読めない": "内とも超えたとも言わない。1b の材料にしない。原因が状態の照らしなら環境・組み立ての照らし、評価なら台本を直すか B1 で読む。倍精度の添え書きが超える時は、評価の直しを先にする"}
def class3(words): return "超" if OVER in words else "読めない" if any(w.startswith("読めない") for w in words) else "内"
def next_word(z_words, t3_words, hit8):
    key = (class3(z_words), class3(t3_words)); return dict(S_z=key[0], T3=key[1], next=NEXT[key] + ("。台本の直しの票（当たった格子の ω′・ε の大きさは出ないまま）" if hit8 else ""))
# --- 量（3 節と 2 節の F）
def zsum(z0, mid, end, tau):
    b = [m + e for m, e in zip(mid, end)]; b[0] += z0; return math.sqrt(sum(v*v for v in b)/tau) + sum(b)
def zrows(q, M):
    """z_*.jsonl の行 → ({(k, which): 行} or None, 外れた照らしの名)。終わりの行が無い（比べた後に落ちた）・状態の数が違えば、行は None"""
    if not q or q[-1].get("done") is not True: return None, ["途中で落ちた"]
    r = {(v["k"], v["which"]): v for v in q[1:-1]}; keys = [(0, "0")] + [(k, w) for k in range(1, M + 1) for w in ("mid", "end")]
    return (r if len(q) == len(keys) + 2 and set(r) == set(keys) else None), list(q[-1].get("failed", ["failed の欄が無い"]))
def zsum_of(r, key, M, tau): return zsum(r[0, "0"][key], [r[k, "mid"][key] for k in range(1, M + 1)], [r[k, "end"][key] for k in range(1, M + 1)], tau)
def z_of(g):
    """(long double の S_z, F) か (None, None)。g["z"] は z_*.jsonl の行。倍精度の z が計器の値とビットで違えば使わない"""
    M = g["M"]
    if not g.get("z"): return None, None
    r, failed = zrows(g["z"], M)
    if r is None or failed: return None, None
    L = g["keiki"]
    if r[0, "0"]["z_double"] != L[0]["z_0"][0] or any(r[k, "mid"]["z_double"] != L[k - 1]["z_mid"][0] or r[k, "end"]["z_double"] != L[k - 1]["z_end"][0] for k in range(1, M + 1)): return None, None
    return zsum_of(r, "z_ld", M, g["tau"]), zsum_of(r, "F_y", M, g["tau"])
def quantities(g):
    """g：dict(N, M, tau, keiki=[歩 1〜M の行], area=[歩 0〜M], off=⑧, z=行 or None, gate=[歩 1〜M の行] or None) → {(行, 場): dict(S, F, S_prime)}, ΣK"""
    L, M, N, tau = g["keiki"], g["M"], g["N"], g["tau"]; assert len(L) == M and len(g["area"]) == M + 1; A = [dict(L=a, H=1 - a) for a in g["area"][1:]]
    K = [{p: len(q["theta_curve"][p]) for p in "LH"} for q in L]; sumK = sum(sum(k.values()) for k in K); tot = lambda f: sum(f(q, p) for q in L for p in "LH")
    Fpt = sum(math.sqrt(a[p])*F1 for a in A for p in "LH"); Fsm = sum(math.sqrt(q["len"][p])*F1 for q in L for p in "LH"); FptK = sum(K[i][p]*math.sqrt(A[i][p])*F1 for i in range(M) for p in "LH"); FsmK = sum(K[i][p]*math.sqrt(q["len"][p])*F1 for i, q in enumerate(L) for p in "LH")
    o = {}; put = lambda row, field, S, F=None: o.__setitem__((row, field), dict(S=S, F=F, S_prime=(S*2*M/sumK if sumK else None) if row in ("ω′", "ε") else S))
    for f in ("run", "hat"):
        for row in ("half", "full"): put(row, f, tot(lambda q, p: q[row][f][p][0]), Fpt)
        put("gamma", f, tot(lambda q, p: q["gamma"][f][p][0]), Fsm)
        put("ϖ_s", f, sum(q["varpi"][f][0] for q in L)); put("ϖ_t", f, sum(q["varpi"][f][1] for q in L))
    for row, col, F in (("ωΘ", "theta_pts", FptK), ("ω′", "theta_curve", FsmK), ("ε", "eps", FsmK)): put(row, "-", tot(lambda q, p: sum(v[0] for v in q[col][p])), F)
    for row, col in (("ε_K", "eps_last"), ("j", "j_stop")): put(row, "-", tot(lambda q, p: q[col][p][0]), Fsm)
    put("α", "-", sum(abs(a - g["area"][0]) for a in g["area"][1:]))
    Sz, Fz = z_of(g); put("S_z", "-", Sz, Fz); o["S_z", "-"]["S_double"] = zsum(L[0]["z_0"][0], [q["z_mid"][0] for q in L], [q["z_end"][0] for q in L], tau)
    if g.get("gate"):
        G = g["gate"]; assert [q["k"] for q in G] == list(range(1, M + 1))
        for f, s in (("run", ""), ("hat", "_a")):
            put("η", f, math.sqrt(sum((2*q["eta" + s])**2 for q in G)/tau)); put("m", f, sum(2*q["m" + s] for q in G)); put("q′", f, sum(q["qend" + s] for q in G)); put("κ", f, (1 + tau*N**1.5)*sum(q["kappa" + s][0] + q["kappa" + s][1] for q in G))
    return o, sumK
def row_word(Q, sumK, g, row, field):
    v = Q[row, field]; th = row in THETA_ROWS and bool(g["off"]); no_ld = row == "S_z" and v["S"] is None
    w = size_word(v["S"], v["F"], g["N"], th, no_ld, row in K_ROWS and sumK == 0)
    return w + (note_double(v["S_double"], g["N"]) if no_ld else "")
def sums(Q, g):
    N, hit, z = g["N"], bool(g["off"]), Q["S_z", "-"]
    def term(row, f="-"):
        if row in THETA_ROWS and hit: return (Q[row, f]["S"], "反復")
        if row == "S_z" and z["S"] is None: return (None, "評価の丸め")
        return (Q[row, f]["S"], None)
    P1 = lambda f: [term("half", f), term("full", f), term("ωΘ"), term("gamma", f), term("j"), term("α"), term("ϖ_s", f), term("ϖ_t", f)]
    forms = {f"P1({f})": P1(f) for f in ("run", "hat")}
    if g.get("gate"):
        R = {f: P1(f) + [term(r, f) for r in ("η", "m", "q′", "κ")] for f in ("run", "hat")}
        forms.update({f"R⁻({f})": R[f] for f in R}); forms["R⁻(run)+S_z"] = R["run"] + [term("S_z")]
        forms.update({f"R⁻({f})+ω′+ε": R[f] + [term("ω′"), term("ε")] for f in R}); forms.update({f"R⁻({f})+S_z+ω′+ε": R[f] + [term("S_z"), term("ω′"), term("ε")] for f in R})
    forms["T3"] = [term(r) for r in ("ω′", "ε", "ε_K", "S_z")]
    out = {}
    for name, t in forms.items():
        full = None if any(v is None for v, _ in t) else sum(v for v, _ in t); w = sum_word(t, N); o = dict(S=full, word=w)
        if name == "T3":
            o["ratio"] = None if full is None else full/line01(N)
            if "評価の丸め" in w: o["word"] = w + note_double(sum(v for v, r in t if r is None) + z["S_double"], N)
            o["guide"] = "読めない" if hit else "目安の内" if Q["ω′", "-"]["S"] + Q["ε", "-"]["S"] <= GUIDE.get(N, float("nan")) else "目安を超えた" if N in GUIDE else None
        out[name] = o
    return out
def marks(g):
    o = {}
    for p in "LH":
        it = [q["it"][p] for q in g["keiki"]]; q = {}
        for n, cols in (("one", ("one_pts", "one_curve")), ("offset", ("offset",))):
            k = sum(any(not v[0] for c in cols for v in i[c]) for i in it); q[n] = f"届かない歩が在る（{k}）" if k else "全部届いた"
        nr = [i["near"] for i in it if i["near"]["calls"]]
        q["near"] = dict(missed=sum(v["missed"] for v in nr), last_max=max((v["last_max"] for v in nr), default=None), steps_over_1e_13=sum(v["last_max"] > yomi_mon.mon.NEAR for v in nr))
        o[p] = q
    return o
def rounded(v): return v["S"] is not None and v["F"] is not None and v["S"] <= TIMES*v["F"]
def power(grids, three):
    """three の 3 格子の (始めの理由, 傾き 2 つ)"""
    out = {}
    for row in PRED:
        V = [grids[N]["Q"][row, "-"] for N in three]; w = blocked(row in THETA_ROWS and any(grids[N]["off"] for N in three), row in K_ROWS and any(grids[N]["sumK"] == 0 for N in three), row == "S_z" and any(v["S"] is None for v in V), any(rounded(v) for v in V))
        out[row] = (w, None, None) if w else (None, slope(V[0]["S_prime"], V[1]["S_prime"], *three[:2]), slope(V[1]["S_prime"], V[2]["S_prime"], *three[1:]))
    return out
def b3_rows(base, alt):
    out = []
    for (row, f), v in base["Q"].items():
        u = alt["Q"].get((row, f))
        if u is None: continue
        o = dict(row=row, field=f, base=v["S_prime"], changed=u["S_prime"])
        if v["F"] is not None or row == "S_z":      # F の在る行だけに語（S_z は long double が無ければ F も無い）
            th = row in THETA_ROWS and bool(base["off"] or alt["off"]); no_ld = row == "S_z" and (v["S"] is None or u["S"] is None); no_K = row in K_ROWS and (base["sumK"] == 0 or alt["sumK"] == 0)
            w = blocked(th, False, no_ld, False) or ("値が無い" if no_K else "読めない（丸めの大きさ）" if rounded(v) or rounded(u) else None)
            q = None if w else math.log2(u["S_prime"]/v["S_prime"]); o.update(q=q, word=w or b3_word(q))
        out.append(o)
    return out
def trial(g):
    """4f：C のフロベニウスの比の、歩での最大だけ。E は作りから 0 で、何も測らない"""
    o = {s: max(q["trial"][s]["C"][0] for q in g["keiki"]) for s in ("mid", "end")}
    if g.get("gate"):
        o.update({k: max(q[k]["C"][0] for q in g["gate"]) for k in ("trial_eta", "trial_eta_a", "trial_qend", "trial_qend_a")}); o["gate_note"] = "門の trial は、向きが丸めで決まる 1 本の標本。語なし"
        o["zeros_cut_at_0"] = sum(q[k] == 0 for q in g["gate"] for k in ("eta", "eta_a", "qend", "qend_a", "q", "q_a")) + sum(v == 0 for q in g["gate"] for k in ("kappa", "kappa_a") for v in q[k])
    return o
def read(grids, b3=None):
    """grids：{N: g}。b3：g or None（基は格子 24＝一番小さい格子）"""
    for g in [*grids.values(), *([b3] if b3 else [])]: g["Q"], g["sumK"] = quantities(g)
    o = dict(rows=[], power=[], marks={}, sums={}, b3=None, grid60=[], next=None, trial={})
    for N, g in sorted(grids.items()):
        for (row, f), v in g["Q"].items():
            o["rows"].append(dict(row=row, field=f, N=N, M=g["M"], sumK=g["sumK"], S=v["S"], S_prime=v["S_prime"], F=v["F"], line20F=None if v["F"] is None else TIMES*v["F"], line01h4=line01(N), size_word=row_word(g["Q"], g["sumK"], g, row, f), **({"S_double": v["S_double"]} if "S_double" in v else {})))
        o["marks"][N] = marks(g); o["sums"][N] = sums(g["Q"], g); o["trial"][N] = trial(g)
    if {24, 36, 48} <= set(grids):
        first = power(grids, (24, 36, 48))
        for row, (w, s1, s2) in first.items():
            word = w or power_word(row, s1, s2); note = None
            if row == "S_z" and word == "この 3 格子と両立する": note = "幅 2.5 の弱い試し"
            if row == "S_z" and word == "予測と両立しない": note = "模型の限りと両立しない（証明した上界の棄却ではない）"
            o["power"].append(dict(row=row, p=PRED[row], w=WIDTH[row], s_24_36=s1, s_36_48=s2, power_word=word, note=note))
            if 60 in grids and word == "判別不能":
                w6, t1, t2 = power(grids, (36, 48, 60))[row]
                o["grid60"].append(dict(row=row, s_36_48=t1, s_48_60=t2, word=w6 or word60(row, s1, s2, t2)))
        three = (24, 36, 48); o["next"] = next_word([next(r["size_word"] for r in o["rows"] if r["row"] == "S_z" and r["N"] == N).split("（倍精度")[0] for N in three], [o["sums"][N]["T3"]["word"].split("（倍精度")[0] for N in three], any(grids[N]["off"] for N in three))
    if b3: o["b3"] = b3_rows(grids[min(grids)], b3)
    return o
# --- S_z の行だけ（計器の記録の無い状態から）
def read_sz(grids):
    """grids：{N: dict(M, tau, z=z_*.jsonl の行)} → S_z の行、冪の語、次の判断（足しの紙の 1・2・5 節）"""
    o = dict(note="事後の読み。計器の z とのビットの一致は確かめられない（照らし①の替わりは状態の照らし）", rows=[], power=[], next=None); V = {}
    for N, g in sorted(grids.items()):
        r, failed = zrows(g["z"], g["M"]); have = lambda key: r is not None and all(key in v for v in r.values()); S = F = Sd = None
        if have("z_double"): Sd = zsum_of(r, "z_double", g["M"], g["tau"])      # 照らしが外れても、倍精度の和は捨てない
        if not failed and have("z_ld"): S, F = zsum_of(r, "z_ld", g["M"], g["tau"]), zsum_of(r, "F_y", g["M"], g["tau"])
        state = [f.split(": ", 1)[1] for f in failed if f.startswith("state check: ")] + [f for f in failed if f == "途中で落ちた"]
        note = f"（状態の照らしの外れ：{'・'.join(state)}。z の丸めを見た物ではない）" if state else ""
        w = size_word(S, F, N, no_ld=S is None)
        if S is None: w += note + (note_double(Sd, N) if Sd is not None else "")
        V[N] = dict(S=S, F=F, note=note)
        o["rows"].append(dict(row="S_z", N=N, M=g["M"], S=S, S_double=Sd, F=F, line20F=None if F is None else TIMES*F, line01h4=line01(N), size_word=w, failed=failed))
    if set(V) >= {24, 36, 48}:
        three = [V[N] for N in (24, 36, 48)]; w = blocked(False, False, any(v["S"] is None for v in three), any(rounded(v) for v in three)); s1 = s2 = None
        if not w: s1, s2 = slope(three[0]["S"], three[1]["S"], 24, 36), slope(three[1]["S"], three[2]["S"], 36, 48); w = power_word("S_z", s1, s2)
        note = "幅 2.5 の弱い試し" if w == "この 3 格子と両立する" else "模型の限りと両立しない（証明した上界の棄却ではない）" if w == "予測と両立しない" else "".join(dict.fromkeys(v["note"] for v in three)) or None
        o["power"].append(dict(row="S_z", p=PRED["S_z"], w=WIDTH["S_z"], s_24_36=s1, s_36_48=s2, power_word=w, note=note))
        words = [q["size_word"].split("（倍精度")[0] for q in o["rows"] if q["N"] in (24, 36, 48)]; key = class3(words)
        o["next"] = dict(S_z=key, next=NEXT_SZ[key] + ("（丸めの大きさの格子が在る）" if key == "内" and any(q.startswith("丸め") for q in words) else ""))
    return o
# --- 読み込み（門を通った後だけ）
def load(d, w, off, z=None, gate=False):
    rows = lambda p: [json.loads(l) for l in open(p)]
    L = rows(os.path.join(d, "log")); area = [L[1]["rec"]["area"]] + [q["rec"]["area"] for q in L[3:-1]]; G = None
    if gate: G = sorted((q for f in sorted(os.listdir(d)) if f.startswith("gate") and f.endswith(".jsonl") for q in rows(os.path.join(d, f))), key=lambda q: q["k"])
    return dict(N=w["N"], M=w["steps"], tau=w["tau"], keiki=rows(os.path.join(d, "keiki.jsonl"))[1:], area=area, off=off, z=rows(z) if z and os.path.exists(z) else None, gate=G)
def main(a):
    o = yomi_mon.args(a, ("--z", "--b3-z", "--out", "--sz-only"))
    if not o["out"] or os.path.exists(o["out"]): raise SystemExit("yomi: --out must name a new file")
    if o["sz"] != bool(o["states"]): raise SystemExit("yomi: --sz-only goes with --states, and only with it")
    if o["sz"]:
        if set(o["z"]) != set(o["states"]) or o["b3z"]: raise SystemExit("yomi: one --z for each --states")
        w = yomi_mon.states_run(o["states"], o["tameshi"])
        g = {N: dict(M=w[N]["steps"], tau=w[N]["tau"], z=[json.loads(l) for l in open(o["z"][N])]) for N in o["states"]}
        if any(q["z"][0]["head"]["N"] != N or q["z"][0]["head"]["M"] != q["M"] or q["z"][0]["head"]["instrument"] is not False for N, q in g.items()): raise SystemExit("yomi: a z file is not of its grid or not of the way of the states")
        r = read_sz(g)
        with open(o["out"], "x") as f: json.dump(r, f, indent=1, ensure_ascii=False)
        print("written"); return
    if set(o["z"]) - set(o["places"]) or (o["b3z"] and not o["b3"]): raise SystemExit("yomi: a z file without its place")
    w, b3, off = yomi_mon.run(o)
    grids = {N: load(d, w[N], off[N], o["z"].get(N), o["gate"]) for N, d in o["places"].items()}
    r = read(grids, load(b3[0], b3[1], off["b3"], o["b3z"], o["gate"]) if b3 else None)
    with open(o["out"], "x") as f: json.dump(r, f, indent=1, ensure_ascii=False)
    print("written")
if __name__ == "__main__": main(sys.argv[1:])
