"""#980 M4 の d（外力ありの MD_l_36_1・MD_h_36_1、1 区間 256 点）の読みの台本（a）。
  python -I yomi_md_a.py <hon> <Y の kotei980.json> <表 980_LINES_M4_d.md> <out.json>
固定の表：design/checks/980_LINES_M4_d.md（5085c57b）。欄の名：980_dai（36db5408、版 Y）。元にした台本：980_yomi_a/yomi_a_dan2.py（23147f7b）。
最初に tools/ops/open_gate.py の require_open を呼ぶ。許しが無ければ、走りのファイルは在るかも見ない。名指した 2 本のほかの置き場は開かない。
記号：歩 k = 1..720（表の n = k-1）。E+_{k-1} = 歩 k の E_step.before（最後の E+ は E_next[0]）、E-_k = E_step.after、P = work、Phi = E_step.visc、g = gamma。
  L+_{k-1} = kn.L0、L-_k = kn.L1、L+_k = 次の歩の L0（最後の歩は自分の L1）、W = -g (L+_k - L+_{k-1})。
  d = E-_k - E+_{k-1} + dsurf - P + Phi、 s = (E+_k - E-_k) + g (L+_k - L-_k)、 r = E+_k - E+_{k-1} - P - W + Phi、
  K = (before + after + g L0 + g L1 + |P| + |Phi|)(n_pts + 2 n_curve) 2^-53 + 2|work_s| + |work_e| + |g mu dA|、
  V_k = E+_0 + g (L0_1 - 2 sqrt(pi A_0)) + sum_{j<=k} max(P_j, 0)（歩 k までの正の仕事だけ）。V = V_720。
線の値（左辺 - 右辺。0 以下なら内）：1 = (E+_k - E+_{k-1}) - (P + W + K)、1a = d - K、2 = sum r - V_k/1000、3 = -V_k/100 - sum r、4 = sum max(s, 0) - V_k/1000。
両辺：d と -2 work_s - work_e - drop + g mu dA の差を、kou x tenkyoku x 2^-53（K の始めの項だけ）と比べる。並べるだけで、語に使わない。
走りの札と語（上から順）：
  NOT RUN（log が無いか空）／INVALID 行 1（頭の ten・hyou が表と違う）／FAIL 行 2（died、線に使う欄の有限でない数。欠け・壊れた行が在っても）／
  NOT RUN（done も died も無い）／INVALID 行 1（done が在って、欠けか壊れた行が在る）／ATAMA（頭のほかの設定が違う：語を付けない）／行 3・4・5／PASS（行 6 か 7。どちらかは、証 1〜3 を見て人が当てる）。
  超えた物（歩・行・ファイル）は並べるだけ。
組の語：頭の設定の違う走りが 1 本でも在れば付けない。FAIL が在れば未達、次に判定不能、残り（2 本とも PASS）は付けず「条件付き か 達成済み」と書く。2 本とも log が無い時も付けない。"""
import sys, os, re, json, math, hashlib, importlib.util

TABLE_VERSION = "5085c57baeff86bb292e09b184e67c7971ea7cf8"
TABLE_PATH = "design/checks/980_LINES_M4_d.md"
HYOU_SHA = "3a7a505a8a2c32b54e383e6740ee34682ac332b7dddfbaa9a5a5c6a7c3154017"
KOTEI_SHA = "a628b7e83f2281129076d6f7896ea3b5e3b9c985f429560c7a8fa4782e46340c"      # 版 Y（36db5408）の kotei980.json。力の数はここからしか辿れない
GROUP = "980-M4d-256"
NAMES = ("MD_l_36_1", "MD_h_36_1")
TEN, N, M, NC, R, GAMMA, MU, TAU = 256, 36, 720, 24, 0.26, 0.1, 0.01, 1 / 720
LINES = ("1", "1a", "2", "3", "4")
KN = ("L0", "L1", "work_s", "work_e", "mu", "dA", "n_pts", "n_curve", "sg")      # 線に使う欄（kn の中）
ES = ("before", "after", "visc")                                                # 同（E_step の中）
TOP = ("work", "dsurf")                                                         # 同（歩の記録の頭）
YABURE = re.compile(r'"(%s)"\s*:\s*(NaN|-?Infinity)' % "|".join(KN + ES + TOP))   # 壊れた行の中の、線に使う欄の有限でない数


def gate():
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    spec = importlib.util.spec_from_file_location("open_gate", os.path.join(root, "tools", "ops", "open_gate.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod.require_open(TABLE_VERSION, GROUP)


def sha_file(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def shurui(x):
    """ok：有限の数、inf：有限でない数、nashi：無いか、数でない"""
    if isinstance(x, bool) or not isinstance(x, (int, float)): return "nashi"
    try: return "ok" if math.isfinite(float(x)) else "inf"
    except OverflowError: return "inf"


def toru(d, *keys):
    for k in keys:
        if isinstance(d, dict): d = d.get(k)
        elif isinstance(d, list) and isinstance(k, int) and len(d) > k: d = d[k]
        else: return None
    return d


# 歩 1..M の欄。線に使う物と、使わない物（欠けは INVALID、有限でない数は並べるだけ）
SEN = [("kn", q) for q in KN] + [("E_step", q) for q in ES] + [(q,) for q in TOP]
HOKA = [("kn", "drop"), ("kn", "dual_s"), ("kn", "dual_e"), ("stop", "theta"), ("stop", "map")]
KIROKU = [("u_rho",), ("umax_L",), ("umax_H",), ("area",)]                       # 全部の記録（0..M）
ji = lambda p: ".".join(map(str, p))


def atama(head, name):
    """頭の設定で、表・数の紙と違う欄（ten・hyou のほか）"""
    drop = name.split("_")[1]; omoi, karui = 1.0, 1.0 / 1000
    onaji = dict(name=name, kind="MD", drop=drop, pos="1", kazu=None, kn=True, N=N, Nc=NC, M=M, NTH=TEN * NC, force=True, load=False)
    kazu = dict(tau=TAU, T=1.0, SGM=GAMMA, R=R, rL=karui if drop == "l" else omoi, rH=omoi if drop == "l" else karui, muL=MU, muH=MU)
    bad = [k for k, v in onaji.items() if type(head.get(k)) is not type(v) or head.get(k) != v]
    bad += [k for k, v in kazu.items() if shurui(head.get(k)) != "ok" or not math.isclose(head[k], v, rel_tol=1e-12)]
    for key, want in (("U", 0.0), ("center", 0.5)):
        v = head.get(key)
        if not (isinstance(v, list) and len(v) == 2 and all(shurui(q) == "ok" and abs(q - want) <= 1e-12 for q in v)): bad.append(key)
    if toru(head, "sha256", "kotei980.json") != KOTEI_SHA: bad.append("sha256.kotei980.json")
    return [f"頭の {k}" for k in bad]


def yomu(d, name):
    """1 本を読む。語を当てる前の材料：fuda（決まっていれば）、row、wake、naraberu、chigau、data"""
    o = dict(fuda=None, row=None, wake=[], naraberu=[], chigau=[], tomatta=None, log=True); nb = o["naraberu"]
    f = os.path.join(d, "log")
    if not os.path.isfile(f) or os.path.getsize(f) == 0:
        o.update(fuda="NOT RUN", wake=["log が無いか空"], log=False); return o
    with open(f, "rb") as h: raw = h.read().decode("utf-8", "replace").splitlines()
    rows, broken = [], []
    for i, line in enumerate(raw, 1):
        try: q = json.loads(line)
        except (ValueError, RecursionError): q = None
        if isinstance(q, dict): rows.append((i, q))
        else: broken.append((i, line))
    heads = [q["head"] for _, q in rows if isinstance(q.get("head"), dict)]
    head = heads[0] if heads else None
    if len(heads) > 1: nb.append(f"head の行が {len(heads)} つ（始めの物で照らした）")
    if head is not None:
        o["chigau"] = atama(head, name)
        t = [k for k, v in (("ten", TEN), ("hyou", HYOU_SHA)) if isinstance(head.get(k), bool) or head.get(k) != v]
        if t: o.update(fuda="INVALID", row=1, wake=[f"頭の {k} が表と違う" for k in t])
    recs = [q["rec"] for _, q in rows if isinstance(q.get("rec"), dict)]
    ends = [(i, q) for i, q in rows if q.get("done") is True]
    done = bool(ends) or any(re.match(r'\s*\{\s*"done"\s*:\s*true', s) for _, s in broken)
    # --- 止まった・有限でない数（欠けや壊れた行より先に見る）
    fail = []
    dead = [q for _, q in rows if "died" in q]
    if dead or any(re.search(r'\{\s*"died"\s*:', s) for _, s in broken):
        o["tomatta"] = dict(k=dead[0]["died"] if dead and shurui(dead[0]["died"]) == "ok" else None, why=str(dead[0].get("why"))[:300] if dead else None)
        fail.append("止まった（died）" + (f"：記録 k = {o['tomatta']['k']}" if o["tomatta"]["k"] is not None else ""))
    inf = [f"歩 {r.get('k')} の {ji(p)}" for r in recs if r.get("k") != 0 for p in SEN if shurui(toru(r, *p)) == "inf"]
    inf += ["記録 0 の area" for r in recs if r.get("k") == 0 and shurui(r.get("area")) == "inf"]
    inf += ["終わりの E_next[0]" for _, q in ends if shurui(toru(q, "E_next", 0)) == "inf"]
    for i, s in broken:
        inf += [f"壊れた行 {i} の {m.group(1)}" for m in YABURE.finditer(s)]
        if re.search(r'"E_next"\s*:\s*\[\s*(NaN|-?Infinity)', s): inf.append(f"壊れた行 {i} の E_next[0]")
        if re.search(r'"rec"\s*:\s*\{\s*"k"\s*:\s*0\s*,', s) and re.search(r'"area"\s*:\s*(NaN|-?Infinity)', s): inf.append(f"壊れた行 {i} の、記録 0 の area")
    if inf: fail.append(f"線に使う欄の有限でない数 {len(inf)} 個：" + "、".join(inf[:5]))
    for p in HOKA + KIROKU:
        ks = [r.get("k") for r in recs if shurui(toru(r, *p)) == "inf" and not (p == ("area",) and r.get("k") == 0)]
        if ks: nb.append(f"線に使わない欄の有限でない数：{ji(p)}（{len(ks)} 個、始めは k = {ks[0]}）")
    # --- 欠けと、超え
    kake = [f"壊れた行 {i}" for i, _ in broken[:5]] + ([f"壊れた行は全部で {len(broken)}"] if len(broken) > 5 else [])
    if head is None: kake.append("head が無い")
    if not any("lines" in q for _, q in rows): kake.append("lines の行が無い")
    by, junban = {}, [r.get("k") for r in recs]
    for r in recs:
        k = r.get("k")
        if shurui(k) != "ok" or k != int(k) or k < 0: kake.append("k の無い歩の記録"); continue
        if k in by:
            if json.dumps(by[k], sort_keys=True) == json.dumps(r, sort_keys=True): nb.append(f"超え：記録 {k} が 2 度（同じ中身）")
            else: kake.append(f"記録 {k} が 2 つ在り、中身が違う")
        else: by[int(k)] = r
    nai = [k for k in range(M + 1) if k not in by]
    if nai: kake.append(f"記録の欠け {len(nai)} 個（始めは {nai[0]}）")
    choka = sorted(k for k in by if k > M)
    if choka: nb.append(f"超え：歩 {M} より後の記録 {len(choka)} 個（{choka[0]}〜{choka[-1]}）")
    if not nai and junban != sorted(junban, key=lambda v: v if shurui(v) == "ok" else -1): nb.append("記録の並びが k の順でない")
    ran = {}
    for k in range(M + 1):
        if k in by:
            for p in KIROKU + (SEN + HOKA if k else []):
                if shurui(toru(by[k], *p)) == "nashi": ran.setdefault(ji(p), []).append(k)
    kake += [f"欄の欠け {p}（{len(v)} 個、始めは k = {v[0]}）" for p, v in ran.items()]
    if ends:
        if shurui(toru(ends[0][1], "E_next", 0)) == "nashi": kake.append("終わりの E_next の欠け")
        if len(ends) > 1: nb.append(f"超え：done の行が {len(ends)} つ")
        ato = sum(1 for i, _ in rows if i > ends[0][0])
        if ato: nb.append(f"超え：done の後の行が {ato} つ")
    elif done: kake.append("done の行が壊れている")
    if done:
        st = [f for k in range(M + 1) for f in ([f"s_{k:03d}.npz"] + ([f"st_{k:03d}.npz"] if k else [])) if not os.path.exists(os.path.join(d, f))]
        if st: kake.append(f"状態のファイルの欠け {len(st)} 個（始めは {st[0]}）")
        yobun = [q for q in os.listdir(d) for m in [re.fullmatch(r"st?_(\d+)\.npz", q)] if m and int(m.group(1)) > M]
        if yobun: nb.append(f"超え：歩 {M} より後の状態のファイル {len(yobun)} 個")
        try:
            with open(os.path.join(d, "deguchi.json"), encoding="utf-8") as h: dg = json.load(h)
            bad = [k for k, v in (("name", name), ("steps", M), ("log_sha256", sha_file(f)), ("gate_sha256", sha_file(os.path.join(d, "gate.jsonl")))) if toru(dg, k) != v]
            if bad: kake.append("deguchi.json の " + "・".join(bad) + " が合わない")
        except (OSError, ValueError): kake.append("deguchi.json か gate.jsonl が無いか読めない")
    sg = [k for k in range(1, M + 1) if k in by and shurui(toru(by[k], "kn", "sg")) == "ok" and not math.isclose(by[k]["kn"]["sg"], GAMMA, rel_tol=1e-12)]
    if sg: o["chigau"].append(f"記録の kn.sg（{len(sg)} 歩、始めは {sg[0]}）")
    # --- 札
    if o["fuda"] == "INVALID": nb += fail + (["done も died も無い"] if not done and not o["tomatta"] else [])
    elif fail: o.update(fuda="FAIL", row=2, wake=fail); nb += kake
    elif not done:
        paused = [q for _, q in rows if "paused" in q]
        o.update(fuda="NOT RUN", wake=[f"done も died も無い（切れた）。最後の記録は k = {max(by) if by else None}" + ("、paused の行が在る" if paused else "")]); nb += [q for q in kake if q.startswith("壊れた行")]
    elif kake: o.update(fuda="INVALID", row=1, wake=kake)
    # --- 線を組む材料（記録がそろい、頭の ten・hyou が合い、数が有限の時だけ）
    if o["row"] != 2 and head is not None and not (o["wake"] and o["wake"][0].startswith("頭の")) and ends and not nai and not ran and not any("中身が違う" in q or "k の無い" in q or "E_next" in q for q in kake):
        if by[0]["area"] <= 0: o.update(fuda="INVALID", row=1, wake=o["wake"] + ["記録 0 の area が正でない"])
        else: o["data"] = dict(by=by, E_next=float(ends[0][1]["E_next"][0]))
    return o


def hakaru(by, E_next):
    """線・量・歩ごとの列"""
    g = GAMMA; S = [by[k] for k in range(1, M + 1)]; tsugi = by.get(M + 1)
    Ep = [float(r["E_step"]["before"]) for r in S]; Lp = [float(r["kn"]["L0"]) for r in S]
    atode = tsugi is not None and shurui(toru(tsugi, "E_step", "before")) == "ok" and shurui(toru(tsugi, "kn", "L0")) == "ok"
    Ep.append(float(tsugi["E_step"]["before"]) if atode else E_next); Lp.append(float(tsugi["kn"]["L0"]) if atode else float(S[-1]["kn"]["L1"]))
    hyoumen = g * (Lp[0] - 2 * math.sqrt(math.pi * by[0]["area"]))
    Vk, sr, sp = Ep[0] + hyoumen, 0.0, 0.0
    C = {q: [] for q in ("P", "Phi", "W", "K", "d", "s", "r", "V_k", "r_wa", "s_sei_wa", "ryouhen_sa", "ryouhen_yurushi", "E_plus", "E_jibun_sa")}
    A = {q: [] for q in LINES}
    for n, r in enumerate(S):
        k, e, P = r["kn"], r["E_step"], float(r["work"]); Phi = float(e["visc"]); W = -g * (Lp[n + 1] - Lp[n])
        maru = (abs(e["before"]) + abs(e["after"]) + g * (abs(k["L0"]) + abs(k["L1"])) + abs(P) + abs(Phi)) * (k["n_pts"] + 2 * k["n_curve"]) * 2.0 ** -53
        men = g * k["mu"] * k["dA"]; K = maru + 2 * abs(k["work_s"]) + abs(k["work_e"]) + abs(men)
        d = e["after"] - Ep[n] + r["dsurf"] - P + Phi
        s = (Ep[n + 1] - e["after"]) + g * (Lp[n + 1] - k["L1"])
        z = Ep[n + 1] - Ep[n] - P - W + Phi
        Vk += max(P, 0.0); sr += z; sp += max(s, 0.0)
        for q, v in (("1", (Ep[n + 1] - Ep[n]) - (P + W + K)), ("1a", d - K), ("2", sr - Vk / 1000), ("3", -Vk / 100 - sr), ("4", sp - Vk / 1000)): A[q].append(v)
        sa = d - (-2 * k["work_s"] - k["work_e"] - k["drop"] + men) if shurui(k["drop"]) == "ok" else None
        E = r.get("E"); jibun = E - Ep[n + 1] if shurui(E) == "ok" else None
        for q, v in (("P", P), ("Phi", Phi), ("W", W), ("K", K), ("d", d), ("s", s), ("r", z), ("V_k", Vk), ("r_wa", sr), ("s_sei_wa", sp), ("ryouhen_sa", sa), ("ryouhen_yurushi", maru), ("E_plus", Ep[n + 1]), ("E_jibun_sa", jibun)): C[q].append(v)
    f = math.fsum; V = Vk
    Q = dict(V=V, V_uchiwake=dict(E_0=Ep[0], hyoumen=hyoumen, sei_no_shigoto=f(max(p, 0.0) for p in C["P"])), Phi_wa=f(C["Phi"]), E_haba=max(Ep) - min(Ep),
             fu_no_shigoto=f(max(-p, 0.0) for p in C["P"]), K_wa=f(C["K"]), s_sei_wa=sp, r_wa=sr)
    Q["hi_V"] = {q: Q[q] / V for q in ("Phi_wa", "E_haba", "fu_no_shigoto", "K_wa", "s_sei_wa", "r_wa")} if V > 0 else None
    L = {}
    for q, v in A.items():
        soto = [i + 1 for i, x in enumerate(v) if not x <= 0]; w = max(v)
        L[q] = {"pass": not soto, "worst": w, "worst_k": v.index(w) + 1, "soto_hajime": soto[0] if soto else None, "soto_kazu": len(soto)}
    soto = [i + 1 for i, (a, b) in enumerate(zip(C["ryouhen_sa"], C["ryouhen_yurushi"])) if a is None or not abs(a) <= b]
    Q["ryouhen"] = dict(au=not soto, awanai_kazu=len(soto), awanai_hajime=soto[0] if soto else None, sa_saidai=max((abs(a) for a in C["ryouhen_sa"] if a is not None), default=None))
    cells = [toru(by[k], "cells") for k in range(1, M + 1)]; zure = [k for k, c in enumerate(cells, 1) if c != [0, 0]]
    Q["cells"] = dict(zero_de_nai_kazu=len(zure), hajime=zure[0] if zure else None, owari=cells[-1])
    return L, Q, C


def hanjiru(L, Q):
    """表 3.1 節の行 3・4・5・8。どれにも当たらなければ PASS。（札, 行, 訳, 並べる物）"""
    V = Q["V"]; soto = [f"線 {q} の外：歩 {v['soto_hajime']} から {v['soto_kazu']} 歩（一番外は歩 {v['worst_k']}）" for q, v in L.items() if not v["pass"]]
    if not V > 0: return "行 8", 8, ["V が正でない"], soto
    chiisai = [t for t, q in (("散逸の和", "Phi_wa"), ("E の最大と最小の差", "E_haba"), ("負の仕事の和の大きさ", "fu_no_shigoto")) if not Q[q] >= V / 10]
    if chiisai: return "試しにならない", 3, [f"{t} < V/10" for t in chiisai], soto
    if not Q["K_wa"] <= V / 10000: return "読めない", 4, ["ΣK_n > V/10000"], soto
    if soto: return "FAIL", 5, soto, []
    return "PASS", None, ["線 1・1a・2・3・4 の全部の内。行 6（条件付き）か行 7（達成済み）かは、証 1〜3 を見て人が当てる"], []


GO = {"FAIL": "未達", "INVALID": "判定不能", "NOT RUN": "判定不能", "試しにならない": "判定不能", "読めない": "判定不能", "行 8": "判定不能", "PASS": None, "ATAMA": None}


def ippon(d, name):
    o = yomu(d, name); data = o.pop("data", None); out = dict(lines=None, ryou=None, retsu=None)
    if data:
        try: L, Q, C = hakaru(**data); json.dumps([L, Q, C], allow_nan=False)
        except (OverflowError, ValueError): L = None; o["wake"].append("有限の欄から組んだ量が有限でない（発散）")
        if L is None: o.update(fuda="FAIL", row=2) if o["fuda"] is None else None
        else:
            out.update(lines=L, ryou=Q, retsu=C); fuda, row, wake, nb = hanjiru(L, Q)
            if o["fuda"] is None: o.update(fuda=fuda, row=row, wake=wake); o["naraberu"] += nb
            else: o["naraberu"].append(f"札は {o['fuda']}。記録から組んだ線は「{fuda}」：" + "、".join(wake + nb))
            if not Q["ryouhen"]["au"]: o["naraberu"].append(f"d_n の両辺が合わない歩が {Q['ryouhen']['awanai_kazu']}（始めは歩 {Q['ryouhen']['awanai_hajime']}）。語に使わない")
    if o["chigau"]:
        o["naraberu"] += [f"設定の違い：{q}" for q in o["chigau"]]
        if o["fuda"] not in ("INVALID", "NOT RUN") and o["row"] != 2:
            if o["fuda"] == "FAIL": o["naraberu"].append("表の数で組めば FAIL（行 5）：" + "、".join(o["wake"]))
            else: o["naraberu"].append(f"表の数で組めば「{o['fuda']}」")
            o.update(fuda="ATAMA", row=None, wake=["頭の設定が表と違う：語を付けない"])
    return dict(fuda=o["fuda"], row=o["row"], word=GO[o["fuda"]], wake=o["wake"], naraberu=o["naraberu"], chigau=o["chigau"], tomatta=o["tomatta"], log=o["log"], **out)


def kumi(runs):
    ichiran = "／".join(f"{n}：{q['fuda']}" + (f"（行 {q['row']}）" if q["row"] else "") + f"：{'、'.join(q['wake'])}" for n, q in runs.items())
    go = lambda w: [n for n, q in runs.items() if q["word"] == w]
    if any(q["chigau"] for q in runs.values()):
        fail = go("未達"); return dict(word=None, note="頭の設定の違う走りが在る：組の語を付けず P 統括へ。" + (f"FAIL の走りが在る：{'、'.join(fail)}。" if fail else "") + ichiran)
    if not any(q["log"] for q in runs.values()): return dict(word=None, note="2 本とも log が無い。流し始めていなければ「流していない」と書き、語を付けない（3.2 節）。流し始めた後なら判定不能。人が当てる。" + ichiran)
    for w in ("未達", "判定不能"):
        if go(w): return dict(word=w, note=ichiran)
    return dict(word=None, note="未達・判定不能のどれにも当たらない。残りは 条件付き か 達成済み（2 本とも達成済みの時だけ）で、証 1〜3 を見て人が当てる。" + ichiran)


def main(hon, kotei_path, table_path, out):
    gate()                                        # 走りのファイルを見る前。許しが無ければ SystemExit
    kotei_sha = sha_file(kotei_path)
    if sha_file(table_path) != HYOU_SHA: raise SystemExit("渡した表が、固定の表の SHA-256 と違う：走りを読まずに止まる")
    if kotei_sha != KOTEI_SHA: raise SystemExit("渡した kotei980.json が、版 Y の SHA-256 と違う：走りを読まずに止まる")
    with open(table_path, encoding="utf-8") as h: soeru = [q[4:].rstrip("\n") for q in h if q.startswith("> - ")]
    runs = {n: ippon(os.path.join(hon, n), n) for n in NAMES}
    d = dict(hyou=f"{TABLE_VERSION}:{TABLE_PATH}", hyou_sha256=HYOU_SHA, kotei_sha256=kotei_sha, kumi=kumi(runs), soeru_ji=soeru, runs=runs)
    with open(out, "w", encoding="utf-8") as h: json.dump(d, h, ensure_ascii=False, indent=1, allow_nan=False)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5: raise SystemExit("使い方：yomi_md_a.py <hon> <Y の kotei980.json> <表 980_LINES_M4_d.md> <out.json>")
    main(*sys.argv[1:])
