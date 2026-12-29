"""#980 M4 の d（外力ありの MD_l_36_1・MD_h_36_1、1 区間 256 点）の読みの台本（a）。
  python -I yomi_md_a.py <hon> <Y の kotei980.json> <表 980_LINES_M4_d.md> <out.json>
固定の表：design/checks/980_LINES_M4_d.md（5085c57b）。欄の名：980_dai（36db5408、版 Y）。元にした台本：980_yomi_a/yomi_a_dan2.py（23147f7b）。
最初に tools/ops/open_gate.py の require_open を呼ぶ。許しが無ければ、走りのファイルは在るかも見ない。名指した 2 本のほかの置き場は開かない。
記号：歩 k = 1..720（表の n = k-1）。E+_{k-1} = 歩 k の E_step.before（最後の E+ は E_next[0]）、E-_k = E_step.after、P = work、Phi = E_step.visc、g = gamma。
  L+_{k-1} = kn.L0、L-_k = kn.L1、L+_k = 次の歩の L0（最後の歩は自分の L1）、W = -g (L+_k - L+_{k-1})。
  d = E-_k - E+_{k-1} + g (L-_k - L+_{k-1}) - P + Phi（dsurf は食い違いの照らしだけに使う）、 s = (E+_k - E-_k) + g (L+_k - L-_k)、 r = E+_k - E+_{k-1} - P - W + Phi、
  K = (before + after + g L0 + g L1 + |P| + |Phi|)(n_pts + 2 n_curve) 2^-53 + 2|work_s| + |work_e| + |g mu dA|、
  V_k = E+_0 + g (L0_1 - 2 sqrt(pi A_0)) + sum_{j<=k} max(P_j, 0)（歩 k までの正の仕事だけ）。V = V_720。
線の値（左辺 - 右辺。0 以下なら内）：1 = (E+_k - E+_{k-1}) - (P + W + K)、1a = d - K、2 = sum r - V_k/1000、3 = -V_k/100 - sum r、4 = sum max(s, 0) - V_k/1000。
両辺：d と -2 work_s - work_e - drop + g mu dA の差を、kou x tenkyoku x 2^-53（K の始めの項だけ）と比べる。並べるだけで、語に使わない。
走りの札と語（上から順。表 3.1 節と P 統括 8172514032）：
  NOT RUN（log が無いか空）／INVALID 行 1（頭の ten・hyou が表と違うか無い）／FAIL 行 2（died、線に使う欄・stop の 4 つ・area の有限でない数。欠け・壊れた行が在っても）／
  NOT RUN（done も died も無い）／INVALID 行 1（done が在って、欠け・壊れ・余りの行・食い違い・記録だけの欄の有限でない数が在る）／ATAMA（頭のほかの設定が違う：語を付けない）／行 3・4・5／PASS（行 6 か 7。どちらかは、証 1〜3 を見て人が当てる）。
  先の札に決まっても、読めた線の外れは並べる。
組の語：正しい設定の走りに FAIL が在れば未達。無くて、設定の違う走りが在れば付けない（P 統括へ）。次に判定不能。残り（2 本とも PASS）は付けず「条件付き か 達成済み」と書く。2 本とも log のファイルが無い時も付けない。"""
import sys, os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import re, json, math, hashlib, importlib.util
from fractions import Fraction as Fr
import numpy as np

TABLE_VERSION = "5085c57baeff86bb292e09b184e67c7971ea7cf8"
TABLE_PATH = "design/checks/980_LINES_M4_d.md"
HYOU_SHA = "3a7a505a8a2c32b54e383e6740ee34682ac332b7dddfbaa9a5a5c6a7c3154017"
KOTEI_SHA = "a628b7e83f2281129076d6f7896ea3b5e3b9c985f429560c7a8fa4782e46340c"      # 版 Y（36db5408）の kotei980.json。力の数はここからしか辿れない
GROUP = "980-M4d-256"
NAMES = ("MD_l_36_1", "MD_h_36_1")
TEN, N, M, NC, R, GAMMA, MU, TAU = 256, 36, 720, 24, 0.26, 0.1, 0.01, 1 / 720
LINES = ("1", "1a", "2", "3", "4")
HABA_DSURF, HABA_AREA = 1e-12, 1e-9      # dsurf と γ(L1 − L0) の差（γ(|L0| + |L1|) に対する比）、記録の area と状態の曲線の面積の差（相対。元の台本と同じ数）
KN = ("L0", "L1", "work_s", "work_e", "mu", "dA", "n_pts", "n_curve", "sg")      # 線に使う欄（kn の中）
ES = ("before", "after", "visc")                                                # 同（E_step の中）
TOP = ("work", "dsurf")                                                         # 同（歩の記録の頭）
YABURE = re.compile(r'"(%s)"\s*:\s*(NaN|-?Infinity)' % "|".join(KN + ES + TOP + ("curve", "solve", "theta", "map", "area")))   # 壊れた行の中の、線に使う欄の有限でない数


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


# 歩 1..M の欄。SEN：線に使う欄と、止めの線に届いたかの 4 つと、歩の後の area（有限でなければ FAIL）。HOKA・KIROKU：記録だけの欄（done の時、有限でなければ INVALID）
SEN = [("kn", q) for q in KN] + [("E_step", q) for q in ES] + [(q,) for q in TOP]
TOME = [("stop", q) for q in ("curve", "solve", "theta", "map")]
HOKA = [("kn", "drop"), ("kn", "dual_s"), ("kn", "dual_e")]
KIROKU = [("u_rho",), ("umax_L",), ("umax_H",), ("E",), ("kin_U",)]              # 全部の記録（0..M）
AREA = ("area",)
SHITTE = {"head", "lines", "rec", "done", "died", "paused", "resumed"}           # 走りの台本が書く行の名
ji = lambda p: ".".join(map(str, p))


def atama(head, name):
    """（表・数の紙と違う欄, 無い欄）。ten・hyou のほか"""
    drop = name.split("_")[1]; omoi, karui = 1.0, 1.0 / 1000
    onaji = dict(name=name, kind="MD", drop=drop, pos="1", kazu=None, kn=True, N=N, Nc=NC, M=M, NTH=TEN * NC, force=True, load=False)
    kazu = dict(tau=TAU, T=1.0, SGM=GAMMA, R=R, rL=karui if drop == "l" else omoi, rH=omoi if drop == "l" else karui, muL=MU, muH=MU)
    nai = [k for k in [*onaji, *kazu, "U", "center"] if k not in head or head[k] is None and k != "kazu"]
    bad = [k for k, v in onaji.items() if k not in nai and (type(head[k]) is not type(v) or head[k] != v)]
    bad += [k for k, v in kazu.items() if k not in nai and (shurui(head[k]) != "ok" or not math.isclose(head[k], v, rel_tol=1e-12))]
    for key, want in (("U", 0.0), ("center", 0.5)):
        v = head.get(key)
        if key not in nai and not (isinstance(v, list) and len(v) == 2 and all(shurui(q) == "ok" and abs(q - want) <= 1e-12 for q in v)): bad.append(key)
    sha = toru(head, "sha256", "kotei980.json")
    if sha is None: nai.append("sha256.kotei980.json")
    elif sha != KOTEI_SHA: bad.append("sha256.kotei980.json")
    if head.get("start_sha256") is None: nai.append("start_sha256")
    return [f"頭の {k}" for k in bad], [f"頭の {k} が無い" for k in nai]


def basis():
    """CCD の再構成の 5 次の基底 F[p][a]（区間 [0,1]、a は節点 -2..3）。元の台本 yomi_a_dan2.py の写し"""
    val = {0: Fr(8, 15), 1: Fr(2, 9), -1: Fr(2, 9), 2: Fr(1, 90), -2: Fr(1, 90)}
    d1 = {1: Fr(2, 5), -1: Fr(-2, 5), 2: Fr(1, 20), -2: Fr(-1, 20)}
    d2 = {0: Fr(-9, 10), 1: Fr(4, 15), -1: Fr(4, 15), 2: Fr(11, 60), -2: Fr(11, 60)}
    rows = []
    for node in (0, 1):
        for r, st in enumerate((val, d1, d2)):
            h = [Fr(math.perm(p, r)) * (Fr(node) ** (p - r)) if p >= r else Fr(0) for p in range(6)]
            rows.append(h + [st.get(i - node, Fr(0)) for i in range(-2, 4)])
    for c in range(6):
        piv = next(i for i in range(c, 6) if rows[i][c])
        rows[c], rows[piv] = rows[piv], rows[c]
        rows[c] = [v / rows[c][c] for v in rows[c]]
        for i in range(6):
            if i != c and rows[i][c]: rows[i] = [a - rows[i][c] * b for a, b in zip(rows[i], rows[c])]
    return [row[6:] for row in rows]


def menseki_hyou():
    """節点 NC の曲線 c の面積 = sum W Im(conj(z) z')/2 の表（区間ごとに 8 点）"""
    F = np.array([[float(v) for v in row] for row in basis()]); g, w = np.polynomial.legendre.leggauss(8); x = (g + 1) / 2
    j = np.repeat(np.arange(NC), 8); X = np.tile(x, NC); P, Q = np.zeros((8 * NC, NC)), np.zeros((8 * NC, NC))
    V = np.stack([X ** p for p in range(6)], 1) @ F; dV = np.stack([p * X ** max(p - 1, 0) for p in range(6)], 1) @ F
    for a in range(6): np.add.at(P, (np.arange(8 * NC), (j + a - 2) % NC), V[:, a]); np.add.at(Q, (np.arange(8 * NC), (j + a - 2) % NC), dV[:, a])
    return np.tile(w / 2, NC), P, Q


def joutai(d, by, head):
    """状態のファイルの中と記録の食い違い、壊れ、欠け"""
    W, P, Q = menseki_hyou(); nai, kowa, chigau = [], [], []

    def hiraku(f, keys):
        if not os.path.isfile(os.path.join(d, f)): nai.append(f); return None
        try:
            with np.load(os.path.join(d, f), allow_pickle=False) as z: o = [np.array(z[k]) for k in keys]
            c, y = o[:2]
            if c.shape != (NC,) or c.dtype.kind != "c" or y.ndim != 1 or not len(y) or y.dtype.kind != "f" or not (np.isfinite(c).all() and np.isfinite(y).all()): raise ValueError
            if len(o) > 2 and (o[2].shape != (2,) or o[2].dtype.kind not in "iu"): raise ValueError
            return o
        except Exception: kowa.append(f); return None
    for k in range(M + 1):
        o = hiraku(f"s_{k:03d}.npz", ("c1", "y1", "cells"))
        if k: hiraku(f"st_{k:03d}.npz", ("cm", "ym"))
        if o is None or k not in by: continue
        c, _, cells = o; z = P @ c; A = .5 * float(W @ (z.conj() * (Q @ c)).imag); r = by[k]
        if shurui(r.get("area")) == "ok" and not abs(A - r["area"]) <= HABA_AREA * abs(r["area"]): chigau.append(f"記録 {k} の area と c1 の面積")
        kc = r.get("cells", [0, 0] if k == 0 else None)
        if kc is not None and kc != cells.tolist(): chigau.append(f"記録 {k} の cells")
        if k == 0 and isinstance(head, dict) and head.get("start_sha256") is not None and hashlib.sha256(c.tobytes()).hexdigest() != head["start_sha256"]: chigau.append("頭の start_sha256 と s_000 の c1")
    return [f"{t} {len(v)} 個（始めは {v[0]}）" for t, v in (("状態のファイルの欠け", nai), ("壊れた状態のファイル", kowa), ("状態と記録の食い違い", chigau)) if v]


def hoka_no_inf(v):
    return any(map(hoka_no_inf, v.values())) if isinstance(v, dict) else any(map(hoka_no_inf, v)) if isinstance(v, list) else shurui(v) == "inf"


def yomu(d, name):
    """1 本を読む。語を当てる前の材料：fuda（決まっていれば）、row、wake、naraberu、chigau、by・E_next"""
    o = dict(fuda=None, row=None, wake=[], naraberu=[], chigau=[], tomatta=None, log=True, by={}, E_next=None); nb = o["naraberu"]
    f = os.path.join(d, "log")
    if not os.path.isfile(f) or os.path.getsize(f) == 0:
        ar = os.path.isfile(f); o.update(fuda="NOT RUN", wake=["log が空" if ar else "log が無い"], log=ar); return o
    with open(f, "rb") as h: raw = h.read().decode("utf-8", "replace").splitlines()
    rows, broken = [], []
    for i, line in enumerate(raw, 1):
        try: q = json.loads(line)
        except (ValueError, RecursionError): q = None
        if isinstance(q, dict): rows.append((i, q))
        else: broken.append((i, line))
    kake = [f"壊れた行 {i}" for i, _ in broken[:5]] + ([f"壊れた行は全部で {len(broken)}"] if len(broken) > 5 else [])
    for i, q in rows:
        if not SHITTE & set(q): kake.append(f"行 {i}：知らない行")
        for k in ("head", "lines", "rec"):
            if k in q and not isinstance(q[k], dict): kake.append(f"行 {i}：{k} の中身が無い")
        if "done" in q and q["done"] is not True: kake.append(f"行 {i}：done が真でない")
    heads = [q["head"] for _, q in rows if isinstance(q.get("head"), dict)]
    head = heads[0] if heads else None
    saki = []                                                                    # 一番先の INVALID：ten・hyou が違うか無い
    if head is None:
        kake.append("head が無い"); s = "\n".join(q for _, q in broken); t, y = re.search(r'"ten"\s*:\s*(\d+)\b(?!\.)', s), re.search(r'"hyou"\s*:\s*"([0-9a-f]{64})"', s)      # 壊れた頭の行の字から読めれば照らす
        if not (t and int(t.group(1)) == TEN and y and y.group(1) == HYOU_SHA): saki.append("頭の ten・hyou が、無いか表と違う（head の行が無いか壊れている）")
    else:
        o["chigau"], nai_ran = atama(head, name); kake += nai_ran
        saki += [f"頭の {k} が" + ("無い" if head.get(k) is None else "表と違う") for k, v in (("ten", TEN), ("hyou", HYOU_SHA)) if isinstance(head.get(k), bool) or head.get(k) != v]
    recs = [q["rec"] for _, q in rows if isinstance(q.get("rec"), dict)]
    ends = [(i, q) for i, q in rows if q.get("done") is True]
    done = bool(ends) or any(re.search(r'done"\s*:\s*true', s) for _, s in broken)
    # --- 止まった・有限でない数（欠けや壊れた行より先に見る）
    fail = []
    dead = [q for _, q in rows if "died" in q]
    if dead or any(re.search(r'\{\s*"died|died"|"why"\s*:', s) for _, s in broken):    # why の欄は died の行にしか無い。前が欠けた切れ端も拾う
        o["tomatta"] = dict(k=dead[0]["died"] if dead and shurui(dead[0]["died"]) == "ok" else None, why=str(dead[0].get("why"))[:300] if dead else None)
        fail.append("止まった（died）" + (f"：記録 k = {o['tomatta']['k']}" if o["tomatta"]["k"] is not None else ""))
    inf = [f"記録 {r.get('k')} の {ji(p)}" for r in recs for p in [AREA] + ([] if r.get("k") == 0 else SEN + TOME) if shurui(toru(r, *p)) == "inf"]
    inf += ["終わりの E_next[0]" for _, q in ends if shurui(toru(q, "E_next", 0)) == "inf"]
    for i, s in broken:
        if '"rec"' in s: t = s[s.index('"rec"'):]
        else: t = "" if re.search(r'(lines|head)"\s*:|"CQ"\s*:', s) else s      # lines・head の行の curve・theta などは、歩の記録の欄でない
        inf += [f"壊れた行 {i} の {m.group(1)}" for m in YABURE.finditer(t)]
        if re.search(r'E_next"\s*:\s*\[\s*(NaN|-?Infinity)', s): inf.append(f"壊れた行 {i} の E_next[0]")
    if inf: fail.append(f"線に使う欄の有限でない数 {len(inf)} 個：" + "、".join(inf[:5]))
    for p in HOKA + KIROKU:
        ks = [r.get("k") for r in recs if shurui(toru(r, *p)) == "inf"]
        if ks: kake.append(f"記録だけの欄の有限でない数：{ji(p)}（{len(ks)} 個、始めは k = {ks[0]}）")
    mita = {p[0] for p in SEN + TOME + HOKA + KIROKU + [AREA]}; hi = sorted({k for r in recs for k, v in r.items() if k not in mita and hoka_no_inf(v)})
    if hi: nb.append("ほかの欄（比など）の有限でない数。語に使わない：" + "・".join(hi))
    # --- 余り、欠け、食い違い
    for t, n in (("head", len(heads)), ("lines", sum("lines" in q for _, q in rows)), ("done", sum("done" in q for _, q in rows))):
        if n > 1: kake.append(f"余り：{t} の行が {n} つ")
    if not any("lines" in q for _, q in rows): kake.append("lines の行が無い")
    by, junban, futatsu = {}, [], set()
    for r in recs:
        k = r.get("k")
        if shurui(k) != "ok" or k != int(k) or k < 0: kake.append("k の無い歩の記録"); continue
        k = int(k); junban.append(k)
        if k in by:
            onaji = json.dumps(by[k], sort_keys=True) == json.dumps(r, sort_keys=True); kake.append(f"余り：記録 {k} が 2 つ（中身は{'同じ' if onaji else '違う'}）")
            if not onaji: futatsu.add(k)
        else: by[k] = r
    nai = [k for k in range(M + 1) if k not in by]
    if nai: kake.append(f"記録の欠け {len(nai)} 個（始めは {nai[0]}）")
    choka = sorted(k for k in by if k > M)
    if choka: kake.append(f"余り：歩 {M} より後の記録 {len(choka)} 個（{choka[0]}〜{choka[-1]}）")
    if junban != sorted(junban): kake.append("余り：記録の並びが k の順でない")
    ran = {}
    for k in range(M + 1):
        if k in by:
            for p in KIROKU + [AREA] + (SEN + TOME + HOKA if k else []):
                if shurui(toru(by[k], *p)) == "nashi": ran.setdefault(ji(p), []).append(k)
            c = by[k].get("cells")
            if k and not (isinstance(c, list) and len(c) == 2 and all(type(q) is int for q in c)): ran.setdefault("cells", []).append(k)
    kake += [f"欄の欠け {p}（{len(v)} 個、始めは k = {v[0]}）" for p, v in ran.items()]
    yoi = lambda r, *P: all(shurui(toru(r, *p)) == "ok" for p in P)
    for t, v in ((f"食い違い：kn.sg が {GAMMA} でない", [k for k, r in by.items() if k and yoi(r, ("kn", "sg")) and r["kn"]["sg"] != GAMMA]),
                 ("食い違い：dsurf と γ(L1 − L0)", [k for k, r in by.items() if k and yoi(r, ("dsurf",), ("kn", "L0"), ("kn", "L1")) and not abs(r["dsurf"] - GAMMA * (r["kn"]["L1"] - r["kn"]["L0"])) <= HABA_DSURF * GAMMA * (abs(r["kn"]["L0"]) + abs(r["kn"]["L1"]))])):
        if v: kake.append(f"{t}（{len(v)} 歩、始めは {min(v)}）")
    if ends:
        if shurui(toru(ends[0][1], "E_next", 0)) == "nashi": kake.append("終わりの E_next の欠け")
        elif shurui(ends[0][1]["E_next"][0]) == "ok" and len(ends) == 1: o["E_next"] = float(ends[0][1]["E_next"][0])
        ato = sum(1 for i, q in rows if i > ends[0][0] and "resumed" not in q and "paused" not in q)
        if ato: kake.append(f"余り：done の後の行が {ato} つ")
    elif done: kake.append("done の行が壊れている")
    if done:
        kake += joutai(d, by, head)
        yobun = [q for q in os.listdir(d) for m in [re.fullmatch(r"st?_(\d+)\.npz", q)] if m and int(m.group(1)) > M]
        if yobun: nb.append(f"歩 {M} より後の状態のファイル {len(yobun)} 個（開いていない）")
        try:
            with open(os.path.join(d, "gate.jsonl"), encoding="utf-8") as h: g = [toru(json.loads(q), "k") for q in h if q.strip()]
            if g != [1, *range(10, M + 1, 10)]: kake.append("gate.jsonl の歩がそろっていない")
        except (OSError, ValueError): kake.append("gate.jsonl が無いか読めない")
        try:
            with open(os.path.join(d, "deguchi.json"), encoding="utf-8") as h: dg = json.load(h)
            bad = [k for k, v in (("name", name), ("steps", M), ("log_sha256", sha_file(f)), ("gate_sha256", sha_file(os.path.join(d, "gate.jsonl")))) if toru(dg, k) != v]
            if bad: kake.append("deguchi.json の " + "・".join(bad) + " が合わない")
        except (OSError, ValueError): kake.append("deguchi.json か gate.jsonl が無いか読めない")
    # --- 札
    if saki: o.update(fuda="INVALID", row=1, wake=saki); nb += fail + kake + (["done も died も無い"] if not done and not o["tomatta"] else [])
    elif fail: o.update(fuda="FAIL", row=2, wake=fail); nb += kake
    elif not done:
        paused = any("paused" in q for _, q in rows)
        o.update(fuda="NOT RUN", wake=[f"done も died も無い（切れた）。最後の記録は k = {max(by) if by else None}" + ("、paused の行が在る" if paused else "")]); nb += kake
    elif kake: o.update(fuda="INVALID", row=1, wake=kake)
    o["saki"] = bool(saki)
    # --- 線を組む材料：歩 0..M の記録のうち、線に使う欄が全部有限の物（中身の違う 2 つが在る歩は除く）
    for k in range(M + 1):
        if k in by and k not in futatsu and (yoi(by[k], *SEN) if k else yoi(by[0], AREA) and by[0]["area"] > 0): o["by"][k] = by[k]
    if by.get(0) and yoi(by[0], AREA) and by[0]["area"] <= 0 and o["fuda"] is None: o.update(fuda="INVALID", row=1, wake=["記録 0 の area が正でない"])
    return o


def yometa(by, E_next):
    """そろわない記録の、読めた所だけの線の外れ。1・1a は組める歩の全部、2・3・4 は歩 1 から続く所まで。（組めた歩の数, 外れ, あふれたか）"""
    g = GAMMA; soto = {q: [] for q in LINES}; tsuzuku = 0 in by and 1 in by; kazu = 0; V = sr = sp = 0.0; afure = False
    wa = [0.0] * 4                                                # 読めた歩の、正の仕事・負の仕事・散逸・K_n の和（あふれを見るだけ）
    if tsuzuku: V = by[1]["E_step"]["before"] + g * (by[1]["kn"]["L0"] - 2 * math.sqrt(math.pi * by[0]["area"]))
    for k in range(1, M + 1):
        if k not in by: tsuzuku = False; continue
        r = by[k]; y, e, P, Phi = r["kn"], r["E_step"], float(r["work"]), float(r["E_step"]["visc"])
        K = (abs(e["before"]) + abs(e["after"]) + g * (abs(y["L0"]) + abs(y["L1"])) + abs(P) + abs(Phi)) * (y["n_pts"] + 2 * y["n_curve"]) * 2.0 ** -53 + 2 * abs(y["work_s"]) + abs(y["work_e"]) + abs(g * y["mu"] * y["dA"])
        d = e["after"] - e["before"] + g * (y["L1"] - y["L0"]) - P + Phi; mita = [d, K]
        wa = [a + b for a, b in zip(wa, (max(P, 0.0), max(-P, 0.0), Phi, K))]
        if not d - K <= 0: soto["1a"].append(k)
        if k < M and k + 1 in by: En, Ln = by[k + 1]["E_step"]["before"], by[k + 1]["kn"]["L0"]
        elif k == M and E_next is not None: En, Ln = E_next, y["L1"]
        else: En = None; tsuzuku = False
        if En is not None:
            kazu += 1; W = -g * (Ln - y["L0"]); z = En - e["before"] - P - W + Phi; s = (En - e["after"]) + g * (Ln - y["L1"]); mita += [W, z, s]
            if not En - e["before"] - (P + W + K) <= 0: soto["1"].append(k)
            if tsuzuku:
                V += max(P, 0.0); sr += z; sp += max(s, 0.0); mita += [V, sr, sp]
                for q, x in (("2", sr - V / 1000), ("3", -V / 100 - sr), ("4", sp - V / 1000)):
                    if not x <= 0: soto[q].append(k)
        afure |= not all(map(math.isfinite, mita + wa))
    E = [r["E_step"]["before"] for k, r in by.items() if k] + ([E_next] if E_next is not None else [])
    afure |= not math.isfinite(V) or bool(E) and not math.isfinite(max(E) - min(E))
    return kazu, [f"線 {q} の外：歩 {v[0]} から {len(v)} 歩" for q, v in soto.items() if v], afure


def hakaru(by, E_next):
    """線・量・歩ごとの列"""
    g = GAMMA; S = [by[k] for k in range(1, M + 1)]
    Ep = [float(r["E_step"]["before"]) for r in S]; Lp = [float(r["kn"]["L0"]) for r in S]
    Ep.append(E_next); Lp.append(float(S[-1]["kn"]["L1"]))
    hyoumen = g * (Lp[0] - 2 * math.sqrt(math.pi * by[0]["area"]))
    Vk, sr, sp = Ep[0] + hyoumen, 0.0, 0.0
    C = {q: [] for q in ("P", "Phi", "W", "K", "d", "s", "r", "V_k", "r_wa", "s_sei_wa", "ryouhen_sa", "ryouhen_yurushi", "E_plus", "E_jibun_sa")}
    A = {q: [] for q in LINES}
    for n, r in enumerate(S):
        k, e, P = r["kn"], r["E_step"], float(r["work"]); Phi = float(e["visc"]); W = -g * (Lp[n + 1] - Lp[n])
        maru = (abs(e["before"]) + abs(e["after"]) + g * (abs(k["L0"]) + abs(k["L1"])) + abs(P) + abs(Phi)) * (k["n_pts"] + 2 * k["n_curve"]) * 2.0 ** -53
        men = g * k["mu"] * k["dA"]; K = maru + 2 * abs(k["work_s"]) + abs(k["work_e"]) + abs(men)
        d = e["after"] - Ep[n] + g * (k["L1"] - k["L0"]) - P + Phi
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
    o = yomu(d, name); by, E_next = o["by"], o["E_next"]; out = dict(lines=None, ryou=None, retsu=None); nb = o["naraberu"]; fail_aru = o["row"] == 2; afure = False
    if len(by) == M + 1 and E_next is not None:
        try: L, Q, C = hakaru(by, E_next); json.dumps([L, Q, C], allow_nan=False)
        except (OverflowError, ValueError): afure = True
        else:
            out.update(lines=L, ryou=Q, retsu=C); fuda, row, wake, more = hanjiru(L, Q); fail_aru |= fuda == "FAIL"
            if o["fuda"] is None: o.update(fuda=fuda, row=row, wake=wake); nb += more
            else: nb.append(f"札は {o['fuda']}。記録から組んだ線は「{fuda}」：" + "、".join(wake + more))
            if not Q["ryouhen"]["au"]: nb.append(f"d_n の両辺が合わない歩が {Q['ryouhen']['awanai_kazu']}（始めは歩 {Q['ryouhen']['awanai_hajime']}）。語に使わない")
    elif by:
        try: n, soto, afure = yometa(by, E_next)
        except OverflowError: afure = True
        else: nb.append(f"札は {o['fuda']}。読めた {n} 歩の線：" + ("、".join(soto) or "外れは無い"))
    if afure:                                                     # 有限の欄の和があふれた：行 2 の「発散」。欠け・切れより先、ten・hyou の違いと died より後
        t = "有限の欄から組んだ量が有限でない（発散）"
        if o["saki"] or o["row"] == 2: nb.append(t)
        else: nb += [f"{o['fuda']} に当たる訳：{q}" for q in o["wake"]]; o.update(fuda="FAIL", row=2, wake=[t])
        fail_aru = True
    tome = bool(o["chigau"]) and not o["saki"]                # 組の語を止める設定の違い。ten・hyou の違う走りは、判定不能に決まっているので数えない
    if o["chigau"]:
        nb += [f"設定の違い：{q}" for q in o["chigau"]]
        if o["fuda"] not in ("INVALID", "NOT RUN") and o["row"] != 2:
            nb.append(f"表の数で組めば「{o['fuda']}」" + (f"（行 {o['row']}）" if o["row"] else "") + "：" + "、".join(o["wake"])); o.update(fuda="ATAMA", row=None, wake=["頭の設定が表と違う：語を付けない"])
    return dict(fuda=o["fuda"], row=o["row"], word=GO[o["fuda"]], wake=o["wake"], naraberu=nb, chigau=o["chigau"], fail_aru=fail_aru, tome=tome, tomatta=o["tomatta"], log=o["log"], **out)


def kumi(runs):
    """表 3.2 節と P 統括 8172514032 の 1"""
    ichiran = "／".join(f"{n}：{q['fuda']}" + (f"（行 {q['row']}）" if q["row"] else "") + f"：{'、'.join(q['wake'])}" + (f"。設定の違い：{'、'.join(q['chigau'])}" if q["chigau"] else "") for n, q in runs.items())
    if any(q["word"] == "未達" and not q["chigau"] for q in runs.values()): return dict(word="未達", note=ichiran)
    if any(q["tome"] for q in runs.values()):
        fail = [n for n, q in runs.items() if q["tome"] and q["fail_aru"]]
        return dict(word=None, note="設定の違う走りが在り、正しい設定の走りに FAIL が無い：組の語を付けず P 統括へ。" + (f"設定の違う走りの FAIL：{'、'.join(fail)}。" if fail else "") + ichiran)
    if not any(q["log"] for q in runs.values()): return dict(word=None, note="2 本とも log が無い。流し始めていなければ「流していない」と書き、語を付けない（3.2 節）。流し始めた後なら判定不能。人が当てる。" + ichiran)
    if any(q["word"] == "判定不能" for q in runs.values()): return dict(word="判定不能", note=ichiran)
    return dict(word=None, note="未達・判定不能のどれにも当たらない。残りは 条件付き か 達成済み（2 本とも達成済みの時だけ）で、証 1〜3 を見て人が当てる。" + ichiran)


def main(hon, kotei_path, table_path, out):
    gate()                                        # 走りのファイルを見る前。許しが無ければ SystemExit
    kotei_sha = sha_file(kotei_path)
    if sha_file(table_path) != HYOU_SHA: raise SystemExit("渡した表が、固定の表の SHA-256 と違う：走りを読まずに止まる")
    if kotei_sha != KOTEI_SHA: raise SystemExit("渡した kotei980.json が、版 Y の SHA-256 と違う：走りを読まずに止まる")
    with open(table_path, encoding="utf-8") as h: soeru = [q[4:].rstrip("\n") for q in h if q.startswith("> - ")]
    runs = {n: ippon(os.path.join(hon, n), n) for n in NAMES}
    d = dict(hyou=f"{TABLE_VERSION}:{TABLE_PATH}", hyou_sha256=HYOU_SHA, kotei_sha256=kotei_sha, kumi=kumi(runs), soeru_ji=soeru, sougoto_E="相ごとの E の列：記録に欄が無く、出していない（合否に使わない）", runs=runs)
    with open(out, "w", encoding="utf-8") as h: json.dump(d, h, ensure_ascii=False, indent=1, allow_nan=False)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5: raise SystemExit("使い方：yomi_md_a.py <hon> <Y の kotei980.json> <表 980_LINES_M4_d.md> <out.json>")
    main(*sys.argv[1:])
