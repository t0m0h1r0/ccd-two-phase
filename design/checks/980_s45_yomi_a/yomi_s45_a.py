"""#980 段 4 の走りまでを読む台本（a）：止まった形 S の、S2 の格子 48 の 6 本（1 区間 64 点、1280 歩、時刻 1）と、線 6 の 24→36・36→48。
yomi_s45_a.py <OUT1> <OUT2> <OUT3> <OUT4> <kotei980.json> <表 980_LINES.md> <out.json>
  OUT1・OUT2・OUT3・OUT4：段 1〜4 の走りの置き場（走りは OUT1/dan1、OUT2/dan2、OUT3/hon、OUT4/hon の下）。
根拠：固定の表 980_LINES.md（f3e581bf）の 0・1.3・1.4・3.3・4 節、元の紙 V_980_sen.md（90b9e078）の 0 節と 2 節の語の表、P 統括の決め（値の前。#980 の投稿 8216735454 の 1〜6、8219544969 の 1・2、8232694164 の 0〜7）。記録の形：走りの台本の版 518dbfa2 の字。
読む所と式は、段 1・段 2 の台本 a の写し（../980_s48_yomi_a/moto）と段 3 の台本 a（../980_s48_yomi_a/yomi_s48_a.py）の関数をそのまま呼ぶ（どれも SHA-256 を固定）。
段 5（格子 60）は読まない。36→48 の次の組 48→60 の 6 つは「流していない」と置く。
初めに open_gate の require_open を段 1〜4 の組の全部で呼ぶ。1 つでも許しが無ければ、走りの場所を見ずに止まる。飛ばす口は無い。
次に置き場の記録（OUT4/hajime.json の段の番号と版、OUT1〜3/deguchi.json の版と表）を照らす。OUT1〜3 の表と OUT3 の版が違うか、OUT1〜3 の記録が読めなければ、走りを読まずに止まる。
  OUT4/hajime.json の違い（読めない時も）は止めない：段 4 の 6 本を開かずに行 1 にして出力を出し、読み直しの前に P 統括へ出すと書く（8232694164 の 6）。
  段 1・2 の版（OUT1・2/deguchi.json と、各走りの deguchi.json に欄が在ればその commit）と頭の 17 ファイルの違いも止めない：その走りを使う単位を行 1 にして名を出す（同 5）。
その次に、段 1〜3 の S の走り 20 本の語を、前の段の読みの式で走りの記録と状態から出し直し、前の読み（8142822134・8162338497・8216643985。20 本とも語なし）と照らす。
1 本でも違えば、段 4 の走りを読まず、何も書かずに止まる（決め 6）。ただし格子 36 の S2 が行 5 なのは止めず、名を出力と「結果の投稿へ」の行に出す（8232694164 の 1）。
状態の t だけが有限でない走りは止めずに読み、note に書く（使わない配列。同 3）。

数え方の単位（元の紙 0 節）
  走り（6）：大きさの線。全部の歩（k = 0..1280）
    線 7：|u|_rho ≤ 1.02 B_N かつ 速さの最大 ≤ U_sigma/1000
    線 8：面積の外れ ≤ 1e-12、形の外れ ≤ 1e-5、圧力の跳びの外れ ≤ 1e-6（R_A の式と名目の R の式の両方が内の時だけ内）
  次数（滴 2 × 位置 3 × 隣の格子 3 組）：線 6。値は時刻 .25 まで（k ≤ M/4）の |u|_rho の最大
    傾き ln(粗/細)/ln(N細/N粗) ≥ 1.8。細 ≤ 1e-11 は「丸めに届いた」で通す。1e-11 < 細 < 100F は読めない。
    F = Σ e_n（細の走りの k = 1..M/4）＋ 10 ×〔同じ滴の S0 の、細の格子以下で一番細かい走り（36 には格子 24、48 には格子 48）の |u|_rho の最大（時刻 .25 まで）〕
語（元の紙 2 節の表を、単位ごとに上から。順の 2 所は決め 1・2）
  行 1 判定不能：使う走りが NOT RUN か INVALID（記録の NaN・無限も INVALID。ただし段 4 の走りは行 4 の下の形を除く）。同じ滴・位置の格子 24 の |u|_rho の最大が、時刻 .25 まででは 1e-11 以下、全部の歩では超える時も INVALID（P 統括へ出す。決め 3）
  行 2 判定不能：同じ滴・位置の S2 の格子 24 の |u|_rho の全部の歩の最大 ≤ 1e-11（決め 3）
  行 4 未達　　：走りの線 7 か 8 の外。行 2 より先、格子 24 の INVALID より先、有限でない Σe_n・恒等式の差より先（決め 1・2）
               段 4 の走りの記録（log・状態）の線と語に使う欄に NaN・無限が在っても、欠け・形の異常・頭や照らしの違いが無く、有限の数で線の外の歩が在れば行 4（NaN の欄と歩は note。
               有限の歩が全部内なら行 1 のまま。8219544969 の 1）。その走りを使う次数の組は行 1
               頭の数の欄か log の cells が有限でない時は、線の外が在っても行 1（note に書き、P 統括へ出す。8232694164 の 2）
  走りの Σe_n は、次数と同じく時刻 .25 の歩まで（表の 1.3。8232694164 の 0）。恒等式の差は全部の歩を歩ごとに見る（同 7）
  歩の並びの外の状態のファイルが在る走りと、bn.json が 2 行以上の走りは行 1（同 4）
  線 7・8 の欄の worst は、どの行でも、数えた量が有限なら値、無ければ null（同 7）
  行 5 判定不能：次数が読めない
  行 6 未達　　：傾きが 1.8 より小さい
  行 10 判定不能：F か恒等式の差が有限でない
  当たらなければ語は出ない（row・word は null）。合格の語は出さない。
  有限でない数は、走りの語がどれでも note に書く（決め 2）。F の S0（格子 48）が読めない組は、格子 24 へ落とさず行 1（決め 4）。
組の語：未達が 1 つでも在れば未達。無ければ語は出ない（null。「語はまだ出ない。48→60 の組が無い」。決め 5）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import hashlib, importlib.util, json, math, re

HERE = os.path.dirname(os.path.abspath(__file__))
MOTO_DIR = os.path.join(HERE, "..", "980_s48_yomi_a", "moto")
MOTO = {"yomi_a.py": "9411d1097d6af5b41b598182241957439c943ad18b64bfbbbf71c9c2be5cd054", "yomi_a2.py": "3a288f80fc545ad7c4581ffe7cdc1be712db38af9668a7a7dc0e93b12c0fdd08"}
HYOU = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
GROUPS = ("980-S-dan1", "980-S-dan2", "980-S-dan3", "980-S-dan4")          # 組の名は 8216735454 の 6
HAN = "518dbfa25892275e9ebfa3f620d37662d68449bc"          # 段 4 の走りの版
NAGASHITA = {1: "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9", 2: "d9b645a3293e7c3847b9e080009188883f1d69bc", 3: "8447b7bf1919a3bd4ec98f63eade618fbfc094cc"}
SUB = {1: "dan1", 2: "dan2", 3: "hon", 4: "hon"}
KOTEI_SHA = "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d"
# 頭の sha256 の欄。8447b7bf の台本の値の写し。下の 17 ファイルは 7b53d457・8447b7bf・518dbfa2 の間で替わっていない（git diff の名で確かめた）
# 段 1・2 の走り（7b53d457・d9b645a3）の頭も、この 17 の値と照らす（8232694164 の 5）。d9b645a3 の中身との一致は、ここでは確かめていない
FILES = {"kotei980.json": KOTEI_SHA,
         "run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a", "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
         "kotei980.py": "28ec013501235118cbc9b2ce59ba96e744a27ca6466efe943f0c7322e9df3d6e", "mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",
         "nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd", "kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",
         "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709", "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",
         "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6", "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",
         "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b", "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",
         "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412", "r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",
         "r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536", "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a"}
DP = [(d, p) for p in "123" for d in "lh"]
NAMES = [f"S2_{d}_48_{p}" for d, p in DP]
MARUME, MIGIWA = 1e-11, 1.8          # 「丸めに届いた」・行 2、線 6 の傾き
SEN8 = dict(area=1e-12, shape=1e-5, p_RA=1e-6, p_R=1e-6)


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def sha_file(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


for _f, _s in MOTO.items():
    if sha_file(os.path.join(MOTO_DIR, _f)) != _s: raise SystemExit(f"moto/{_f} が固定した版と違う：何も読まない")
A2 = _load(os.path.join(MOTO_DIR, "yomi_a2.py"), "yomi_a2_moto"); A1 = A2.A1
Bad, need = A1.Bad, A1.need
if A2.HYOU != HYOU: raise SystemExit("moto の表の版が違う：何も読まない")
T_NASHI = set()          # 状態の t が有限でなかったファイルの道


def t_nozoku(mod):
    """moto の load_state を包む。t（使わない配列）に有限でない数が在れば、除いて道を控える（8232694164 の 3）。ほかの配列は替えない"""
    moto_load = mod.load_state

    def load(path):
        import numpy as np
        q = moto_load(path); t = q.get("t")
        if t is not None and t.dtype.kind in "fc" and not np.isfinite(t).all():
            del q["t"]; T_NASHI.add(path)
        return q
    mod.load_state = load


t_nozoku(A2)
S48_PATH = os.path.join(HERE, "..", "980_s48_yomi_a", "yomi_s48_a.py")          # 段 3 の読みの台本 a（be7b61bb）
if sha_file(S48_PATH) != "6161fbcfd87191ee4201952f3f37362541f8e4695e6b2f0ea9a9bf150b5f5ac5": raise SystemExit("yomi_s48_a.py が固定した版と違う：何も読まない")
S48 = _load(S48_PATH, "yomi_s48_a_mae")
t_nozoku(S48.A2)
# 前の読みの語（走りごとの (行, 語)）。3 つの投稿は、どれも「当てた線は全部内、語はまだ出ない、外れ・欠けなし」
MAE_GO = {n: (None, None) for n in [*A1.NAMES["S"],          # 段 1：8142822134（S の 10 本。M4 の 2 本は許しの外で、読まない）
                                    *A2.NAMES["S"],          # 段 2：8162338497（S の 8 本）
                                    *S48.NAMES]}             # 段 3：8216643985（2 本）


# ---------------- 門 ----------------
def gate():
    """許しが 1 つでも無ければ SystemExit。返すのは、組ごとの許しの commit"""
    mod = _load(os.path.join(HERE, "..", "..", "..", "tools", "ops", "open_gate.py"), "open_gate")
    return {g: mod.require_open(HYOU, g) for g in GROUPS}


def okiba(outs):
    """置き場の記録の照らし：段の番号・版・表。dict(hajime=段 4 の違いの字か空, han={段 1・2 の番号: 版の違いの字}) を返す。
    OUT1〜3 が読めない・表が違う・OUT3 の版が違う時は、走りを読まずに止まる"""
    def yomu(f):
        try:
            with open(f, encoding="utf-8") as h: q = json.load(h)
        except (OSError, ValueError) as e: raise SystemExit(f"置き場の記録が読めない（{os.path.basename(f)}、{type(e).__name__}）：走りは読まない")
        if not isinstance(q, dict): raise SystemExit("置き場の記録の形が違う：走りは読まない")
        return q
    waru, han = [], {}
    try: q = yomu(os.path.join(outs[4], "hajime.json"))
    except SystemExit: waru.append("読めないか形が違う")
    else:
        if q.get("dan") != 4: waru.append("段の番号が 4 でない")
        if q.get("commit") != HAN: waru.append("版が 518dbfa2 でない")
    for i in (1, 2, 3):
        q = yomu(os.path.join(outs[i], "deguchi.json"))
        if q.get("commit") != NAGASHITA[i]:
            if i == 3: raise SystemExit(f"OUT{i}/deguchi.json の版が、段 {i} を流した版と違う：走りは読まない")
            han[i] = f"OUT{i}/deguchi.json の版が、段 {i} を流した版と違う"
        if q.get("hyou") != A2.HYOU_SHA: raise SystemExit(f"OUT{i}/deguchi.json の表の SHA-256 が違う：走りは読まない")
    return dict(hajime="OUT4/hajime.json の" + "・".join(waru) if waru else "", han=han)


# ---------------- 段 1〜3 の語を出し直して、前の読みと照らす（決め 6） ----------------
def dan1_go(d, kotei):
    """段 1 の S の 10 本。段 1 の台本の読み（read_run）と語（evaluate）。A1.N は段 2 の読みが替えるので、ここで 24 に戻す"""
    A1.N = 24; loaded = {}
    for n in A1.NAMES["S"]:
        C = A1.consts(n, kotei)
        _, data, _ = A1.read_run(os.path.join(d, n), n, C, A2.HYOU_SHA, A1._get(kotei, ("hyou", "SM")), KOTEI_SHA)
        loaded[n] = (data, C)
    o = {}
    for n, (data, C) in loaded.items():
        if data is None: o[n] = (1, "判定不能"); continue
        res = A1.evaluate(n, data, C, loaded[f"S0_{C['drop']}_24_1"][0])[3]
        o[n] = (None, None) if res is None else res
    return o


def mae_go(outs, kotei):
    """段 1〜3 の S の走りの語を、走りから出し直す：名 -> (行, 語)"""
    o = dan1_go(os.path.join(outs[1], SUB[1]), kotei)
    r2 = A2.judge("S", A2.load("S", os.path.join(outs[1], SUB[1]), os.path.join(outs[2], SUB[2]), KOTEI_SHA))[0]
    r3 = S48.judge(os.path.join(outs[3], SUB[3]))[0]
    o.update({n: (r["row"], r["word"]) for runs in (r2, r3) for n, r in runs.items()})
    return o


def yomenai36(go):
    """読み直した格子 36 の S2 で、行 5（次数は読めない）の走りの名"""
    return [n for n in A2.NAMES["S"] if n.startswith("S2_") and go.get(n) == (5, "判定不能")]


def terasu(go):
    """前の読みの語と 1 本でも違えば止まる（yomenai36 の走りは除く）。名と行と語だけを出し、値は出さない"""
    yurusu = set(yomenai36(go))
    chigau = [f"{n}（行 {go.get(n, (None, '読んでいない'))[0]}、{go.get(n, (None, '読んでいない'))[1]}）" for n, v in MAE_GO.items() if go.get(n) != v and n not in yurusu]
    if chigau: raise SystemExit("読み直した段 1〜3 の語が前の読みと違う：段 4 の語は出さない。P 統括へ：" + "・".join(chigau))


# ---------------- 走り 1 本を読む ----------------
def log_rows(d):
    with open(d + "/log", encoding="utf-8", errors="replace") as h: raw = h.read().splitlines()
    rows = []
    for l in raw:
        try: q = json.loads(l)
        except ValueError: continue
        if isinstance(q, dict): rows.append(q)
    return rows


def head_tashi(rows):
    """moto に無い頭の照らし。外れの字の並び"""
    heads = [r["head"] for r in rows if "head" in r]; waru = []
    if len(heads) != 1: waru.append("head の行が 1 本でない")
    h = heads[0].get("sha256") if heads and isinstance(heads[0], dict) else None; h = h if isinstance(h, dict) else {}
    chigau = [n for n in FILES if h.get(n) != FILES[n]]; amari = sorted(set(h) - set(FILES))
    if chigau: waru.append("頭の sha256 が走りの版と違うか無い：" + "・".join(chigau))
    if amari: waru.append("頭の sha256 に余りの名：" + "・".join(amari[:8]))
    return waru


def otosu(r, waru):
    return dict(r, status="INVALID", data=None, why=(r["why"] + "。" if r["why"] else "") + "／".join(dict.fromkeys(waru))) if waru else r


def han_miru(d, stage):
    """段 1・2 の 1 本の、頭の 17 ファイルと版の違い（8232694164 の 5）。無ければ空の並び。開くのは log と deguchi.json だけ。
    読めない物は、ここでは数えない（札の側が言う）。走りの deguchi.json に commit の欄が無ければ、版は置き場の記録（okiba）で見る"""
    waru = []
    try:
        rows = log_rows(d)
        if any("head" in r for r in rows): waru = head_tashi(rows)
    except OSError: pass
    try:
        with open(d + "/deguchi.json", encoding="utf-8") as h: dg = json.load(h)
    except (OSError, ValueError): dg = None
    if isinstance(dg, dict) and "commit" in dg and dg["commit"] != NAGASHITA[stage]: waru.append(f"deguchi.json の版が、段 {stage} を流した版と違う")
    return waru


def bn_gyou(d):
    with open(d + "/bn.json", encoding="utf-8") as h: return len(h.read().splitlines())


def sen_atai(data, C):
    """線 7・8 の、量 − 線 の全部の歩の最大。線 7 の計算の順はこのまま（8232694164 の 7）"""
    st, cq = data["state"], data["curve"]; u, spd = [q["u"] for q in st], [q["spd"] for q in st]
    return {"7": max(max(u) - 1.02 * data["B_N"], max(spd) - math.sqrt(C["gamma"] / (C["heavy"] * C["R"])) / 1000),
            "8": max(cq[k] - v for k, v in SEN8.items())}


def sen_ran(w, miru=True):
    """線の欄 1 つ。worst は有限なら値、そうでなければ null。miru が偽（走りが確かめられない）か NaN なら pass は null"""
    return {"pass": (w <= 0) if miru and not math.isnan(w) else None, "worst": fin(w)}


def curve_ayumi(c1s, cms, scells, C):
    """歩ごとの線 8 の量（k = 0..M）。式と歩の範囲は moto の curve_quantities と同じ。要る状態が有限でない歩の量は入れない。
    c1s：s_k の曲線（0..M）。cms：st_k の曲線（1..M）。scells：s_k の cells（0..M）"""
    import numpy as np
    yuu = lambda c: bool(np.isfinite(c).all())
    A0 = A1.Curve(c1s[0]).A if yuu(c1s[0]) else None
    out, prev = [], None
    for k in range(C["M"] + 1):
        q = {}; new = A1.Curve(c1s[k]) if yuu(c1s[k]) else None
        if new is not None:
            q["shape"] = A1.shape(new, C["R"])
            if A0 is not None: q["area"] = abs(new.A / A0 - 1)
            if k and prev is not None and yuu(cms[k - 1]):
                old = prev; shift = np.array(scells[k]) - np.array(scells[k - 1])
                if shift.any(): old = A1.Curve(prev.c - complex(int(shift[0]), int(shift[1])) / C["N"])
                p = A1.pressure_q(old, A1.Curve(cms[k - 1]), new, A1.Curve((old.c + c1s[k]) / 2))
                q["p_RA"] = abs(p * math.sqrt(prev.A / math.pi) - 1); q["p_R"] = abs(p * C["R"] - 1)
        out.append(q); prev = new
    return out


def nan_basho(d, C):
    """log の頭と使う欄、状態の配列の、NaN・無限の在る欄と歩の全部を 1 つの字にする。無ければ空の字"""
    import numpy as np
    at = {}          # 欄の名 -> 歩の並び（歩の無い欄は空）

    def oku(n, k=None):
        v = at.setdefault(n, [])
        if k is not None: v.append(k)

    for r in log_rows(d):
        if isinstance(r.get("head"), dict):
            for n in A2.head_miru(r["head"], C, None)[1]: oku(n)
        q = r.get("rec")
        if isinstance(q, dict):
            f = A2.Fields(); A2.jotai_ran(f, q)
            if q.get("k") != 0: A2.ayumi_ran(f, q)
            k = q.get("k")
            for n in f.nan: oku(n, k if isinstance(k, int) else None)
        if "done" in r:
            f = A2.Fields(); f(r, "E_next", 0)
            for n in f.nan: oku("終わりの行の " + n)
    for k in range(C["M"] + 1):
        for head in ("s", "st") if k else ("s",):
            path = f"{d}/{head}_{k:03d}.npz"
            if not os.path.isfile(path): continue
            try: q = A2.load_state(path)
            except Bad: continue          # 読めないことは、札の側が言う
            for n, v in q.items():
                if v.dtype.kind in "fc" and not np.isfinite(v).all(): oku(f"状態 {head} の {n}", k)

    def haba(ks):
        o = []
        for k in sorted(set(ks)):
            if o and k == o[-1][1] + 1: o[-1][1] = k
            else: o.append([k, k])
        return "、".join(str(a) if a == b else f"{a}〜{b}" for a, b in o)

    return "・".join(n + (f"（歩 {haba(ks)}）" if ks else "") for n, ks in at.items())


def nan_soto(d, C):
    """NaN・無限の在る段 4 の 1 本。(有限の歩の 量 − 線 の最大 {"7": …, "8": …}, 確かめられない訳の並び)。
    訳が在る（頭の数の欄か log の cells が有限でない）時は、線の外が在っても行 1（8232694164 の 2）。
    欄の欠け・形の異常・頭の違い・ファイルと照らしの違いが 1 つでも在れば両方とも空（行 1 のまま）。moto は NaN が在るとこの照らしの一部を飛ばすので、ここで全部を当てる。
    照らしは、有限でない値を違いに数えない"""
    f = A2.Fields(); M = C["M"]; yuu = math.isfinite; nashi = ({}, [])
    q = A2.read_log(d, C, KOTEI_SHA, dict(status="INVALID", why="", hyou_ok=False, data=None, C=C))
    if isinstance(q, dict): return nashi          # NOT RUN・died
    rows, head, hnan, chigai, ijou = q
    recs, nai, ok = A2.check_steps(rows, C)
    if chigai or ijou or nai or not ok or head_tashi(rows): return nashi
    A2.check_lines(rows)
    f([r for r in rows if "done" in r][0], "E_next", 0)
    state = [A2.jotai_ran(f, r) for r in recs]; steps, cells = [], []
    for r in recs[1:]:          # ok なので、recs[0] が歩 0
        s, ce = A2.ayumi_ran(f, r); steps.append(s); cells.append(ce)
    if f.lack or any(len(r["cells"]) > 2 for r in recs[1:]): return nashi
    files = [f"s_{i:03d}.npz" for i in range(M + 1)] + [f"st_{i:03d}.npz" for i in range(1, M + 1)]
    if any(not os.path.isfile(f"{d}/{n}") for n in files): return nashi
    if any(re.fullmatch(r"st?_.*\.npz", n) and n not in files for n in os.listdir(d)): return nashi
    curves, scells, bad = A2.read_states(d, C, A2.Fields())
    if bad: return nashi
    dg = A2.check_deguchi(d, C)
    if dg.get("gate_sha256") != A1.sha_file(d + "/gate.jsonl") or dg.get("commit") != HAN: return nashi
    A2.check_gate(d, C)
    if any(yuu(s["work"]) and s["work"] != 0 for s in steps): return nashi
    if any(yuu(s["sg"]) and not math.isclose(s["sg"], C["gamma"], rel_tol=1e-12) for s in steps): return nashi
    if len(scells) != M + 1 or any(yuu(y) and x != y for a, b in zip(scells, [[0, 0]] + cells) for x, y in zip(a, b)): return nashi
    import numpy as np
    for c, s in zip(curves, state):
        if np.isfinite(c).all() and yuu(s["area"]) and not abs(A1.Curve(c).A - s["area"]) <= 1e-9 * abs(s["area"]): return nashi
    c0 = curves[0]; B_N = None
    if bn_gyou(d) >= 2: return nashi
    with open(d + "/bn.json", encoding="utf-8") as h: b = json.load(h)
    if b.get("name") != C["name"]: return nashi
    kaita = float(b["B_N"])
    if np.isfinite(c0).all():          # 始めの曲線が有限でなければ、B_N は出せず、|u|_rho の線は当てない
        if hashlib.sha256(c0.tobytes()).hexdigest() != str(head["start_sha256"]).lower(): return nashi
        A2.check_start(c0, C); B_N = A1.bn_value(c0, C["gamma"])
        if not math.isclose(kaita, B_N, rel_tol=1e-12): return nashi
    lim = math.sqrt(C["gamma"] / (C["heavy"] * C["R"])) / 1000; v7 = []
    for r in recs:
        if B_N is not None and yuu(r["u_rho"]): v7.append(r["u_rho"] - 1.02 * B_N)
        v7 += [r[n] - lim for n in ("umax_L", "umax_H") if yuu(r[n])]          # 2 つの速さは別に見る（max は NaN の順で替わる）
    cms = [A2.load_state(f"{d}/st_{k:03d}.npz")["cm"] for k in range(1, M + 1)]
    v8 = [s[key] - v for s in curve_ayumi(curves, cms, scells, C) for key, v in SEN8.items() if key in s and yuu(s[key])]
    atama = (["頭の数の欄（" + "・".join(hnan) + "）"] if hnan else []) + (["log の cells"] if not all(yuu(v) for ce in cells for v in ce) else [])
    return {k: max(v) for k, v in (("7", v7), ("8", v8)) if v}, atama


def nan_miru(d, C):
    """8219544969 の 1。(NaN の欄と歩の字, 有限の歩の 量 − 線 の最大, 確かめられない訳)。NaN・無限が無ければ None"""
    try: basho = nan_basho(d, C)
    except Exception: return None
    if not basho: return None
    try: atai, atama = nan_soto(d, C)
    except Exception: atai, atama = {}, []          # 照らせない物は、欠けか形の異常（行 1）
    return basho, atai, atama


def read_48(d, name):
    """段 4 の 1 本。状態まで読む（moto の段 2 の読み）。使えない走りは、NaN・無限と線の外も見る"""
    r = _read_48(d, name)
    if r["status"] == "INVALID":
        x = nan_miru(d, r["C"])
        if x: r = dict(r, nan=x)
    t = sorted(os.path.basename(p) for p in T_NASHI if os.path.dirname(p) == d)
    if t: r = dict(r, t_nashi=t)
    return r


def _read_48(d, name):
    C = A2.consts(name)
    try:
        r = dict(A2.read_run(d, name, KOTEI_SHA), C=C)
        if r["status"] != "OK": return r
        waru = head_tashi(log_rows(d))
        with open(d + "/deguchi.json", encoding="utf-8") as h: dg = json.load(h)
        if dg.get("commit") != HAN: waru.append("deguchi.json の版が 518dbfa2 でないか無い")
        files = {f"s_{i:03d}.npz" for i in range(C["M"] + 1)} | {f"st_{i:03d}.npz" for i in range(1, C["M"] + 1)}
        soto = sorted(n for n in os.listdir(d) if re.fullmatch(r"st?_.*\.npz", n) and n not in files)
        if soto: waru.append("歩の外の状態のファイル：" + "・".join(soto[:8]))
        if bn_gyou(d) >= 2: waru.append("bn.json が 2 行以上")
        if waru: r = dict(r, sen=sen_atai(r["data"], C))          # 行 1 にしても、数えた線の値は出す（8232694164 の 7）
        return otosu(r, waru)
    except Exception as e: return dict(status="INVALID", why="読めないか欠け：" + type(e).__name__, hyou_ok=False, data=None, C=C)


def read_mae(d, name, en):
    """前の段の 1 本。開くのは log と deguchi.json だけ。en：床 F に要る歩の欄も取る"""
    C = A2.consts(name); stage = {24: 1, 36: 2}.get(C["N"]); han = han_miru(d, stage) if stage else []
    r = _read_mae(d, name, en, C)
    if han: r = dict(otosu(r, han), han=han)
    return r


def _read_mae(d, name, en, C):
    try:
        r = dict(A2.read_dan1(d, name, KOTEI_SHA), C=C)
        if r["status"] != "OK": return r
        rows = log_rows(d); waru = head_tashi(rows)
        if en:
            f = A2.Fields(); recs = A2.check_steps(rows, C)[0]
            steps = [A2.ayumi_ran(f, q)[0] for q in recs if q.get("k") != 0]
            if f.lack: waru.append("欄の欠け：" + f.ji(f.lack))
            if f.nan: waru.append("NaN か無限の数：" + f.ji(f.nan))
            r["data"] = dict(r["data"], steps=steps)
        return otosu(r, waru)
    except Exception as e: return dict(status="INVALID", why="読めないか欠け：" + type(e).__name__, hyou_ok=False, data=None, C=C)


def keys():
    """使う走りの全部：名 -> (段, 読み方)。読み方は "48"・True（歩の欄も）・False"""
    o = {f"S0_{d}_24_1": (1, False) for d in "lh"}
    o.update({f"S2_{d}_24_{p}": (1, False) for d, p in DP}); o.update({f"S2_{d}_36_{p}": (2, True) for d, p in DP})
    o.update({f"S0_{d}_48_1": (3, False) for d in "lh"}); o.update({n: (4, "48") for n in NAMES})
    return o


def load_one(d, name, how):
    return read_48(d, name) if how == "48" else read_mae(d, name, how)


def load(outs, oki=None):
    """oki：okiba の返り。段 4 の置き場の違いは 6 本を開かずに行 1、段 1・2 の置き場の版の違いはその段の走りを行 1 にする"""
    hajime, han = (oki["hajime"], oki["han"]) if oki else ("", {})
    o = {}
    for n, (s, how) in keys().items():
        if how == "48" and hajime: o[n] = dict(status="INVALID", why=hajime + "（開かずに行 1）", hyou_ok=False, data=None, C=A2.consts(n)); continue
        r = load_one(os.path.join(outs[s], SUB[s], n), n, how)
        if s in han: r = dict(otosu(r, [han[s]]), han=r.get("han", []) + [han[s]])
        o[n] = r
    return o


# ---------------- 語 ----------------
def invalid_24(name):
    return (f"INVALID：P 統括へ出す。格子 24 の {name} の |u|_rho が、時刻 .25 まででは 1e-11 以下、全部の歩では超える"
            "（行 2 の時刻の幅は、値の後に決めない。8216735454 の 3）")


def mado_dake(r):
    """格子 24 の走り r（読めた物）：時刻 .25 まででだけ 1e-11 以下になるか"""
    return r["status"] == "OK" and top(r) <= MARUME < top(r, True)


def run_word(l7, l8, zero24, mugen, mado=None):
    """走り 1 本。zero24：格子 24 の相手の全部の歩の最大が 1e-11 以下（相手が読めなければ None）。mado：時刻 .25 まででだけ 1e-11 以下の相手の名。(row, word, note)"""
    out = [k for k, v in (("7", l7), ("8", l8)) if v["pass"] is False]
    ato = ("。有限でない数：" + "・".join(mugen)) if mugen else ""
    if out: return 4, "未達", "線 " + "・".join(out) + " の外" + ("。" + invalid_24(mado) if mado else "") + ato
    if mado: return 1, "判定不能", invalid_24(mado) + ato
    if zero24: return 2, "判定不能", "試しにならない（同じ滴・位置の格子 24 の |u|_rho が 1e-11 以下）" + ato
    if mugen: return 10, "判定不能", "それ以外：" + "・".join(mugen) + " が有限でない"
    return None, None, "語はまだ出ない。線 7・8 は内（合格の語ではない）" + ("。格子 24 の相手が読めず、行 2 は見ていない" if zero24 is None else "")


def pair_word(a, b, nc, nf, z_mado, z_zen, F, aite=""):
    """次数の 1 組。a・b：粗・細の時刻 .25 までの最大。z_mado・z_zen：格子 24 の相手 aite の、時刻 .25 までと全部の歩の最大。F：細の床"""
    slope = math.log(a / b) / math.log(nf / nc) if a > 0 and b > 0 else None
    o = dict(row=None, word=None, state=None, so=a, komaka=b, katamuki=slope, komaka_wari_F=b / F if math.isfinite(F) and F > 0 else None)
    ato = "" if math.isfinite(F) else "。有限でない数：床 F"
    if z_zen <= MARUME: return dict(o, row=2, word="判定不能", state="試しにならない" + ato)
    if z_mado <= MARUME: return dict(o, row=1, word="判定不能", state=invalid_24(aite) + ato)
    if b <= MARUME: return dict(o, state="丸めに届いた" + ato)
    if not math.isfinite(F): return dict(o, row=10, word="判定不能", state="床 F が有限でない")
    if b < 100 * F: return dict(o, row=5, word="判定不能", state="読めない")
    if a > 0 and math.log(a / b) / math.log(nf / nc) >= MIGIWA: return dict(o, state="1.8 以上")
    return dict(o, row=6, word="未達", state="1.8 より小さい")


def top(r, zenbu=False):
    s = r["data"]["state"]; return max(q["u"] for q in (s if zenbu else s[:r["C"]["M"] // 4 + 1]))


def yuka(data, C, upto):
    try: F = A1.residual_sum(data, C, upto)
    except (OverflowError, ValueError): return math.inf
    return math.inf if math.isnan(F) else F


def koutou(data):
    v = [A1.identity(dict(steps=[s])) for s in data["steps"]]; return max(v) if all(map(math.isfinite, v)) else math.inf


def fin(v):
    return v if v is not None and math.isfinite(v) else None


def nan_soto_ga_miru(r):
    """頭の数の欄か log の cells が有限でない走りで、有限の数の線の外が見えた線の名（8232694164 の 2）"""
    if "nan" not in r or not r["nan"][2]: return []
    return [k for k, w in r["nan"][1].items() if w > 0]


def judge_run(name, reads):
    r = reads[name]; C = r["C"]; _, d, _, p = name.split("_"); aite = f"S2_{d}_24_{p}"; s24 = reads[aite]
    o = dict(status=r["status"], hyou_ok=r["hyou_ok"], row=None, word=None, note=r["why"], lines={k: {"pass": None, "worst": None} for k in ("7", "8")})
    t_ato = ("。状態の t に有限でない数（使わない配列。読む）：" + "・".join(r["t_nashi"][:8]) + (f" ほか {len(r['t_nashi']) - 8}" if len(r["t_nashi"]) > 8 else "")) if r.get("t_nashi") else ""
    han_ato = f"使う段 1 の走り {aite} の頭の 17 ファイルか版が違う（P 統括へ出す。8232694164 の 5）" if s24.get("han") else ""
    if r["status"] != "OK":
        o["row"], o["word"] = 1, "判定不能"
        for k, w in r.get("sen", {}).items(): o["lines"][k] = sen_ran(w, False)
        if "nan" in r:          # 8219544969 の 1：有限の数で線の外が在れば行 4。無ければ行 1 のまま
            basho, atai, atama = r["nan"]; o["note"] += "。NaN か無限の欄と歩：" + basho
            for k, w in atai.items(): o["lines"][k] = sen_ran(w, not atama and w > 0)          # NaN が在るので、内（pass が真）とは書かない
            soto = [k for k, w in atai.items() if w > 0]
            if atama and soto:
                o["note"] = "P 統括へ出す：有限の数で線 " + "・".join(soto) + " の外が見えたが、" + "・".join(atama) + " が有限でないので行 1（8232694164 の 2）。" + o["note"]
            elif soto:
                o["row"], o["word"], why = run_word(o["lines"]["7"], o["lines"]["8"], None, [], aite if mado_dake(s24) else None)
                o["note"] = why + "。" + o["note"]
        if han_ato: o["note"] += "。" + han_ato
        o["note"] += t_ato
        return o
    data = r["data"]; st, cq, half = data["state"], data["curve"], C["M"] // 2; u, spd = [q["u"] for q in st], [q["spd"] for q in st]
    o["lines"] = {k: sen_ran(w) for k, w in sen_atai(data, C).items()}
    F, ident = yuka(data, C, C["M"] // 4), koutou(data); mugen = [n for n, v in (("Σe_n", F), ("恒等式の差", ident)) if not math.isfinite(v)]
    zero = top(s24, True) <= MARUME if s24["status"] == "OK" else None
    o["row"], o["word"], o["note"] = run_word(o["lines"]["7"], o["lines"]["8"], zero, mugen, aite if mado_dake(s24) else None)
    if han_ato:          # 行 4（確かめられた走りの線の外）は弱めない
        if o["row"] == 4: o["note"] += "。" + han_ato
        else: o["row"], o["word"], o["note"] = 1, "判定不能", han_ato + (("。有限でない数：" + "・".join(mugen)) if mugen else "")
    o["note"] += t_ato
    if o["row"] == 1: o["status"] = "INVALID"
    early = max(spd[:half + 1]); hi = max(spd[half:]) / early if early > 0 else None
    if hi is not None and hi > 1.1: o["note"] += "。後の半分で大きい（速さの最大。記録だけ）"
    if (cq["p_RA"] <= SEN8["p_RA"]) != (cq["p_R"] <= SEN8["p_R"]): o["note"] += "。圧力の 2 つの式が割れた"
    if data["cells"] or cq["moved"]: o["note"] += f"。ずらした数 cells が 0 でない歩：{data['cells'][:5]}、替わった歩：{cq['moved'][:5]}"
    o.update(u_rho_max=max(u), u_rho_max_k=u.index(max(u)), hayasa_max=max(spd), B_N=data["B_N"], u_wari_BN=max(u) / data["B_N"] if data["B_N"] > 0 else None,
             menseki_max=cq["area"], katachi_max=cq["shape"], p_RA_max=cq["p_RA"], p_nominalR_max=cq["p_R"], sum_e_n=fin(F), ident_dn_max=fin(ident), kouhan_wari_zenhan=fin(hi),
             nensei_jikan_no_bai={"重い相": C["T"] * C["mu"] / C["heavy"] / (2 * C["R"]) ** 2, "軽い相": C["T"] * C["mu"] / min(C["rL"], C["rH"]) / (2 * C["R"]) ** 2})
    return o


def judge_pair(d, p, nc, nf, reads):
    """次数の 1 組（nc → nf）"""
    if nf == 60: return dict(row=1, word="判定不能", state="流していない（段 5。この台本は読まない）")
    s0 = f"S0_{d}_{24 if nf == 36 else 48}_1"; need_ = [f"S2_{d}_{nc}_{p}", f"S2_{d}_{nf}_{p}", f"S2_{d}_24_{p}", s0]
    nai = [f"{n}（{reads[n]['status']}）" for n in dict.fromkeys(need_) if reads[n]["status"] != "OK"]
    if nai: return dict(row=1, word="判定不能", state="入力が無い：" + "・".join(nai))
    c, f, z, e = (reads[n] for n in need_); zan = yuka(f["data"], f["C"], f["C"]["M"] // 4); ten = 10 * top(e); F = zan + ten
    o = pair_word(top(c), top(f), nc, nf, top(z), top(z, True), F, f"S2_{d}_24_{p}")
    return dict(o, F=fin(F), sum_e_n=fin(zan), S0_10bai=ten, S0=s0)


def sheet_word(runs, pairs):
    every = {**runs, **pairs}
    hit = [n for n, r in every.items() if r["word"] == "未達"]; fu = [n for n, r in every.items() if r["word"] == "判定不能"]
    nokori = "波が流れない間、(イ)・G4・項目 16 は判定不能"
    if hit: return dict(word="未達", units=hit, rows=sorted({every[n]["row"] for n in hit}), hantei_funou=fu, note="48→60 の組は無い。" + nokori)
    return dict(word=None, units=[], rows=[], hantei_funou=fu, note="語はまだ出ない。48→60 の組が無い。" + nokori)


def han_gyou(han):
    """han：走りの名 -> 違いの字の並び。P 統括へ出す行"""
    return ["段 1・2 の走りの頭の 17 ファイルか版が違う（使う単位は行 1。8232694164 の 5）：" + "・".join(f"{n}（{'／'.join(dict.fromkeys(v))}）" for n, v in han.items())] if han else []


def kekka_gyou(go, pairs):
    """結果の投稿に写せる行（8232694164 の 1）。読み直した格子 36 が行 5 の時だけ"""
    each = []
    for n in yomenai36(go):
        _, d, _, p = n.split("_"); k = f"S2_{d}_{p}_24-36"
        each.append(f"{n}（組 {k} は行 {pairs[k]['row']}）")
    if not each: return []
    return ["読み直した格子 36 の走りが行 5「次数は読めない」：" + "・".join(each) + "。前の読みの投稿 8162338497 には行 5 の有無が書かれていない"]


def judge(reads, oki=None):
    runs = {n: judge_run(n, reads) for n in NAMES}
    pairs = {f"S2_{d}_{p}_{nc}-{nf}": judge_pair(d, p, nc, nf, reads) for d, p in DP for nc, nf in ((24, 36), (36, 48), (48, 60))}
    soto = [n for n, q in pairs.items() if q["row"] == 6]
    line6 = {"pass": False if soto else None, "soto": soto}          # 3 組の全部が読めるまで true にしない
    mae = {n: dict(status=reads[n]["status"], why=reads[n]["why"]) for n in keys() if n not in NAMES}
    he = [f"S2_{d}_24_{p}" for d, p in DP if mado_dake(reads[f"S2_{d}_24_{p}"])]          # INVALID として P 統括へ出す走り
    sheet = sheet_word(runs, pairs)
    if he: sheet["note"] += "。INVALID：P 統括へ出す（格子 24 が時刻 .25 まででだけ 1e-11 以下）：" + "・".join(he)
    hoka = []          # ほかに P 統括へ出す行
    if oki and oki["hajime"]:
        hoka.append(f"段 4 の置き場の記録が違う（{oki['hajime']}）：6 本を行 1。読み直しの前に P 統括へ出す（8216735454 の 7、8232694164 の 6）")
        sheet["note"] += "。" + hoka[-1]
    hoka += [f"{n}：有限の数で線 {'・'.join(nan_soto_ga_miru(reads[n]))} の外が見えたが、行 1（頭の数の欄か log の cells が有限でない。8232694164 の 2）" for n in NAMES if nan_soto_ga_miru(reads[n])]
    han = {n: reads[n]["han"] for n in keys() if reads[n].get("han")}
    t = sorted(os.path.basename(os.path.dirname(p)) + "/" + os.path.basename(p) for p in T_NASHI)
    return dict(runs=runs, jisuu=pairs, line6=line6, mae_no_dan=mae, p_toukatsu_e=he, p_toukatsu_hoka=hoka, dan12_han=han, jotai_t_nashi=t, sheets={"S": sheet})


def main(out1, out2, out3, out4, kotei_path, table_path, out):
    ok = gate()          # 走りの場所を見る前
    if sha_file(table_path) != A2.HYOU_SHA: raise SystemExit("渡された表が、固定の表（f3e581bf）と違う：何も読まない")
    if sha_file(kotei_path) != KOTEI_SHA: raise SystemExit("渡された kotei980.json が、走りの版の物と違う：何も読まない")
    with open(kotei_path, encoding="utf-8") as h: kotei = json.load(h)
    A2.check_kotei(kotei)
    outs = {1: out1, 2: out2, 3: out3, 4: out4}; oki = okiba(outs)
    go = mae_go(outs, kotei); terasu(go)          # 段 4 の走りを読む前
    j = judge(load(outs, oki), oki)
    for s, names in ((1, A1.NAMES["S"]), (2, A2.NAMES["S"])):          # 段 4 の単位が使わない段 1・2 の走り（S1・S3）も、頭と版を見る
        for n in names:
            if n in keys(): continue
            v = han_miru(os.path.join(outs[s], SUB[s], n), s) + ([oki["han"][s]] if s in oki["han"] else [])
            if v: j["dan12_han"][n] = v
    j["p_toukatsu_hoka"] += han_gyou(j["dan12_han"])
    q = dict(inputs=dict(hyou=HYOU, hyou_sha256=A2.HYOU_SHA, nagashita={"1": NAGASHITA[1], "2": NAGASHITA[2], "3": NAGASHITA[3], "4": HAN}, kotei_sha256=KOTEI_SHA, yurushi=ok,
                         kime="8216735454・8219544969・8232694164", mae_no_yomi=["8142822134", "8162338497", "8216643985"]), mae_no_go={n: list(v) for n, v in go.items()},
             kekka_ni_utsusu=kekka_gyou(go, j["jisuu"]), **j)
    s = json.dumps(q, ensure_ascii=False, indent=1, allow_nan=False)
    with open(out, "w", encoding="utf-8") as h: h.write(s + "\n")
    print("written")
    if q["p_toukatsu_e"]: print("P 統括へ出す（INVALID）：" + "・".join(q["p_toukatsu_e"]))
    for l in q["p_toukatsu_hoka"]: print("P 統括へ出す：" + l)
    for l in q["kekka_ni_utsusu"]: print("結果の投稿へ：" + l)


if __name__ == "__main__":
    if len(sys.argv) != 8: raise SystemExit("使い方：yomi_s45_a.py <OUT1> <OUT2> <OUT3> <OUT4> <kotei980.json> <表 980_LINES.md> <out.json>")
    main(*sys.argv[1:])
