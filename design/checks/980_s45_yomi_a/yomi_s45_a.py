"""#980 段 4 の走りまでを読む台本（a）：止まった形 S の、S2 の格子 48 の 6 本（1 区間 64 点、1280 歩、時刻 1）と、線 6 の 24→36・36→48。
yomi_s45_a.py <OUT1> <OUT2> <OUT3> <OUT4> <kotei980.json> <表 980_LINES.md> <out.json>
  OUT1・OUT2・OUT3・OUT4：段 1〜4 の走りの置き場（走りは OUT1/dan1、OUT2/dan2、OUT3/hon、OUT4/hon の下）。
根拠：固定の表 980_LINES.md（f3e581bf）の 0・1.3・1.4・3.3・4 節、元の紙 V_980_sen.md（90b9e078）の 0 節と 2 節の語の表。記録の形：走りの台本の版 518dbfa2 の字。
読む所と式は、段 1・段 2 の台本 a の写し（../980_s48_yomi_a/moto。SHA-256 を固定）の関数をそのまま呼ぶ。
段 5（格子 60）は読まない。36→48 の次の組 48→60 の 6 つは「流していない」と置く。
初めに open_gate の require_open を段 1〜4 の組の全部で呼ぶ。1 つでも許しが無ければ、走りの場所を見ずに止まる。飛ばす口は無い。
次に置き場の記録（OUT4/hajime.json の段の番号と版、OUT1〜3/deguchi.json の版と表）を照らす。違えば走りを読まずに止まる。

数え方の単位（元の紙 0 節）
  走り（6）：大きさの線。全部の歩（k = 0..1280）
    線 7：|u|_rho ≤ 1.02 B_N かつ 速さの最大 ≤ U_sigma/1000
    線 8：面積の外れ ≤ 1e-12、形の外れ ≤ 1e-5、圧力の跳びの外れ ≤ 1e-6（R_A の式と名目の R の式の両方が内の時だけ内）
  次数（滴 2 × 位置 3 × 隣の格子 3 組）：線 6。値は時刻 .25 まで（k ≤ M/4）の |u|_rho の最大
    傾き ln(粗/細)/ln(N細/N粗) ≥ 1.8。細 ≤ 1e-11 は「丸めに届いた」で通す。1e-11 < 細 < 100F は読めない。
    F = Σ e_n（細の走りの k = 1..M/4）＋ 10 ×〔同じ滴の S0 の、細の格子以下で一番細かい走り（36 には格子 24、48 には格子 48）の |u|_rho の最大（時刻 .25 まで）〕
語（元の紙 2 節の表を、単位ごとに上から）
  行 1 判定不能：使う走りが NOT RUN か INVALID
  行 2 判定不能：同じ滴・位置の S2 の格子 24 の |u|_rho ≤ 1e-11
  行 4 未達　　：走りの線 7 か 8 の外
  行 5 判定不能：次数が読めない
  行 6 未達　　：傾きが 1.8 より小さい
  行 10 判定不能：F か恒等式の差が有限でない
  当たらなければ語は出ない（row・word は null）。合格の語は出さない。
組の語（この読みの分）：未達が 1 つでも在れば未達。無くて、表の字で決まらない単位（word = 未決）が在れば null。どちらも無ければ判定不能（48→60 を流していない）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import hashlib, importlib.util, json, math, re

HERE = os.path.dirname(os.path.abspath(__file__))
MOTO_DIR = os.path.join(HERE, "..", "980_s48_yomi_a", "moto")
MOTO = {"yomi_a.py": "9411d1097d6af5b41b598182241957439c943ad18b64bfbbbf71c9c2be5cd054", "yomi_a2.py": "3a288f80fc545ad7c4581ffe7cdc1be712db38af9668a7a7dc0e93b12c0fdd08"}
HYOU = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
GROUPS = ("980-S-dan1", "980-S-dan2", "980-S-dan3", "980-S-dan4")          # 段 4 の組の名は、前の段の名の並びからの当て（README の決まらない所）
HAN = "518dbfa25892275e9ebfa3f620d37662d68449bc"          # 段 4 の走りの版
NAGASHITA = {1: "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9", 2: "d9b645a3293e7c3847b9e080009188883f1d69bc", 3: "8447b7bf1919a3bd4ec98f63eade618fbfc094cc"}
SUB = {1: "dan1", 2: "dan2", 3: "hon", 4: "hon"}
KOTEI_SHA = "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d"
# 頭の sha256 の欄。8447b7bf の台本の値の写し。下の 17 ファイルは 7b53d457・8447b7bf・518dbfa2 の間で替わっていない（git diff の名で確かめた）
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


# ---------------- 門 ----------------
def gate():
    """許しが 1 つでも無ければ SystemExit。返すのは、組ごとの許しの commit"""
    mod = _load(os.path.join(HERE, "..", "..", "..", "tools", "ops", "open_gate.py"), "open_gate")
    return {g: mod.require_open(HYOU, g) for g in GROUPS}


def okiba(outs):
    """置き場の記録の照らし：段の番号・版・表。違えば走りを読まずに止まる"""
    def yomu(f):
        try:
            with open(f, encoding="utf-8") as h: q = json.load(h)
        except (OSError, ValueError) as e: raise SystemExit(f"置き場の記録が読めない（{os.path.basename(f)}、{type(e).__name__}）：走りは読まない")
        if not isinstance(q, dict): raise SystemExit("置き場の記録の形が違う：走りは読まない")
        return q
    q = yomu(os.path.join(outs[4], "hajime.json"))
    if q.get("dan") != 4: raise SystemExit("OUT4/hajime.json の段の番号が 4 でない：走りは読まない")
    if q.get("commit") != HAN: raise SystemExit("OUT4/hajime.json の版が 518dbfa2 でない：走りは読まない")
    for i in (1, 2, 3):
        q = yomu(os.path.join(outs[i], "deguchi.json"))
        if q.get("commit") != NAGASHITA[i]: raise SystemExit(f"OUT{i}/deguchi.json の版が、段 {i} を流した版と違う：走りは読まない")
        if q.get("hyou") != A2.HYOU_SHA: raise SystemExit(f"OUT{i}/deguchi.json の表の SHA-256 が違う：走りは読まない")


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


def read_48(d, name):
    """段 4 の 1 本。状態まで読む（moto の段 2 の読み）"""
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
        return otosu(r, waru)
    except Exception as e: return dict(status="INVALID", why="読めないか欠け：" + type(e).__name__, hyou_ok=False, data=None, C=C)


def read_mae(d, name, en):
    """前の段の 1 本。開くのは log と deguchi.json だけ。en：床 F に要る歩の欄も取る"""
    C = A2.consts(name)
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


def load(outs):
    return {n: load_one(os.path.join(outs[s], SUB[s], n), n, how) for n, (s, how) in keys().items()}


# ---------------- 語 ----------------
def run_word(l7, l8, zero24, mugen):
    """走り 1 本。zero24：格子 24 の相手の最大が 1e-11 以下（相手が読めなければ None）。(row, word, note)"""
    out = [k for k, v in (("7", l7), ("8", l8)) if v["pass"] is False]; soto = "線 " + "・".join(out) + " の外"
    if zero24 and out: return None, "未決", "行 2（格子 24 が 1e-11 以下）と行 4（" + soto + "）の両方に当たる。表の上からの順は行 2、歩の線の字は行 4。主の決めが要る"
    if zero24: return 2, "判定不能", "試しにならない（同じ滴・位置の格子 24 の |u|_rho が 1e-11 以下）"
    if out: return 4, "未達", soto
    if mugen: return 10, "判定不能", "それ以外：" + "・".join(mugen) + " が有限でない"
    return None, None, "語はまだ出ない。線 7・8 は内（合格の語ではない）" + ("。格子 24 の相手が読めず、行 2 は見ていない" if zero24 is None else "")


def pair_word(a, b, nc, nf, z_mado, z_zen, F):
    """次数の 1 組。a・b：粗・細の時刻 .25 までの最大。z_mado・z_zen：格子 24 の相手の、時刻 .25 までと全部の歩の最大。F：細の床"""
    slope = math.log(a / b) / math.log(nf / nc) if a > 0 and b > 0 else None
    o = dict(row=None, word=None, state=None, so=a, komaka=b, katamuki=slope, komaka_wari_F=b / F if math.isfinite(F) and F > 0 else None)
    if z_zen <= MARUME: return dict(o, row=2, word="判定不能", state="試しにならない")
    if z_mado <= MARUME: return dict(o, word="未決", state="格子 24 の最大が、時刻 .25 まででは 1e-11 以下、全部の歩では超える。行 2 の時刻の幅は表の字に無い")
    if b <= MARUME: return dict(o, state="丸めに届いた")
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


def judge_run(name, reads):
    r = reads[name]; C = r["C"]; _, d, _, p = name.split("_"); s24 = reads[f"S2_{d}_24_{p}"]
    o = dict(status=r["status"], hyou_ok=r["hyou_ok"], row=None, word=None, note=r["why"], lines={k: {"pass": None, "worst": None} for k in ("7", "8")})
    if r["status"] != "OK": o["row"], o["word"] = 1, "判定不能"; return o
    data = r["data"]; st, cq, half = data["state"], data["curve"], C["M"] // 2; u, spd = [q["u"] for q in st], [q["spd"] for q in st]
    o["lines"]["7"] = A1.line(max(max(u) - 1.02 * data["B_N"], max(spd) - math.sqrt(C["gamma"] / (C["heavy"] * C["R"])) / 1000))
    o["lines"]["8"] = A1.line(max(cq[k] - v for k, v in SEN8.items()))
    F, ident = yuka(data, C, C["M"]), koutou(data); mugen = [n for n, v in (("Σe_n", F), ("恒等式の差", ident)) if not math.isfinite(v)]
    zero = top(s24, True) <= MARUME if s24["status"] == "OK" else None
    o["row"], o["word"], o["note"] = run_word(o["lines"]["7"], o["lines"]["8"], zero, mugen)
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
    o = pair_word(top(c), top(f), nc, nf, top(z), top(z, True), F)
    return dict(o, F=fin(F), sum_e_n=fin(zan), S0_10bai=ten, S0=s0)


def sheet_word(runs, pairs):
    every = {**runs, **pairs}; miketsu = [n for n, r in every.items() if r["word"] == "未決"]
    hit = [n for n, r in every.items() if r["word"] == "未達"]
    nokori = "前の段の走りの語（S0・S1・S2 の格子 24・36・S3）はここで数え直さない。波が流れない間、(イ) と G4 は判定不能"
    if hit: return dict(word="未達", units=hit, rows=sorted({every[n]["row"] for n in hit}), miketsu=miketsu, note=nokori)
    if miketsu: return dict(word=None, units=[], rows=[], miketsu=miketsu, note="表の字で決まらない単位が在る。主の決めが要る。" + nokori)
    fu = [n for n, r in every.items() if r["word"] == "判定不能"]
    return dict(word="判定不能" if fu else None, units=fu, rows=sorted({every[n]["row"] for n in fu}), miketsu=[], note="未達の単位は無い。48→60 は流していない。" + nokori)


def judge(reads):
    runs = {n: judge_run(n, reads) for n in NAMES}
    pairs = {f"S2_{d}_{p}_{nc}-{nf}": judge_pair(d, p, nc, nf, reads) for d, p in DP for nc, nf in ((24, 36), (36, 48), (48, 60))}
    soto = [n for n, q in pairs.items() if q["row"] == 6]
    line6 = {"pass": False if soto else None, "soto": soto}          # 3 組の全部が読めるまで true にしない
    mae = {n: dict(status=reads[n]["status"], why=reads[n]["why"]) for n in keys() if n not in NAMES}
    return dict(runs=runs, jisuu=pairs, line6=line6, mae_no_dan=mae, sheets={"S": sheet_word(runs, pairs)})


def main(out1, out2, out3, out4, kotei_path, table_path, out):
    ok = gate()          # 走りの場所を見る前
    if sha_file(table_path) != A2.HYOU_SHA: raise SystemExit("渡された表が、固定の表（f3e581bf）と違う：何も読まない")
    if sha_file(kotei_path) != KOTEI_SHA: raise SystemExit("渡された kotei980.json が、走りの版の物と違う：何も読まない")
    with open(kotei_path, encoding="utf-8") as h: A2.check_kotei(json.load(h))
    outs = {1: out1, 2: out2, 3: out3, 4: out4}; okiba(outs)
    q = dict(inputs=dict(hyou=HYOU, hyou_sha256=A2.HYOU_SHA, nagashita={"1": NAGASHITA[1], "2": NAGASHITA[2], "3": NAGASHITA[3], "4": HAN}, kotei_sha256=KOTEI_SHA, yurushi=ok), **judge(load(outs)))
    s = json.dumps(q, ensure_ascii=False, indent=1, allow_nan=False)
    with open(out, "w", encoding="utf-8") as h: h.write(s + "\n")
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 8: raise SystemExit("使い方：yomi_s45_a.py <OUT1> <OUT2> <OUT3> <OUT4> <kotei980.json> <表 980_LINES.md> <out.json>")
    main(*sys.argv[1:])
