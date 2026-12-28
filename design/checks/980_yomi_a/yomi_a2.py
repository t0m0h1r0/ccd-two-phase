"""#980 段 2（格子 36 の 16 本：M4 の a・b 6、c 2、S2 6、S3 2）の読みの台本（a）。
yomi_a2.py <dan1> <dan2> <kotei980.json> <表 980_LINES.md> <out.json>      （ほかに <out.json>.ho.json：M4 の毎歩の並び）
根拠：表 980_LINES.md（f3e581bf）、元の紙 V_980_sen.md（90b9e078）、補い 980_yomi_hosoku.md（5adf7ccf。線 8 の圧力）・980_hosoku_M4.md（81c87d07。M4 の止まった走り）。欄の名：980_dai（d9b645a3）。
記録を読む前に tools/ops/open_gate.py の require_open を紙ごとに呼ぶ。許しの無い紙は、走りが在るかも見ず、出力にも出さない。
S の紙は、行 5・線 6 の窓に段 1 の S0・S2（格子 24）の値が要るので、980-S-dan2 と 980-S-dan1 の両方の許しが要る。
線 1〜4・7・8・K_n・e_n・B_N・3 つの曲線の量の式は、yomi_a.py（段 1 の台本）の物をそのまま呼ぶ。ここに在るのは、組・設定の照らし・語。

走りの札（上から）：
（主の決め：980_awase/KETTEI_dan2.md、880f4b48 の決め 1〜46）
  記録が無い、終わりの行（done・died）が無い → NOT RUN → 判定不能（行 1）
  died が在る（書きかけの行も） → M4 は FAIL → 未達（行 2。訳も、頭の設定の違いも問わない）。S は INVALID → 判定不能（行 1）
  log の欄の欠け（頭の欄、歩の E・dsurf、歩 0 の E、長さの足りない欄、並びでない center・U も）・歩の欠け、歩の cells が 3 つ以上、done より前の読めない行 → INVALID（行 1）
  log の頭と使う欄に NaN・無限が在り、欄がそろう → M4 は FAIL → 未達（行 2。頭の値の違い、記録の形の異常、ファイルの欠けや照らしの違いが一緒でも。note に書く）。S は INVALID（行 1）
  頭の値の違い、記録の形の異常（done の行が 1 本でない・done の後の行・歩の行の重なりや余り・gate.jsonl の歩の並び）→ INVALID（行 1）
  ファイル・照らし（deguchi.json と gate_sha256 の欄、SHA-256、lines の行ほか）の欠けか違い → INVALID（行 1）
  状態のファイルに NaN・無限が在り、上の欠けが無い → M4 は FAIL → 未達（行 2）。S は INVALID（行 1）
  有限でない数は、札がどれでも note に書く。
段 1 で開くのは、名指した 8 本（S0 2、S2 の格子 24 6）の log と deguchi.json だけ。取る値は k と u_rho。
M4 の語：行 3（測りが何もしなかった）→ 4（ΣK_n）→ 5（線 1・1a・2・3・4 の外）→ 6（全部が内：条件付き）→ 8（それ以外：判定不能）。行 7（達成済み）は出さない。
S の語：行 4（線 7・8 の外：未達）→ S2 だけ：行 1（段 1 の相手が欠ける・止まる・NaN・頭や SHA-256 が違う）・2（格子 24 が 1e-11 以下）・5（読めない）・6（24→36 の傾きが 1.8 より小さい：未達）→ 語はまだ出ない。
  線 6 は、隣の格子 3 組のうち 36→48・48→60 が無いので「当てていない」（pass は null）。24→36 が読めて 1.8 より小さい時だけ false。S に合格の語（条件付き・達成済み）は出さない。
窓（S2、時刻 .25 まで＝格子 36 は 180 歩、24 は 80 歩）：F = Σe_n + 10 ×（同じ滴の S0、格子 24 の |u|_rho の最大）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import hashlib, importlib.util, json, math, re, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


A1 = _load(os.path.join(HERE, "yomi_a.py"), "yomi_a_dan1")
Bad, need = A1.Bad, A1.need

HYOU = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
HYOU_SHA = "2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7"
HOSOKU = ["5adf7ccf537ca751911363401934abc2381c1697", "81c87d073ee7c83ef76d64cc74f6dca28abdadfd"]
GROUPS = {"S": ("980-S-dan2", "980-S-dan1"), "M4": ("980-M4abc-dan2",)}
NAMES = {"M4": [f"MA_{d}_36_{p}" for p in "123" for d in "lh"] + ["MC_l_36_1", "MC_h_36_1"],
         "S": [f"S2_{d}_36_{p}" for p in "123" for d in "lh"] + ["S3_l_36_1", "S3_h_36_1"]}
DAN1 = ["S0_l_24_1", "S0_h_24_1"] + [f"S2_{d}_24_{p}" for p in "123" for d in "lh"]          # 窓と傾きの入力
LINES = ("1", "1a", "2", "3", "4", "5", "6", "7", "8")
# 表の 1.1・2.1 節の数（数の紙 kotei980.json と照らす）
SU = dict(gamma=0.1, R=0.26, T=1.0, omoi=1.0, mitsudohi=1000, tau_h2=1.8, mu=0.01, mu_karui=1e-4, ichi={"1": (0, 0), "2": (0.31, 0.17), "3": (0.5, 0.23)})
FUKINTOU, KATACHI = (0.02, 2, 0.7), ((2, 0.05, 0.3), (3, 0.03, 1.1))
MIGIWA, CHIISAI = 1.8, 1e-11          # 線 6 の傾き、「丸めに届いた」


# ---------------- 許し ----------------
def gate():
    mod = _load(os.path.join(HERE, "..", "..", "..", "tools", "ops", "open_gate.py"), "open_gate")
    ok, why = {}, {}
    for sheet, groups in GROUPS.items():
        try: ok[sheet] = [mod.require_open(HYOU, g) for g in groups]
        except SystemExit as e: why[sheet] = str(e)
    return ok, why


# ---------------- 設定 ----------------
def check_kotei(k):
    """数の紙が、表の数と同じか。違えば何も読まない"""
    g = A1._get
    try:
        ok = g(k, ("hyou", "SM")) == HYOU_SHA and g(k, ("K", "shiki")) == ["kou", "tenkyoku", "u", "wa", "tasu"] and g(k, ("K", "Ep")) == "furui"
        ok = ok and g(k, ("kyotsu", "mitsudohi")) == SU["mitsudohi"] and g(k, ("kyotsu", "tau_h2")) == SU["tau_h2"] and g(k, ("kyotsu", "nenseihi")) == 100
        ok = ok and {p: tuple(v) for p, v in g(k, ("kyotsu", "ichi")).items()} == SU["ichi"]
        for f in "SM":
            ok = ok and g(k, (f, "T")) == SU["T"] and g(k, (f, "R")) == SU["R"]
            for d in "lh":
                ok = ok and g(k, (f, d, "rho_omoi")) == SU["omoi"] and g(k, (f, d, "mu")) == SU["mu"] and g(k, (f, d, "gamma")) == SU["gamma"]
                ok = ok and g(k, (f, d + "100", "mu_omoi")) == SU["mu"] and g(k, (f, d + "100", "mu_karui")) == SU["mu_karui"]
        ok = ok and tuple(g(k, ("S", "fukintou"))) == FUKINTOU and tuple(map(tuple, g(k, ("M", "katachi")))) == KATACHI and g(k, ("M", "setten")) == "ko"
        ok = ok and g(k, ("M", "uzu")) == [[0.3, 1, 0.4, 0.9], [0.1, 2, 0.0, 0.5]]
    except (KeyError, TypeError, AttributeError): ok = False
    if not ok: raise SystemExit("数の紙 kotei980.json が、固定の表の数と違う：何も読まない")


def consts(name):
    kind, drop, n, pos = name.split("_"); N = int(n); far = kind in ("MC", "S3"); M = round(SU["T"] * N * N / SU["tau_h2"])
    light = SU["omoi"] / SU["mitsudohi"]; mk = SU["mu_karui"] if far else SU["mu"]; inn = drop == "l"
    return dict(name=name, kind=kind, drop=drop, pos=pos, N=N, NC=2 * N // 3, M=M, tau=SU["T"] / M, T=SU["T"], gamma=SU["gamma"], R=SU["R"], ten=256 if far else 64,
                rL=light if inn else SU["omoi"], rH=SU["omoi"] if inn else light, muL=mk if inn else SU["mu"], muH=SU["mu"] if inn else mk,
                heavy=SU["omoi"], mu=mk, ctr=[0.5 + v / N for v in SU["ichi"][pos]])          # mu は小さい方（e_n の g_n に入る）


def head_miru(h, C, kotei_sha):
    """頭の照らし。(欄の欠け, 有限でない数の欄, 値の違い) の名の並び。欠け：欄が無い・数の欄が数でない・長さが足りない（決め 20）。
    有限でない数は、台本が数として比べる欄だけを見る（決め 18・23）"""
    lack, nan, chigai = [], [], []
    su = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)

    def kazu(n, v, val, chikai):
        if su(v) and not math.isfinite(v): nan.append(n)
        elif chikai:
            if not su(v): lack.append(n)
            elif not math.isclose(v, val, rel_tol=1e-12): chigai.append(n)
        elif v != val: (chigai if su(v) else lack).append(n)

    def aru(key):
        if key in h: return True
        lack.append("head." + key); return False

    if aru("hyou") and h["hyou"] != HYOU_SHA: chigai.append("head.hyou")
    for key, val in dict(name=C["name"], kind=C["kind"], drop=C["drop"], pos=C["pos"], kazu=None).items():
        if aru(key) and h[key] != val: chigai.append("head." + key)
    for key, val in dict(N=C["N"], Nc=C["NC"], M=C["M"], ten=C["ten"], NTH=C["ten"] * C["NC"], DEEP=0).items():
        if aru(key): kazu("head." + key, h[key], val, False)
    for key, val in dict(kn=True, force=False, load=False).items():
        if aru(key) and h[key] is not val: chigai.append("head." + key)
    for key, val in dict(tau=C["tau"], T=C["T"], SGM=C["gamma"], R=C["R"], rL=C["rL"], rH=C["rH"], muL=C["muL"], muH=C["muH"], CQ=0.01).items():
        if aru(key): kazu("head." + key, h[key], val, True)
    for key, val, haba in (("U", [0.0, 0.0], 0.0), ("center", C["ctr"], 1e-12)):
        if not aru(key): continue
        v = h[key]
        if not isinstance(v, list): lack.append("head." + key); continue          # 並びでないのは欄の欠け（決め 35）
        if len(v) < 2: lack.append("head." + key)
        elif len(v) > 2: chigai.append("head." + key)
        for i, (a, b) in enumerate(zip(v, val)):
            n = f"head.{key}.{i}"
            if not su(a): lack.append(n)
            elif not math.isfinite(a): nan.append(n)
            elif abs(a - b) > haba: chigai.append(n)
    if aru("start_sha256") and not (isinstance(h["start_sha256"], str) and re.fullmatch("[0-9a-fA-F]{64}", h["start_sha256"])): chigai.append("head.start_sha256")          # 64 字の 16 進（決め 36）。段 2 は s_000.npz とも照らす
    if aru("sha256"):
        v = h["sha256"]
        if not isinstance(v, dict): chigai.append("head.sha256")
        elif "kotei980.json" not in v: lack.append("head.sha256.kotei980.json")
        elif v["kotei980.json"] != kotei_sha: chigai.append("head.sha256.kotei980.json")
    return lack, nan, chigai


def head_chigai(chigai):
    return "head の " + "・".join(n[5:] for n in chigai) + " が表と違う"


def check_head(h, C, kotei_sha):
    lack, nan, chigai = head_miru(h, C, kotei_sha)
    need(not lack, "欄の欠け：" + "・".join(lack)); need(not nan, "NaN か無限の数：" + "・".join(nan)); need(not chigai, head_chigai(chigai))


def check_start(c, C):
    """始めの曲線の節点が、表の形の上に在るか（S：1.1 節の角度。M4：2.1 節の形、弧長で等間隔、1 点めは角度 0）"""
    import numpy as np
    n = C["NC"]; need(c.shape == (n,) and np.isfinite(c).all(), "始めの曲線の形")
    F0 = [float(v) for v in A1.basis()[0]]; z = sum(F0[a] * np.roll(c, 2 - a) for a in range(6)) - complex(*C["ctr"])
    if C["kind"][0] == "S":
        t = 2 * np.pi * np.arange(n) / n
        if C["kind"] != "S0": t = t + FUKINTOU[0] * np.sin(FUKINTOU[1] * t + FUKINTOU[2])
        need(abs(z - C["R"] * np.exp(1j * t)).max() < 1e-10, "始めの曲線が表の円と違う"); return
    q = C["R"] / math.sqrt(1 + sum(a * a for _, a, _ in KATACHI) / 2); th = np.unwrap(np.angle(z))
    r = lambda t: q * (1 + sum(a * np.cos(m * (t - p)) for m, a, p in KATACHI)); dr = lambda t: -q * sum(a * m * np.sin(m * (t - p)) for m, a, p in KATACHI)
    need(abs(th[0]) < 1e-10 and abs(abs(z) - r(th)).max() < 1e-10, "始めの曲線が表のゆがめた滴と違う")
    g, w = np.polynomial.legendre.leggauss(30); b = np.r_[th, th[0] + 2 * np.pi]; h = np.diff(b) / 2; x = (b[:-1] + h)[:, None] + h[:, None] * g[None, :]
    s = (np.hypot(r(x), dr(x)) * w).sum(1) * h
    need((h > 0).all() and abs(s / s.mean() - 1).max() < 1e-9, "始めの節点が弧長で等間隔でない")


# ---------------- 走り 1 本を読む ----------------
KN = ("L0", "L1", "work_s", "work_e", "drop", "mu", "dA", "dual_s", "dual_e", "n_pts", "n_curve", "sg")


YOMENAI = (OSError, ValueError, KeyError, IndexError, TypeError, AttributeError, ArithmeticError, EOFError, zipfile.BadZipFile)


class Fields:
    """欄を取る。欠け（無い・数でない）と NaN・無限の名を控えて、どちらも先へ行く"""
    def __init__(s): s.nan, s.lack = [], []

    def __call__(s, d, *keys):
        n = ".".join(map(str, keys))
        for k in keys:
            if not (isinstance(d, dict) and k in d or isinstance(d, list) and isinstance(k, int) and len(d) > k): s.lack.append(n); return math.nan
            d = d[k]
        if isinstance(d, bool) or not isinstance(d, (int, float)): s.lack.append(n); return math.nan
        if not math.isfinite(d): s.nan.append(n)
        return float(d)

    def ji(s, q):
        q = sorted(set(q)); return "・".join(q[:8]) + (f" ほか {len(q) - 8}" if len(q) > 8 else "")


def jotai_ran(f, r):
    """記録の 1 行から、状態の欄（段 2）"""
    return dict(u=f(r, "u_rho"), spd=max(f(r, "umax_L"), f(r, "umax_H")), area=f(r, "area"), E=f(r, "E"))


def ayumi_ran(f, r):
    """歩の行（k = 1 から）の欄：(歩の量, cells)"""
    s = {q: f(r, "kn", q) for q in KN}
    s.update(before=f(r, "E_step", "before"), after=f(r, "E_step", "after"), visc=f(r, "E_step", "visc"), work=f(r, "work"), dsurf=f(r, "dsurf"), theta=f(r, "stop", "theta"), map=f(r, "stop", "map"))
    return s, [f(r, "cells", 0), f(r, "cells", 1)]


def load_state(path):
    """状態のファイル 1 つの配列の全部。中身が何でも、読めなければ Bad（欠け。決め 44）。壊れた中身が出す例外の型は限れないので、ここだけは全部を受ける"""
    import numpy as np
    try:
        with np.load(path) as z: return {i: np.array(z[i]) for i in z.files}
    except Exception as e: raise Bad(f"状態のファイルが読めない（欠け）：{os.path.basename(path)}（{type(e).__name__}）")


def yuugen_de_nai(d, C, dan1):
    """(note に足す字, log の欄の名)。有限でない数を note に書くための名（語はここで決めない。決め 14）。欠けや壊れで飛ばさず、在る物を全部見る。
    log は頭と使う欄（段 1 の相手は u_rho だけ）。段 2 は状態のファイルも見る（段 1 の相手の状態は開かない）"""
    f = Fields(); files = []
    try:
        with open(d + "/log", encoding="utf-8", errors="replace") as h: raw = h.read().splitlines()
    except OSError: raw = []
    for l in raw:
        try: q = json.loads(l)
        except ValueError: continue
        if not isinstance(q, dict): continue
        if isinstance(q.get("head"), dict): f.nan += head_miru(q["head"], C, None)[1]
        r = q.get("rec")
        if isinstance(r, dict):
            if dan1: f(r, "u_rho")
            else:
                jotai_ran(f, r)
                if r.get("k") != 0: ayumi_ran(f, r)
        if "done" in q and not dan1: f(q, "E_next", 0)
    if not dan1:
        import numpy as np
        for n in [f"s_{k:03d}.npz" for k in range(C["M"] + 1)] + [f"st_{k:03d}.npz" for k in range(1, C["M"] + 1)]:
            if not os.path.isfile(f"{d}/{n}"): continue
            try: q = load_state(f"{d}/{n}")
            except Bad: continue          # 読めないことは、札の側が言う
            if not all(np.isfinite(v).all() for v in q.values() if v.dtype.kind in "fc"): files.append(n)
    part = [w + "（" + f.ji(v) + "）" for w, v in (("log の欄 ", f.nan), ("状態 ", files)) if v]
    return ("。NaN か無限の数が在る：" + "、".join(part) if part else ""), f.nan


def read_log(d, C, kotei_sha, o):
    """記録の行。(rows, head, 頭の有限でない数の欄, 頭の値の違い, 記録の形の異常) か、語の決まった dict（NOT RUN・died）。
    頭の欄の欠けはここで止める。ほかの 3 つは呼ぶ側で当てる（log の NaN が先。決め 22）"""
    m4 = C["kind"][0] == "M"
    if not os.path.isfile(d + "/log"): return dict(o, status="NOT RUN", why="記録が無い（流していない）")
    with open(d + "/log", encoding="utf-8", errors="replace") as h: raw = h.read().splitlines()
    rows, torn, owari = [], [], []          # owari：done の行の、log の中の番号
    for i, l in enumerate(raw):
        try: q = json.loads(l)
        except ValueError: q = None
        if not isinstance(q, dict): torn.append(i); continue
        rows.append(q)
        if "done" in q: owari.append(i)
    head = next((r["head"] for r in rows if isinstance(r.get("head"), dict)), {}); o["hyou_ok"] = head.get("hyou") == HYOU_SHA
    dead = [r for r in rows if "died" in r]
    if dead or any(l.lstrip().startswith('{"died"') for l in raw):
        why = "途中で止まった（died" + (f"、歩 {dead[0]['died']}：{str(dead[0].get('why', ''))[:200]}" if dead else "") + "）"
        try: check_head(head, C, kotei_sha)
        except Bad as e: why += f"。頭の設定も合わない（{e}）"
        return dict(o, status="FAIL" if m4 else "INVALID", why=why)
    if not owari: return dict(o, status="NOT RUN", why="終わりの行が無い（時間切れ・メモリ切れ・人が止めた、か、まだ流れている）")
    need(not [i for i in torn if i < owari[0]], "log に読めない行"); need(head and "head" in rows[0], "head が無い")
    lack, hnan, chigai = head_miru(head, C, kotei_sha); need(not lack, "欄の欠け：" + "・".join(lack))
    ijou = []
    if len(owari) != 1: ijou.append("done の行が 1 本でない")
    if rows[-1].get("done") is not True or any(i > owari[0] for i in torn): ijou.append("終わりの行が最後でない")
    return rows, head, hnan, chigai, ijou          # lines の行も呼ぶ側で見る（決め 11・13）


def cells_ran(recs):
    """歩の行の cells の並び（欄の欠けを先に見てから呼ぶ）"""
    return [r["cells"] for r in recs if r.get("k") != 0]


def check_lines(rows):
    need(any("lines" in r for r in rows), "lines の行が無い")


def check_steps(rows, C):
    """(歩の記録, 無い歩の番号, 並びが 0..M と同じか)"""
    recs = [r["rec"] if isinstance(r["rec"], dict) else {} for r in rows if "rec" in r]
    k = [r.get("k") for r in recs]
    return recs, [i for i in range(C["M"] + 1) if i not in k], k == list(range(C["M"] + 1))


def check_deguchi(d, C):
    with open(d + "/deguchi.json", encoding="utf-8") as h: dg = json.load(h)
    need(dg.get("name") == C["name"] and dg.get("steps") == C["M"], "deguchi.json の名か歩の数")
    need(dg.get("log_sha256") == A1.sha_file(d + "/log"), "deguchi.json の SHA-256 が log と違う"); return dg


def check_gate(d, C):
    """gate.jsonl の歩は 1 と 10 の倍数（走りの側 dan980.py の確かめと同じ並び）"""
    with open(d + "/gate.jsonl", encoding="utf-8") as h: k = [json.loads(l)["k"] for l in h]
    need(k == [1, *range(10, C["M"] + 1, 10)], "gate.jsonl の歩がそろっていない")


def read_dan1(d, name, kotei_sha):
    """窓の入力（段 1）。開くのは log と deguchi.json だけ。取る値は k と u_rho だけ（ほかは head と終わりの行の確かめ）"""
    C = consts(name); r = _read_dan1(d, C, kotei_sha)
    note, nan = yuugen_de_nai(d, C, True)
    return dict(r, why=r["why"] + note, u_nan="u_rho" in nan,          # u_nan・head_nan：使う段 2 の走りの note にも書く（決め 25・37）
                head_nan=sorted({n for n in nan if n.startswith("head.")}))


def _read_dan1(d, C, kotei_sha):
    o = dict(status="INVALID", why="", hyou_ok=False, data=None, C=C); f = Fields()
    try:
        q = read_log(d, C, kotei_sha, o)
        if isinstance(q, dict): return q
        rows, _, hnan, chigai, ijou = q
        check_lines(rows); recs, nai, ok = check_steps(rows, C); u = [f(r, "u_rho") for r in recs]
        need(not f.lack, "欄の欠け：" + f.ji(f.lack)); need(not nai, "歩の欠け"); need(not f.nan and not hnan, "NaN か無限の数")
        need(not chigai, head_chigai(chigai)); need(not ijou, "・".join(ijou)); need(ok, "歩の行の重なり・余り・順の違い"); check_deguchi(d, C)
        return dict(o, status="OK", data=dict(state=[dict(u=v) for v in u]))
    except Bad as e: return dict(o, why=str(e))
    except YOMENAI as e: return dict(o, why="読めないか欠け：" + type(e).__name__)


def read_states(d, C, f):
    """段 2 の状態の全部。曲線（s の c1）と cells と、長さ・形が記録の形と違う配列の名を返す。有限でない数の在るファイルの名は f.nan に足す。
    形を照らすのは c1・cm（節点の数の複素の並び）と cells（整数 2 つ）。y1・ym は表に長さが無く、有限かだけを見る"""
    import numpy as np
    curves, cells, katachi = [], [], []
    for k in range(C["M"] + 1):
        for name, keys in ((f"s_{k:03d}.npz", ("c1", "y1", "cells")),) + (((f"st_{k:03d}.npz", ("cm", "ym")),) if k else ()):
            q = load_state(f"{d}/{name}")
            need(set(keys) <= set(q), "状態の欄の欠け：" + name); need(all(v.dtype.kind in "iufc" for v in q.values()), "状態の数でない欄：" + name)
            if not all(np.isfinite(v).all() for v in q.values()): f.nan.append(name)
            c = "c1" if "c1" in keys else "cm"
            if q[c].shape != (C["NC"],) or q[c].dtype.kind != "c": katachi.append(f"{name} の {c}")
            if "c1" in keys:
                if q["cells"].shape != (2,) or q["cells"].dtype.kind not in "iu": katachi.append(name + " の cells")          # 整数でない型は、値に依らず型の違い（決め 46）
                curves.append(q["c1"]); cells.append(q["cells"].tolist())
    return curves, cells, katachi


def read_run(d, name, kotei_sha):
    """段 2 の 1 本。dict(status, why, hyou_ok, data)。status：OK・NOT RUN・INVALID・FAIL（M4 の行 2 だけ）"""
    C = consts(name); r = _read_run(d, C, kotei_sha)
    return dict(r, why=r["why"] + yuugen_de_nai(d, C, False)[0])


def _read_run(d, C, kotei_sha):
    name = C["name"]; m4 = C["kind"][0] == "M"; o = dict(status="INVALID", why="", hyou_ok=False, data=None, C=C); f = Fields()
    nan = lambda: dict(o, status="FAIL" if m4 else "INVALID", why="NaN か無限の数で止める")
    try:
        q = read_log(d, C, kotei_sha, o)
        if isinstance(q, dict): return q
        rows, head, hnan, hchigai, ijou = q; recs, nai, ok = check_steps(rows, C); owari = [r for r in rows if "done" in r]
        E_next = f(owari[0], "E_next", 0)
        for r in owari[1:]:          # 余りの done の行の有限でない数も、log の NaN
            g2 = Fields(); g2(r, "E_next", 0); f.nan += g2.nan
        state = [jotai_ran(f, r) for r in recs]; steps = []; cells = []
        for r in recs:
            if r.get("k") == 0: continue          # 歩 0 には歩の欄が無い（重なった歩 0 の行も）
            s, ce = ayumi_ran(f, r); cells.append(ce); steps.append(s)
        need(not f.lack, "欄の欠け：" + f.ji(f.lack)); need(not nai, "歩の欠け：" + f.ji(map(str, nai)))          # 欠けが NaN より先（行 1。決め 5・20）
        need(all(len(v) <= 2 for v in cells_ran(recs)), "歩の cells が 3 つ以上")          # log の NaN より先（行 1。決め 34）
        f.nan += hnan
        if not ok: ijou = ijou + ["歩の行の重なり・余り・順の違い"]
        if hchigai: ijou = [head_chigai(hchigai)] + ijou

        # 照らし（外れは行 1）。M4 で log に NaN が在る時は、行 2 のままで note に書くだけ（決め 11・13・22）
        def gaiyoku():
            need(all(s["work"] == 0 for s in steps), "外力の仕事が 0 でない（表は外力なし）")

        def sg():
            need(all(math.isclose(s["sg"], C["gamma"], rel_tol=1e-12) for s in steps), "sg が表と違う")

        def aru():
            files = [f"s_{i:03d}.npz" for i in range(C["M"] + 1)] + [f"st_{i:03d}.npz" for i in range(1, C["M"] + 1)]; gone = [n for n in files if not os.path.isfile(f"{d}/{n}")]
            need(not gone, "状態のファイルの欠け：" + f.ji(gone))

        def deguchi():
            need(check_deguchi(d, C).get("gate_sha256") == A1.sha_file(d + "/gate.jsonl"), "deguchi.json の SHA-256 が gate と違う")

        def katachi():
            need(not bad, "状態の配列の長さ・形が記録の形と違う（欠け）：" + f.ji(bad))

        def yuugen(v):
            import numpy as np
            return bool(np.isfinite(v).all())

        def masu():          # 有限でない状態の値は、違いに数えない
            need(len(scells) == len(cells) + 1 and all(a == b or not yuugen(a) for a, b in zip(scells, [[0, 0]] + cells)), "log の cells と状態の cells が合わない")

        def menseki():
            need(all(abs(A1.Curve(c).A - q["area"]) <= 1e-9 * abs(q["area"]) for c, q in zip(curves, state) if yuugen(c)), "記録の area と状態の曲線が合わない")

        def hajime():
            import numpy as np
            c = curves[0]
            if not np.isfinite(c).all(): return          # 始めの曲線の NaN は欠けに数えない（決め 12）
            need(hashlib.sha256(c.tobytes()).hexdigest() == str(head["start_sha256"]).lower(), "s_000.npz の曲線が head の始めと違う"); check_start(c, C)          # 16 進の大文字・小文字は区別しない（決め 38）

        chigai = []

        def miru(g):
            try: g()
            except Bad as e: chigai.append(str(e))
            except YOMENAI as e: chigai.append("読めないか欠け：" + type(e).__name__)

        if f.nan:
            if not m4: return nan()
            chigai += ijou
            for g in (lambda: check_lines(rows), gaiyoku, sg, aru, deguchi, lambda: check_gate(d, C)): miru(g)
            try: curves, scells, bad = read_states(d, C, Fields())
            except (Bad,) + YOMENAI as e: chigai.append("状態が読めない：" + (str(e) if isinstance(e, Bad) else type(e).__name__))
            else:
                for g in (katachi, masu, menseki, hajime): miru(g)
            r = nan()
            if chigai: r["why"] += "。欠けと違い（語は替えない）：" + "／".join(chigai)
            return r
        need(not ijou, "記録の形の異常か頭の違い：" + "／".join(ijou)); check_lines(rows); gaiyoku(); sg(); aru()
        curves, scells, bad = read_states(d, C, f); deguchi(); check_gate(d, C)
        katachi()          # 状態の NaN より先（行 1。決め 40）
        if f.nan:
            r = nan()
            if m4:          # 状態と記録の照らしの違いは、語を替えず note に書く（決め 39・41）
                for g in (masu, menseki, hajime): miru(g)
                if chigai: r["why"] += "。状態と記録の違い（語は替えない）：" + "／".join(chigai)
            return r
        masu(); menseki(); hajime(); c = curves[0]
        data = dict(state=state, steps=steps, E_next=E_next, cells=[k + 1 for k, v in enumerate(cells) if v != [0.0, 0.0]])
        if not m4:
            A1.N = C["N"]          # yomi_a.py の曲線の量は、格子の数をその名から取る
            data["curve"] = A1.curve_quantities(d, C, [q["area"] for q in state])
            with open(d + "/bn.json", encoding="utf-8") as h: b = json.load(h)
            data["B_N"] = A1.bn_value(c, C["gamma"])
            need(b.get("name") == name and math.isclose(float(b["B_N"]), data["B_N"], rel_tol=1e-12), "B_N が 2 本の台本で合わない")
        return dict(o, status="OK", data=data)
    except Bad as e: return dict(o, why=str(e))
    except YOMENAI as e: return dict(o, why="読めないか欠け：" + type(e).__name__)


# ---------------- M4 ----------------
def per_step(data, C):
    """毎歩の並び（合否には使わない。yomi_a.py の線と同じ式を、並べるためにもう 1 度数える）"""
    st, g = data["steps"], C["gamma"]; Ep = [s["before"] for s in st] + [data["E_next"]]; o = {k: [] for k in ("K", "d", "s", "r", "E_furui", "E_jibun")}
    for n, s in enumerate(st):
        nx = st[n + 1]["L0"] if n + 1 < len(st) else s["L1"]
        o["K"].append((abs(s["before"]) + abs(s["after"]) + g * (s["L0"] + s["L1"]) + abs(s["work"]) + abs(s["visc"])) * (s["n_pts"] + 2 * s["n_curve"]) * 2.0 ** -53
                      + 2 * abs(s["work_s"]) + abs(s["work_e"]) + abs(s["sg"] * s["mu"] * s["dA"]))
        o["d"].append(s["after"] - Ep[n] + s["dsurf"] - s["work"] + s["visc"]); o["s"].append(Ep[n + 1] - s["after"] + g * (nx - s["L1"]))
        o["r"].append(Ep[n + 1] - Ep[n] - s["work"] + g * (nx - s["L0"]) + s["visc"])
    o["E_furui"], o["E_jibun"] = Ep, [q["E"] for q in data["state"]]; return o


def m4_word(x, lines):
    """元の紙 1 節の語の表の行 3〜8（行 1・2 は read_run）"""
    V = x["V"]
    if x["sum_phi"] < V / 10 or x["E_range"] < V / 10: return 3, "判定不能", "試しにならない（散逸の和か E の幅が V/10 より小さい）"
    if x["sum_K"] > V / 10000: return 4, "判定不能", "読めない（許しが線に近い）"
    out = [k for k in ("1", "1a", "2", "3", "4") if lines[k]["pass"] is False]
    if out: return 5, "未達", "線 " + "・".join(out) + " の外"
    if V > 0 and all(lines[k]["pass"] is True for k in ("1", "1a", "2", "3", "4")):
        return 6, "条件付き", "この組では、仕事で説明できない増えは無い。測った格子に当たる証明は無い（証 1〜3 の札は、この台本では見ていない）"
    return 8, "判定不能", "それ以外（線の内とも外とも決まらない）"


# ---------------- S ----------------
def window(data, C, s0, s2):
    """S2 の行 5・線 6（24→36 の 1 組）。s0・s2：格子 24 の S0・S2 の読み（同じ滴、s2 は同じ位置）"""
    lack = [f"{r['C']['name']}（{r['status']}：{r['why']}）" for r in (s0, s2) if r["status"] != "OK"]
    if lack: return dict(state="入力が無い", why="段 1 の " + "・".join(lack))
    top = lambda r: max(q["u"] for q in r["data"]["state"][:r["C"]["M"] // 4 + 1])
    own = dict(C=C, data=data); zan = A1.residual_sum(data, C, C["M"] // 4); ten = 10 * top(s0); F = zan + ten; a, b = top(s2), top(own)
    w = dict(state=None, u24=a, u36=b, sum_e_n=zan, S0_10bai=ten, F=F, u36_wari_F=b / F if F > 0 else None, katamuki_24_36=math.log(a / b) / math.log(1.5) if a > 0 and b > 0 else None)
    if max(q["u"] for q in s2["data"]["state"]) <= CHIISAI: w["state"] = "試しにならない"
    elif b <= CHIISAI: w["state"] = "丸めに届いた"
    elif b < 100 * F: w["state"] = "読めない"
    else: w["state"] = "1.8 以上" if w["katamuki_24_36"] is not None and w["katamuki_24_36"] >= MIGIWA else "1.8 より小さい"
    return w


def s_word(kind, lines, w):
    """元の紙 2 節の語の表の行 2・4〜6・10 と、段 1 の相手が使えない時の行 1（自分の行 1 は read_run）。線 7・8 の外（未達）が先。合格の語は出さない"""
    out = [k for k in ("7", "8") if lines[k]["pass"] is False]
    if out: return 4, "未達", "線 " + "・".join(out) + " の外" + ("。窓も当てられない：" + w["why"] if w and w["state"] == "入力が無い" else "")
    if not all(lines[k]["pass"] is True for k in ("7", "8")): return 10, "判定不能", "それ以外（線の内とも外とも決まらない）"
    inside = "大きさの線（7・8）は内。"
    if kind == "S2":
        s = w["state"]
        if s == "入力が無い": return 1,"判定不能", inside + "窓を当てられない：" + w["why"]
        if s == "試しにならない": return 2, "判定不能", inside + "同じ滴・位置の格子 24 の |u|_rho が 1e-11 以下（不等間隔の円が試しになっていない）"
        if s == "読めない": return 5, "判定不能", inside + "次数は読めない（格子 36 の値が 1e-11 より大きく 100F より小さい）"
        if s == "1.8 より小さい": return 6, "未達", inside + "線 6 の外：24→36 の傾きが 1.8 より小さい。2 次以上と合わない"
        if s in ("1.8 以上", "丸めに届いた"): return None, None, f"語はまだ出ない。{inside}線 6 は当てていない（格子 48・60 が無い。24→36 の 1 組は「{s}」）"
        return 10, "判定不能", "それ以外"
    return None, None, "語はまだ出ない。256 点の設定で、" + inside + "(ア) の全部の線はそろっていない"


# ---------------- 組み立て ----------------
def load(sheet, dan1, dan2, kotei_sha):
    r = {n: read_run(os.path.join(dan2, n), n, kotei_sha) for n in NAMES[sheet]}
    if sheet == "S": r.update({n: read_dan1(os.path.join(dan1, n), n, kotei_sha) for n in DAN1})
    return r


def judge_run(name, reads):
    """(出力の 1 本, 毎歩の並びか None)"""
    o, h = _judge_run(name, reads); C = reads[name]["C"]
    if C["kind"] == "S2":          # 決め 25・37：段 2 の走りの読みが OK でなくても書く
        for n in (f"S0_{C['drop']}_24_1", f"S2_{C['drop']}_24_{C['pos']}"):
            if reads.get(n, {}).get("u_nan"): o["note"] += f"。段 1 の相手 {n} の u_rho に有限でない数"
            if reads.get(n, {}).get("head_nan"): o["note"] += f"。段 1 の相手 {n} の head に有限でない数（{'・'.join(reads[n]['head_nan'])}）"
    return o, h


def _judge_run(name, reads):
    r = reads[name]; C, data = r["C"], r["data"]; m4 = C["kind"][0] == "M"
    o = dict(status=r["status"], hyou_ok=r["hyou_ok"], complete=r["status"] == "OK", row=None, word=None, note=r["why"], lines={k: {"pass": None, "worst": None} for k in LINES}, F=None, ident_dn_max=None, p_RA_max=None, p_nominalR_max=None)
    if r["status"] != "OK":
        o["row"], o["word"] = {"FAIL": (2, "未達"), "INVALID": (1, "判定不能"), "NOT RUN": (1, "判定不能")}[r["status"]]; return o, None
    o["ident_dn_max"] = A1.identity(data); o["cells_ga_0_de_nai_ho"] = data["cells"]
    if m4:
        lines, x = A1.energy_lines(data, C); o["lines"].update(lines); o["row"], o["word"], o["note"] = m4_word(x, o["lines"]); h = per_step(data, C); V = x["V"]
        if C["ten"] == 256: o["note"] = "256 点の設定で：" + o["note"]
        o.update(V=V, sum_phi_wari_V=x["sum_phi"] / V, E_haba_wari_V=x["E_range"] / V, sum_K_wari_V=x["sum_K"] / V, sum_s_sei_wari_V=math.fsum(max(v, 0.0) for v in h["s"]) / V,
                 sum_r_wari_V=math.fsum(h["r"]) / V, E_furui_jibun_sa_max=max(abs(a - b) for a, b in zip(h["E_furui"], h["E_jibun"])), E_sou_goto="記録に欄が無い")
        return o, h
    st, cq, half = data["state"], data["curve"], C["M"] // 2; u, spd = max(q["u"] for q in st), max(q["spd"] for q in st)
    o["lines"]["7"] = A1.line(max(u - 1.02 * data["B_N"], spd - math.sqrt(C["gamma"] / (C["heavy"] * C["R"])) / 1000))
    o["lines"]["8"] = A1.line(max(cq["area"] - 1e-12, cq["shape"] - 1e-5, cq["p_RA"] - 1e-6, cq["p_R"] - 1e-6)); w = None
    if C["kind"] == "S2":
        w = window(data, C, reads[f"S0_{C['drop']}_24_1"], reads[f"S2_{C['drop']}_24_{C['pos']}"]); o["F"], o["mado"] = w.get("F"), w
        if w["state"] == "入力が無い": o["complete"] = False          # 決め 15
        if w["state"] == "1.8 より小さい": o["lines"]["6"] = {"pass": False, "worst": None if w["katamuki_24_36"] is None else MIGIWA - w["katamuki_24_36"]}
    o["row"], o["word"], o["note"] = s_word(C["kind"], o["lines"], w); early = max(q["spd"] for q in st[:half + 1])
    if (cq["p_RA"] <= 1e-6) != (cq["p_R"] <= 1e-6): o["note"] += "。圧力の 2 つの式が割れた"
    if cq["moved"]: o["note"] += f"。cells が替わった歩：{cq['moved']}"
    o.update(p_RA_max=cq["p_RA"], p_nominalR_max=cq["p_R"], menseki_max=cq["area"], katachi_max=cq["shape"], u_rho_max=u, hayasa_max=spd, B_N=data["B_N"], u_wari_BN=u / data["B_N"] if data["B_N"] > 0 else None,
             sum_e_n=A1.residual_sum(data, C, C["M"]), kouhan_wari_zenhan=max(q["spd"] for q in st[half:]) / early if early > 0 else None)
    return o, None


def sheet_word(sheet, runs):
    """組の語：FAIL が在れば未達、次に判定不能。合格の側の語は出さない（段 3 から後が無い）"""
    each = "、".join(f"{n}={r['status'] if r['status'] != 'OK' else ''}{'' if r['row'] is None else '行' + str(r['row'])}{r['word'] or 'まだ'}" for n, r in runs.items())
    for word in ("未達", "判定不能"):
        hit = [n for n, r in runs.items() if r["word"] == word]
        if hit: return dict(word=word, runs=hit, rows=sorted({r["row"] for r in runs.values() if r["word"] == word and r["row"] is not None}), note=each)
    more = "格子 48 の a・b と、d（外力あり）が無い" if sheet == "M4" else "線 6 は当てていない（格子 48・60 が無い）。波が流れない間、(イ) と G4 は判定不能のまま"
    return dict(word=None, runs=[], rows=[], note=f"組の語はまだ出ない（{more}）。" + each)


def judge(sheet, reads):
    runs, steps = {}, {}
    for n in NAMES[sheet]:
        runs[n], h = judge_run(n, reads)
        if h: steps[n] = h
    return runs, sheet_word(sheet, runs), steps


def main(dan1, dan2, kotei_path, table_path, out):
    ok, why = gate()                      # 走りのファイルを見る前
    for s, w in why.items(): print(f"{s} は開かない：{w}", file=sys.stderr)
    if not ok: raise SystemExit("どの紙も開けない")
    if A1.sha_file(table_path) != HYOU_SHA: raise SystemExit("渡された表が、固定の表（f3e581bf）と違う")
    with open(kotei_path, encoding="utf-8") as h: check_kotei(json.load(h))
    ksha = A1.sha_file(kotei_path); runs, sheets, steps = {}, {}, {}
    for sheet in NAMES:
        if sheet not in ok: continue
        r, sheets[sheet], h = judge(sheet, load(sheet, dan1, dan2, ksha)); runs.update(r); steps.update(h)
    q = dict(inputs=dict(hyou=HYOU, hyou_sha256=HYOU_SHA, hosoku=HOSOKU, kotei_sha256=ksha, yurushi=ok), runs=runs, sheets=sheets)
    for f, v in ((out, q), (out + ".ho.json", steps)):
        s = json.dumps(v, ensure_ascii=False, indent=1 if f == out else None, allow_nan=False)
        with open(f, "w", encoding="utf-8") as h: h.write(s + "\n")
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 6: raise SystemExit("使い方：yomi_a2.py <dan1> <dan2> <kotei980.json> <表 980_LINES.md> <out.json>")
    main(*sys.argv[1:])
