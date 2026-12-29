"""#980 段 3 の読みの台本（a）：止まった形 S の、格子 48 の S0 の 2 本（S0_l_48_1・S0_h_48_1。1 区間 64 点、1280 歩、時刻 1）。
yomi_s48_a.py <hon> <kotei980.json> <表 980_LINES.md> <out.json>      <hon>：走りの名の場所が並ぶ場所（s48980.py の OUT/hon）
根拠：表 980_LINES.md（f3e581bf）、元の紙 V_980_sen.md（90b9e078）2 節の語の表、補い 980_yomi_hosoku.md（5adf7ccf）、主の決め KETTEI_dan2.md（880f4b48）、段 3 へ進む決め 8162355167。
記録の形：流している版 8447b7bf（投稿 8165815382）の run980.py・kn980.py・stop.py・gate980.py・dan980.py・s48980.py の字。
読む所と式は、段 1・段 2 の台本 a（664aafc2）の写し moto/ の関数をそのまま呼ぶ。ここに在るのは、組・線 5 と 8・語・流している版の照らし。
初めに tools/ops/open_gate.py の require_open(f3e581bf…, 980-S-dan3) を呼ぶ。許しの行が無ければ、走りが在るかも見ずに止まる。飛ばす口は無い。

当てる線（表の 0 節・元の紙の (ア)。S0 に当てるのは 5 と 8 だけ）
  線 5：全部の歩（k = 0..1280）の最大で、|u|_rho ≤ 1e-11 かつ 速さの最大（umax_L・umax_H）≤ 1e-9
  線 8：面積の外れ ≤ 1e-12（k = 1..1280）、形の外れ ≤ 1e-5（k = 0..1280）、圧力の跳びの外れ ≤ 1e-6（k = 1..1280。R_A の式と名目の R の式の両方が内の時だけ内）
  床 F = Σ e_n（全部の歩。丸めは入れない）、e_n = 2 dual_s + dual_e + sqrt(rho_重 Phi_n/(tau mu)) (stop.theta + stop.map)
語（走り 1 本。上から）
  行 1 判定不能：NOT RUN（記録か終わりの行が無い）、INVALID（died・NaN や無限・欠け・頭や版や SHA-256 の違い・head の行が 1 本でない・頭の sha256 の余りの名・歩の外の状態のファイル・bn.json の欠けや名の違い・記録の形の異常）
  行 10 判定不能：床 F か恒等式の差が有限でない（行 3・4 より先に見る）
  行 3 判定不能：線 5 の外で、F > 1e-11（反復の残りと分けられない）
  行 4 未達　　：線 5 か 8 の外
  どれにも当たらない：語はまだ出ない（row・word は null）。線が全部内でも、合格の語は出さない
組の語：未達が 1 本でも在れば未達、無くて判定不能が在れば判定不能、どちらも無ければ null。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import hashlib, importlib.util, json, math, re

HERE = os.path.dirname(os.path.abspath(__file__))
HYOU = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
GROUP = "980-S-dan3"
NAMES = ["S0_l_48_1", "S0_h_48_1"]
HAN = "8447b7bf1919a3bd4ec98f63eade618fbfc094cc"          # 流している版
KOTEI_SHA = "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d"          # その版の kotei980.json
FILES = {"kotei980.json": KOTEI_SHA,          # 頭の sha256 の欄（run980.py の files）。その版の木から数えた
         "run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a", "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
         "kotei980.py": "28ec013501235118cbc9b2ce59ba96e744a27ca6466efe943f0c7322e9df3d6e", "mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",
         "nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd", "kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",
         "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709", "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",
         "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6", "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",
         "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b", "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",
         "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412", "r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",
         "r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536", "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a"}
MOTO = {"yomi_a.py": "9411d1097d6af5b41b598182241957439c943ad18b64bfbbbf71c9c2be5cd054", "yomi_a2.py": "3a288f80fc545ad7c4581ffe7cdc1be712db38af9668a7a7dc0e93b12c0fdd08"}          # 664aafc2 の台本 a の写し
LINES = ("1", "1a", "2", "3", "4", "5", "6", "7", "8")
U_SEN, HAYASA_SEN, YUKA_SEN = 1e-11, 1e-9, 1e-11          # 線 5 の 2 つ、語の表の行 3 の床
SEN8 = dict(area=1e-12, shape=1e-5, p_RA=1e-6, p_R=1e-6)


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def sha_file(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


for _f, _s in MOTO.items():
    if sha_file(os.path.join(HERE, "moto", _f)) != _s: raise SystemExit(f"moto/{_f} が 664aafc2 の台本と違う：何も読まない")
A2 = _load(os.path.join(HERE, "moto", "yomi_a2.py"), "yomi_a2_moto"); A1 = A2.A1
Bad, need = A1.Bad, A1.need
if A2.HYOU != HYOU: raise SystemExit("moto の表の版が違う：何も読まない")


def gate():
    """許しの行が無ければ SystemExit。返すのは、許しの在る main の commit"""
    return _load(os.path.join(HERE, "..", "..", "..", "tools", "ops", "open_gate.py"), "open_gate").require_open(HYOU, GROUP)


# ---------------- 走り 1 本を読む ----------------
def read_run(d, name):
    """dict(status, why, hyou_ok, data)。status：OK・NOT RUN・INVALID。S の止まった走りと NaN は INVALID（元の紙 0 節、決め 16）"""
    C = A2.consts(name); o = dict(status="INVALID", why="", hyou_ok=False, data=None, C=C)
    try: r = _read_run(d, C, o)
    except Bad as e: r = dict(o, why=str(e))
    except Exception as e: r = dict(o, why="読めないか欠け：" + type(e).__name__)          # どんな中身でも落ちない（決め 44 と同じ考え）
    try: note = A2.yuugen_de_nai(d, C, False)[0]
    except Exception as e: note = f"。有限でない数を見る所が読めない（{type(e).__name__}）"; r["status"] = r["status"] if r["status"] != "OK" else "INVALID"
    r["why"] += note; return r


def _read_run(d, C, o):
    import numpy as np
    q = A2.read_log(d, C, KOTEI_SHA, o)          # NOT RUN・died はここで決まる。頭の欄の欠けもここで止まる
    if isinstance(q, dict): return q
    rows, head, hnan, hchigai, ijou = q; f = A2.Fields(); waru = []

    def miru(g):
        """外れを全部ならべる（語はどれも行 1）"""
        try: return g()
        except Bad as e: waru.append(str(e))
        except Exception as e: waru.append("読めないか欠け：" + type(e).__name__)

    # log
    recs, nai, ok = A2.check_steps(rows, C); f([r for r in rows if "done" in r][0], "E_next", 0)
    state = [A2.jotai_ran(f, r) for r in recs]; steps, cells = [], []
    for r in recs:
        if r.get("k") == 0: continue          # 歩 0 には歩の欄が無い
        s, ce = A2.ayumi_ran(f, r); steps.append(s); cells.append(ce)
    if f.lack: waru.append("欄の欠け：" + f.ji(f.lack))
    if nai: waru.append("歩の欠け：" + f.ji(map(str, nai)))
    elif not ok: waru.append("歩の行の重なり・余り・順の違い")
    if hnan or f.nan: waru.append("NaN か無限の数")          # 名は note に出る
    if hchigai: waru.append(A2.head_chigai(hchigai))
    if any(not isinstance(v, list) or len(v) > 2 for v in (r.get("cells") for r in recs if r.get("k") != 0) if v is not None): waru.append("歩の cells の形")
    waru += ijou; miru(lambda: A2.check_lines(rows))
    if sum("head" in r for r in rows) != 1: waru.append("head の行が 1 本でない")          # head の後・歩 0 の前に切れて、続きから流すと起き得る
    if not all(s["work"] == 0 for s in steps): waru.append("外力の仕事が 0 でない（表は外力なし）")
    if not all(math.isclose(s["sg"], C["gamma"], rel_tol=1e-12) for s in steps): waru.append("sg が表と違う")
    h = head["sha256"] if isinstance(head["sha256"], dict) else {}; chigau = [n for n in FILES if h.get(n) != FILES[n]]
    if chigau: waru.append("頭の sha256 が、流している版 8447b7bf と違うか無い：" + "・".join(chigau))
    amari = sorted(set(h) - set(FILES))
    if amari: waru.append("頭の sha256 に、流している版の 17 に無い名：" + f.ji(amari))
    # 出口の記録と門の歩
    def deguchi():
        dg = A2.check_deguchi(d, C); need(dg.get("gate_sha256") == sha_file(d + "/gate.jsonl"), "deguchi.json の SHA-256 が gate と違う")
        need(dg.get("commit") == HAN, "deguchi.json の commit が、流している版 8447b7bf と違うか無い")
    def bn():          # 線 7 は S0 に当てないので、値は比べない。在る・読める・名・有限だけ
        with open(d + "/bn.json", encoding="utf-8") as h: b = json.load(h)
        need(isinstance(b, dict) and b.get("name") == C["name"], "bn.json の名が走りと違うか無い"); v = b.get("B_N")          # 書き手は字で書く（bn980.py の nstr）
        need(isinstance(v, (str, int, float)) and not isinstance(v, bool) and math.isfinite(float(v)), "bn.json の B_N が無いか有限の数でない")

    def yomu(g, n):
        try: g()
        except (OSError, ValueError, ArithmeticError) as e: raise Bad(f"{n} が無いか読めない：{type(e).__name__}")
    miru(deguchi); miru(lambda: A2.check_gate(d, C)); miru(lambda: yomu(bn, "bn.json"))
    # 状態
    files = [f"s_{i:03d}.npz" for i in range(C["M"] + 1)] + [f"st_{i:03d}.npz" for i in range(1, C["M"] + 1)]; gone = [n for n in files if not os.path.isfile(f"{d}/{n}")]
    if gone: waru.append("状態のファイルの欠け：" + f.ji(gone))
    soto = sorted(n for n in os.listdir(d) if re.fullmatch(r"st?_.*\.npz", n) and n not in set(files))
    if soto: waru.append("歩 0〜1280 の外の状態のファイル：" + f.ji(soto))
    g = A2.Fields(); st = None if gone else miru(lambda: A2.read_states(d, C, g))
    if g.nan: waru.append("状態に NaN か無限の数")
    if st:
        curves, scells, katachi = st
        if katachi: waru.append("状態の配列の長さ・形・型が記録の形と違う（欠け）：" + f.ji(katachi))
        else:
            c = curves[0]
            if np.isfinite(c).all():
                if hashlib.sha256(c.tobytes()).hexdigest() != str(head["start_sha256"]).lower(): waru.append("s_000.npz の曲線が head の始めと違う")
                miru(lambda: A2.check_start(c, C))          # 等間隔の円の上に在るか
            if scells != [[0, 0]] + cells: waru.append("log の cells と状態の cells が合わない")
    need(not waru, "／".join(dict.fromkeys(waru)))
    A1.N = C["N"]          # moto/yomi_a.py の曲線の量は、格子の数をその名から取る
    cq = A1.curve_quantities(d, C, [q["area"] for q in state])          # 記録の area と状態の曲線の照らし（相対 1e-9）を含む
    return dict(o, status="OK", data=dict(state=state, steps=steps, curve=cq))


# ---------------- 線と語 ----------------
def yuka(data, C):
    """床 F。和が倍精度であふれたら無限（行 10）"""
    try: F = A1.residual_sum(data, C, C["M"])
    except (OverflowError, ValueError): return math.inf
    return math.inf if math.isnan(F) else F


def koutou(data):
    """恒等式の差（ident_dn_max）。どれかの歩で有限でなければ無限（max は後の歩の NaN を落とすので、歩ごとに見る）"""
    v = [A1.identity(dict(steps=[s])) for s in data["steps"]]; return max(v) if all(map(math.isfinite, v)) else math.inf


def s0_word(l5, l8, F, ident):
    """元の紙 2 節の語の表の行 3・4・10。S0 に当たる行だけ。F か恒等式の差が有限でなければ、線の内外に依らず行 10"""
    out = [k for k, v in (("5", l5), ("8", l8)) if v["pass"] is False]
    mugen = [n for n, v in (("床 F", F), ("恒等式の差", ident)) if not math.isfinite(v)]
    if mugen: return 10, "判定不能", "それ以外：" + "・".join(mugen) + " が有限でない（倍精度であふれた。値は null）" + ("。線 " + "・".join(out) + " は外" if out else "")
    if not l5["pass"] and F > YUKA_SEN:
        return 3, "判定不能", "読めない：線 5 の外だが、床 F が 1e-11 を超える（反復の残りと分けられない）" + ("。**線 8 も外**（行 3 が先に当たる）" if "8" in out else "")
    if out: return 4, "未達", "線 " + "・".join(out) + " の外"
    return None, None, "語はまだ出ない。線 5・8 は内（合格の語ではない）"


def judge_run(r):
    C, data = r["C"], r["data"]; fin = lambda v: v if v is not None and math.isfinite(v) else None
    o = dict(status=r["status"], hyou_ok=r["hyou_ok"], complete=r["status"] == "OK", row=None, word=None, note=r["why"], lines={k: {"pass": None, "worst": None} for k in LINES},
             F=None, ident_dn_max=None, p_RA_max=None, p_nominalR_max=None)
    if r["status"] != "OK": o["row"], o["word"] = 1, "判定不能"; return o
    st, cq, half = data["state"], data["curve"], C["M"] // 2; u, spd, F, ident = [q["u"] for q in st], [q["spd"] for q in st], yuka(data, C), koutou(data)
    o["lines"]["5"] = A1.line(max(max(u) - U_SEN, max(spd) - HAYASA_SEN)); o["lines"]["8"] = A1.line(max(cq[k] - v for k, v in SEN8.items()))
    o["row"], o["word"], o["note"] = s0_word(o["lines"]["5"], o["lines"]["8"], F, ident)
    early = max(spd[:half + 1]); hi = max(spd[half:]) / early if early > 0 else None
    if hi is not None and hi > 1.1: o["note"] += "。後の半分で大きい（速さの最大。記録だけ）"
    if (cq["p_RA"] <= SEN8["p_RA"]) != (cq["p_R"] <= SEN8["p_R"]): o["note"] += "。圧力の 2 つの式が割れた"
    if cq["moved"]: o["note"] += f"。cells が替わった歩：{cq['moved']}"
    o.update(F=fin(F), u_rho_max=max(u), u_rho_max_k=u.index(max(u)), hayasa_max=max(spd), hayasa_max_k=spd.index(max(spd)), menseki_max=cq["area"], katachi_max=cq["shape"], p_RA_max=cq["p_RA"], p_nominalR_max=cq["p_R"],
             ident_dn_max=fin(ident), kouhan_wari_zenhan=fin(hi), nensei_jikan_no_bai={"重い相": C["T"] * C["mu"] / C["heavy"] / (2 * C["R"]) ** 2, "軽い相": C["T"] * C["mu"] / min(C["rL"], C["rH"]) / (2 * C["R"]) ** 2})
    return o


def sheet_word(runs):
    each = "、".join(f"{n}={r['status'] if r['status'] != 'OK' else ''}{'' if r['row'] is None else '行' + str(r['row'])}{r['word'] or 'まだ'}" for n, r in runs.items())
    for word in ("未達", "判定不能"):
        hit = [n for n, r in runs.items() if r["word"] == word]
        if hit: return dict(word=word, runs=hit, rows=sorted({runs[n]["row"] for n in hit}), note=each)
    return dict(word=None, runs=[], rows=[], note="組の語はまだ出ない（段 3 の S0 の 2 本だけ。合格の語は出さない。線 6 は読んでいない。波の (イ) が決まるまで G4 は判定不能のまま）。" + each)


def judge(hon):
    runs = {n: judge_run(read_run(os.path.join(hon, n), n)) for n in NAMES}
    return runs, sheet_word(runs)


def main(hon, kotei_path, table_path, out):
    ok = gate()          # 走りのファイルを見る前
    if sha_file(table_path) != A2.HYOU_SHA: raise SystemExit("渡された表が、固定の表（f3e581bf）と違う：何も読まない")
    if sha_file(kotei_path) != KOTEI_SHA: raise SystemExit("渡された kotei980.json が、流している版 8447b7bf の物と違う：何も読まない")
    with open(kotei_path, encoding="utf-8") as h: A2.check_kotei(json.load(h))
    runs, sheet = judge(hon)
    s = json.dumps(dict(inputs=dict(hyou=HYOU, hyou_sha256=A2.HYOU_SHA, hosoku="5adf7ccf537ca751911363401934abc2381c1697", kime="880f4b487162e30beede7858d399b06a4a47b95b", nagashita=HAN, kotei_sha256=KOTEI_SHA, yurushi={GROUP: ok}),
                        runs=runs, sheets={"S": sheet}), ensure_ascii=False, indent=1, allow_nan=False)
    with open(out, "w", encoding="utf-8") as h: h.write(s + "\n")
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5: raise SystemExit("使い方：yomi_s48_a.py <hon> <kotei980.json> <表 980_LINES.md> <out.json>")
    main(*sys.argv[1:])
