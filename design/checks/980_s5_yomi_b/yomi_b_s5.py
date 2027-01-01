"""#980 の G4 の止まった形（S）の、段 5（S2 の格子 60 の 6 本）と 48→60 の組までの読みの台本（2 本のうちの b）。
python -I -B yomi_b_s5.py <dan1> <dan2> <dan3> <dan4> <dan5> <han5> <mae4> <kotei980.json> <980_LINES.md> <out.json>
<dan1>〜<dan4>・数の紙・表は、段 4 の台本 yomi_b_s45.py と同じ物。<dan5> は段 5 の OUT/hon（上の OUT に hajime.json が在る）。
<han5> は、段 5 を流す許しの行に書いた版（40 桁）。下の HAN5 の 2 つの 1 つでなければ、何も開かずに止まる。
<mae4> は段 4 の前の読みの語のファイル（JSON）：{走りの名: {"row": 行か null, "word": 語か null, ほかの欄は見ない}}。格子 48 の S2 の 6 本が要る。段 4 の台本 b の out.json.shousai.json をそのまま渡せる。無い・読めない・足りない時は、走りを読まず、何も書かない（段 5 の語は出さない）。
元の字：固定の表 980_LINES.md（f3e581bf）の 1・4 節、#980 の決め 8278592726（段 5 の読み）と、そこが当てる 8216735454・8219544969・8232694164・8239566632・8241391478・8245320714。
段 1〜4 の読みと語は、隣の場所 980_s45_yomi_b の段 4 の台本（替えない）の関数を、その main と同じ順で呼ぶ。足すのは、段 4 の語の照らし、格子 60 の 6 本、線 6 の 48→60 の組、段 5 を読んだ後の紙の語。
床 F の S0 は格子 48（読めなければ格子 24 へ落とさず、行 1）。紙の語は、未達が在れば「未達」、段 1〜5 の走りと次数の組が全部そろって読めた時だけ「条件付き」、ほかは出さない。G4 と項目 16 の語は出さない（「判定不能」のまま）。
走りを開く前に、門 require_open を 5 つの組の全部で呼ぶ。1 つでも許しが無ければ、何も開かず、何も書かない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, importlib.util

_s = importlib.util.spec_from_file_location("yomi_b_s45_980", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "980_s45_yomi_b", "yomi_b_s45.py"))
V4 = importlib.util.module_from_spec(_s)
_s.loader.exec_module(V4)                        # 段 1〜3 の台本も読み、RLIMIT_AS が掛かる
S, D, Y, np = V4.S, V4.D, V4.Y, V4.np

KUMI = V4.KUMI + ("980-S-dan5",)
HAN5 = ("396af7cabaabbac9051c0e50024ddc693c3e0e0d", "1c440730b26c86713e4a556187ad7f733bd50f0a")      # 段 5 の版（GB 5・GB 7）。どちらで流したかは、許しの行（引数）で決まる
KOTEI5 = "c1ab1ddbd1457ee54177a1cabbec627b2abc9e707e6b9809b78077152f211720"      # 頭の 17 ファイルのうち、段 4 までの版と中身が違うただ 1 つ kotei980.py の SHA-256（HAN5 の 2 つで同じ。ほかの 16 は git の中身の番号が段 3・4 の版と同じ）
GYOU_JOUKEN = None                               # 「条件付き」の行の番号。読んだ字の中に無いので置かない（README）


def na5(ho):
    """格子 60 の走りの名。5 つ目は歩の数（版 HAN5 の kotei980.py の parse と bussei：T = 歩の数 x tau_h2 / N^2）"""
    return [f"S2_{d}_60_{p}_{ho}" for d in "lh" for p in "123"]


NA5 = na5(500)                                   # 時刻 .25 まで（固定の表の線 6 の「500 歩」）
_kazu = D.kazu_no_hyou


def kazu_no_hyou(kz, name):
    """名に歩の数が在る走り（格子 60）は、歩の数と時刻をそれに替える。ほかの走りは段 4 までの台本のまま"""
    p = name.split("_")
    h = _kazu(kz, "_".join(p[:4]))
    if len(p) == 5:
        M = int(p[4])
        T = M * kz["kyotsu"]["tau_h2"]["v"] / h["N"]**2
        h.update(M=M, T=T, tau=T / M)
    return h


D.kazu_no_hyou = Y.kitei_no_kazu = kazu_no_hyou


def atama5(h, name):
    """head の kind・drop・pos と 17 ファイル。kotei980.py だけが段 5 の版の中身で、ほかは段 4 までと同じ"""
    q = h.get("sha256")
    if isinstance(q, dict):
        if q.get("kotei980.py") != KOTEI5:
            return "head の sha256 の kotei980.py が、段 5 の版と違うか、無い"
        h = dict(h, sha256={**q, "kotei980.py": S.SHA17["kotei980.py"]})
    return S.atama_no_chigai(h, name)


def han_chigai5(d, han):
    """走りの出口の記録の commit と、段 5 の OUT の hajime.json の段の番号・commit。違えば字"""
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
    except (OSError, ValueError):
        return "deguchi.json が無いか読めない"
    c = q.get("commit") if isinstance(q, dict) else None
    if c != han:
        return "deguchi.json の commit が、段 5 の許しの行の版と違うか、無い" + ("（もう 1 つの版で流れた）" if c in HAN5 else "") + "（P 統括へ）"
    mae = "（読み直しの前に P 統括へ）"
    try:
        h = json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(d))), "hajime.json"), encoding="utf-8"))
    except (OSError, ValueError):
        return "段の始めの記録 hajime.json が無いか読めない" + mae
    if not isinstance(h, dict) or type(h.get("dan")) is not int or h["dan"] != 5:
        return "hajime.json の段の番号が 5 でない" + mae
    if h.get("commit") != han:
        return "hajime.json の commit が、段 5 の許しの行の版と違う" + mae
    return None


def terashi5(h, d, name, kz, han):
    return atama5(h, name) or S.bn_no_chigai(d) or V4.narabi_no_soto(d, name, kz) or han_chigai5(d, han)


class H5(V4.H4):
    """段 5 の走り。線の当て方（ateru）は段 4 の走りと同じ。照らしの版と段の番号だけを替える"""
    def __init__(s, dan5, name, hyou, kz, ks, han):
        s.han = han
        super().__init__(dan5, name, hyou, kz, ks)

    def yomu(s, hyou, kz, ks):
        try:
            D.Hashiri2.yomu(s, hyou, kz, ks)
            w = terashi5(s.h, s.d, s.name, kz, s.han)
            if w:
                raise Y.Kakeru(w)
        except Y.Kakeru:
            raise
        except Exception as e:
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")


def hoka5(d, name, hyou, kz, ks, han):
    """有限でない数のほかに、欠け・記録の形の異常・頭の違いが在れば、その字。無ければ None（段 4 の hoka4 と同じ形）"""
    w = D.kake_hoka(d, name, hyou, kz, ks)
    if w:
        return w
    try:
        h = D.gyou_atama(d + "/log")
        w = terashi5(h, d, name, kz, han)
        if w:
            return w
        if Y.gyou(d + "/bn.json")[0].get("name") != name:
            return "bn.json の name が違う"
        c0 = D.yomu_joutai(d + "/s_000.npz", "c1")[0]
        if np.isfinite(c0).all():
            B = Y.BN(c0.astype(complex), h["SGM"])[0]
            bn = Y.mp.mpf(Y.gyou(d + "/bn.json")[0]["B_N"])
            if not float(abs(bn / B - 1)) <= 1e-12:
                return "B_N が、bn.json と、この台本の 45 桁の数えで合わない"
    except Y.Kakeru as e:
        return str(e)
    except Exception as e:
        return f"照らせない（{type(e).__name__}）"
    return None


def yomu_mae4(f):
    """段 4 の前の読みの語 {名: (行, 語)}。格子 48 の S2 の 6 本が要る。段 1〜3 の走りの名も在れば取る。足りない・形が違う時は止まる"""
    tomaru = "：走りを読まず、何も書かない（段 5 の語は出さない）"
    try:
        q = json.load(open(f, encoding="utf-8"))
    except (OSError, ValueError):
        q = None
    if not isinstance(q, dict):
        raise SystemExit("段 4 の前の読みのファイルが無いか読めない" + tomaru)
    go = {(None, None), (1, "判定不能"), (2, "判定不能"), (4, "未達"), (5, "判定不能"), (6, "未達"), (10, "判定不能")}      # go4 の出す行と語の全部
    o = {}
    for n in Y.KAMI["S"][1] + D.S_NA + S.NA + V4.NA4:
        v = q.get(n)
        if n not in q and n not in V4.NA4:
            continue
        if not isinstance(v, dict) or "row" not in v or "word" not in v or not (v["row"] is None or type(v["row"]) is int) or not (v["word"] is None or isinstance(v["word"], str)):
            raise SystemExit(f"段 4 の前の読みのファイルに、{n} の row と word が無いか、形が違う" + tomaru)
        if n in V4.NA4 and (v["row"], v["word"]) not in go:
            raise SystemExit(f"段 4 の前の読みのファイルの {n} の行と語の組が、語の表に無い" + tomaru)
        o[n] = (v["row"], v["word"])
    return o


def terashi4(H, mae):
    """読み直した段 1〜4 の語が、前の読みのファイルの語と違う所の字の並び。空なら同じ"""
    return [f"{q.name}（今 行 {q.row}、語 {q.word}。前 行 {mae[q.name][0]}、語 {mae[q.name][1]}）" for q in H if q.name in mae and (q.row, q.word) != mae[q.name]]


def sen6_60(q, c48):
    """線 6 の格子 48→60 の 1 組。どちらも時刻 .25 までの u_rho の最大（段 4 の sen6_48 と同じ式と順）"""
    c, f = D.saidai25(c48), D.saidai25(q)
    q.slope = math.log(c / f) / math.log(q.N / c48.N) if c > 0 and f > 0 else None
    z = q.sai["sen6"] = dict(arai_48=c, komakai_60=f, katamuki=q.slope, F=q.F, F_zan=q.sai.get("F_zan"), F_S0=q.sai.get("F_S0"))
    if f <= 1e-11:
        z["kumi"] = "丸めに届いた（通す）"
    elif q.F is None:
        z["kumi"] = "当てていない（床 F が出ない）"
    elif f < 100 * q.F:
        q.yomenai, z["kumi"] = True, "読めない（細かい方が 100F より小さい）"
    elif q.slope is not None and q.slope >= 1.8:
        z["kumi"] = "1.8 以上（通す）"
    else:
        z["kumi"] = "1.8 より小さい（外）"
        q.lines["6"] = {"pass": False, "worst": None if q.slope is None else 1.8 - q.slope}
    zen = "傾き " + ("出ない" if q.slope is None else f"{q.slope:.4f}") + f"、{z['kumi']}"
    if q.yomenai:
        zen += f"、F の 2 つの分 {q.sai['F_zan']:.3e}・{q.sai['F_S0']:.3e}"
    q.chui.append("線 6 の 48→60 の組：" + zen)


def go5(q, a24, c48, s0, hazure):
    """語の表。順は段 4 の go4 と同じ（線 7・8 の外が先）。hazure：同じ滴・位置の格子 24・36 の S2 のうち、版の違う走りの名"""
    a24_ok, c48_ok = a24.complete and a24.name not in hazure, c48.ate and not hazure
    if not q.complete:
        q.row, q.word = 1, "判定不能"
    elif any(q.lines[k]["pass"] is False for k in ("7", "8")):
        q.row, q.word = 4, "未達"
    elif not q.ate:
        q.row, q.word = 10, "判定不能"
    elif a24_ok and max(x["u_rho"] for x in a24.r) <= 1e-11:
        q.row, q.word = 2, "判定不能"
    elif q.yomenai:
        q.row, q.word = 5, "判定不能"
    elif q.lines["6"]["pass"] is False:
        q.row, q.word = 6, "未達"
    q.aite_dame = not (a24_ok and c48_ok and s0.complete)
    if q.complete and q.aite_dame:
        q.chui.append("相手（格子 24・48 の S2 か、格子 48 の S0）が欠けるか、格子 24・36 の S2 の版が違い、行 2・線 6・床のどれかが出ない")
        if q.word != "未達":
            q.complete, q.row, q.word = False, 1, "判定不能"
            q.wake.append("線 6 か床の入力が欠けたか、版が違う")


def yomu5(dan5, han, aite, C, E, hs, kz, ks, warui):
    s0, c48 = {q.name: q for q in C}, {q.name: q for q in E}
    H = []
    for n in NA5:
        _, d, _, p, _ = n.split("_")
        q = H5(dan5, n, hs, kz, ks, han)
        H.append(q)
        a0, a24, b = s0[f"S0_{d}_48_1"], aite[f"S2_{d}_24_{p}"], c48[f"S2_{d}_48_{p}"]
        hazure = [a for a in (a24.name, f"S2_{d}_36_{p}") if a in warui]
        q.invalid = b.invalid                    # 格子 24 が時刻 .25 まででだけ 1e-11 以下。この 1 本と 48→60 の組に付ける（8278592726）
        nf = V4.hiyuugen(q.d)
        if nf:
            q.chui.append("有限でない数（NaN・inf）の欄と歩：" + "、".join(nf))
        tn = V4.t_no_warui(q.d)
        if tn:
            q.chui.append("状態の t に有限でない数（使わない配列。止めない）：" + "・".join(tn))
        if hazure:
            q.chui.append("版の違う走りを使う（P 統括へ）：" + "、".join(f"{a}（{warui[a]}）" for a in hazure))
        if q.complete:
            V4.ateru4(q, a0)
            if q.complete and not q.ate:
                V4.ateru_soto(q, kz)
        else:
            S.nashi(q)
        if q.complete and q.ate and not q.invalid:
            if b.ate and not hazure:             # 格子 48 の走り自身が読めて測れていれば、その相手の欠けに依らず傾きは出る
                sen6_60(q, b)
            else:
                q.chui.append("線 6 の 48→60 の組は当てていない：格子 48 の相手が読めないか測れないか、格子 24・36 の S2 が版の違う走り")
        go5(q, a24, b, a0, hazure)
        if not q.complete and any(x.startswith("head の ") or (x.startswith("歩 ") and x.endswith(" の cells")) for x in nf):
            if V4.ateru_soto(q, kz):             # 8232694164 の 2
                q.chui.append("頭の数の欄か log の cells が有限でない走りで、有限の数で線 7・8 の外が見えた。行 1 のまま。P 統括へ")
        elif not q.complete and nf and not (q.died or q.tomatta):      # 8219544969 の 1
            w = hoka5(q.d, n, hs, kz, ks, han)
            if w:
                q.wake.append(f"ほかの欠けか違いも在る：{w}")
            elif V4.ateru_soto(q, kz):
                q.row, q.word = 4, "未達"
        if q.invalid:
            q.chui.append(V4.INVALID + "。48→60 の組も INVALID。値の後に決めず P 統括へ")
            q.aite_dame = True
            if q.word != "未達":
                q.complete, q.row, q.word = False, 1, "判定不能"
                q.wake.append(V4.INVALID)
        V4.ran78(q, kz)
    return H


def kami_no_go5(H, pairs, ban=()):
    """S の紙の、段 5 を読んだ後の語。未達が 1 本でも在れば未達。段 1〜5 の走りと次数の組が全部そろって読めて、外れが無い時だけ「条件付き」。ほかは出さない"""
    soto = lambda q: [k for k, v in q.lines.items() if v["pass"] is False]
    W = "重い W が読み終わるまで、G4 と項目 16 は「判定不能」のまま"
    o = [f"段 1〜5 の S の {len(H)} 本の読み（格子 60 は時刻 .25 まで）。S3 は 256 点の設定で"]
    o += [f"{w}。その段の走りの全部を版の違う走りにした（P 統括へ）" for w in ban]
    for g, k, t in (("36", "24→36", "。前の読みの投稿 8162338497 には、行 5 の有無が書かれていない"), ("48", "36→48", ""), ("60", "48→60", "")):
        a = [q.name for q in H if q.name.startswith("S2_") and q.name.split("_")[2] == g and q.row == 5]
        if a:
            o.append(f"格子 {g} の行 5「次数は読めない」（{k} の組）：" + "、".join(a) + t)
    u = [(q.sai["u_rho_max"], q.name) for q in H if q.kata == "S2" and q.complete and "u_rho_max" in q.sai]
    if u:
        o.append("不等間隔の円には偽の流れが在る。読めた S2 の ‖u‖_ρ の最大は %.3e（%s）" % max(u))
    dame = [q.name + ("（途中で止まった）" if getattr(q, "tomatta", None) or q.died else "") for q in H if not q.complete and q.word != "未達"]
    if dame:
        o.append("読めない走り（NOT RUN か INVALID。S の止まった走りは行 1）：" + "、".join(dame))
    narabi = [f"{q.name} 行 {q.row} {q.word}" + (f"（{'・'.join(q.wake)}）" if q.wake else "") + (f"（線 {'・'.join(soto(q))} の外）" if soto(q) else "") for q in H if q.word]
    if narabi:
        o.append("、".join(narabi))
    o += [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    a = [q for q in H if q.word == "未達"]
    if a:
        return dict(row=min(q.row for q in a), word="未達", note="。".join([W] + o))
    nokori = [q.name for q in H if q.word or not q.complete or getattr(q, "aite_dame", False)]
    nokori += [f"{k.replace('_', ' ')} の組" for k, v in pairs.items() if "（通す）" not in v["kumi"]]
    if nokori or len(pairs) != 18:
        return dict(row=None, word=None, note="。".join(["S の紙の語は出さない。段 1〜5 の走りと次数の組が、全部はそろって読めていない：" + "、".join(nokori), W] + o))
    return dict(row=GYOU_JOUKEN, word="条件付き", note="。".join(["線 5〜8 は、当てた走りと組の全部で内。証 6 がまだ無いので「条件付き」まで（固定の表の 1.4 節）", W] + o))


def main(dan1, dan2, dan3, dan4, dan5, han, mae4, kotei, hyou, out):
    if han not in HAN5:
        raise SystemExit("段 5 の版の引数が、知っている 2 つの版のどちらでもない：何も開かない")
    require_open = Y.mon()
    dame = []
    for g in KUMI:                               # 値の前に、門を全部聞く
        try:
            require_open(D.HAN, g)
        except SystemExit as e:
            dame.append(str(e))
    if dame:
        raise SystemExit("許しが無い：何も開かない（" + "／".join(dame) + "）")
    if any(v is None for b in V4.BAN12.values() for v in b.values()):
        raise SystemExit("段 1・2 の版の定数 BAN12 が空欄：走りを読まない")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks, kz = sha(hyou), sha(kotei), json.load(open(kotei, encoding="utf-8"))
    mae = yomu_mae4(mae4)                        # 走りより先に、段 4 の語の相手を見る
    # ここから段 4 の読みまでは、段 4 の台本の main と同じ順
    ban = V4.dan_kiroku((dan1, dan2, dan3), hs, kz)
    A = V4.yomu1(dan1, hs, kz, ks)
    B, aite = V4.yomu2(dan1, dan2, hs, kz, ks)
    C = V4.yomu3(dan3, hs, kz, ks)
    chigai = V4.terashi(A, B, C)
    if chigai:
        raise SystemExit("段 1〜3 の語が、前の読みと違う：段 4・5 は開かず、何も書かない。P 統括へ：" + "、".join(chigai))
    warui = {}
    for dan, H in ((1, A), (2, B)):
        for q in H:
            w = ban[dan] if dan in ban else V4.han12(q.d, dan, q.complete)
            if w:
                warui[q.name] = w
    V4.han_no_tani(A, B, warui)
    for q in B:
        if q.name.startswith("S2_") and q.row == 5:
            q.sai["sen6"] = dict(q.sai["sen6"], kumi="行 5「次数は読めない」（細かい方が 100F より小さい）")
    E = V4.yomu4(dan4, aite, B, C, hs, kz, ks, warui)
    chigai = terashi4(A + B + C + E, mae)        # 段 5 を開く前に照らす（8278592726 の 1）
    if chigai:
        raise SystemExit("読み直した段 1〜4 の語が、段 4 の前の読みと違う：段 5 は開かず、何も書かない。P 統括へ：" + "、".join(chigai))
    for q in B + E:                              # 段 4 までの台本の note のうち、段 5 を読んだ後に合わなくなる字だけを落とす
        q.chui = [c.replace("（48→60 の組は流していない）", "").replace("（48・60 の組は当てていない）", "") for c in q.chui]
    G = yomu5(dan5, han, aite, C, E, hs, kz, ks, warui)
    runs, sai, pairs, kumi_na = {}, {}, {}, {2: "24_36", 4: "36_48", 5: "48_60"}
    for dan, H in ((1, A), (2, B), (3, C), (4, E), (5, G)):
        for q in H:
            runs[q.name] = dict(dan=dan, hyou_ok=q.hyou_ok, complete=q.complete and not getattr(q, "aite_dame", False), lines=q.lines, F=q.F, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR)
            sai[q.name] = dict(row=q.row, word=q.word, wake=q.wake, chui=q.chui, **q.sai)
            if "sen6" in q.sai:
                pairs[f"{q.name.split('_')[1]}_{q.name.split('_')[3]}_{kumi_na[dan]}"] = q.sai["sen6"]
    for H, gs in ((E, ("24_36", "36_48")), (G, ("48_60",))):
        for q in H:
            if q.invalid:
                _, d, _, p = q.name.split("_")[:4]
                for g in gs:
                    pairs[f"{d}_{p}_{g}"] = dict(pairs.get(f"{d}_{p}_{g}", {}), kumi=V4.INVALID)
    for d in "lh":                               # 当てなかった 48→60 の組も、名を出す
        for p in "123":
            pairs.setdefault(f"{d}_{p}_48_60", dict(kumi="当てていない（走りか相手が読めないか、版が違う）"))
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks, mae4_sha256=sha(mae4), han5=han), runs=runs, pairs=pairs, sheets=dict(S=kami_no_go5(A + B + C + E + G, pairs, list(ban.values()))))
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f == out + ".shousai.json")
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 11:
        raise SystemExit("使い方：yomi_b_s5.py <dan1> <dan2> <dan3> <dan4> <dan5> <段 5 の版> <段 4 の前の読みの語> <kotei980.json> <980_LINES.md> <out.json>")
    main(*sys.argv[1:])
