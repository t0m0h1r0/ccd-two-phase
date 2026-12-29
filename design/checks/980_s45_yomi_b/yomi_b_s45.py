"""#980 の G4 の止まった形（S）の、段 4（S2 の格子 48 の 6 本）の走りまでの読みの台本（2 本のうちの b）。
python -I -B yomi_b_s45.py <dan1> <dan2> <dan3> <dan4> <kotei980.json> <980_LINES.md> <out.json>
<dan1>・<dan2> は段 1・2 の置き場（下に走りの名）。<dan3> は s48980.py の OUT/hon、<dan4> は s45980.py（--dan 4）の OUT/hon（上の OUT に hajime.json が在る）。
元の字：固定の表 980_LINES.md（f3e581bf）の 1・4 節、元の紙 V_980_sen.md（90b9e078）の G4 の節、走りの版 518dbfa2 の s45980.py。
段 1〜3 の走りの読みと線の当て方は、隣の場所 980_s48_yomi_b の 3 本の台本（替えない）をそのまま使う。段 4 で足すのは、線 6 の格子 36→48 の組と、床 F の S0 を格子 48 にする事、走りの版と段の番号の照らし。
段 5（格子 60）は読まない。格子 48→60 の組は「流していない」で、合格の語は出さない。
走りを開く前に、門 require_open を 4 つの組の全部で呼ぶ。1 つでも許しが無ければ、何も開かず、何も書かない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, importlib.util

_s = importlib.util.spec_from_file_location("yomi_b_s48_980", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "980_s48_yomi_b", "yomi_b_s48.py"))
S = importlib.util.module_from_spec(_s)
_s.loader.exec_module(S)                         # yomi_b.py・yomi_b_dan2.py も読み、RLIMIT_AS が掛かる
D, Y = S.D, S.Y

KUMI = ("980-S-dan1", "980-S-dan2", "980-S-dan3", "980-S-dan4")
NA4 = [f"S2_{d}_48_{p}" for d in "lh" for p in "123"]
NAGASHITA4 = "518dbfa25892275e9ebfa3f620d37662d68449bc"      # 段 4 の走りの版（出口の記録と hajime.json の commit）。違う版で流したら、値の前に直す


def han4(d):
    """走りの出口の記録の commit と、OUT の hajime.json の段の番号・commit。違えば字"""
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
    except (OSError, ValueError):
        return "deguchi.json が無いか読めない"
    if not isinstance(q, dict) or q.get("commit") != NAGASHITA4:
        return "deguchi.json の commit が、段 4 の走りの版と違うか、無い"
    try:
        h = json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(d))), "hajime.json"), encoding="utf-8"))
    except (OSError, ValueError):
        return "段の始めの記録 hajime.json が無いか読めない"
    if not isinstance(h, dict) or type(h.get("dan")) is not int or h["dan"] != 4:
        return "hajime.json の段の番号が 4 でない"
    if h.get("commit") != NAGASHITA4:
        return "hajime.json の commit が、段 4 の走りの版と違う"
    return None


class H1(Y.Hashiri):
    """段 1 の走り。読み方は段 1 の台本のまま。どんな中身でも落とさず欠けにする"""
    def yomu(s, hyou, kz, ks):
        try:
            super().yomu(hyou, kz, ks)
        except Y.Kakeru:
            raise
        except Exception as e:
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")


class H4(S.Hashiri3):
    """段 4 の走り。段 3 の照らしのうち、版の照らしを段 4 の版と段の番号にする"""
    def yomu(s, hyou, kz, ks):
        try:
            D.Hashiri2.yomu(s, hyou, kz, ks)
            w = S.atama_no_chigai(s.h, s.name) or S.bn_no_chigai(s.d) or S.joutai_no_warui(s.d) or han4(s.d)
            if w:
                raise Y.Kakeru(w)
        except Y.Kakeru:
            raise
        except Exception as e:
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")


def yomu1(dan1, hs, kz, ks):
    """段 1 の S の 10 本（段 1 の台本の main の S の分と同じ順と当て方）"""
    H = {}
    for n in Y.KAMI["S"][1]:
        q = H[n] = H1(dan1, n, hs, kz, ks)
        q.ate = False
        if q.complete:
            try:
                q.ateru(H.get(f"S0_{n.split('_')[1]}_24_1"))
                aru = ("7", "8") if q.kata == "S2" else ("5", "8")
                v = [q.lines[k]["worst"] for k in aru] + [q.pA, q.pR, q.ident]
                if any(q.lines[k]["pass"] is None for k in aru) or not all(x is not None and math.isfinite(x) for x in v):
                    raise ValueError("当てるはずの線が出ないか、測りの数が有限でない")
                q.ate = True
            except Y.Kakeru as e:
                q.complete = False
                q.wake.append(str(e))
            except Exception as e:
                q.wake.append(f"測りが数を出せなかった：{type(e).__name__}")
        if not q.complete:
            S.nashi(q)
            q.row, q.word = 1, "判定不能"        # 固定の表 1.4・元の紙：S の欠け・止まった走りは行 1
        elif not q.ate:
            S.nashi(q)
            q.row, q.word = 10, "判定不能"
        else:
            q.go()
    return list(H.values())


def yomu2(dan1, dan2, hs, kz, ks):
    """段 2 の S の 8 本（段 2 の台本の main の S の分と同じ）。(走り, dan1 の相手)"""
    aite = {n: D.Aite(dan1, n, hs, kz, ks) for n in D.AITE}
    H = []
    for n in D.S_NA:
        q = D.Hashiri2(dan2, n, hs, kz, ks)
        H.append(q)
        if q.complete:
            D.ateru(q, aite)
        D.go(q, aite)
        q.yometa = q.complete                    # この走り自身が読めたか（dan1 の欠けで落とす前）
        q.aite_dame = q.kata == "S2" and not (aite[f"S0_{n.split('_')[1]}_24_1"].complete and aite[n.replace("_36_", "_24_")].complete)
        if q.complete and q.aite_dame:
            q.chui.append("dan1 の相手が欠けて、線 6 と床が出ない")
            if q.word != "未達":
                q.complete, q.row, q.word = False, 1, "判定不能"
                q.wake.append("線 6 の入力（dan1）が欠けた")
    return H, aite


def yomu3(dan3, hs, kz, ks):
    H = []
    for n in S.NA:
        q = S.Hashiri3(dan3, n, hs, kz, ks)
        H.append(q)
        if q.complete:
            S.ateru(q)
        else:
            S.nashi(q)
        S.go(q)
    return H


def ateru4(q, s0):
    """線 7・8 と床 F。s0 は同じ滴の S0 の格子 48 の走り"""
    try:
        q.ateru(s0)
        v = [q.lines[k]["worst"] for k in ("7", "8")] + [q.pA, q.pR, q.ident] + ([] if q.F is None else [q.F])
        if any(q.lines[k]["pass"] is None for k in ("7", "8")) or not all(x is not None and math.isfinite(x) for x in v):
            raise ValueError("当てるはずの線が出ないか、測りの数が有限でない")
        q.ate = True
        u = lambda a: max(max(x["umax_L"], x["umax_H"]) for x in a) if a else None
        ato, mae = u([a for a in q.r if a["k"] * q.tau >= .5 * (1 - 1e-12)]), u([a for a in q.r if a["k"] * q.tau <= .5 * (1 + 1e-12)])
        if ato is not None and mae:
            q.sai["hayasa_ato_mae"] = ato / mae
            if ato / mae > 1.1:
                q.chui.append(f"後の半分で大きい（速さの比 {ato / mae:.3f}。記録だけ）")
    except Y.Kakeru as e:
        q.complete = False
        q.wake.append(str(e))
    except Exception as e:
        q.wake.append(f"測りが数を出せなかった：{type(e).__name__}")
    if not q.ate:
        S.nashi(q)


def sen6_48(q, c36):
    """線 6 の格子 36→48 の 1 組。どちらも時刻 .25 までの u_rho の最大"""
    c, f = D.saidai25(c36), D.saidai25(q)
    q.slope = math.log(c / f) / math.log(q.N / c36.N) if c > 0 and f > 0 else None
    z = q.sai["sen6"] = dict(arai_36=c, komakai_48=f, katamuki=q.slope, F=q.F, F_zan=q.sai.get("F_zan"), F_S0=q.sai.get("F_S0"))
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
    q.chui.append("線 6 の 36→48 の組（48→60 の組は流していない）：" + zen)


def go4(q, a24, c36, s0):
    """語の表。順は段 2 の台本と同じ（線 7・8 の外が行 2 より先）。合格の語は出さない"""
    if not q.complete:
        q.row, q.word = 1, "判定不能"
    elif not q.ate:
        q.row, q.word = 10, "判定不能"
    elif any(q.lines[k]["pass"] is False for k in ("7", "8")):
        q.row, q.word = 4, "未達"
    elif a24.complete and max(x["u_rho"] for x in a24.r) <= 1e-11:
        q.row, q.word = 2, "判定不能"
    elif q.yomenai:
        q.row, q.word = 5, "判定不能"
    elif q.lines["6"]["pass"] is False:
        q.row, q.word = 6, "未達"
    q.aite_dame = not (a24.complete and c36.yometa and s0.complete)
    if q.complete and q.aite_dame:
        q.chui.append("相手（格子 24・36 の S2 か、格子 48 の S0）が欠けて、行 2・線 6・床のどれかが出ない")
        if q.word != "未達":
            q.complete, q.row, q.word = False, 1, "判定不能"
            q.wake.append("線 6 か床の入力が欠けた")


def yomu4(dan4, aite, H2, H3, hs, kz, ks):
    c36 = {q.name: q for q in H2}
    s0 = {q.name: q for q in H3}
    H = []
    for n in NA4:
        q = H4(dan4, n, hs, kz, ks)
        H.append(q)
        a0 = s0[f"S0_{n.split('_')[1]}_48_1"]
        b = c36[n.replace("_48_", "_36_")]
        a24 = aite[n.replace("_48_", "_24_")]
        if q.complete:
            ateru4(q, a0)
        else:
            S.nashi(q)
        if q.complete and q.ate:
            if b.yometa:                          # 36 の走り自身が読めていれば、dan1 の欠けに依らず傾きは出る
                sen6_48(q, b)
            else:
                q.chui.append("線 6 の 36→48 の組は当てていない：格子 36 の相手が読めない")
        go4(q, a24, b, a0)
    return H


def kami_no_go(H, H4_):
    """S の紙の、段 4 の走りまでの語。未達が 1 本でも在れば未達、無くて判定不能が在れば判定不能、どれも無ければ語は出さない"""
    soto = lambda q: [k for k, v in q.lines.items() if v["pass"] is False]
    narabi = [f"{q.name} 行 {q.row} {q.word}" + (f"（{'・'.join(q.wake)}）" if q.wake else "") + (f"（線 {'・'.join(soto(q))} の外）" if soto(q) else "") for q in H if q.word]
    o = [f"段 1〜4 の S の {len(H)} 本の読み。格子 48→60 の組と格子 60 の走りは、流していない。S3 は 256 点の設定で"]
    u = [(q.sai["u_rho_max"], q.name) for q in H if q.kata == "S2" and q.complete and "u_rho_max" in q.sai]
    if u:
        o.append("不等間隔の円には偽の流れが在る。読めた S2 の ‖u‖_ρ の最大は %.3e（%s）" % max(u))
    dame = [q.name + ("（途中で止まった）" if getattr(q, "tomatta", None) or q.died else "") for q in H if not q.complete]
    if dame:
        o.append("読めない走り（NOT RUN か INVALID。S の止まった走りは行 1）：" + "、".join(dame))
    if narabi:
        o.append("、".join(narabi))
    o += [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    for w in ("未達", "判定不能"):
        a = [q for q in H if q.word == w]
        if a:
            return dict(row=min(q.row for q in a), word=w, note="。".join(o))
    return dict(row=None, word=None, note="。".join(["語はまだ出ない（紙の合格の語は出さない）"] + o))


def main(dan1, dan2, dan3, dan4, kotei, hyou, out):
    require_open = Y.mon()
    dame = []
    for g in KUMI:                               # 値の前に、門を全部聞く
        try:
            require_open(D.HAN, g)
        except SystemExit as e:
            dame.append(str(e))
    if dame:
        raise SystemExit("許しが無い：何も開かない（" + "／".join(dame) + "）")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks, kz = sha(hyou), sha(kotei), json.load(open(kotei, encoding="utf-8"))
    A = yomu1(dan1, hs, kz, ks)
    B, aite = yomu2(dan1, dan2, hs, kz, ks)
    C = yomu3(dan3, hs, kz, ks)
    E = yomu4(dan4, aite, B, C, hs, kz, ks)
    runs, sai, pairs = {}, {}, {}
    for dan, H in ((1, A), (2, B), (3, C), (4, E)):
        for q in H:
            runs[q.name] = dict(dan=dan, hyou_ok=q.hyou_ok, complete=q.complete and not getattr(q, "aite_dame", False), lines=q.lines, F=q.F, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR)
            sai[q.name] = dict(row=q.row, word=q.word, wake=q.wake, chui=q.chui, **q.sai)
            if "sen6" in q.sai:
                pairs[f"{q.name.split('_')[1]}_{q.name.split('_')[3]}_{'24_36' if dan == 2 else '36_48'}"] = q.sai["sen6"]
    for d in "lh":
        for p in "123":
            pairs[f"{d}_{p}_48_60"] = dict(kumi="流していない")
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks), runs=runs, pairs=pairs, sheets=dict(S=kami_no_go(A + B + C + E, E)))
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f == out + ".shousai.json")
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 8:
        raise SystemExit("使い方：yomi_b_s45.py <dan1> <dan2> <dan3> <dan4> <kotei980.json> <980_LINES.md> <out.json>")
    main(*sys.argv[1:])
