"""#980 の段 3 の G4 の S0 の格子 48 の 2 本（S0_l_48_1・S0_h_48_1）の読みの台本（2 本のうちの b）。
python -I -B yomi_b_s48.py <dan3> <kotei980.json> <980_LINES.md> <out.json>
<dan3> は走りの台本 s48980.py の OUT/hon（下に走りの名の置き場が在る所）。kotei980.json は走りの版 8447b7bf の物。
元の字：固定の表 980_LINES.md（f3e581bf）、元の紙 V_980_sen.md（90b9e078。G4 の語の表）、補い 980_yomi_hosoku.md（5adf7ccf）、決め 980_awase/KETTEI_dan2.md（880f4b48）、流す版 8447b7bf。
当てる線は 5（‖u‖_ρ ≤ 1e-11、速さ ≤ 1e-9）と 8（面積・形・圧力）だけ。6・7 は S2・S3 の線、1〜4 は M4 の線。
読みの道具は、同じ所の yomi_b.py・yomi_b_dan2.py（どちらも 0ff6a9fc の写し。替えない）を使う。dan1・dan2 の走りは開かない。
走りを開く前に、門 require_open(表の版, "980-S-dan3") を呼ぶ。許しが無ければ何も開かず、何も書かない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, importlib.util

_s = importlib.util.spec_from_file_location("yomi_b_dan2_980", os.path.join(os.path.dirname(os.path.abspath(__file__)), "yomi_b_dan2.py"))
D = importlib.util.module_from_spec(_s)
_s.loader.exec_module(D)                         # yomi_b.py を読み、RLIMIT_AS が掛かる
Y = D.Y
import numpy as np

KUMI = "980-S-dan3"
NA = ["S0_l_48_1", "S0_h_48_1"]
NAGASHITA = "8447b7bf1919a3bd4ec98f63eade618fbfc094cc"      # 走りの版（#980 の 8165815382）。出口の記録の commit
SEN = ("5", "8")
_katachi = D.hyou_no_katachi


def hyou_no_katachi(kz, name, n, N):
    """S0 の始めの曲線は、等間隔の円（走りの台本 mondai980.py の circle）。段 2 の台本の式は S2・S3 の不等間隔の円なので、S0 だけ替える"""
    if name.split("_")[0] != "S0":
        return _katachi(kz, name, n, N)
    ctr = complex(*(.5 + b / N for b in kz["kyotsu"]["ichi"]["v"][name.split("_")[3]]))
    return ctr + kz["S"]["R"]["v"] * np.exp(2j * np.pi * np.arange(n) / n)


D.hyou_no_katachi = hyou_no_katachi


def han_no_chigai(d):
    """出口の記録の commit が、走りの版と違えば字。deguchi.json が無い・読めない時は、ほかの照らしが名指すので None"""
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(q, dict) or q.get("commit") != NAGASHITA:
        return "deguchi.json の commit が、走りの版 8447b7bf と違うか、無い"
    return None


class Hashiri3(D.Hashiri2):
    def yomu(s, hyou, kz, ks):
        try:
            super().yomu(hyou, kz, ks)
            w = han_no_chigai(s.d)
            if w:
                raise Y.Kakeru(w)
        except Y.Kakeru:
            raise
        except Exception as e:                   # どんな中身でも落とさず、欠けにする（決め 44）
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")

    def __init__(s, dan, name, hyou, kz, ks):
        super().__init__(dan, name, hyou, kz, ks)
        s.tomatta = None if s.complete else D.tomatta_nan(s.d)[0]


def nashi(q):
    q.F = q.ident = q.pA = q.pR = None
    q.lines = {x: {"pass": None, "worst": None} for x in Y.SEN}


def ateru(q):
    """線 5・8 を当てる。数が出ないか有限でなければ ate は False（語の表の行 10）"""
    try:
        q.ateru(None)
        v = [q.lines[k]["worst"] for k in SEN] + [q.pA, q.pR, q.F, q.ident]
        if any(q.lines[k]["pass"] is None for k in SEN) or not all(x is not None and math.isfinite(x) for x in v):
            raise ValueError("当てるはずの線が出ないか、測りの数が有限でない")
        q.ate = True
        u = lambda a: max(max(x["umax_L"], x["umax_H"]) for x in a) if a else None
        ato, mae = u([a for a in q.r if a["k"] * q.tau >= .5 * (1 - 1e-12)]), u([a for a in q.r if a["k"] * q.tau <= .5 * (1 + 1e-12)])
        if ato is not None and mae:              # 元の紙の「記録だけ」
            q.sai["hayasa_ato_mae"] = ato / mae
            if ato / mae > 1.1:
                q.chui.append(f"後の半分で大きい（速さの比 {ato / mae:.3f}。記録だけ）")
    except Y.Kakeru as e:
        q.complete = False
        q.wake.append(str(e))
    except Exception as e:
        q.wake.append(f"測りが数を出せなかった：{type(e).__name__}")
    if not q.ate:
        nashi(q)


def go(q):
    """G4 の語の表を上から順に。合格の語（行 7・8）は出さない"""
    if not q.complete:
        q.row, q.word = 1, "判定不能"
    elif not q.ate:
        q.row, q.word = 10, "判定不能"
    elif q.lines["5"]["pass"] is False and q.F > 1e-11:
        q.row, q.word = 3, "判定不能"
    elif any(q.lines[k]["pass"] is False for k in SEN):
        q.row, q.word = 4, "未達"


def kami_no_go(H):
    """段 3 の 2 本だけの語。未達が在れば未達、無くて判定不能が在れば判定不能、どれも無ければ語は出さない"""
    soto = lambda q: [k for k, v in q.lines.items() if v["pass"] is False]
    narabi = [(f"{q.name} 行 {q.row} {q.word}" if q.word else f"{q.name} 語はまだ出ない") + (f"（{'・'.join(q.wake)}）" if q.wake else "") + (f"（線 {'・'.join(soto(q))} の外）" if soto(q) else "") for q in H]
    o = [f"段 3 の S0 の格子 48 の {len(H)} 本だけの読み。当てた線は 5・8。S の紙の段 1・2 の語は、この台本は読まない", "、".join(narabi)]
    dame = [q.name + ("（途中で止まった）" if q.tomatta else "") for q in H if not q.complete]
    if dame:
        o.append("読めない走り（NOT RUN か INVALID。S の止まった走りは行 1）：" + "、".join(dame))
    o += [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    for w in ("未達", "判定不能"):
        a = [q for q in H if q.word == w]
        if a:
            return dict(row=min(q.row for q in a), word=w, note="。".join(o))
    return dict(row=None, word=None, note="。".join(["語はまだ出ない（紙の合格の語は出さない）"] + o))


def main(dan3, kotei, hyou, out):
    require_open = Y.mon()
    try:
        require_open(D.HAN, KUMI)                # 値の前
    except SystemExit as e:
        raise SystemExit(f"許しが無い：何も開かない（{e}）")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks, kz = sha(hyou), sha(kotei), json.load(open(kotei, encoding="utf-8"))
    H, runs, sai = [], {}, {}
    for n in NA:
        q = Hashiri3(dan3, n, hs, kz, ks)
        H.append(q)
        if q.complete:
            ateru(q)
        else:
            nashi(q)
        go(q)
        runs[n] = dict(hyou_ok=q.hyou_ok, complete=q.complete, lines=q.lines, F=q.F, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR)
        sai[n] = dict(row=q.row, word=q.word, wake=q.wake, tomatta=q.tomatta, chui=q.chui, **q.sai)
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks), runs=runs, sheets=dict(S=kami_no_go(H)))
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f == out + ".shousai.json")
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("使い方：yomi_b_s48.py <dan3> <kotei980.json> <980_LINES.md> <out.json>")
    main(*sys.argv[1:])
