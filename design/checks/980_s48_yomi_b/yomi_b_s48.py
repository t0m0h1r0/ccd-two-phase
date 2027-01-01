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
import sys, re, json, math, hashlib, importlib.util

_s = importlib.util.spec_from_file_location("yomi_b_dan2_980", os.path.join(os.path.dirname(os.path.abspath(__file__)), "yomi_b_dan2.py"))
D = importlib.util.module_from_spec(_s)
_s.loader.exec_module(D)                         # yomi_b.py を読み、RLIMIT_AS が掛かる
Y = D.Y
import numpy as np

KUMI = "980-S-dan3"
NA = ["S0_l_48_1", "S0_h_48_1"]
NAGASHITA = "8447b7bf1919a3bd4ec98f63eade618fbfc094cc"      # 走りの版（#980 の 8165815382）。出口の記録の commit
# 走りの head の sha256 の 17 ファイル（run980.py の files）。版 NAGASHITA の木の中身の SHA-256（git show <版>:<道> | sha256sum）
SHA17 = {
    "run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a",   # design/checks/980_dai/run980.py
    "start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",   # design/checks/980_dai/start145.py
    "kotei980.py": "28ec013501235118cbc9b2ce59ba96e744a27ca6466efe943f0c7322e9df3d6e",   # design/checks/980_dai/kotei980.py
    "mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",   # design/checks/980_dai/mondai980.py
    "nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd",   # design/checks/980_dai/nami980.py
    "kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",   # design/checks/980_dai/kn980.py
    "kotei980.json": "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d",   # design/checks/980_dai/kotei980.json
    "stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709",   # crest/step/setups/stop_tau_h4/stop.py
    "fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",   # crest/step/fastA.py
    "fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6",   # crest/step/fastpy.py
    "r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",   # crest/step/r3t.py
    "r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b",   # crest/step/r3o2.py
    "r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",   # crest/step/r3r_d.py
    "r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412",   # crest/step/r2space.py
    "r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",   # crest/step/r2move.py
    "r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536",   # crest/step/r3g.py
    "theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a",   # crest/step/theta.py
}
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


def atama_no_chigai(h, name):
    """head の kind・drop・pos が走りの名（固定の表の組）のとおりで、sha256 の 17 ファイルが走りの版のとおりか。違えば字"""
    p = name.split("_")
    for k, v in (("kind", p[0]), ("drop", p[1]), ("pos", p[3])):
        if h.get(k) != v:
            return f"head の {k} が、固定の値と違う"
    q = h.get("sha256")
    if not isinstance(q, dict):
        return "head の sha256 が無い"
    w = sorted(k for k in set(SHA17) | set(q) if q.get(k) != SHA17.get(k) or k not in q)
    return f"head の sha256 が、走りの版と違うか欠ける：{'・'.join(w)}" if w else None


def bn_no_chigai(d):
    """bn.json は、全体が 1 行の 1 つの組。B_N は真偽でなく、倍精度で有限の数（書き手 bn980.py は字で書く）。違えば字"""
    try:
        t = open(d + "/bn.json", encoding="utf-8").read()
        q = json.loads(t)
        v = q["B_N"]
        if len(t.splitlines()) != 1 or not isinstance(q, dict):
            return "bn.json が、1 行の 1 つの組でない"
        if isinstance(v, bool) or not isinstance(v, (str, int, float)) or not math.isfinite(float(v)):
            return "bn.json の B_N が、倍精度で有限の数でない"
    except Exception as e:
        return f"bn.json が 1 つの組として読めないか、B_N が数でない（{type(e).__name__}）"
    return None


def joutai_no_warui(d):
    """状態のファイル（s_*.npz・st_*.npz）の全部の配列（読みに使わない t なども）。有限でない値か、読めない・数でない配列が在れば字（決め 18）"""
    for f in sorted(os.listdir(d)):
        if not re.fullmatch(r"(s|st)_\d+\.npz", f):
            continue
        try:
            with np.load(f"{d}/{f}", allow_pickle=False) as q:
                for k in q.files:
                    a = q[k]
                    if a.dtype.kind not in "iufc":
                        return f"{f} の {k} が数でない"
                    if not np.isfinite(a).all():
                        return f"有限でない数：{f} の {k}"
        except Exception as e:
            return f"{f} が読めない（{type(e).__name__}）"
    return None


class Hashiri3(D.Hashiri2):
    def yomu(s, hyou, kz, ks):
        try:
            super().yomu(hyou, kz, ks)
            w = atama_no_chigai(s.h, s.name) or bn_no_chigai(s.d) or joutai_no_warui(s.d) or han_no_chigai(s.d)
            if w:
                raise Y.Kakeru(w)
        except Y.Kakeru:
            raise
        except Exception as e:                   # どんな中身でも落とさず、欠けにする（決め 44）
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")

    def __init__(s, dan, name, hyou, kz, ks):
        super().__init__(dan, name, hyou, kz, ks)
        s.tomatta = None if s.complete else D.tomatta_nan(s.d)[0]
        if not s.complete and os.path.isdir(s.d):     # 先にほかの欠けで止まっても、状態の有限でない数は note に書く（決め 14）
            w = joutai_no_warui(s.d)
            if w and w not in s.wake:
                s.chui.append(w)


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
