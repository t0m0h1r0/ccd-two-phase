"""#980 の段 2（格子 36 の 16 本）の読みの台本（2 本のうちの b）。
python -I yomi_b_dan2.py <dan1> <dan2> <kotei980.json> <980_LINES.md> <out.json>
元の字：固定の表 980_LINES.md（f3e581bf）、元の紙 V_980_sen.md（90b9e078）、線 8 の補い 980_yomi_hosoku.md（5adf7ccf）、M4 の止まった走りの補い 980_hosoku_M4.md（81c87d07）、欄の名は 980_dai/（d9b645a3）。
曲線の道具、線 1〜5・7・8 の式、床 F、走り 1 本の欠けの確かめは、段 1 の台本 yomi_b.py の物をそのまま使う（同じ所に在る yomi_b.py を道で読む）。
紙の走りを読む前に、その紙の組で門 require_open を呼ぶ。S の紙は 980-S-dan2 と 980-S-dan1 の両方がそろった時だけ読む（どちらかが無ければ S の走りは開かず、出力の runs に出さない）。M4 は 980-M4abc-dan2 だけで、dan1 は開かない。
dan1 から開くのは、走りの名で名指した 8 本の log だけ：S0 の 2 本（時刻 .25 までの u_rho。床 F）と S2 の格子 24 の 6 本（u_rho。線 6 の傾きと、語の表の行 2）。状態・bn.json・gate.jsonl・deguchi.json と、S1 の走りは開かない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, importlib.util

_s = importlib.util.spec_from_file_location("yomi_b_980", os.path.join(os.path.dirname(os.path.abspath(__file__)), "yomi_b.py"))
Y = importlib.util.module_from_spec(_s)
_s.loader.exec_module(Y)                         # RLIMIT_AS もここで掛かる
import numpy as np

HAN = Y.HYOU_HAN
S_NA = [f"S2_{d}_36_{p}" for d in "lh" for p in "123"] + [f"S3_{d}_36_1" for d in "lh"]
M_NA = [f"MA_{d}_36_{p}" for d in "lh" for p in "123"] + [f"MC_{d}_36_1" for d in "lh"]
KAMI = {"S": (("980-S-dan2", "980-S-dan1"), S_NA), "MA": (("980-M4abc-dan2",), M_NA)}      # 紙ごとに、要る許しの全部
AITE = [f"S0_{d}_24_1" for d in "lh"] + [f"S2_{d}_24_{p}" for d in "lh" for p in "123"]      # dan1 から読む物


def kazu_no_hyou(kz, name):
    """固定の数から、この走りの head の値。粘性比 100（S3・MC）は、重い相と軽い相の粘性を l100・h100 から取る"""
    kata, drop, n, pos = name.split("_")
    g, n = kz["S" if kata[0] == "S" else "M"], int(n)
    ro, ga = g[drop]["rho_omoi"]["v"], g[drop]["gamma"]["v"]
    rk = ro / kz["kyotsu"]["mitsudohi"]["v"]
    if kata in ("S3", "MC"):
        mo, mk, ten = g[drop + "100"]["mu_omoi"]["v"], g[drop + "100"]["mu_karui"]["v"], 256
        if not math.isclose(max(mo / mk, mk / mo), kz["kyotsu"]["nenseihi"]["v"], rel_tol=1e-12):
            raise Y.Kakeru("数の紙の粘性比が 100 でない")
    else:
        mo, mk, ten = g[drop]["mu"]["v"], g[drop]["mu"]["v"], 64
    T = g["T"]["v"]
    M = round(T * n * n / kz["kyotsu"]["tau_h2"]["v"])
    inn = drop == "l"                            # L は滴の中
    return dict(rL=rk if inn else ro, rH=ro if inn else rk, muL=mk if inn else mo, muH=mo if inn else mk, SGM=ga, R=g["R"]["v"], N=n, T=T, M=M, tau=T / M,
                Nc=2 * n // 3, ten=ten, NTH=ten * (2 * n // 3))


Y.kitei_no_kazu = kazu_no_hyou


def yuugen(f):
    """max() は NaN を落とし得るので、形と圧力の値は 1 つずつ有限を確かめる"""
    def g(*a):
        v = f(*a)
        if not math.isfinite(v):
            raise ValueError("形か圧力の値が有限でない")
        return v
    return g


Y.atsuryoku, Y.katachi = yuugen(Y.atsuryoku), yuugen(Y.katachi)


def atama(h, name, hyou, kz, ks):
    """head が固定の表と数の紙のとおりか。違えば Kakeru"""
    if h.get("hyou") != hyou or hyou != kz["hyou"]["SM"]["v"]:
        raise Y.Kakeru("hyou が、固定の表の SHA-256 と違う")
    if h.get("name") != name or h.get("kn") is not True:
        raise Y.Kakeru("head の name か kn が違う")
    if not isinstance(h.get("sha256"), dict) or h["sha256"].get("kotei980.json") != ks:
        raise Y.Kakeru("head の sha256 の kotei980.json が、渡された数の紙と違う")
    for k, v in kazu_no_hyou(kz, name).items():
        if not math.isclose(Y.toru(h, k), v, rel_tol=1e-12):
            raise Y.Kakeru(f"head の {k} が、固定の数と違う")
    pos = kz["kyotsu"]["ichi"]["v"][name.split("_")[3]]
    c = h.get("center")
    if not isinstance(c, list) or len(c) != 2 or any(not isinstance(a, float) or not abs(a - (.5 + b / h["N"])) <= 1e-12 for a, b in zip(c, pos)):
        raise Y.Kakeru("head の center が、固定の位置と違う")
    if h.get("force") is not False or h.get("U") != [0., 0.]:
        raise Y.Kakeru("head の force か U が、外力なし・並進なしでない")


# 線と床に使う欄
RAN0 = (("area",), ("u_rho",), ("umax_L",), ("umax_H",))
RAN = (("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("work",), ("stop", "theta"), ("stop", "map")) + tuple(("kn", k) for k in ("work_s", "work_e", "dual_s", "dual_e", "drop", "dA", "mu", "L0", "L1", "sg", "n_pts", "n_curve"))


def tomatta_nan(d):
    """(止まった行の字 か None, 使う欄・状態に有限でない数が在るか)。ほかの欠けに先立って見る（M4 の FAIL を、欠けで隠さない）"""
    died, nan = None, False
    warui = lambda v: isinstance(v, float) and not math.isfinite(v)
    try:
        L = open(d + "/log", encoding="utf-8").read().splitlines()
    except (OSError, UnicodeDecodeError):
        L = []
    for l in L:
        try:
            q = json.loads(l)
        except ValueError:
            continue
        if not isinstance(q, dict):
            continue
        if "died" in q:
            died = f"歩 {q['died']} で止まった（{q.get('why', '')}）"
        if isinstance(q.get("E_next"), list) and q["E_next"]:
            nan |= warui(q["E_next"][0])
        r = q.get("rec")
        if isinstance(r, dict):
            for m in RAN0 + (RAN if r.get("k") else ()):
                v = r
                for k in m:
                    v = v.get(k) if isinstance(v, dict) else None
                nan |= warui(v)
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if f.endswith(".npz") and f.startswith(("s_", "st_")):
            try:
                with np.load(f"{d}/{f}", allow_pickle=False) as q:
                    nan |= any(not np.isfinite(q[k]).all() for k in q.files)
            except Exception:                    # 読めないファイルは、欠けの側で名指す
                pass
    return died, nan


class Hashiri2(Y.Hashiri):
    def __init__(s, dan, name, hyou, kz, ks):
        s.fail = None                            # M4 だけ：止まった・NaN
        s.yomenai = s.ate = False
        s.slope = None
        super().__init__(dan, name, hyou, kz, ks)
        if s.name[0] == "M" and not s.complete:
            died, nan = tomatta_nan(s.d)
            if died or nan:
                try:
                    q = Y.gyou_atama(s.d + "/log")
                    atama(q, name, hyou, kz, ks)
                    s.fail = died or "使う欄か状態に有限でない数（NaN・発散）"
                except Y.Kakeru as e:
                    s.wake.append(f"止まった・NaN が在るが、固定の表の走りと確かめられない：{e}")

    def yomu(s, hyou, kz, ks):
        L = Y.gyou(s.d + "/log")
        if L and isinstance(L[0].get("head"), dict):
            s.hyou_ok = L[0]["head"].get("hyou") == hyou == kz["hyou"]["SM"]["v"]
        super().yomu(hyou, kz, ks)
        atama(s.h, s.name, hyou, kz, ks)
        if len(s.c[0][0]) != s.h["Nc"]:
            raise Y.Kakeru("曲線の点の数が、固定の数と違う")
        if s.kata == "S3" and not s.sai["B_N_hi_sa"] <= 1e-12:
            raise Y.Kakeru("B_N が、bn.json と、この台本の 45 桁の数えで合わない")


def gyou_atama(f):
    """log の 1 行目の head だけ（後の行が壊れていても取る）"""
    try:
        q = json.loads(open(f, encoding="utf-8").readline())["head"]
        assert isinstance(q, dict)
    except Exception:
        raise Y.Kakeru("log の 1 行目の head が読めない")
    return q


Y.gyou_atama = gyou_atama


class Aite:
    """dan1 の走り 1 本。log だけを開き、k と u_rho だけを持つ。S0 は時刻 .25 までの u_rho、S2 は全部の歩の u_rho"""
    def __init__(s, dan1, name, hyou, kz, ks):
        s.name, s.complete, s.wake, s.r = name, False, [], []
        try:
            L = Y.gyou(os.path.join(dan1, name, "log"))
            if any("died" in q for q in L):
                raise Y.Kakeru("途中で止まった")
            if not L or not isinstance(L[0].get("head"), dict) or sum("head" in q for q in L) != 1:
                raise Y.Kakeru("log の頭（head）が 1 つでない")
            h = L[0]["head"]
            atama(h, name, hyou, kz, ks)
            s.tau, s.N, M = h["tau"], h["N"], h["M"]
            r = [q["rec"] for q in L if "rec" in q]
            if [a.get("k") for a in r] != list(range(M + 1)):
                raise Y.Kakeru("歩が欠けたか、重なった")
            if sum("done" in q for q in L) != 1 or L[-1].get("done") is not True:
                raise Y.Kakeru("終わりの行（done）が無い")
            for a in r:
                if name.startswith("S0_") and not a["k"] * s.tau <= .25 * (1 + 1e-12):
                    continue
                s.r.append(dict(k=a["k"], u_rho=Y.toru(a, "u_rho")))
            s.complete = True
        except Y.Kakeru as e:
            s.wake.append(str(e))


def saidai25(q):
    """時刻 .25 までの u_rho の最大"""
    return max(a["u_rho"] for a in q.r if a["k"] * q.tau <= .25 * (1 + 1e-12))


def sen6(q, aite, s0):
    """線 6 の、格子 24→36 の 1 組。残りの 2 組（48・60）は無いので、外れが無ければ「当てていない」"""
    if aite is None or not aite.complete:
        q.chui.append("線 6 は当てていない：格子 24 の相手が読めない")
        return
    c, f = saidai25(aite), saidai25(q)
    q.slope = math.log(c / f) / math.log(q.N / aite.N) if c > 0 and f > 0 else None
    z = q.sai["sen6"] = dict(arai_24=c, komakai_36=f, katamuki=q.slope, F=q.F, F_zan=q.sai.get("F_zan"), F_S0=q.sai.get("F_S0"))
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
    q.chui.append("線 6 の 24→36 の組（48・60 の組は当てていない）：" + zen)


def ateru(q, aite):
    """線を当てる。測りで数が壊れた時は、表の「それ以外」の行"""
    mm = q.kata
    try:
        if q.name[0] == "M":
            q.kata = "MA"                        # MC も同じ線
        s0 = aite.get(f"S0_{q.name.split('_')[1]}_24_1")
        q.ateru(s0)
        q.kata = mm
        if mm == "S2":
            sen6(q, aite.get(q.name.replace("_36_", "_24_")), s0)
        if mm[0] == "S":
            u = lambda a: max(max(x["umax_L"], x["umax_H"]) for x in a) if a else None
            ato, mae = u([a for a in q.r if a["k"] * q.tau >= .5 * (1 - 1e-12)]), u([a for a in q.r if a["k"] * q.tau <= .5 * (1 + 1e-12)])
            if ato is not None and mae:
                q.sai["hayasa_ato_mae"] = ato / mae
                if ato / mae > 1.1:
                    q.chui.append(f"後の半分で大きい（速さの比 {ato / mae:.3f}。記録だけ）")
        aru = {"MA": ("1", "1a", "2", "3", "4"), "S": ("7", "8")}["MA" if q.name[0] == "M" else "S"]
        kazu = [q.lines[k]["worst"] for k in aru] + ([q.pA, q.pR] if q.name[0] == "S" else []) + [q.ident]
        if any(q.lines[k]["pass"] is None for k in aru) or not all(math.isfinite(v) for v in kazu):
            raise ValueError("当てるはずの線が出ないか、測りの数が有限でない")
        q.ate = True
    except Y.Kakeru as e:
        q.complete = False
        q.wake.append(str(e))
    except Exception as e:
        q.wake.append(f"測りが数を出せなかった：{type(e).__name__}: {e}")
    finally:
        q.kata = mm
    if not q.ate:
        q.F = q.ident = q.pA = q.pR = None
        q.lines = {x: {"pass": None, "worst": None} for x in Y.SEN}


def go(q, aite):
    """語の表を上から順に。下の組を待たずに決まる行だけ。全部が線の内でも、合格の語は出さない"""
    m4 = q.name[0] == "M"
    if q.fail:
        q.row, q.word = 2, "未達"
        return
    if not q.complete:
        return
    if not q.ate:
        q.row, q.word = (8 if m4 else 10), "判定不能"
        return
    soto = any(v["pass"] is False for k, v in q.lines.items() if k != "6")
    if m4:
        v = q.V[-1]
        if q.sai["sumPhi"] < v / 10 or q.sai["E_haba"] < v / 10:
            q.row, q.word = 3, "判定不能"
        elif q.sai["sumK"] > v / 10000:
            q.row, q.word = 4, "判定不能"
        elif soto:
            q.row, q.word = 5, "未達"
        return
    a = aite.get(q.name.replace("_36_", "_24_")) if q.kata == "S2" else None
    if a is not None and a.complete and max(x["u_rho"] for x in a.r) <= 1e-11:
        q.row, q.word = 2, "判定不能"
    elif soto:
        q.row, q.word = 4, "未達"
    elif q.yomenai:
        q.row, q.word = 5, "判定不能"
    elif q.lines["6"]["pass"] is False:
        q.row, q.word = 6, "未達"


def kami_no_go(kami, H, aite):
    """紙 1 枚。FAIL が 1 本でも在れば未達。無くて欠けが在れば語を出さない。無くて判定不能が在れば判定不能。どれも無ければ「語はまだ出ない」"""
    chui = [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    soto = lambda q: [k for k, v in q.lines.items() if v["pass"] is False]
    narabi = [f"{q.name} 行 {q.row} {q.word}" + (f"（{q.fail}）" if q.fail else f"（{'・'.join(q.wake)}）" if q.wake else "") + (f"（線 {'・'.join(soto(q))} の外）" if soto(q) else "") for q in H if q.word]
    narabi += [f"{q.name} 語はまだ出ない" for q in H if q.complete and not q.word]
    dame = [f"{q.name}（{'・'.join(q.wake)}）" for q in H if not q.complete and not q.fail]
    o = [f"段 2 の {len(H)} 本の読み"]
    if kami == "S":
        o.append("線 5 は段 2 に当てる組が無い。線 6 は格子 24→36 の組だけで、48・60 の組は当てていない。S3 は 256 点の設定で")
    else:
        o.append("MC は 256 点の設定で。格子 48 と組 d は当てていない")
    if dame:
        o.append("読めない走り（NOT RUN か INVALID" + ("。S の止まった走りは行 1" if kami == "S" else "") + "）：" + "、".join(dame))
    o += (["、".join(narabi)] if narabi else []) + chui
    if any(a is not None and not a.complete for a in aite):
        o.append("dan1 の読めない走り：" + "、".join(f"{a.name}（{'・'.join(a.wake)}）" for a in aite if not a.complete))
    for w in ("未達", "判定不能"):
        a = [q for q in H if q.word == w]
        if a and (w == "未達" or not dame):
            return dict(row=min(q.row for q in a), word=w, note="。".join(o))
    if dame:
        return dict(row=None, word=None, note="。".join(["語を出さない"] + o))
    return dict(row=None, word=None, note="。".join(["語はまだ出ない（合格の語は出さない）"] + o))


def main(dan1, dan2, kotei, hyou, out):
    require_open = Y.mon()
    aku, sheets = [], {}
    for k, (kumi, _) in KAMI.items():            # 値の前に、門を全部聞く
        dame = []
        for g in kumi:
            try:
                require_open(HAN, g)
            except SystemExit as e:
                dame.append(str(e))
        if dame:
            sheets[k] = dict(row=None, word=None, note="開かない（許しが無い）：" + "／".join(dame))
        else:
            aku.append(k)
    if not aku:
        raise SystemExit("どの紙も許しが無い：何も開かない")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks, kz, runs, sai = sha(hyou), sha(kotei), json.load(open(kotei, encoding="utf-8")), {}, {}
    for k in aku:
        aite = {n: Aite(dan1, n, hs, kz, ks) for n in AITE} if k == "S" else {}
        H = []
        for n in KAMI[k][1]:
            q = Hashiri2(dan2, n, hs, kz, ks)
            H.append(q)
            if q.complete:
                ateru(q, aite)
            go(q, aite)
            if q.kata == "S2" and q.complete and not (aite[f"S0_{n.split('_')[1]}_24_1"].complete and aite[n.replace("_36_", "_24_")].complete):
                q.chui.append("dan1 の相手が欠けて、線 6 と床が出ない")
                if not q.word:
                    q.complete = False
                    q.wake.append("線 6 の入力（dan1）が欠けた")
            runs[n] = dict(hyou_ok=q.hyou_ok, complete=q.complete, lines=q.lines, F=q.F if q.kata == "S2" else None, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR, slope_24_36=q.slope)
            sai[n] = dict(row=q.row, word=q.word, wake=q.wake, fail=q.fail, chui=q.chui, **q.sai)
        sheets[k] = kami_no_go(k, H, list(aite.values()))
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks), runs=runs, sheets={k: sheets[k] for k in KAMI})
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f == out + ".shousai.json")
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("使い方：yomi_b_dan2.py <dan1> <dan2> <kotei980.json> <980_LINES.md> <out.json>")
    main(*sys.argv[1:])
