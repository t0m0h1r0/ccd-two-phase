"""#980 の段 2（格子 36 の 16 本）の読みの台本（2 本のうちの b）。
python -I yomi_b_dan2.py <dan1> <dan2> <kotei980.json> <980_LINES.md> <out.json>
元の字：固定の表 980_LINES.md（f3e581bf）、元の紙 V_980_sen.md（90b9e078）、線 8 の補い 980_yomi_hosoku.md（5adf7ccf）、M4 の止まった走りの補い 980_hosoku_M4.md（81c87d07）、欄の名は 980_dai/（d9b645a3）。
曲線の道具、線 1〜5・7・8 の式、床 F、走り 1 本の欠けの確かめは、段 1 の台本 yomi_b.py の物をそのまま使う（同じ所に在る yomi_b.py を道で読む）。
紙の走りを読む前に、その紙の組で門 require_open を呼ぶ。S の紙は 980-S-dan2 と 980-S-dan1 の両方がそろった時だけ読む（どちらかが無ければ S の走りは開かず、出力の runs に出さない）。M4 は 980-M4abc-dan2 だけで、dan1 は開かない。
dan1 から開くのは、走りの名で名指した 8 本の log と deguchi.json（log の SHA-256 の照らし）だけ：S0 の 2 本（時刻 .25 までの u_rho。床 F）と S2 の格子 24 の 6 本（u_rho。線 6 の傾きと、語の表の行 2）。状態・bn.json・gate.jsonl と、S1 の走りは開かない。
2 本の台本の食い違いは、980_awase/KETTEI_dan2.md（880f4b48）の決め 1〜46 と足しにそろえる。"""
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
_gyou = Y.gyou


def gyou(f):
    """UTF-8 でない行も「読めない」にする（台本を落とさない）"""
    try:
        return _gyou(f)
    except UnicodeDecodeError:
        raise Y.Kakeru(f"{os.path.basename(f)} に読めない行が在る")


Y.gyou = gyou
# 状態の配列の型（numpy の kind）。c1・cm は複素、y1・ym は数、cells は整数（決め 46）。真偽・字・ほかは数でない
KATA = dict(c1="c", cm="c", y1="iufc", ym="iufc", cells="iu")


def yomu_joutai(f, *na):
    """状態のファイルの配列。どんな中身でも、読めない・型が違う時は Kakeru（決め 43・44）。長さは呼ぶ側が照らす"""
    b = os.path.basename(f)
    try:
        with np.load(f, allow_pickle=False) as q:
            o = [np.asarray(q[k]) for k in na]
    except Exception as e:
        raise Y.Kakeru(f"{b} が無いか読めない（{type(e).__name__}）")
    for k, v in zip(na, o):
        if v.dtype.kind not in KATA[k]:
            raise Y.Kakeru(f"{b} の {k} の型が違う")
    return o


def npz(f, *na):
    """段 1 の台本の npz の替わり。型も見る"""
    o = yomu_joutai(f, *na)
    if not all(np.isfinite(v).all() for v in o):
        raise Y.Kakeru(f"有限でない数：{os.path.basename(f)}")
    return o


Y.npz = npz


def yurui(f):
    """1 行ごとに読む。読めない行・形の違う行は None（後の行は読み続ける）"""
    o = []
    for l in open(f, "rb").read().splitlines():
        try:
            q = json.loads(l.decode("utf-8"))
        except ValueError:
            q = None
        o.append(q if isinstance(q, dict) else None)
    return o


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
    v = h.get("start_sha256", "0" * 64)          # 欄が無いのは、欠けの側で名指す
    if not (isinstance(v, str) and len(v) == 64 and set(v) <= set("0123456789abcdefABCDEF")):
        raise Y.Kakeru("head の start_sha256 が、64 字の 16 進でない")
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
    if h.get("load") is not False or h.get("DEEP") != 0 or h.get("CQ") != .01 or h.get("kazu", "nai") is not None:
        raise Y.Kakeru("head の load・DEEP・CQ・kazu が、本の走りの値でない")


def setten_no_atai(c):
    """係数 c の曲線の、節点での値"""
    return (8 / 15) * c + (2 / 9) * (np.roll(c, 1) + np.roll(c, -1)) + (1 / 90) * (np.roll(c, 2) + np.roll(c, -2))


def hyou_no_katachi(kz, name, n, N):
    """表の始めの曲線の、節点の点（S2・S3 は 1.1 節、MA・MC は 2.1 節）"""
    kata, pos = name.split("_")[0], name.split("_")[3]
    ctr = complex(*(.5 + b / N for b in kz["kyotsu"]["ichi"]["v"][pos]))
    t = 2 * np.pi * np.arange(n) / n
    if kata[0] == "S":
        a, m, p = kz["S"]["fukintou"]["v"]
        return ctr + kz["S"]["R"]["v"] * np.exp(1j * (t + a * np.sin(m * t + p)))
    ka = kz["M"]["katachi"]["v"]
    if kz["M"]["setten"]["v"] != "ko":
        raise Y.Kakeru("数の紙の節点の置き方が、弧長で等間隔でない")
    r = lambda u: kz["M"]["R"]["v"] / np.sqrt(1 + sum(a * a for _, a, _ in ka) / 2) * (1 + sum(a * np.cos(m * (u - p)) for m, a, p in ka))
    dr = lambda u: kz["M"]["R"]["v"] / np.sqrt(1 + sum(a * a for _, a, _ in ka) / 2) * sum(-a * m * np.sin(m * (u - p)) for m, a, p in ka)
    x, w = np.polynomial.legendre.leggauss(16)

    def nagasa(u):                               # 0 から u までの弧長（64 片 x 16 点）
        h = u / 64
        s = h * (np.arange(64)[:, None] + (x + 1) / 2)
        return float((np.hypot(r(s), dr(s)) * w).sum() * h / 2)
    L, u = nagasa(2 * np.pi), t.copy()
    for j in range(n):
        for _ in range(12):
            u[j] -= (nagasa(u[j]) - L * j / n) / np.hypot(r(u[j]), dr(u[j]))
    return ctr + r(u) * np.exp(1j * u)


def chigau(chigai, shurui, ji):
    """状態と記録の照らしの違い（決め 39 の 4 つ）。chigai（dict）が在れば、落とさずに種類ごとの 1 つめを貯める"""
    if chigai is None:
        raise Y.Kakeru(ji)
    chigai.setdefault(shurui, ji)


def hajime_no_terashi(h, kz, name, c0, cells0, recs, chigai=None):
    """始めの曲線（start_sha256 と表の形）、cells の欄、work。c0・cells・work は、有限でない数が在れば比べない（NaN の側で名指す）"""
    if len(c0) != h["Nc"]:
        raise Y.Kakeru("曲線の点の数が、固定の数と違う")
    if "start_sha256" not in h:
        raise Y.Kakeru("欄が欠けた：head の start_sha256")
    if np.isfinite(c0).all():
        if h["start_sha256"].lower() != hashlib.sha256(np.asarray(c0, complex).tobytes()).hexdigest():
            chigau(chigai, "sha", "始めの曲線が、head の start_sha256 と違う")
        if not np.abs(setten_no_atai(c0) - hyou_no_katachi(kz, name, len(c0), h["N"])).max() <= 1e-10:
            chigau(chigai, "katachi", "始めの曲線の形が、表の形と違う")
    if np.any(cells0[np.isfinite(cells0)]):
        chigau(chigai, "cells0", "始めの cells が 0 でない")
    for a in recs[1:]:
        if not isinstance(a.get("cells"), list):
            raise Y.Kakeru("欄が欠けた：cells")
        w = a.get("work")
        if isinstance(w, (int, float)) and math.isfinite(w) and w != 0:
            raise Y.Kakeru("work が 0 でない（外力の無い走り）")


# 線と床に使う欄
RAN0 = (("area",), ("u_rho",), ("umax_L",), ("umax_H",), ("E",))
RAN = (("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("work",), ("dsurf",), ("stop", "theta"), ("stop", "map")) + tuple(("kn", k) for k in ("work_s", "work_e", "dual_s", "dual_e", "drop", "dA", "mu", "L0", "L1", "sg", "n_pts", "n_curve"))


# head の欄のうち、この台本が数を比べる物と、在る事を求める物
ATAMA_KAZU = ("rL", "rH", "muL", "muH", "SGM", "R", "N", "T", "M", "tau", "Nc", "ten", "NTH", "center", "U", "CQ", "DEEP")
ATAMA_ARU = ATAMA_KAZU + ("hyou", "name", "kn", "sha256", "start_sha256", "force", "load", "kazu", "drop", "kind", "pos")
JOUTAI = ("c1", "y1", "cells", "cm", "ym")       # 状態の配列


def warui(v):
    """有限でない数か、それを含む並び"""
    return any(map(warui, v)) if isinstance(v, list) else isinstance(v, float) and not math.isfinite(v)


def tomatta_nan(d):
    """(止まった行の字 か None, log の頭と使う欄に有限でない数が在るか, 状態の配列に在るか)。ほかの欠けに先立って見る（欠けで隠さない）"""
    died, nan, joutai = None, False, False
    try:
        L = [l.decode("utf-8", "replace") for l in open(d + "/log", "rb").read().splitlines()]
    except OSError:
        L = []
    for l in L:
        if l.lstrip().startswith('{"died"'):     # 書きかけの行でも、止まったと読む
            died = died or "途中で止まった（died の行）"
        try:
            q = json.loads(l)
        except ValueError:
            continue
        if not isinstance(q, dict):
            continue
        if "died" in q:
            died = f"歩 {q['died']} で止まった（{q.get('why', '')}）"
        if isinstance(q.get("head"), dict):
            nan |= any(warui(q["head"].get(k)) for k in ATAMA_KAZU)
        if isinstance(q.get("E_next"), list) and q["E_next"]:
            nan |= warui(q["E_next"][0])
        r = q.get("rec")
        if isinstance(r, dict):
            for m in RAN0 + (RAN + (("cells",),) if r.get("k") else ()):
                v = r
                for k in m:
                    v = v.get(k) if isinstance(v, dict) else None
                nan |= warui(v)
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if f.endswith(".npz") and f.startswith(("s_", "st_")):
            try:
                with np.load(f"{d}/{f}", allow_pickle=False) as q:
                    for k in q.files:
                        if k in JOUTAI:
                            try:                 # 1 つの配列が読めなくても、ほかの配列の NaN は見る
                                joutai |= bool(not np.isfinite(q[k]).all())
                            except Exception:
                                pass
            except Exception:                    # 読めないファイルは、欠けの側で名指す
                pass
    return died, nan, joutai


def kazu_ka(v):
    """数か（有限かは問わない）"""
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def atama_no_kake(h):
    """照らす head の欄の欠け（欄が無い・数の欄が数でない・長さが足りない）の字。無ければ None"""
    for k in ATAMA_ARU:
        if k not in h:
            return f"欄が欠けた：head の {k}"
    for k in ATAMA_KAZU:
        v = h[k]
        if not (isinstance(v, list) and len(v) >= 2 and all(map(kazu_ka, v)) if k in ("center", "U") else kazu_ka(v)):
            return f"欄が欠けた：head の {k}"
    if not isinstance(h["sha256"], dict) or "kotei980.json" not in h["sha256"]:
        return "欄が欠けた：head の sha256 の kotei980.json"
    return None


def log_no_kake(d, name, kz):
    """log の欄の欠けの字。無ければ None。値の違い、形の異常、log の外のファイルは見ない。歩の数は固定の数から"""
    def aru(q, m):
        for k in m:
            if not isinstance(q, dict) or k not in q:
                return False
            q = q[k]
        return isinstance(q, list) and len(q) >= 2 and all(map(kazu_ka, q)) if m == ("cells",) else kazu_ka(q)
    try:
        L = yurui(d + "/log")
        M = kazu_no_hyou(kz, name)["M"]
    except OSError:
        return "ファイルが無いか読めない：log"
    except Y.Kakeru as e:
        return str(e)
    owari = next((i for i, q in enumerate(L) if q is not None and "done" in q), len(L))
    if None in L[:owari]:                        # 最初の done より後の読めない行は、形の異常
        return "log の done の前に読めない行が在る"
    L = [q for q in L if q is not None]
    h = L[0].get("head") if L else None
    if not isinstance(h, dict):
        return "欄が欠けた：head"
    kake = atama_no_kake(h)
    if kake:
        return kake
    r = [q["rec"] for q in L if isinstance(q.get("rec"), dict)]
    for a in r:                                  # 余りの歩の行も見る
        if not kazu_ka(a.get("k")):
            return "欄が欠けた：k"
        if a["k"] and isinstance(a.get("cells"), list) and len(a["cells"]) > 2:
            return "歩の cells が 3 つ以上"            # 決め 34：欄の欠けと同じ行 1
        for m in RAN0 + (RAN + (("cells",),) if a["k"] else ()):
            if not aru(a, m):
                return "欄が欠けた：" + ".".join(m)
    k_aru = [a["k"] for a in r]
    if any(k not in k_aru for k in range(M + 1)):
        return "歩が欠けた"
    owari = [q for q in L if "done" in q]
    if not owari:
        return "終わりの行（done）が無い"
    nx = next((q for q in owari if q["done"] is True), owari[0]).get("E_next")
    if not isinstance(nx, list) or not nx or not kazu_ka(nx[0]):
        return "欄が欠けた：E_next"
    return None


def katachi_no_ijou(d, name, kz):
    """段 2 の走りの「記録の形の異常」の字の全部。欠けたファイルと欄は、ここでは名指さない（門の歩の欠けだけは名指す）"""
    o = []
    M = kazu_no_hyou(kz, name)["M"]
    try:
        L = yurui(d + "/log")
    except OSError:
        L = []
    owari = [i for i, q in enumerate(L) if q is not None and "done" in q]
    if owari:
        if None in L[owari[0] + 1:]:
            o.append("done の後に読めない行が在る")
        if len(owari) != 1:
            o.append("done の行が 1 本でない")
        if any(L[i]["done"] is not True for i in owari):
            o.append("done が true でない行が在る")
        if owari[0] != len(L) - 1:
            o.append("done の後に行が在る")
    ks = [q["rec"].get("k") for q in L if q is not None and isinstance(q.get("rec"), dict)]
    if all(k in ks for k in range(M + 1)) and ks != list(range(M + 1)):
        o.append("歩の行の重なり・余りか、順の違い")
    kimari = [1, *range(10, M + 1, 10)]
    try:
        g = [None if q is None else q.get("k") for q in yurui(d + "/gate.jsonl")]
    except OSError:
        g = kimari
    if g != kimari:
        o.append("門（gate.jsonl）の歩が欠けた" if any(k not in g for k in kimari) else "門（gate.jsonl）の歩の並びが、決まった並びと違う")
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
        if isinstance(q, dict) and "gate_sha256" not in q:
            o.append("deguchi.json の gate_sha256 の欄が無い")
    except (OSError, ValueError):
        pass
    return o


def deguchi_no_terashi(d, name, M, L):
    """決め 13 の照らし：log の lines の行、deguchi.json の log_sha256 の欄・name・steps"""
    if not any(isinstance(q.get("lines"), dict) for q in L):
        raise Y.Kakeru("log に lines の行が無い")
    try:
        q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
    except (OSError, ValueError):
        raise Y.Kakeru("deguchi.json が無いか読めない")
    if not isinstance(q, dict) or "log_sha256" not in q:
        raise Y.Kakeru("欄が欠けた：deguchi.json の log_sha256")
    if q.get("name") != name or q.get("steps") != M:
        raise Y.Kakeru("deguchi.json の name か steps が違う")


def kake_hoka(d, name, hyou, kz, ks, chigai=None):
    """有限でない数のほかに欠けが在れば、その字。無ければ None。数は有限でなくても欄が在れば在ると見る
    chigai（dict）を渡すと、状態と記録の照らしの違い（決め 39）は落とさずに貯め、ほかの照らしを続ける"""
    def aru(q, *michi):
        for k in michi:
            if not isinstance(q, dict) or k not in q:
                raise Y.Kakeru("欄が欠けた：" + ".".join(michi))
            q = q[k]
        if isinstance(q, bool) or not isinstance(q, (int, float)):
            raise Y.Kakeru("欄が欠けた：" + ".".join(michi))
        return q

    def yomu_npz(f, *na):
        return yomu_joutai(f"{d}/{f}", *na)
    try:
        kake = log_no_kake(d, name, kz)
        if kake:
            raise Y.Kakeru(kake)
        L = Y.gyou(d + "/log")
        if not L or not isinstance(L[0].get("head"), dict) or sum("head" in q for q in L) != 1:
            raise Y.Kakeru("log の頭（head）が 1 つでない")
        h = L[0]["head"]
        atama(h, name, hyou, kz, ks)
        M = h["M"]
        r = [q["rec"] for q in L if "rec" in q]
        if [a.get("k") for a in r] != list(range(M + 1)):
            raise Y.Kakeru("歩が欠けたか、重なった")
        if sum("done" in q for q in L) != 1 or L[-1].get("done") is not True:
            raise Y.Kakeru("終わりの行（done）が無い")
        nx = L[-1].get("E_next")
        if not isinstance(nx, list) or not nx or not isinstance(nx[0], (int, float)):
            raise Y.Kakeru("欄が欠けた：E_next")
        for a in r:
            for m in RAN0 + (RAN if a["k"] else ()):
                aru(a, *m)
            if a["k"] and math.isfinite(a["kn"]["sg"]) and a["kn"]["sg"] != h["SGM"]:
                raise Y.Kakeru("kn.sg が head の SGM と違う")
        for k in range(M + 1):
            c, _, ce = yomu_npz(f"s_{k:03d}.npz", "c1", "y1", "cells")
            if c.shape != (h["Nc"],) or ce.shape != (2,):
                raise Y.Kakeru(f"s_{k:03d}.npz の形が違う")
            if k == 0:
                hajime_no_terashi(h, kz, name, c.astype(complex), ce, r, chigai)
            else:
                if len(r[k]["cells"]) != 2 or any(np.isfinite(v) and a != int(v) for a, v in zip(r[k]["cells"], ce)):
                    chigau(chigai, "cells", f"歩 {k} の cells が、log と状態で違う")
                if yomu_npz(f"st_{k:03d}.npz", "cm", "ym")[0].shape != (h["Nc"],):
                    raise Y.Kakeru(f"st_{k:03d}.npz の形が違う")
            if np.isfinite(c).all() and math.isfinite(r[k]["area"]):
                A = Y.menseki(c.astype(complex))
                if not abs(r[k]["area"] - A) <= 1e-9 * abs(A):
                    chigau(chigai, "area", f"歩 {k} の記録の area が、状態の曲線の囲む面積と、割合 1e-9 より違う")
        Y.gyou(d + "/gate.jsonl")
        ij = katachi_no_ijou(d, name, kz)
        if ij:
            raise Y.Kakeru("記録の形の異常：" + "・".join(ij))
        try:
            q = json.load(open(d + "/deguchi.json", encoding="utf-8"))
        except (OSError, ValueError):
            raise Y.Kakeru("deguchi.json が無いか読めない")
        for k, f in (("log_sha256", "log"), ("gate_sha256", "gate.jsonl")):
            if k in q and q[k] != hashlib.sha256(open(f"{d}/{f}", "rb").read()).hexdigest():
                raise Y.Kakeru(f"{f} の SHA-256 が、出口の記録と違う")
        deguchi_no_terashi(d, name, M, L)
    except Y.Kakeru as e:
        return str(e)
    except Exception as e:                       # 有限でない数の在る log で、比べの形が壊れた時
        return f"照らせない（{type(e).__name__}）"
    return None


class Hashiri2(Y.Hashiri):
    def __init__(s, dan, name, hyou, kz, ks):
        s.fail = None                            # M4 だけ：止まった・NaN
        s.yomenai = s.ate = False
        s.slope = None
        super().__init__(dan, name, hyou, kz, ks)
        if s.complete:
            return
        died, nan, joutai = tomatta_nan(s.d)
        if nan or joutai:
            s.chui.append("使う欄か状態に有限でない数（NaN・inf）が在る")
        if s.name[0] != "M":
            return
        if died:                                 # 頭の設定が違っても FAIL。違いは note に書く
            s.fail = died
            try:
                atama(gyou_atama(s.d + "/log"), name, hyou, kz, ks)
            except Y.Kakeru as e:
                s.chui.append(f"頭の違い：{e}")
        elif nan:                                # log の NaN は、log の欄の欠けが無ければ FAIL。ほかの欠け・違い・形の異常は note
            kake = log_no_kake(s.d, name, kz)
            if kake is None:
                s.fail = "log に有限でない数（NaN・発散）"
                try:
                    atama(gyou_atama(s.d + "/log"), name, hyou, kz, ks)
                except Y.Kakeru as e:
                    s.chui.append(f"頭の違い：{e}")
                ij = katachi_no_ijou(s.d, name, kz)
                if ij:
                    s.chui.append("記録の形の異常：" + "・".join(ij))
                hoka = kake_hoka(s.d, name, hyou, kz, ks)
                if hoka is not None:
                    s.chui.append(f"ほかの欠けか違い：{hoka}")
            else:
                s.wake.append(f"ほかの欠けも在る：{kake}")
        elif joutai:                             # 状態だけの NaN は、ほかの欠けが無ければ FAIL。状態と記録の違いは note（決め 39）
            chigai = {}
            hoka = kake_hoka(s.d, name, hyou, kz, ks, chigai)
            s.chui += [f"状態と記録の違い：{v}" for v in chigai.values()]
            if hoka is None:
                s.fail = "状態に有限でない数（NaN・発散）"
            else:
                s.wake.append(f"ほかの欠けも在る：{hoka}")

    def yomu(s, hyou, kz, ks):
        L = Y.gyou(s.d + "/log")
        if L and isinstance(L[0].get("head"), dict):
            s.hyou_ok = L[0]["head"].get("hyou") == hyou == kz["hyou"]["SM"]["v"]
        try:
            super().yomu(hyou, kz, ks)
        except Y.Kakeru:
            raise
        except Exception as e:                   # どんな中身でも落とさず、欠けにする（決め 44）
            raise Y.Kakeru(f"読めない中身（{type(e).__name__}）")
        # 段 1 の台本の note は大文字の 16 進を違いと書く。違いは、下の hajime_no_terashi が大小を問わずに落とす
        s.chui = [c for c in s.chui if c != "始めの曲線が、head の start_sha256 と違う"]
        atama(s.h, s.name, hyou, kz, ks)
        hajime_no_terashi(s.h, kz, s.name, s.c[0][0], s.c[0][1], s.r)
        deguchi_no_terashi(s.d, s.name, s.M, L)
        kake = log_no_kake(s.d, s.name, kz)
        if kake:
            raise Y.Kakeru(kake)
        for a in s.r:                            # 段 1 の台本が見ない使う欄。有限でない数もここで落とす
            Y.toru(a, "E")
            if a["k"]:
                Y.toru(a, "dsurf")
        ij = katachi_no_ijou(s.d, s.name, kz)
        if ij:
            raise Y.Kakeru("記録の形の異常：" + "・".join(ij))
        if s.name[0] == "S" and Y.gyou(s.d + "/bn.json")[0].get("name") != s.name:
            raise Y.Kakeru("bn.json の name が違う")
        if s.kata == "S3" and not s.sai["B_N_hi_sa"] <= 1e-12:
            raise Y.Kakeru("B_N が、bn.json と、この台本の 45 桁の数えで合わない")

    def ateru(s, s0):
        """線 1a の d_n の、歩の中の表面の項は、記録の欄 dsurf で読む（決め 24）"""
        super().ateru(s0)
        if s.kata == "MA":
            x = [math.fsum((a["E_step"]["after"], -s.Ep[n], a["dsurf"], -a["work"], a["E_step"]["visc"])) - s.K_[n] for n, a in enumerate(s.r[1:])]
            w = max(x)
            s.lines["1a"] = {"pass": w <= 0, "worst": w}
            s.sai["sen"]["1a"] = dict(aru_ho=x.index(w) + 1)


def gyou_atama(f):
    """log の 1 行目の head だけ（後の行が壊れていても取る）"""
    try:
        q = json.loads(open(f, encoding="utf-8").readline())["head"]
        assert isinstance(q, dict)
    except Exception:
        raise Y.Kakeru("log の 1 行目の head が読めない")
    return q


class Aite:
    """dan1 の走り 1 本。log と deguchi.json（log の SHA-256 を照らす）だけを開き、k と u_rho だけを持つ。S0 は時刻 .25 までの u_rho、S2 は全部の歩の u_rho"""
    def __init__(s, dan1, name, hyou, kz, ks):
        s.name, s.complete, s.wake, s.r = name, False, [], []
        try:
            G = [q for q in yurui(os.path.join(dan1, name, "log")) if q is not None]
        except OSError:
            G = []
        s.u_nan = any(isinstance(q.get("rec"), dict) and warui(q["rec"].get("u_rho")) for q in G)
        s.head_nan = any(isinstance(q.get("head"), dict) and any(warui(q["head"].get(k)) for k in ATAMA_KAZU) for q in G)
        if s.u_nan or s.head_nan:
            s.wake.append("有限でない数（NaN・inf）が在る")     # ほかの欠けで止まる前に書く
        try:
            L = Y.gyou(os.path.join(dan1, name, "log"))
            if any("died" in q for q in L):
                raise Y.Kakeru("途中で止まった")
            if not L or not isinstance(L[0].get("head"), dict) or sum("head" in q for q in L) != 1:
                raise Y.Kakeru("log の頭（head）が 1 つでない")
            h = L[0]["head"]
            kake = atama_no_kake(h)                  # start_sha256 は、状態を開かないので欄が在る事だけ
            if kake:
                raise Y.Kakeru(kake)
            atama(h, name, hyou, kz, ks)
            s.tau, s.N, M = h["tau"], h["N"], h["M"]
            r = [q["rec"] for q in L if "rec" in q]
            if [a.get("k") for a in r] != list(range(M + 1)):
                raise Y.Kakeru("歩が欠けたか、重なった")
            if sum("done" in q for q in L) != 1 or L[-1].get("done") is not True:
                raise Y.Kakeru("終わりの行（done）が無い")
            for a in r:
                u = Y.toru(a, "u_rho")           # 有限でないのは、どの歩でも欠け
                if name.startswith("S0_") and not a["k"] * s.tau <= .25 * (1 + 1e-12):
                    continue
                s.r.append(dict(k=a["k"], u_rho=u))
            try:
                q = json.load(open(os.path.join(dan1, name, "deguchi.json"), encoding="utf-8"))
                d = q["log_sha256"]
            except (OSError, ValueError, KeyError, TypeError):
                raise Y.Kakeru("deguchi.json が無いか、log_sha256 が取れない")
            if d != hashlib.sha256(open(os.path.join(dan1, name, "log"), "rb").read()).hexdigest():
                raise Y.Kakeru("log の SHA-256 が、出口の記録と違う")
            deguchi_no_terashi(os.path.join(dan1, name), name, M, L)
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
    if max(a["u_rho"] for a in aite.r) <= 1e-11:
        q.chui.append("線 6 は当てていない：格子 24 の相手の全部の歩の u_rho の最大が 1e-11 以下")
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
    """走り 1 本の語。M4 は全部が線の内なら行 6「条件付き」。S は、全部が内でも語を出さない（残りの組を待つ）"""
    m4 = q.name[0] == "M"
    if q.fail:
        q.row, q.word = 2, "未達"
        return
    if not q.complete:
        q.row, q.word = 1, "判定不能"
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
        elif all(q.lines[k]["pass"] is True for k in ("1", "1a", "2", "3", "4")):
            q.row, q.word = 6, "条件付き"
        return
    a = aite.get(q.name.replace("_36_", "_24_")) if q.kata == "S2" else None
    if soto:                                     # 線 7・8 の外（行 4）は、行 2 より先
        q.row, q.word = 4, "未達"
    elif a is not None and a.complete and max(x["u_rho"] for x in a.r) <= 1e-11:
        q.row, q.word = 2, "判定不能"
    elif q.yomenai:
        q.row, q.word = 5, "判定不能"
    elif q.lines["6"]["pass"] is False:
        q.row, q.word = 6, "未達"


def kami_no_go(kami, H, aite):
    """紙 1 枚。出す語は「未達」「判定不能」だけ。FAIL が 1 本でも在れば未達。無くて欠けか判定不能が在れば判定不能。どれも無ければ「語はまだ出ない」"""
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
        if a:
            return dict(row=min(q.row for q in a), word=w, note="。".join(o))
    return dict(row=None, word=None, note="。".join(["語はまだ出ない（紙の合格の語は出さない）"] + o))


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
            if q.kata == "S2":
                for a in (aite[f"S0_{n.split('_')[1]}_24_1"], aite[n.replace("_36_", "_24_")]):
                    for aru, na in ((a.u_nan, "u_rho"), (a.head_nan, "head")):     # 走りの読みが欠けでも書く
                        if aru:
                            q.chui.append(f"dan1 の相手 {a.name} の {na} に有限でない数（NaN・inf）が在る")
            aite_dame = q.kata == "S2" and not (aite[f"S0_{n.split('_')[1]}_24_1"].complete and aite[n.replace("_36_", "_24_")].complete)
            if q.complete and aite_dame:
                q.chui.append("dan1 の相手が欠けて、線 6 と床が出ない")
                if q.word != "未達":             # 線 7・8 は相手を使わないので、外なら行 4「未達」のまま（決めの足し）。行 1 は 7・8 が内の走り
                    q.complete, q.row, q.word = False, 1, "判定不能"
                    q.wake.append("線 6 の入力（dan1）が欠けた")
            runs[n] = dict(hyou_ok=q.hyou_ok, complete=q.complete and not aite_dame,lines=q.lines, F=q.F if q.kata == "S2" else None, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR, slope_24_36=q.slope)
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
