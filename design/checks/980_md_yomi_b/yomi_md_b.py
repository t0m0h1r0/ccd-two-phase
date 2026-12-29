"""#980 の M4 の d（外力ありの MD_l_36_1・MD_h_36_1、1 区間 256 点）の読みの台本（2 本のうちの b）。
python -I yomi_md_b.py <走りの置き場（名の入れ物の親。通し台本の OUT/hon）> <kotei980.json> <980_LINES_M4_d.md> <out.json>
正は固定の表 design/checks/980_LINES_M4_d.md（5085c57b）。元にした台本は 980_yomi_b/yomi_b_dan2_256.py（07ae3a5c）で、差は README。
道具の走り（MD_l_24_1）と a〜c の走りは開かない。
頭で、走りの物を 1 つも開かず、一覧も取らないうちに、門 tools/ops/open_gate.py の require_open を呼ぶ。門を飛ばす口は無い。

走り 1 本の札（上から順に当て、最初の物）：
  INVALID（行 1）：頭が読めて、ten か hyou が表と違うか無い
  FAIL（行 2）   ：died の在る行（壊れた行の字 "died" も）、線に使う欄の有限でない数（壊れた行の中で欄の名が読める物も）、有限の値の和があふれる（発散）。欄の欠けや壊れた行が在っても
  設定違い       ：頭のほかの設定の値が違う（並べる）
  INVALID（行 1）：頭の欄が無い、余りの行（頭・lines が 2 つ、同じ歩が 2 度、歩が多い、知らない行。paused・resumed は数えない）
  NOT RUN        ：記録が無い、または done が無い（切れ）
  INVALID（行 1）：done なのに欠け・食い違い
組の語（表の 3.2 節）：正しい設定の走りが FAIL なら「未達」。そうでなく、設定違いの走りが在れば（その走りの FAIL だけでも）語を付けない
  行 3・行 4（判定不能）、行 5（未達）、線の内（語は人が付ける）

歩 n（記録 k = n + 1）：E_n^+ = E_step.before（終わりは done の E_next[0]）、E_{n+1}^- = E_step.after、L_n^+ = kn.L0、L_{n+1}^- = kn.L1（終わりの L^+ は L1）、P = work、Phi = E_step.visc
  1  : max_n [E_{n+1}^+ - E_n^+ - P_n - W_n - K_n]、W_n = -gamma (L_{n+1}^+ - L_n^+)、K_n = kou tenkyoku 2^-53 + 2|work_s| + |work_e| + |sg mu dA|、kou は |P| を含む
  1a : max_n [d_n - K_n]、d_n = E_{n+1}^- - E_n^+ + gamma (L_{n+1}^- - L_n^+) - P_n + Phi_n
  2  : max_k [Σ r_n - V_k/1000]、r_n = E_{n+1}^+ - E_n^+ - P_n - W_n + Phi_n、V_k = E(0) + gamma (L(0) - 2 sqrt(pi A)) + 歩 k までの Σ max(P_n, 0)
  3  : max_k [-V_k/100 - Σ r_n]
  4  : max_k [Σ max(s_{n+1}, 0) - V_k/1000]、s_{n+1} = (E_{n+1}^+ - E_{n+1}^-) + gamma (L_{n+1}^+ - L_{n+1}^-)
  行 3：Σ Phi < V/10、E の最大と最小の差 < V/10、Σ max(-P_n, 0) < V/10 のどれか（V は終わりの V_k）。行 4：Σ K_n > V/10000
ident_dn_max：max_n |d_n - (-2 work_s - work_e - drop + sg mu dA)|（両辺の差。合否に使わない）
画面には値を出さない。細かい数は <out.json>.shousai.json。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, re, hashlib, importlib.util, resource
resource.setrlimit(resource.RLIMIT_AS, (2 * 2**30, 2 * 2**30))
from fractions import Fraction as Fr
import numpy as np

HYOU_HAN = "5085c57baeff86bb292e09b184e67c7971ea7cf8"
HYOU_SHA = "3a7a505a8a2c32b54e383e6740ee34682ac332b7dddfbaa9a5a5c6a7c3154017"      # その版の design/checks/980_LINES_M4_d.md
KOTEI_SHA = "a628b7e83f2281129076d6f7896ea3b5e3b9c985f429560c7a8fa4782e46340c"      # 流す版 Y（36db5408）の kotei980.json。力の数はここからしか辿れない
TEN_SU = 256
KUMI = "980-M4d-256"
DSURF_HABA = 1e-12      # 欄 dsurf と gamma (L1 - L0) の食い違いと見る幅：差 > DSURF_HABA x gamma x (|L0| + |L1|)
NA = ["MD_l_36_1", "MD_h_36_1"]
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
SEN = ("1", "1a", "2", "3", "4", "5", "6", "7", "8")      # 出力の形は a〜c の台本と同じ。5〜8 は d に無く、いつも null
# 線の式に入る欄
SHIKI = [("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("work",)] + [("kn", k) for k in ("work_s", "work_e", "dA", "mu", "L0", "L1", "sg", "n_pts", "n_curve")]
# 線に使う欄と同じに扱う物（有限でない数は FAIL、無ければ INVALID）。歩 0 は area だけ
TSUKAU = SHIKI + [("dsurf",), ("area",)] + [("stop", k) for k in ("curve", "solve", "theta", "map")]
# 記録だけの欄（有限でない数と欠けは INVALID）。ほかの欄の有限でない数は並べるだけ
KIROKU = [(k,) for k in ("u_rho", "umax_L", "umax_H", "E", "kin_U")]
KIROKU_AYUMI = [("kn", k) for k in ("dual_s", "dual_e", "drop")]


def mon():
    """この台本と同じ木の門だけを、道を名指して読む"""
    p = os.path.join(ROOT, "tools", "ops", "open_gate.py")
    s = importlib.util.spec_from_file_location("open_gate_980md_b", p)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m.require_open


# ---- 曲線の囲む面積（記録の area との照らしだけ）。phi = B + B''/60（B は 5 次の B スプライン）
def _bspline(p, x0):
    c = [Fr(0)] * (p + 1)
    h = Fr(p + 1, 2)
    for j in range(p + 2):
        a = Fr(x0) + h - j
        if a < 0:
            continue
        w = Fr((-1)**j * math.comb(p + 1, j), math.factorial(p))
        for i in range(p + 1):
            c[i] += w * math.comb(p, i) * a**(p - i)
    return c


def kitei():
    o = []
    for a in range(6):
        x0 = 2 - a
        b = _bspline(5, x0)
        d2 = [u - 2 * v + w for u, v, w in zip(_bspline(3, x0 + 1), _bspline(3, x0), _bspline(3, x0 - 1))] + [Fr(0)] * 2
        o.append([u + v / 60 for u, v in zip(b, d2)])
    return o


KI = kitei()
KI_F = np.array([[float(v) for v in r] for r in KI])


def _hangen():
    g, w = np.polynomial.legendre.leggauss(25)
    xi = np.concatenate([(g + 1) / 4, (g + 1) / 4 + .5])
    f = lambda d: np.array([[0. if i < d else (i if d else 1.) * x**(i - d) for i in range(6)] for x in xi]) @ KI_F.T
    return np.tile(w / 4, 2), f(0), f(1)


HW, HP, HD = _hangen()


def menseki(c):
    c = c - c.mean()
    ix = (np.arange(len(c))[:, None] + np.arange(-2, 4)[None]) % len(c)
    return float(((np.conj(c[ix] @ HP.T) * (c[ix] @ HD.T)).imag * HW[None]).sum()) / 2


# ---- 読み
class Kakeru(Exception):
    """欠け・食い違い"""


def suu(v):
    return not isinstance(v, bool) and isinstance(v, (int, float))


def hiku(q, michi):
    for k in michi:
        if not isinstance(q, dict) or k not in q:
            return None
        q = q[k]
    return q


def yuugen(v):
    """倍精度の有限の数か（大きすぎる整数は、有限でないと見る）"""
    try:
        return math.isfinite(v)
    except OverflowError:
        return False


def chikai(x, v):
    return suu(x) and yuugen(x) and math.isclose(x, v, rel_tol=1e-12)


def kowareta_hiyuugen(l):
    """読めない行の中で、値が NaN・Infinity の、線に使う欄。欄の名の字から後ろへたどって入れ物を探し、
    入れ物の名が読めなければ（前が欠けた）、末の名だけで当てる"""
    o = []
    if re.search(r'"E_next"\s*:\s*\[\s*(?:NaN|-?Infinity)', l):
        o.append("E_next")
    for m in re.finditer(r'"(\w+)"\s*:\s*(?:NaN|-?Infinity)', l):
        na, fukasa, oya = m.group(1), 0, None
        for i in range(m.start() - 1, -1, -1):
            if l[i] == "}":
                fukasa += 1
            elif l[i] == "{":
                if not fukasa:
                    q = re.search(r'"(\w+)"\s*:\s*$', l[:i])
                    oya = q.group(1) if q else None
                    break
                fukasa -= 1
        o += [".".join(f) for f in TSUKAU if f[-1] == na and (len(f) == 1 or oya in (None, f[0]))]
    return o


class Hassan(Exception):
    """有限の値の式があふれた"""


def kazu(v, na):
    if not suu(v):
        raise Kakeru(f"欄が欠けた：{na}")
    if not yuugen(v):
        raise Kakeru(f"有限でない数：{na}")
    return v


def toru(q, *michi):
    return kazu(hiku(q, michi), ".".join(michi))


def yomu_gyou(f):
    """(読めた行, 読めない行 [(行の番号, 字)])"""
    o, bad = [], []
    for i, l in enumerate(open(f, encoding="utf-8", errors="replace").read().splitlines()):
        try:
            q = json.loads(l)
        except (ValueError, RecursionError):
            q = None
        o.append(q) if isinstance(q, dict) else bad.append((i + 1, l))
    return o, bad


def npz(f, *na):
    if not os.path.isfile(f):
        raise Kakeru(f"ファイルが無い：{os.path.basename(f)}")
    try:
        with np.load(f, allow_pickle=False) as q:
            o = [np.array(q[k]) for k in na]
        if not all(np.isfinite(v).all() for v in o):
            raise Kakeru(f"有限でない数：{os.path.basename(f)}")
    except Kakeru:
        raise
    except Exception as e:
        raise Kakeru(f"{os.path.basename(f)} が読めない（{type(e).__name__}）")
    return o


def hoka(r):
    f = lambda v: any(map(f, v.values())) if isinstance(v, dict) else any(map(f, v)) if isinstance(v, list) else isinstance(v, float) and not math.isfinite(v)
    return sorted({k for a in r for k, v in a.items() if f(v)})


def kitei_no_kazu(kz, name):
    g = kz["M"]
    drop = name.split("_")[1]
    ro, ga, mu = g[drop]["rho_omoi"]["v"], g[drop]["gamma"]["v"], g[drop]["mu"]["v"]
    rk = ro / kz["kyotsu"]["mitsudohi"]["v"]
    n = int(name.split("_")[2])
    M = round(g["T"]["v"] * n * n / kz["kyotsu"]["tau_h2"]["v"])
    return dict(rL=rk if drop == "l" else ro, rH=ro if drop == "l" else rk, muL=mu, muH=mu, SGM=ga, R=g["R"]["v"], N=n, T=g["T"]["v"], M=M, tau=g["T"]["v"] / M)


def hozon(r1, b, l, g, area0):
    """歩の記録 r1（歩 1〜m）と E^+・L^+（m + 1 個ずつ）から、d・s・r・K・V_k・線 1 の左辺・手の式との差"""
    o = dict(d=[], s=[], r=[], K=[], sen1=[], V=[], sa=[])
    Vk = b[0] + g * (l[0] - 2 * math.sqrt(math.pi * area0))
    o["E0"], o["yobun"] = b[0], g * (l[0] - 2 * math.sqrt(math.pi * area0))
    for n, a in enumerate(r1):
        k, P, Ph, Em = a["kn"], a["work"], a["E_step"]["visc"], a["E_step"]["after"]
        W = -g * (l[n + 1] - l[n])
        d = math.fsum((Em, -b[n], g * (k["L1"] - l[n]), -P, Ph))
        se = math.fsum((b[n + 1], -Em, g * (l[n + 1] - k["L1"])))
        kou = abs(b[n]) + abs(Em) + g * (abs(k["L0"]) + abs(k["L1"])) + abs(P) + abs(Ph)
        maru = kou * (k["n_pts"] + 2 * k["n_curve"]) * 2.**-53
        men = k["sg"] * k["mu"] * k["dA"]
        K = maru + 2 * abs(k["work_s"]) + abs(k["work_e"]) + abs(men)
        Vk += max(P, 0.)
        o["d"].append(d); o["s"].append(se); o["r"].append(math.fsum((b[n + 1], -b[n], -P, -W, Ph))); o["K"].append(K); o["V"].append(Vk)
        o["sen1"].append(math.fsum((b[n + 1], -b[n], -P, -W, -K)))
        if suu(k.get("drop")) and yuugen(k["drop"]):     # 記録だけの欄。無い・有限でないは、記録の照らし（INVALID）の仕事
            try:
                v = abs(d - math.fsum((-2 * k["work_s"], -k["work_e"], -k["drop"], men)))
            except (OverflowError, ValueError):
                v = None
            if v is not None and yuugen(v):
                o["sa"].append(v)
    if not all(yuugen(v) for x in o.values() for v in (x if isinstance(x, list) else [x])):
        raise Hassan()
    return o


def sen_no_retsu(o):
    """線ごとの、歩の左辺 − 右辺"""
    kei = lambda x: [math.fsum(x[:i + 1]) for i in range(len(x))]
    R, S = kei(o["r"]), kei([max(v, 0.) for v in o["s"]])
    x = {"1": o["sen1"], "1a": [d - k for d, k in zip(o["d"], o["K"])], "2": [a - v / 1000 for a, v in zip(R, o["V"])],
         "3": [-v / 100 - a for a, v in zip(R, o["V"])], "4": [a - v / 1000 for a, v in zip(S, o["V"])]}
    if not all(yuugen(v) for y in x.values() for v in y):
        raise Hassan()
    return x


class Hashiri:
    def __init__(s, oya, name, hyou, kz, ks):
        s.name, s.d = name, os.path.join(oya, name)
        s.hyou_ok, s.complete, s.wake, s.chui, s.sai = False, False, [], [], {}
        s.lines = {k: dict(**{"pass": None}, worst=None) for k in SEN}
        s.ident = s.row = s.word = s.fuda = None
        s.chigai = []                            # 頭の、値の違う設定
        s.aru = False                            # 記録（log）が在る
        s.handan(hyou, kz, ks)

    def kimeru(s, fuda, row, word, *wake):
        s.fuda, s.row, s.word = fuda, row, word
        s.wake += wake

    def handan(s, hyou, kz, ks):
        f = s.d + "/log"
        if not os.path.isfile(f):
            return s.kimeru("NOT RUN", None, None, "ファイルが無い：log")
        s.aru = True
        L, bad = yomu_gyou(f)
        s.L, s.bad = L, bad
        if not L and not any(l.strip() for _, l in bad):
            return s.kimeru("NOT RUN", None, None, "log が空")
        hd = [q["head"] for q in L if "head" in q]
        hs = [h for h in hd if isinstance(h, dict)]
        s.hyou_ok = bool(hs) and all(h.get("hyou") == hyou == kz["hyou"]["Md"]["v"] == HYOU_SHA for h in hs)
        ten_ok = all(suu(h.get("ten")) and h["ten"] == TEN_SU for h in hs)
        yomeru = bool(hs)
        if not hs:                               # 頭の行が途中で切れた時は、読める ten・hyou の字で照らす
            for _, l in bad:
                if '"head"' in l:
                    h_ = re.findall(r'"hyou"\s*:\s*"([^"]*)"', l)
                    t_ = re.findall(r'"ten"\s*:\s*([0-9]+(?:\.[0-9]+)?)\s*[,}]', l)      # 数の後ろが切れた物は読めたと見ない
                    if h_ and t_:
                        s.hyou_ok = all(x == hyou == kz["hyou"]["Md"]["v"] == HYOU_SHA for x in h_)
                        ten_ok = all(float(x) == TEN_SU for x in t_)
                        yomeru = True
        if not yomeru or not (s.hyou_ok and ten_ok):  # ten・hyou が違うか無い。died より先
            try:
                s.koe(hs or [{}], kz)
            except Hassan:
                s.chui.append("超えは数えられない（式があふれる）")
            if not yomeru:
                return s.kimeru("INVALID", 1, "判定不能", "INVALID（この組の走りではない。P 統括へ）：頭（head）の行が無いか、ten・hyou の字が読めない")
            return s.kimeru("INVALID", 1, "判定不能", "INVALID（この組の走りではない。P 統括へ）：" + "、".join(([] if s.hyou_ok else ["hyou が無いか、固定の表の SHA-256 と違う"]) + ([] if ten_ok else [f"頭の ten が無いか、{TEN_SU} でない"])))
        chigai, nashi = s.settei(hs[0], kz, ks) if hs else ([], [])     # 切れた頭のほかの欄は照らさない
        s.chigai = chigai
        kaku = (["頭の設定も違う：" + "・".join(chigai)] if chigai else []) + (["頭の欄が無い：" + "・".join(nashi)] if nashi else [])
        fail = [f"歩 {q['died']} で止まった（{q.get('why', '')}）" for q in L if "died" in q]
        fail += [f"読めない {i} 行目に died の行の字が在る" for i, l in bad if '"died"' in l or re.search(r'"why"\s*:', l)]      # why は died の行にしか無い
        yuugen_ = s.yuugen_de_nai(L) + [f"読めない {i} 行目の {m}" for i, l in bad for m in kowareta_hiyuugen(l)]
        if yuugen_:
            fail.append("線に使う欄が有限でない数：" + "、".join(yuugen_))
        try:
            s.koe(hs, kz)
        except Hassan:
            fail.append("発散：有限の値の式があふれる")
        if fail:
            return s.kimeru("FAIL", 2, "未達", "FAIL（行 2）：" + "、".join(fail), *kaku)
        if chigai:
            return s.kimeru("設定違い", None, None, "頭の設定が違う：" + "・".join(chigai), *kaku[1:])
        amari = s.amari(kz) + (["始めの状態が、head の start_sha256 と違う"] if hs and s.hajime_chigau(hs[0]) else [])
        if nashi or amari:
            return s.kimeru("INVALID", 1, "判定不能", *(["頭の欄が欠けた：" + "・".join(nashi)] if nashi else []), *(["余りの行ほか：" + "・".join(amari)] if amari else []))
        if not any("done" in q for q in L):
            return s.kimeru("NOT RUN", None, None, "切れた（done も died も無い）")
        try:
            s.zenbu(kz)
        except Hassan:
            s.keshi()
            return s.kimeru("FAIL", 2, "未達", "FAIL（行 2）：発散：有限の値の式があふれる")
        except (Kakeru, OSError, ValueError, TypeError, KeyError, AttributeError, OverflowError, ZeroDivisionError) as e:
            s.keshi()
            return s.kimeru("INVALID", 1, "判定不能", str(e) if isinstance(e, Kakeru) else f"読めない（{type(e).__name__}）")
        s.complete = True
        s.go()

    def keshi(s):
        s.lines = {k: dict(**{"pass": None}, worst=None) for k in SEN}
        s.ident = None

    def settei(s, h, kz, ks):
        """ten・hyou のほかの、頭の欄の (値の違う名, 無い名)"""
        _, drop, n, pos = s.name.split("_")
        nc = 2 * int(n) // 3
        chigau, nashi = [], []

        def miru(na, ok, q=h, k=None):
            k = k or na
            if k not in q:
                nashi.append(na)
            elif not ok(q[k]):
                chigau.append(na)

        onaji = lambda v: lambda x: type(x) is type(v) and x == v
        miru("name", onaji(s.name))
        miru("kn", lambda x: x is True)
        miru("force", lambda x: x is True)
        miru("load", lambda x: x is False)
        miru("kind", onaji("MD"))
        miru("drop", onaji(drop))
        miru("pos", onaji(pos))
        miru("kazu", lambda x: x is None)
        miru("Nc", lambda x: chikai(x, nc))
        miru("NTH", lambda x: chikai(x, TEN_SU * nc))
        ten2 = lambda v: lambda x: isinstance(x, list) and len(x) == 2 and all(chikai(a, b) for a, b in zip(x, v))
        miru("center", ten2([.5 + c / int(n) for c in kz["kyotsu"]["ichi"]["v"][pos]]))
        miru("U", ten2([0., 0.]))
        if not isinstance(h.get("start_sha256"), str):
            nashi.append("start_sha256")
        sh = h.get("sha256")
        if isinstance(sh, dict):
            miru("sha256 の kotei980.json", lambda x: x == ks, sh, "kotei980.json")
        else:
            (chigau if "sha256" in h else nashi).append("sha256 の kotei980.json")
        for k, v in kitei_no_kazu(kz, s.name).items():
            miru(k, lambda x: chikai(x, v))
        return chigau, nashi

    def hajime_chigau(s, h):
        """始めの状態（s_000.npz の c1）と head の start_sha256 が違う。状態が読めなければ False（done の走りは後で欠けになる）"""
        if not isinstance(h.get("start_sha256"), str):
            return False
        try:
            c, = npz(s.d + "/s_000.npz", "c1")
        except Kakeru:
            return False
        return h["start_sha256"] != hashlib.sha256(c.astype(complex).tobytes()).hexdigest()

    def amari(s, kz):
        """流す台本の正しい記録からは出ない行。paused・resumed は数えない"""
        L, o = s.L, []
        M = kitei_no_kazu(kz, s.name)["M"]
        for k in ("head", "lines"):
            if sum(k in q for q in L) > 1:
                o.append(f"{k} が 2 つ以上")
        ks = [q["rec"].get("k") for q in L if isinstance(q.get("rec"), dict)]
        if any(type(k) is not int or not 0 <= k <= M for k in ks):
            o.append("歩の番号が 0〜M の外")
        if len(ks) != len({repr(k) for k in ks}):
            o.append("同じ歩が 2 度")
        if any(not set(q) & {"head", "lines", "rec", "done", "died", "paused", "resumed"} for q in L):
            o.append("知らない行")
        return o

    def yuugen_de_nai(s, L):
        o = []
        warui = lambda v: suu(v) and not yuugen(v)
        for q in L:
            a = q.get("rec")
            if isinstance(a, dict):
                for m in [("area",)] if a.get("k") == 0 else TSUKAU:
                    if warui(hiku(a, m)):
                        o.append(f"歩 {a.get('k')} の {'.'.join(m)}")
            if "done" in q:
                nx = q.get("E_next")
                if isinstance(nx, list) and nx and warui(nx[0]):
                    o.append("E_next")
        return o

    def koe(s, hs, kz):
        """記録の始めから続けて読める歩だけに線を当て、超えを並べる（超えは札も語も替えない。式があふれれば Hassan）"""
        try:
            h = hs[0]
            g = kitei_no_kazu(kz, s.name)
            r = {}
            for q in s.L:
                a = q.get("rec")
                if isinstance(a, dict) and type(a.get("k")) is int:
                    r.setdefault(a["k"], a)
            yoi = lambda a: all(suu(hiku(a, m)) and yuugen(hiku(a, m)) for m in SHIKI)
            m = 0
            while m + 1 in r and yoi(r[m + 1]):
                m += 1
            area0 = hiku(r.get(0), ("area",))
            if not m or not (suu(area0) and yuugen(area0) and area0 > 0):
                return
            r1 = [r[k] for k in range(1, m + 1)]
            b = [a["E_step"]["before"] for a in r1]
            l = [a["kn"]["L0"] for a in r1]
            nx = [q["E_next"][0] for q in s.L if "done" in q and isinstance(q.get("E_next"), list) and q["E_next"]]
            owari = m == g["M"] and nx and suu(nx[0]) and yuugen(nx[0])
            if owari:
                x = sen_no_retsu(hozon(r1, b + [nx[0]], l + [r1[-1]["kn"]["L1"]], g["SGM"], area0))
            else:                                # 最後の歩は、次の歩の E^+ が無いので、線 1a だけ
                x = sen_no_retsu(hozon(r1, b + [r1[-1]["E_step"]["after"]], l + [r1[-1]["kn"]["L1"]], g["SGM"], area0))
                x = {k: v if k == "1a" else v[:-1] for k, v in x.items()}
            koeta = {k: next(i + 1 for i, v in enumerate(y) if v > 0) for k, y in x.items() if any(v > 0 for v in y)}
            s.sai["koe"] = dict(ayumi=m, sen=koeta, head_name=h.get("name"))
            if koeta:
                s.chui.append("超え（参考。札も語も替えない）：" + "、".join(f"線 {k}（歩 {v}）" for k, v in koeta.items()))
        except (OverflowError, ValueError):     # 欄は有限と見てあるので、和か積があふれた
            raise Hassan()
        except (TypeError, KeyError, AttributeError, IndexError, ZeroDivisionError) as e:
            s.chui.append(f"超えは数えられない（{type(e).__name__}）")

    def zenbu(s, kz):
        L = s.L
        if s.bad:
            raise Kakeru(f"log の {s.bad[0][0]} 行目が読めない")
        hd = [q["head"] for q in L if "head" in q]
        if len(hd) != 1 or not isinstance(hd[0], dict) or "head" not in L[0]:
            raise Kakeru("log の頭（head）が 1 つでない")
        h = s.h = hd[0]
        for k in kitei_no_kazu(kz, s.name):
            toru(h, k)
        M = h["M"]
        if type(M) is not int:
            raise Kakeru("head の M の形が違う")
        if not any(isinstance(q.get("lines"), dict) for q in L):
            raise Kakeru("lines の行が欠けた")
        r = [q["rec"] for q in L if "rec" in q]
        if not all(isinstance(a, dict) for a in r):
            raise Kakeru("rec の形が違う（null ほか）")
        if [a.get("k") for a in r] != list(range(M + 1)):
            raise Kakeru("歩が欠けたか、重なった")
        end = [q for q in L if "done" in q]
        ato = L[next(i for i, q in enumerate(L) if "done" in q) + 1:] if end else []
        if len(end) != 1 or end[0]["done"] is not True or any(not set(q) & {"paused", "resumed"} or set(q) & {"head", "lines", "rec", "died"} for q in ato):
            raise Kakeru("終わりの行（done）の形が違う")
        nx = end[0].get("E_next")
        if not isinstance(nx, list) or not nx:
            raise Kakeru("欄が欠けた：E_next")
        Eend = kazu(nx[0], "E_next")
        for a in r:
            toru(a, "area")
            for m in KIROKU:
                toru(a, *m)
        if not r[0]["area"] > 0:
            raise Kakeru("始めの面積が正でない")
        for a in r[1:]:
            for m in TSUKAU + KIROKU_AYUMI:
                toru(a, *m)
            if "cells" not in a:
                raise Kakeru(f"欄が欠けた：歩 {a['k']} の cells")
            k_, g_ = a["kn"], h["SGM"]
            if abs(a["dsurf"] - g_ * (k_["L1"] - k_["L0"])) > DSURF_HABA * g_ * (abs(k_["L0"]) + abs(k_["L1"])):
                raise Kakeru(f"歩 {a['k']} の dsurf が gamma (L1 - L0) と食い違う")
            if a["kn"]["sg"] != h["SGM"]:
                raise Kakeru("kn.sg が head の SGM と違う")
        C = []
        for k in range(M + 1):
            c, _, ce = npz(f"{s.d}/s_{k:03d}.npz", "c1", "y1", "cells")
            if c.ndim != 1 or len(c) < 6 or ce.shape != (2,):
                raise Kakeru(f"s_{k:03d}.npz の形が違う")
            C.append((c.astype(complex), ce.astype(float)))
            if k and [int(v) for v in ce] != r[k]["cells"]:
                raise Kakeru(f"歩 {k} の cells が、log と状態で違う")
            if k:
                cm, _ = npz(f"{s.d}/st_{k:03d}.npz", "cm", "ym")
                if cm.shape != c.shape or c.shape != C[0][0].shape:
                    raise Kakeru(f"歩 {k} の曲線の点の数が違う")
        for k, (a, (c, _)) in enumerate(zip(r, C)):
            b = menseki(c)
            if not abs(a["area"] - b) <= 1e-9 * abs(b):
                raise Kakeru(f"歩 {k} の記録の area が、状態の曲線の囲む面積と、割合 1e-9 より違う")
        if any(ce.any() for _, ce in C):
            s.chui.append("箱の真ん中へ戻した（cells が 0 でない）。替わった歩：" + "・".join(str(k) for k in range(1, M + 1) if (C[k][1] != C[k - 1][1]).any()))
        g = [q.get("k") for q in yomu_gate(s.d + "/gate.jsonl")]
        if g != [1, *range(10, M + 1, 10)]:
            raise Kakeru("門（gate.jsonl）の歩の並びが違う（欠け・余り・2 度）")
        if not os.path.isfile(s.d + "/deguchi.json"):
            raise Kakeru("ファイルが無い：deguchi.json")
        try:
            q = json.load(open(s.d + "/deguchi.json", encoding="utf-8"))
        except ValueError:
            raise Kakeru("deguchi.json が読めない")
        if not isinstance(q, dict):
            raise Kakeru("deguchi.json の形が違う")
        if "log_sha256" not in q:
            raise Kakeru("欄が欠けた：deguchi.json の log_sha256")
        for k, v in (("name", s.name), ("steps", M)):
            if type(q.get(k)) is not type(v) or q[k] != v:
                raise Kakeru(f"deguchi.json の {k} が無いか、違う")
        for k, f in (("log_sha256", "log"), ("gate_sha256", "gate.jsonl")):
            if k not in q:
                raise Kakeru(f"欄が欠けた：deguchi.json の {k}")
            if q[k] != hashlib.sha256(open(f"{s.d}/{f}", "rb").read()).hexdigest():
                raise Kakeru(f"{f} の SHA-256 が、出口の記録と違う")
        s.sai["yuugen_de_nai_ran"] = hoka(r)
        if s.sai["yuugen_de_nai_ran"]:
            s.chui.append("記録に有限でない数の在る欄（線にも記録の照らしにも使わない。並べるだけ）：" + "・".join(s.sai["yuugen_de_nai_ran"]))
        try:
            s.ateru(r, Eend, h["SGM"])
        except (OverflowError, ValueError):
            raise Hassan()

    def ateru(s, r, Eend, g):
        b = [a["E_step"]["before"] for a in r[1:]] + [Eend]
        l = [a["kn"]["L0"] for a in r[1:]] + [r[-1]["kn"]["L1"]]
        o = hozon(r[1:], b, l, g, r[0]["area"])
        for sen, x in sen_no_retsu(o).items():
            w = max(x)
            s.lines[sen] = {"pass": w <= 0, "worst": w}
            s.sai.setdefault("sen", {})[sen] = dict(aru_ho=x.index(w) + 1)
        s.ident = max(o["sa"]) if len(o["sa"]) == len(r) - 1 else None
        P = [a["work"] for a in r[1:]]
        V = o["V"][-1]
        s.sai.update(V=V, E0=o["E0"], hyoumen_yobun=o["yobun"], sei_no_shigoto=math.fsum(max(p, 0.) for p in P), fu_no_shigoto=math.fsum(max(-p, 0.) for p in P),
                     sumK=math.fsum(o["K"]), sumPhi=math.fsum(a["E_step"]["visc"] for a in r[1:]), E_haba=max(b) - min(b), tsugime_hi=math.fsum(max(v, 0.) for v in o["s"]) / V)

    def go(s):
        """走り 1 本の語の表（行 3 から）"""
        v = s.sai["V"]
        soto = [k for k, q in s.lines.items() if q["pass"] is False]
        fusoku = [n for n, k in (("ΣΦ", "sumPhi"), ("E の幅", "E_haba"), ("負の仕事の和", "fu_no_shigoto")) if s.sai[k] < v / 10]
        if soto:
            s.chui.append("線の外：" + "・".join(soto))
        if fusoku:
            s.kimeru("判定不能", 3, "判定不能", "行 3：V/10 に届かない：" + "、".join(fusoku))
        elif s.sai["sumK"] > v / 10000:
            s.kimeru("判定不能", 4, "判定不能", "行 4：ΣK_n > V/10000")
        elif soto:
            s.kimeru("FAIL", 5, "未達", "行 5：線 " + "・".join(soto) + " の外")
        else:
            s.fuda = "線の内"


def yomu_gate(f):
    if not os.path.isfile(f):
        raise Kakeru("ファイルが無い：gate.jsonl")
    o, bad = yomu_gyou(f)
    if bad:
        raise Kakeru(f"gate.jsonl の {bad[0][0]} 行目が読めない")
    return o


def kumi_no_go(H):
    """d の語（表の 3.2 節）。正しい設定の FAIL が在れば未達。設定違いが在る・2 本とも記録が無い時は語を付けない。次に判定不能。残りは人"""
    narabi = "、".join(f"{q.name}：{q.fuda}" + (f" 行 {q.row}" if q.row else "") + (f"（{'・'.join(q.wake)}）" if q.wake else "") for q in H)
    chui = [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    kazoe = f"止まった走り（行 2）{sum(q.row == 2 for q in H)} 本・NOT RUN {sum(q.fuda == 'NOT RUN' for q in H)} 本・欠けた走り（行 1）{sum(q.row == 1 for q in H)} 本"
    o = lambda row, word, *t: dict(row=row, word=word, note="。".join([*t, narabi, kazoe] + chui))
    a = [q for q in H if q.fuda == "FAIL" and not q.chigai]
    if a:
        return o(min(q.row for q in a), "未達", "d の 2 本の読み")
    if not any(q.aru for q in H):
        return o(None, None, "語を付けない：2 本とも記録が無い（流していないなら、新しい語を付けない。置き場の違いは人が見る）")
    if any(q.chigai for q in H):
        return o(None, None, "組の語を付けない：頭の設定が違う走りが在る（P 統括へ）")
    a = [q for q in H if q.fuda in ("INVALID", "NOT RUN", "判定不能")]
    if a:
        return o(min((q.row for q in a if q.row), default=None), "判定不能", "d の 2 本の読み")
    return o(None, None, "当てた線は 2 本とも内。条件付きか達成済みかは、証を見て人が付ける（表の 3.1 節の行 6・7）")


def main(oya, kotei, hyou, out):
    require_open = mon()
    try:
        require_open(HYOU_HAN, KUMI)             # 値の前に、門を聞く
    except SystemExit as e:
        raise SystemExit(f"許しが無い：何も開かない（{e}）")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks = sha(hyou), sha(kotei)
    if hs != HYOU_SHA or ks != KOTEI_SHA:
        raise SystemExit("渡した表か数の紙が、固定の版でない：走りは何も開かない")
    kz = json.load(open(kotei, encoding="utf-8"))
    H = [Hashiri(oya, n, hs, kz, ks) for n in NA]
    runs = {q.name: dict(hyou_ok=q.hyou_ok, complete=q.complete, lines=q.lines, F=None, ident_dn_max=q.ident, p_RA_max=None, p_nominalR_max=None, fuda=q.fuda, row=q.row, word=q.word) for q in H}
    sai = {q.name: dict(row=q.row, word=q.word, wake=q.wake, chui=q.chui, **q.sai) for q in H}
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks), runs=runs, sheets=dict(MD=kumi_no_go(H)))
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f != out)
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("使い方：yomi_md_b.py <走りの置き場> <kotei980.json> <980_LINES_M4_d.md> <out.json>")
    main(*sys.argv[1:])
