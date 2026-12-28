"""#980 の M4 の a〜c の流し直し（1 区間 256 点）の、段 2（格子 36 の a・b の 6 本と c の 2 本）と段 3（格子 48 の a・b の 2 本）の読みの台本（2 本のうちの b）。許しの在る段だけを開く。S は読まない。
python -I yomi_b_dan2_256.py <走りの置き場の親> <kotei980.json> <980_LINES_M4_256.md> <out.json>
段 1 の版 yomi_b.py（ca6e0fee）からの差は、組の一覧と、それに必ず伴う物だけ：許しの組名、「事後」の字を外す（格子 24 だけの字）、c（MC）の粘性を数の紙の l100・h100 から取る、c に a・b と同じ線と語の表を当てる、段の字。下の S の説明と式は前の版のまま残すが、通らない。
元の字：固定の表 design/checks/980_LINES.md（f3e581bf）、元の紙 V_980_sen.md（90b9e078）、定義の補い 980_yomi_hosoku.md（5adf7ccf）、線 8 の式の元 145_teki_run/read145.py の area・shape・pressure（1d9f1128）、欄の名は 980_dai/（7b53d457）。
頭で、走りの物を 1 つも開かず、一覧も取らないうちに、門 tools/ops/open_gate.py の require_open を紙ごとに呼ぶ。許しの無い紙の走りは開かない。門を飛ばす口は無い。

各線の worst（左辺 − 右辺 の最大。余りが負なら通り）に入れた物。歩 n は、記録 k = n + 1 の 1 行（時刻 n の + から n+1 の + まで）：
  E_n^+ = 記録 n+1 の E_step.before（K6 の furui）、終わりは done の行の E_next[0]。E_{n+1}^- = E_step.after。L_n^+ = 記録 n+1 の kn.L0、L_{n+1}^- = kn.L1（終わりの L^+ は L1）。P = work、Phi = E_step.visc、gamma = SGM
  1  : max_n [E_{n+1}^+ - E_n^+ - P_n - W_n - K_n]、W_n = -gamma (L_{n+1}^+ - L_n^+)、K_n = kou tenkyoku 2^-53 + 2|work_s| + |work_e| + |sg mu dA|
  1a : max_n [d_n - K_n]、d_n = E_{n+1}^- - E_n^+ + gamma (L_{n+1}^- - L_n^+) - P_n + Phi_n
  2  : max_k [Σ_{n<=k} r_n - V_k/1000]、r_n = E_{n+1}^+ - E_n^+ - P_n - W_n + Phi_n、V_k = E(0) + gamma (L(0) - 2 sqrt(pi A)) + Σ max(P_n, 0)、A = 記録 0 の area
  3  : max_k [-V_k/100 - Σ_{n<=k} r_n]
  4  : max_k [Σ_{n<=k} max(s_{n+1}, 0) - V_k/1000]、s_{n+1} = (E_{n+1}^+ - E_{n+1}^-) + gamma (L_{n+1}^+ - L_{n+1}^-)
  5  : S0・S1。max( max_k u_rho - 1e-11, max_k max(umax_L, umax_H) - 1e-9 )
  6  : 段 1 は格子が 1 つなので読めない。いつも null
  7  : S2。max( max_k u_rho - 1.02 B_N, max_k max(umax_L, umax_H) - U_sigma/1000 )。B_N は s_000.npz の c1 から 45 桁で数えた物（bn.json と比で 1e-12 まで合う事を求める）
  8  : S の全部。4 つの分の最大：面積 - 1e-12、形 - 1e-5、圧力（R_A の式）- 1e-6、圧力（名目の R の式）- 1e-6。4 つが全部線以下の時だけ true
       面積 = max_{n=1..M} |A_n/A_0 - 1|（A は s_n.npz の曲線から）。形 = max_{n=0..M}（面積の重心から測った半径と sqrt(A_n/pi) の差の最大）/R、区間ごとに 64 点
       圧力 = max_{n=1..M} |p_n R_A/gamma - 1|（R_A = sqrt(A_{n-1}/pi)）と |p_n R/gamma - 1|（R = .26）、p_n = gamma (d.g)/(n.d)。g：c_{n-1} と c_n の間の離散の長さの勾配、n：2 つの真ん中の面積の勾配、d = M^-1 grad A（途中の曲線 cm_n）
p_RA_max・p_nominalR_max：上の圧力の 2 つの最大（MA は null）
F（S だけ）：S0・S1 は Σ e_n。S2 は、時刻 .25 までの Σ e_n + 10 x（同じ滴の S0 の u_rho の、時刻 .25 までの最大）。e_n = 2 dual_s + dual_e + sqrt(rho_重 Phi/(tau mu_小)) (stop.theta + stop.map)
ident_dn_max：max_n |d_n - (-2 work_s - work_e - drop + sg mu dA)|
細かい数（分ごとの値、U_sigma、B_N、使わない欄の有限でない物の名）は <out.json>.shousai.json。画面には値を出さない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, hashlib, importlib.util, resource
resource.setrlimit(resource.RLIMIT_AS, (2 * 2**30, 2 * 2**30))
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp

HYOU_HAN = "cda161667c80a5208f7cf85c57c653155624541b"
HYOU_SHA = "5079d2778f08b3798aebed0543a518ef2d6b65ffd4033310509ee12358ad7270"      # その版の design/checks/980_LINES_M4_256.md
TEN_SU = 256                                     # 1 区間の点の数（走りの頭の ten）
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
KAMI = {"MA": ("980-M4abc-256-dan2", ["MA_h_36_2", "MA_l_36_1", "MA_h_36_1", "MA_l_36_2", "MA_l_36_3", "MA_h_36_3", "MC_l_36_1", "MC_h_36_1"]),      # 走りの側の m4980.py（242c7efd）の DAN[2]
        "MA48": ("980-M4abc-256-dan3", ["MA_l_48_1", "MA_h_48_1"])}      # 同じ DAN[3]
SEN = ("1", "1a", "2", "3", "4", "5", "6", "7", "8")
KETA = 45


def mon():
    """この台本と同じ木の門だけを、道を名指して読む"""
    p = os.path.join(ROOT, "tools", "ops", "open_gate.py")
    s = importlib.util.spec_from_file_location("open_gate_980b", p)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m.require_open


# ---- 曲線：phi = B + B''/60（B は 5 次の B スプライン、台は [-3, 3]）。ちょうどの分数で、区間 [0, 1] の多項式にする
def _bspline(p, x0):
    """中心の揃った p 次の B スプラインを、t = x0 + xi（0 <= xi <= 1）で書いた、xi の多項式の係数。x0 は節目の上"""
    c = [Fr(0)] * (p + 1)
    h = Fr(p + 1, 2)
    for j in range(p + 2):
        a = Fr(x0) + h - j                       # (t + h - j)_+^p
        if a < 0:
            continue
        w = Fr((-1)**j * math.comb(p + 1, j), math.factorial(p))
        for i in range(p + 1):
            c[i] += w * math.comb(p, i) * a**(p - i)
    return c


def kitei():
    """KI[a][i]：区間 [j, j+1) の上で、係数 c_{j+a-2} に掛かる多項式の xi^i の係数（a = 0..5）"""
    o = []
    for a in range(6):
        x0 = 2 - a                               # t = j + xi - (j + a - 2)
        b = _bspline(5, x0)
        d2 = [u - 2 * v + w for u, v, w in zip(_bspline(3, x0 + 1), _bspline(3, x0), _bspline(3, x0 - 1))] + [Fr(0)] * 2
        o.append([u + v / 60 for u, v in zip(b, d2)])
    return o


KI = kitei()
KI_F = np.array([[float(v) for v in r] for r in KI])


def ten(c, xi, d=0):
    """区間ごと・xi ごとの z か z'（倍精度）"""
    c = np.asarray(c, complex)
    n = len(c)
    P = np.array([[0. if i < d else (i if d else 1.) * x**(i - d) for i in range(6)] for x in xi]) @ KI_F.T
    ix = (np.arange(n)[:, None] + np.arange(-2, 4)[None]) % n
    return c[ix] @ P.T


def gauss(n):
    """[0, 1] の n 点の則（KETA 桁）"""
    o = []
    for x in np.polynomial.legendre.leggauss(n)[0]:
        x = mp.mpf(float(x))
        for _ in range(6):
            a, b = mp.mpf(1), x
            for k in range(1, n):
                a, b = b, ((2 * k + 1) * x * b - k * a) / (k + 1)
            q = n * (a - x * b) / (1 - x * x)
            x -= b / q
        a, b = mp.mpf(1), x
        for k in range(1, n):
            a, b = b, ((2 * k + 1) * x * b - k * a) / (k + 1)
        q = n * (a - x * b) / (1 - x * x)
        o.append(((1 + x) / 2, 1 / ((1 - x * x) * q * q)))
    return o


def nagasa(c):
    """（離散の長さ L_h：節点の半区間ごとに 25 点の則、面積 A）。KETA 桁。係数は倍精度の数をちょうどと見る"""
    n = len(c)
    X, Y = [mp.mpf(float(v.real)) for v in c], [mp.mpf(float(v.imag)) for v in c]
    K = [[mp.mpf(v.numerator) / v.denominator for v in r] for r in KI]
    T = []
    for h in (0, 1):
        for g, w in gauss(25):
            x = (h + g) / 2
            T.append((w / 2, [mp.fsum(K[a][i] * x**i for i in range(6)) for a in range(6)], [mp.fsum(i * K[a][i] * x**(i - 1) for i in range(1, 6)) for a in range(6)]))
    L, A = [], []
    for j in range(n):
        ix = [(j + a - 2) % n for a in range(6)]
        for w, S, D in T:
            x, y = mp.fdot(S, [X[i] for i in ix]), mp.fdot(S, [Y[i] for i in ix])
            u, v = mp.fdot(D, [X[i] for i in ix]), mp.fdot(D, [Y[i] for i in ix])
            L.append(w * mp.sqrt(u * u + v * v))
            A.append(w * (x * v - y * u) / 2)
    return mp.fsum(L), mp.fsum(A)


def BN(c, gamma):
    """B_N = sqrt(2 gamma (L_h(0) - 2 sqrt(pi A)))。引き算は KETA 桁"""
    with mp.workdps(KETA):
        L, A = nagasa(c)
        d = L - 2 * mp.sqrt(mp.pi * A)
        if not d > 0:
            raise ValueError("L(0) - 2 sqrt(pi A) が正でない")
        return mp.sqrt(2 * mp.mpf(repr(float(gamma))) * d), L, A


_G = np.polynomial.legendre.leggauss(8)


def juushin(c):
    """曲線の囲む面の重心（倍精度。8 点の則で、15 次まで厳密）"""
    xi, w = (_G[0] + 1) / 2, _G[1] / 2
    z, p = ten(c, xi), ten(c, xi, 1)
    s = lambda f: float((f * w[None]).sum())
    A = s((np.conj(z) * p).imag) / 2
    return complex(s(z.real**2 * p.imag) / 2 / A, -s(z.imag**2 * p.real) / 2 / A)


def _hangen():
    """半区間ごと 25 点の則（倍精度）：重み、値の行列、1 階の行列（点 x 6）"""
    g, w = np.polynomial.legendre.leggauss(25)
    xi = np.concatenate([(g + 1) / 4, (g + 1) / 4 + .5])
    f = lambda d: np.array([[0. if i < d else (i if d else 1.) * x**(i - d) for i in range(6)] for x in xi]) @ KI_F.T
    return np.tile(w / 4, 2), f(0), f(1)


HW, HP, HD = _hangen()


def menseki(c):
    c = c - c.mean()                             # 面積は平行移動で替わらない。桁落ちを減らすだけ
    ix = (np.arange(len(c))[:, None] + np.arange(-2, 4)[None]) % len(c)
    return float(((np.conj(c[ix] @ HP.T) * (c[ix] @ HD.T)).imag * HW[None]).sum()) / 2


def katachi(c, R):
    """面積の重心から測った半径と sqrt(A/pi) の差の最大 / R"""
    return float(np.abs(np.abs(ten(c, np.arange(64) / 64) - juushin(c)) - math.sqrt(menseki(c) / math.pi)).max()) / R


def atsuryoku(c0, cm, c1):
    """p/gamma = (d.g)/(n.d)"""
    n = len(c0)
    ix = (np.arange(n)[:, None] + np.arange(-2, 4)[None]) % n
    d0, d1, dm, de = (c[ix] @ HD.T for c in (c0, c1, cm, (c0 + c1) / 2))
    def tsumu(f, B):                             # 積分 f phi_k（か phi_k'）を k ごとに
        o = np.zeros(n, complex)
        np.add.at(o, ix, (f * HW[None]) @ B)
        return o
    g = tsumu((d0 + d1) / (np.abs(d0) + np.abs(d1)), HD)
    nn, nm = tsumu(-1j * de, HP), tsumu(-1j * dm, HP)      # N = (y', -x')
    M = np.zeros((n, n))
    for j in range(n):
        M[np.ix_(ix[j], ix[j])] += HP.T @ (HP * (HW * np.abs(dm[j]))[:, None])
    d = np.linalg.solve(M, np.c_[nm.real, nm.imag])
    e = lambda v: float(d[:, 0] @ v.real + d[:, 1] @ v.imag)
    return e(g) / e(nn)


# ---- 走り 1 本を読む
class Kakeru(Exception):
    """欠け・有限でない数・食い違い。その走りは complete = false"""


def kazu(v, na):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise Kakeru(f"欄が欠けた：{na}")
    if not math.isfinite(v):
        raise Kakeru(f"有限でない数：{na}")
    return v


def toru(q, *michi):
    na = ".".join(map(str, michi))
    for k in michi:
        if not isinstance(q, dict) or k not in q:
            raise Kakeru(f"欄が欠けた：{na}")
        q = q[k]
    return kazu(q, na)


def gyou(f):
    if not os.path.isfile(f):
        raise Kakeru(f"ファイルが無い：{os.path.basename(f)}")
    o = []
    for i, l in enumerate(open(f, encoding="utf-8").read().splitlines()):
        try:
            q = json.loads(l)
        except ValueError:
            raise Kakeru(f"{os.path.basename(f)} の {i + 1} 行目が読めない")
        if not isinstance(q, dict):
            raise Kakeru(f"{os.path.basename(f)} の {i + 1} 行目の形が違う")
        o.append(q)
    return o


def npz(f, *na):
    if not os.path.isfile(f):
        raise Kakeru(f"ファイルが無い：{os.path.basename(f)}")
    try:
        with np.load(f, allow_pickle=False) as q:
            o = [np.array(q[k]) for k in na]
    except Exception as e:
        raise Kakeru(f"{os.path.basename(f)} が読めない（{type(e).__name__}）")
    if not all(np.isfinite(v).all() for v in o):
        raise Kakeru(f"有限でない数：{os.path.basename(f)}")
    return o


def hoka(r):
    """有限でない数の在る欄の名（読みに使わない欄も含む。記録だけ）"""
    f = lambda v: any(map(f, v.values())) if isinstance(v, dict) else any(map(f, v)) if isinstance(v, list) else isinstance(v, float) and not math.isfinite(v)
    return sorted({k for a in r for k, v in a.items() if f(v)})


def kitei_no_kazu(kz, name):
    """固定の数から、この走りの物性。{head の欄: 値}"""
    g = kz["S" if name[0] == "S" else "M"]
    drop = name.split("_")[1]
    ro, ga = (g[drop][k]["v"] for k in ("rho_omoi", "gamma"))
    mo, mk = (g[drop + "100"][k]["v"] for k in ("mu_omoi", "mu_karui")) if name[:2] == "MC" else (g[drop]["mu"]["v"],) * 2      # 重い相・軽い相の粘性
    rk = ro / kz["kyotsu"]["mitsudohi"]["v"]
    n = int(name.split("_")[2])
    M = round(g["T"]["v"] * n * n / kz["kyotsu"]["tau_h2"]["v"])
    return dict(rL=rk if drop == "l" else ro, rH=ro if drop == "l" else rk, muL=mk if drop == "l" else mo, muH=mo if drop == "l" else mk, SGM=ga, R=g["R"]["v"], N=n, T=g["T"]["v"], M=M, tau=g["T"]["v"] / M)


class Hashiri:
    def __init__(s, dan1, name, hyou, kz, ks):
        s.name, s.d, s.kata = name, os.path.join(dan1, name), name.split("_")[0].replace("MC", "MA")      # c も a・b と同じ線・語の表
        s.hyou_ok, s.complete, s.wake, s.chui, s.sai = False, False, [], [], {}
        s.lines = {k: dict(**{"pass": None}, worst=None) for k in SEN}
        s.F = s.ident = s.pA = s.pR = None
        s.row = s.word = None
        s.died = None
        try:
            s.yomu(hyou, kz, ks)
            s.complete = True
        except Kakeru as e:
            s.wake.append(str(e))

    def yomu(s, hyou, kz, ks):
        L = gyou(s.d + "/log")
        hd = [q["head"] for q in L if "head" in q]
        if len(hd) != 1 or not isinstance(hd[0], dict) or "head" not in L[0]:
            raise Kakeru("log の頭（head）が 1 つでない")
        h = s.h = hd[0]
        s.hyou_ok = h.get("hyou") == hyou == kz["hyou"]["M4"]["v"] == HYOU_SHA
        ten_ok = type(h.get("ten")) is int and h["ten"] == TEN_SU
        if not (s.hyou_ok and ten_ok):           # この組の走りではない。died を見る前に INVALID
            raise Kakeru("INVALID（この組の走りではない。died が在っても INVALID が先。P 統括へ）：" + "、".join(([] if s.hyou_ok else ["hyou が、固定の表の SHA-256 と違う"]) + ([] if ten_ok else [f"頭の ten が {TEN_SU} でない"])))
        for q in L:
            if "died" in q:
                s.died = f"歩 {q['died']} で止まった（{q.get('why', '')}）"
        if s.died:
            raise Kakeru(s.died)
        if h.get("name") != s.name or h.get("kn") is not True:
            raise Kakeru("head の name か kn が違う")
        if not isinstance(h.get("sha256"), dict) or h["sha256"].get("kotei980.json") != ks:
            raise Kakeru("head の sha256 の kotei980.json が、渡された数の紙と違う")
        for k, v in kitei_no_kazu(kz, s.name).items():      # 歩の数 M、T、tau = T/M も
            if not math.isclose(toru(h, k), v, rel_tol=1e-12):
                raise Kakeru(f"head の {k} が、固定の数と違う")
        M, s.tau, s.N = h["M"], h["tau"], h["N"]
        if not isinstance(M, int):
            raise Kakeru("head の M の形が違う")
        s.M = M
        r = s.r = [q["rec"] for q in L if "rec" in q]
        if [a.get("k") for a in r] != list(range(M + 1)):
            raise Kakeru("歩が欠けたか、重なった")
        end = [q for q in L if "done" in q]
        if len(end) != 1 or L[-1] is not end[0] or end[0]["done"] is not True:
            raise Kakeru("終わりの行（done）が無い")
        nx = end[0].get("E_next")
        if not isinstance(nx, list) or not nx:
            raise Kakeru("欄が欠けた：E_next")
        s.Eend = kazu(nx[0], "E_next")
        for a in r:
            for k in ("area", "u_rho", "umax_L", "umax_H"):
                toru(a, k)
        if not r[0]["area"] > 0:
            raise Kakeru("始めの面積が正でない")
        for a in r[1:]:
            for m in (("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("work",), ("stop", "theta"), ("stop", "map")):
                toru(a, *m)
            for k in ("work_s", "work_e", "dual_s", "dual_e", "drop", "dA", "mu", "L0", "L1", "sg", "n_pts", "n_curve"):
                toru(a, "kn", k)
            if a["kn"]["sg"] != h["SGM"]:
                raise Kakeru("kn.sg が head の SGM と違う")
        s.c, s.cm = [], []
        for k in range(M + 1):
            c, y, ce = npz(f"{s.d}/s_{k:03d}.npz", "c1", "y1", "cells")
            if c.ndim != 1 or len(c) < 6 or ce.shape != (2,):
                raise Kakeru(f"s_{k:03d}.npz の形が違う")
            s.c.append((c.astype(complex), ce.astype(float)))
            if k and "cells" in r[k] and [int(v) for v in ce] != r[k]["cells"]:
                raise Kakeru(f"歩 {k} の cells が、log と状態で違う")
            if k:
                cm, _ = npz(f"{s.d}/st_{k:03d}.npz", "cm", "ym")
                if cm.shape != c.shape or c.shape != s.c[0][0].shape:
                    raise Kakeru(f"歩 {k} の曲線の点の数が違う")
                s.cm.append(cm.astype(complex))
        s.A = [menseki(c) for c, _ in s.c]
        for k, (a, b) in enumerate(zip(r, s.A)):
            if not abs(a["area"] - b) <= 1e-9 * abs(b):
                raise Kakeru(f"歩 {k} の記録の area が、状態の曲線の囲む面積と、割合 1e-9 より違う")
        if any(ce.any() for _, ce in s.c):
            s.chui.append("箱の真ん中へ戻した（cells が 0 でない）。替わった歩：" + "・".join(str(k) for k in range(1, M + 1) if (s.c[k][1] != s.c[k - 1][1]).any()))
        g = [q.get("k") for q in gyou(s.d + "/gate.jsonl")]
        if not {1, *range(10, M + 1, 10)} <= set(g):
            raise Kakeru("門（gate.jsonl）の歩が欠けた")
        if not os.path.isfile(s.d + "/deguchi.json"):
            raise Kakeru("ファイルが無い：deguchi.json")
        try:
            q = json.load(open(s.d + "/deguchi.json", encoding="utf-8"))
        except ValueError:
            raise Kakeru("deguchi.json が読めない")
        for k, f in (("log_sha256", "log"), ("gate_sha256", "gate.jsonl")):
            if k not in q:
                s.chui.append(f"deguchi.json に {k} が無く、照らせない")
            elif q[k] != hashlib.sha256(open(f"{s.d}/{f}", "rb").read()).hexdigest():
                raise Kakeru(f"{f} の SHA-256 が、出口の記録と違う")
        if h.get("start_sha256") not in (None, hashlib.sha256(s.c[0][0].tobytes()).hexdigest()):
            s.chui.append("始めの曲線が、head の start_sha256 と違う")
        if s.name[0] == "S":
            q = gyou(s.d + "/bn.json")
            try:
                s.bn = mp.mpf(q[0]["B_N"])
            except Exception:
                raise Kakeru("欄が欠けた：bn.json の B_N")
            if not mp.isfinite(s.bn):
                raise Kakeru("有限でない数：bn.json の B_N")
            try:
                s.B, Lh, A = BN(s.c[0][0], h["SGM"])
            except ValueError as e:
                raise Kakeru(str(e))
            hi = float(abs(s.bn / s.B - 1))
            s.sai.update(B_N=mp.nstr(s.B, 17), B_N_bnjson=mp.nstr(s.bn, 17), B_N_hi_sa=hi, L0_sa=float(Lh - mp.mpf(r[1]["kn"]["L0"])), area0_sa=float(A - mp.mpf(r[0]["area"])))
            if not hi <= 1e-12:
                if s.kata == "S2":
                    raise Kakeru("B_N が、bn.json と、この台本の 45 桁の数えで合わない")
                s.chui.append("B_N が bn.json と合わない（この走りの線には使わない）")
        s.sai["yuugen_de_nai_ran"] = hoka(r)

    # ---- 量
    def hozon(s):
        """歩ごとの d・s・r・K・手の式と、V_k"""
        r, g, M = s.r, s.h["SGM"], s.M
        b = [a["E_step"]["before"] for a in r[1:]] + [s.Eend]
        l = [a["kn"]["L0"] for a in r[1:]] + [r[M]["kn"]["L1"]]
        s.Ep = b
        Vk = b[0] + g * (l[0] - 2 * math.sqrt(math.pi * r[0]["area"]))
        s.d_, s.s_, s.r_, s.K_, s.sen1, s.V, s.sa = [], [], [], [], [], [], []
        for n in range(M):
            a = r[n + 1]
            k, P, Ph, Em = a["kn"], a["work"], a["E_step"]["visc"], a["E_step"]["after"]
            W = -g * (l[n + 1] - l[n])
            d = math.fsum((Em, -b[n], g * (k["L1"] - l[n]), -P, Ph))
            se = math.fsum((b[n + 1], -Em, g * (l[n + 1] - k["L1"])))
            kou = abs(b[n]) + abs(Em) + g * (abs(k["L0"]) + abs(k["L1"])) + abs(P) + abs(Ph)
            maru = kou * (k["n_pts"] + 2 * k["n_curve"]) * 2.**-53
            men = k["sg"] * k["mu"] * k["dA"]
            K = maru + 2 * abs(k["work_s"]) + abs(k["work_e"]) + abs(men)
            Vk += max(P, 0.)
            s.d_.append(d); s.s_.append(se); s.r_.append(math.fsum((b[n + 1], -b[n], -P, -W, Ph))); s.K_.append(K); s.V.append(Vk)
            s.sen1.append(math.fsum((b[n + 1], -b[n], -P, -W, -K)))
            s.sa.append(abs(d - math.fsum((-2 * k["work_s"], -k["work_e"], -k["drop"], men))))
        s.ident = max(s.sa)

    def yuka(s, s0):
        """床 F"""
        h = s.h
        ro, mu = max(h["rL"], h["rH"]), min(h["muL"], h["muH"])
        made = lambda q, k: k * q.tau <= .25 * (1 + 1e-12)
        e = []
        for a in s.r[1:]:
            if s.kata == "S2" and not made(s, a["k"]):
                continue
            k = a["kn"]
            e.append(2 * k["dual_s"] + k["dual_e"] + math.sqrt(ro * max(a["E_step"]["visc"], 0.) / (s.tau * mu)) * (a["stop"]["theta"] + a["stop"]["map"]))
        s.sai["F_zan"] = math.fsum(e)
        s.F = s.sai["F_zan"]
        if s.kata == "S2":
            if s0 is None or not s0.complete:
                s.F = None
                s.chui.append("同じ滴の S0 が読めないので、床 F は出ない")
                return
            s.sai["F_S0"] = 10 * max(a["u_rho"] for a in s0.r if made(s0, a["k"]))
            s.F += s.sai["F_S0"]

    # ---- 線
    def oku(s, sen, wake):
        """wake：{分の名: (左辺, 右辺)}"""
        s.lines[sen] = {"pass": all(h <= m for h, m in wake.values()), "worst": max(h - m for h, m in wake.values())}
        s.sai.setdefault("sen", {})[sen] = {na: dict(hidari=h, migi=m) for na, (h, m) in wake.items()}

    def ateru(s, s0):
        s.hozon()
        r, h = s.r, s.h
        kei = lambda x: [math.fsum(x[:i + 1]) for i in range(len(x))]
        if s.kata == "MA":
            R, S = kei(s.r_), kei([max(v, 0.) for v in s.s_])
            for sen, x in (("1", s.sen1), ("1a", [d - k for d, k in zip(s.d_, s.K_)]), ("2", [a - v / 1000 for a, v in zip(R, s.V)]),
                           ("3", [-v / 100 - a for a, v in zip(R, s.V)]), ("4", [a - v / 1000 for a, v in zip(S, s.V)])):
                w = max(x)
                s.lines[sen] = {"pass": w <= 0, "worst": w}
                s.sai.setdefault("sen", {})[sen] = dict(aru_ho=x.index(w) + 1)
            s.sai.update(V=s.V[-1], sumK=math.fsum(s.K_), sumPhi=math.fsum(a["E_step"]["visc"] for a in r[1:]), E_haba=max(s.Ep) - min(s.Ep), tsugime_hi=S[-1] / s.V[-1])
            return
        s.yuka(s0)
        u, um = max(a["u_rho"] for a in r), max(max(a["umax_L"], a["umax_H"]) for a in r)
        s.umax = u
        s.sai.update(u_rho_max=u, hayasa_max=um)
        if s.kata in ("S0", "S1"):
            s.oku("5", {"u_rho": (u, 1e-11), "速さ": (um, 1e-9)})
        else:
            s.sai["U_sigma"] = math.sqrt(h["SGM"] / (max(h["rL"], h["rH"]) * h["R"]))
            s.oku("7", {"u_rho": (u, float(mp.mpf("1.02") * s.B)), "速さ": (um, s.sai["U_sigma"] / 1000)})
        R, C = h["R"], [c for c, _ in s.c]
        A, p = s.A, []
        for k in range(1, s.M + 1):              # 歩の始めに home でずらした時は、前の曲線も同じ数だけずらす
            p.append(atsuryoku(C[k - 1] - complex(*(s.c[k][1] - s.c[k - 1][1])) / s.N, s.cm[k - 1], C[k]))
        s.pA = max(abs(q * math.sqrt(a / math.pi) - 1) for q, a in zip(p, A))
        s.pR = max(abs(q * R - 1) for q in p)
        s.oku("8", {"面積": (max(abs(a / A[0] - 1) for a in A[1:]), 1e-12), "形": (max(katachi(c, R) for c in C), 1e-5), "圧力 R_A": (s.pA, 1e-6), "圧力 名目の R": (s.pR, 1e-6)})
        if (s.pA <= 1e-6) != (s.pR <= 1e-6):
            s.chui.append(f"圧力の跳びの 2 つの式が割れた：R_A {s.pA:.3e}、名目の R {s.pR:.3e}")
        s.sai.update(area_log_sa=max(abs(a["area"] / b - 1) for a, b in zip(r, A)), mu_sa=max(abs(a["kn"]["mu"] - q) for a, q in zip(r[1:], p)))
        if all("e_G" in a and isinstance(a["e_G"], (int, float)) for a in r):
            s.sai["e_G_max"] = max(a["e_G"] for a in r)      # 始めの曲線からの外れ。円からではないので、線には使わない

    # ---- 語の表を上から順に。段 1 では、下の組を待たずに決まる行だけ（補いの 2 節）。当たらなければ row・word は null
    def go(s):
        if not s.complete:
            return
        t = [v["pass"] for v in s.lines.values()]
        if s.kata == "MA":
            v = s.V[-1]
            if s.sai["sumPhi"] < v / 10 or s.sai["E_haba"] < v / 10:
                s.row, s.word = 3, "判定不能"
            elif s.sai["sumK"] > v / 10000:
                s.row, s.word = 4, "判定不能"
            elif False in t:
                s.row, s.word = 5, "未達"
            return
        if s.kata == "S2" and s.umax <= 1e-11:
            s.row, s.word = 2, "判定不能"
        elif s.kata != "S2" and s.lines["5"]["pass"] is False and s.F > 1e-11:
            s.row, s.word = 3, "判定不能"
        elif False in t:
            s.row, s.word = 4, "未達"


def kami_no_go(kami, H):
    """紙 1 枚の語。FAIL が在れば未達、次に判定不能、どちらも無ければ「語はまだ出ない」。読めない走りが在れば、語は出さない"""
    chui = [f"{q.name}：{'・'.join(q.chui)}" for q in H if q.chui]
    dame = [q for q in H if not q.complete]
    narabi = "、".join((f"{q.name} 行 {q.row} {q.word}" if q.word else f"{q.name} 語はまだ出ない") + ("（線 " + "・".join(k for k, v in q.lines.items() if v["pass"] is False) + " の外）" if any(v["pass"] is False for v in q.lines.values()) else "") for q in H if q.complete)
    if dame:
        o = "語を出さない。読めない走り：" + "、".join(f"{q.name}（{'・'.join(q.wake)}）" for q in dame)
        if any(q.died for q in dame):
            o += "。途中で止まった走りは、語の表では行 " + ("1（INVALID → 判定不能）" if kami == "S" else "2（FAIL → 未達）")
        return dict(row=None, word=None, note="。".join([o] + ([narabi] if narabi else []) + chui))
    o = f"段 {3 if kami == 'MA48' else 2} の {len(H)} 本だけの読み" + ("（線 6 は格子の組が無く、読めない）" if kami == "S" else "")
    for w in ("未達", "判定不能"):
        a = [q for q in H if q.word == w]
        if a:
            return dict(row=min(q.row for q in a), word=w, note="。".join([o, narabi] + chui))
    return dict(row=None, word=None, note="。".join(["語はまだ出ない", o + "。当てた線は全部内"] + chui))


def main(dan1, kotei, hyou, out):
    require_open = mon()
    aku, sheets = [], {}
    for k, (kumi, _) in KAMI.items():            # 値の前に、門を全部聞く
        try:
            require_open(HYOU_HAN, kumi)
            aku.append(k)
        except SystemExit as e:
            sheets[k] = dict(row=None, word=None, note=f"開かない（許しが無い）：{e}")
    if not aku:
        raise SystemExit("どの紙も許しが無い：何も開かない")
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
    hs, ks, kz, runs, sai = sha(hyou), sha(kotei), json.load(open(kotei, encoding="utf-8")), {}, {}
    for k in aku:
        H = {}
        for n in KAMI[k][1]:                     # S0 が先。S2 の床に要る
            q = H[n] = Hashiri(dan1, n, hs, kz, ks)
            if q.complete:
                try:
                    q.ateru(H.get(f"S0_{n.split('_')[1]}_24_1"))
                except Kakeru as e:
                    q.complete, q.F, q.ident, q.pA, q.pR = False, None, None, None, None
                    q.lines = {x: {"pass": None, "worst": None} for x in SEN}
                    q.wake.append(str(e))
            q.go()
            runs[n] = dict(hyou_ok=q.hyou_ok, complete=q.complete, lines=q.lines, F=q.F, ident_dn_max=q.ident, p_RA_max=q.pA, p_nominalR_max=q.pR)
            sai[n] = dict(row=q.row, word=q.word, wake=q.wake, chui=q.chui, **q.sai)
        sheets[k] = kami_no_go(k, list(H.values()))
    o = dict(inputs=dict(hyou_sha256=hs, kotei_sha256=ks), runs=runs, sheets={k: sheets[k] for k in KAMI})
    for f, v in ((out, o), (out + ".shousai.json", sai)):
        with open(f + ".tmp", "w", encoding="utf-8") as w:
            json.dump(v, w, ensure_ascii=False, indent=1, allow_nan=f == out + ".shousai.json")
        os.replace(f + ".tmp", f)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("使い方：yomi_b_dan2_256.py <走りの置き場の親> <kotei980.json> <980_LINES_M4_256.md> <out.json>")
    main(*sys.argv[1:])
