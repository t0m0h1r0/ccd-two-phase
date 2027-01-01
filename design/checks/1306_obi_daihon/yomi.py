"""#1306 帯の読みの台本（design/checks/945_obi_sekkei.md の版 5。試しの形は katachi.md）。

流し方（cwd はどこでもよい。置き場は読むだけ。--out は新しいファイル）：
  ① genmitsu  厳密な界面の a_j と道具の行（道具 1・道具 2・対照 k）。走りの置き場を受け取らない。
  ② ichi      格子 60 の 1 状態の秒・メモリ・床の門だけ。帯の値は出さない。
  ③ kumi      組の読み（1 組）。
  matome      4 組の ③ の出力をまとめる（3.4 節）。走りは開かない。
走りの置き場を開くのは、②③で --hiraku が在る時だけ。②③は --expect-sha（固定した台本の SHA-256）が要る。

定め：e = y_m - Pi_m u(t_m)、k = Pi_m u - u、e+k = y_m - u、e-k = y_m + u - 2 Pi_m u。Pi_m は、曲線 cm から組み直した段の空間
（PAD 1、延長つき）への、密度の重みつき L2 の当てはめ（点は ta.py の始めの当てはめと同じ r3g.points(c, [(0,0)], 6, 24)）。
和の点は Space.pts（r2space の既定：切れないセル 8x8、切れたセル 16）。切れたセルは Space.cut。
帯 j は、切れたセルから縦・横・斜めに j 周り以内（周期）。
7 個組の並び：[相の全体, 帯1, 帯2, 帯3, 外1, 外2, 外3]。
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True                          # crest/step に __pycache__ を書かない
import argparse, hashlib, json, math, re, resource, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEP_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step"))

GRIDS = (36, 48, 60)
STEPS = {24: 24, 36: 54, 48: 96, 60: 150}
TEND, RAD, CENTER = 0.075, 0.26, (0.5473, 0.5119)
GROUPS = {"r1000": (1000.0, 0.0), "p03": (100.0, 0.3), "m03": (100.0, -0.3), "c0": (100.0, 0.0)}   # 組 -> (密度比, 置き方)
MAIN_GROUP = "r1000"
PHASES = ("L", "H")
PH_NAME = {"L": "軽い相", "H": "重い相"}
JS = (1, 2, 3)
TARGETS = ("e", "ep", "em")                             # e, e+k, e-k
W_NO, W_YES, W_UNREAD = "集まっていない", "集まっている", "読めない"
PREFIX = "当てはめを相手にした段の誤差の勾配は"
R_WIDTH, R_TARGET, R_MID, R_GRID, R_NAN = "帯の幅で替わる", "相手で替わる", "中間", "格子で替わる", "傾きが出せない"
R_DOM = "代わりが支配"


# ====================================================================================================
# 1. 状態を開かずに試せる関数：帯と和
# ====================================================================================================
def band_masks(cut, N):
    """切れたセルの組 -> j = 1, 2, 3 の帯（N x N の真偽の表）。周期で、縦・横・斜めに j 周り以内。"""
    base = np.zeros((N, N), bool)
    for i, k in cut:
        base[i % N, k % N] = True
    out = []
    for j in JS:
        m = np.zeros((N, N), bool)
        for p in range(-j, j + 1):
            for q in range(-j, j + 1):
                m |= np.roll(np.roll(base, p, axis=0), q, axis=1)
        out.append(m)
    return out


def point_cells(x, y, N):
    return np.floor(np.asarray(x)*N).astype(int) % N, np.floor(np.asarray(y)*N).astype(int) % N


def sums7(w, val, inband):
    """w・val を 7 個組に足す。inband = [帯1, 帯2, 帯3] の点ごとの真偽。外は帯の否定で別に足す（全体からの引き算にしない）。"""
    v = w*val
    return np.array([v.sum()] + [v[b].sum() for b in inband] + [v[~b].sum() for b in inband])


def grad2(g):
    """g = (ux, uy, vx, vy) -> 4 つの成分の 2 乗の和。"""
    return g[0]**2 + g[1]**2 + g[2]**2 + g[3]**2


def error_fields(gy, gp, gx):
    """gy = grad y_m、gp = grad Pi u、gx = 厳密な grad u（それぞれ 4 x n）-> |grad|^2 の欄。e+k と e-k は点で直に作る。"""
    return dict(e=grad2(gy - gp), k=grad2(gp - gx), ep=grad2(gy - gx), em=grad2(gy + gx - 2*gp))


def time_sum(series, tau):
    """段ごとの 7 個組（M x 7）-> sum tau * 値。"""
    return tau*np.asarray(series, float).sum(0)


def kappa(fv, area, j):
    """(rho, a, kappa)。出せない時は None。"""
    A, B, S, b = float(fv[0]), float(fv[j]), float(area[0]), float(area[j])
    if not all(map(math.isfinite, (A, B, S, b))) or A <= 0 or S <= 0:
        return None, None, None
    rho, a = B/A, b/S
    if a <= 0:
        return rho, a, None
    return rho, a, rho/a


def slope(a1, k1, a2, k2):
    """粗い格子 1 から細かい格子 2 への P = ln(k2/k1)/ln(a1/a2)。出せない時は None。"""
    if any(v is None for v in (a1, k1, a2, k2)):
        return None
    if not all(map(math.isfinite, (a1, k1, a2, k2))) or min(a1, k1, a2, k2) <= 0:
        return None
    if abs(a1 - a2) <= 1e-12*max(a1, a2):
        return None
    return math.log(k2/k1)/math.log(a1/a2)


def slopes3(per_grid):
    """per_grid = {格子: (a の 3 つ（j 1,2,3）, kappa の 3 つ)} -> (主 [P_j1, P_j2, P_j3], 確かめ j=2 の [P36_48, P48_60])。
    語に使う格子は 36・48・60 だけ（ほかを渡すと受け付けない）。欠けた格子の傾きは None。"""
    extra = set(per_grid) - set(GRIDS)
    if extra:
        raise ValueError(f"語に使わない格子を渡した：{sorted(extra)}")

    def P(n1, n2, i):
        if n1 not in per_grid or n2 not in per_grid:
            return None
        return slope(per_grid[n1][0][i], per_grid[n1][1][i], per_grid[n2][0][i], per_grid[n2][1][i])
    return [P(36, 60, i) for i in range(3)], [P(36, 48, 1), P(48, 60, 1)]


# ====================================================================================================
# 2. 語・門・まとめ
# ====================================================================================================
def _fin(v):
    return v is not None and math.isfinite(v)


def phase_word(main, conf):
    """main = {相手: [P_j1, P_j2, P_j3]}、conf = {相手: [P36_48, P48_60]}（相手は e・ep・em）-> (語, 訳の並び)。"""
    assert set(main) == set(TARGETS) and set(conf) == set(TARGETS)
    assert all(len(main[f]) == 3 and len(conf[f]) == 2 for f in TARGETS)
    m = [main[f][i] for f in TARGETS for i in range(3)]
    c = [v for f in TARGETS for v in conf[f]]
    if not all(map(_fin, m + c)):
        return W_UNREAD, [R_NAN]
    if all(v <= 0.25 for v in m) and all(v <= 0.5 for v in c):
        return W_NO, []
    if all(v >= 0.75 for v in m) and all(v >= 0.5 for v in c):
        return W_YES, []
    cls = {f: ["低" if v <= 0.25 else "高" if v >= 0.75 else "中" for v in main[f]] for f in TARGETS}
    why = []
    if any(len(set(cls[f])) > 1 for f in TARGETS):
        why.append(R_WIDTH)
    if any(len({cls[f][i] for f in TARGETS}) > 1 for i in range(3)):
        why.append(R_TARGET)
    flat = [x for f in TARGETS for x in cls[f]]
    if "中" in flat:
        why.append(R_MID)
    if set(flat) in ({"低"}, {"高"}):
        why.append(R_GRID)
    return W_UNREAD, why


def gate_states(numbers, M):
    """状態の番号がちょうど 1..M。"""
    return sorted(numbers) == list(range(1, M + 1))


def gate_times(ts, M, T=TEND):
    """t_m = (m - 1/2) tau。ts は m = 1..M の順。"""
    tau = T/M
    return len(ts) == M and all(abs(float(t) - (m - 0.5)*tau) <= 1e-12 for m, t in enumerate(ts, 1))


HEAD_KEYS = ("N", "Nc", "M", "r", "mmu", "center", "shift", "NTH", "CASE", "WT", "SGM", "R", "T", "tau", "sha256")


def gate_head(head, N, r, shift):
    """走りの頭の設定が 2 節の表と合うか -> 合わない鍵の名の並び（空なら合）。鍵が無い時は KeyError（語にせず止める）。"""
    for key in HEAD_KEYS:
        head[key]
    M = STEPS[N]
    want_c = [CENTER[0] + shift/N, CENTER[1] + shift/N]
    bad = []

    def near(a, b):
        return abs(float(a) - float(b)) <= 1e-12*max(1.0, abs(float(b)))
    for key, ok in (("N", head["N"] == N), ("M", head["M"] == M), ("r", near(head["r"], r)), ("mmu", near(head["mmu"], 1.0)),
                    ("shift", near(head["shift"], shift)),
                    ("center", len(head["center"]) == 2 and all(near(a, b) for a, b in zip(head["center"], want_c))),
                    ("NTH", head["NTH"] == 64*head["Nc"]), ("CASE", head["CASE"] == "tgs"), ("WT", head["WT"] == "mass"),
                    ("SGM", near(head["SGM"], 0.1)), ("R", near(head["R"], RAD)), ("T", near(head["T"], TEND)),
                    ("tau", near(head["tau"], TEND/M))):
        if not ok:
            bad.append(key)
    return bad


def gate_version(shas, ta_sha=None):
    """shas = {36: 頭の sha256 の辞書, 48: ..., 60: ...}。既定は 3 つが同じ。
    ta_sha を渡した組（n60_run の在る組）は、60 が ta.py の版：60 の ta.py の SHA がそれと同じで、
    36・48 と共通の名の SHA が一致し、36 と 48 は全部一致。"""
    if shas[36] != shas[48]:
        return False
    if ta_sha is None:
        return shas[60] == shas[36]
    common = set(shas[60]) & set(shas[36])
    return shas[60].get("ta.py") == ta_sha and bool(common) and all(shas[60][f] == shas[36][f] for f in common)


def gate_area_match(run_a, exact_a):
    """run_a・exact_a = {(格子, 相, j): a_j}。全部で相対 1 % 以内。"""
    if set(run_a) != set(exact_a) or not run_a:
        return False
    return all(_fin(run_a[k]) and _fin(exact_a[k]) and exact_a[k] > 0 and abs(run_a[k] - exact_a[k]) <= 0.01*exact_a[k] for k in run_a)


def gate_area_sum(area):
    """area = 面積の 7 個組。帯 + 外 = 相（相対 1e-12）。"""
    return area[0] > 0 and all(abs(area[j] + area[3 + j] - area[0]) <= 1e-12*area[0] for j in JS)


def gate_floor(fl, e):
    """fl・e = {相: 7 個組（sum tau）}。相ごとに帯 1,2,3 と外 1,2,3 の 6 つで fl <= 1e-4 e。
    領域が空で両方 0 なら合（0 <= 0）。-> {相: [6 つの真偽]}"""
    return {ph: [bool(math.isfinite(fl[ph][i]) and math.isfinite(e[ph][i]) and fl[ph][i] <= 1e-4*e[ph][i]) for i in range(1, 7)] for ph in fl}


def gate_dominance(k_tot, e_tot):
    """1 つの相。k_tot・e_tot = {格子: 相の全体の sum tau |grad|^2}。36・48・60 の全部で k <= .1 e。"""
    return all(n in k_tot and n in e_tot and _fin(k_tot[n]) and _fin(e_tot[n]) and k_tot[n] <= 0.1*e_tot[n] for n in GRIDS)


def gate_tool1(kappas, slopes):
    """一様の場：kappa = 1、P = 0（絶対 1e-10）。"""
    return all(_fin(v) and abs(v - 1) <= 1e-10 for v in kappas) and all(_fin(v) and abs(v) <= 1e-10 for v in slopes)


def gate_tool2(main3, conf2):
    """1 つの相。主 3 つ >= 3/4、j = 2 の確かめ 2 つ >= 1/2。"""
    return len(main3) == 3 and len(conf2) == 2 and all(_fin(v) and v >= 0.75 for v in main3) and all(_fin(v) and v >= 0.5 for v in conf2)


def gate_control_k(main3):
    """1 つの相。主 3 つ <= 1/4。確かめは見ない。"""
    return len(main3) == 3 and all(_fin(v) and v <= 0.25 for v in main3)


def judge(group_gates, dom_pass, words):
    """group_gates = {門の名: 合否}（組ごと）、dom_pass = {相: 合否}（相ごと）、words = {相: (語, 訳)} -> {相: (語, 訳)}。"""
    failed = [name for name, ok in group_gates.items() if not ok]
    if failed:
        return {ph: (W_UNREAD, [f"門：{n}" for n in failed]) for ph in PHASES}
    return {ph: (tuple(words[ph]) if dom_pass[ph] else (W_UNREAD, [R_DOM])) for ph in PHASES}


def group_sentence(final):
    """final = {相: (語, 訳)} -> 1 組の語（3.4 節）。"""
    yes = [ph for ph in PHASES if final[ph][0] == W_YES]
    if all(final[ph][0] == W_NO for ph in PHASES):
        body = W_NO
    elif yes:
        body = "と".join(PH_NAME[ph] for ph in yes) + "で" + W_YES
        for ph in PHASES:
            if final[ph][0] == W_UNREAD and final[ph][1] == [R_DOM]:
                body += f"。{PH_NAME[ph]}は{W_UNREAD}（{R_DOM}）"
    else:
        parts = []
        for ph in PHASES:
            w, why = final[ph]
            parts.append(f"{PH_NAME[ph]}：{w}" + (f"（{'・'.join(why)}）" if why else ""))
        body = W_UNREAD + "。" + "、".join(parts)
    return PREFIX + "、" + body


def four_groups(finals):
    """finals = {組の名: {相: (語, 訳)}}（4 組ちょうど）-> まとめの文の並び。"""
    if set(finals) != set(GROUPS):
        raise ValueError(f"4 組がそろわない：{sorted(finals)}")
    same = all(len({finals[g][ph][0] for g in GROUPS}) == 1 for ph in PHASES)
    if same:
        first = group_sentence(finals[MAIN_GROUP])
        return ["今の格子の、この問題の 4 組で：" + first, f"主の組（{MAIN_GROUP}）：{first}"]
    return ["組で替わる"] + [f"{g}{'（主の組）' if g == MAIN_GROUP else ''}：{group_sentence(finals[g])}" for g in GROUPS]


# ====================================================================================================
# 3. 記録だけの欄（語に渡さない）
# ====================================================================================================
def changed_flags(cuts):
    """段ごとの切れたセルの組 -> 前の段から替わったか。始めの段は None（割合の分母は M - 1）。"""
    return [None] + [set(cuts[m]) != set(cuts[m - 1]) for m in range(1, len(cuts))]


def q_record(series, N, changed):
    """series = M x 7 の |grad|^2 の段ごとの和（tau を掛けない）。帯ごとの Q_h、最大の歩、集中の度合い、上位 5 歩。"""
    s = np.asarray(series, float)
    M = len(s)
    h = 1.0/N
    out = {}
    for j in JS:
        v = s[:, j]
        tot = float(v.sum())
        order = np.argsort(-v, kind="stable")[:5]
        out[f"j{j}"] = dict(
            Q=float(math.sqrt(max(v.max(), 0.0))/h**3.5), step_of_max=int(order[0]) + 1,
            concentration=(float(v.max())/tot if tot > 0 else None),
            top5=[dict(step=int(m) + 1, norm=float(math.sqrt(max(v[m], 0.0))), cut_changed=changed[m]) for m in order])
    flags = [f for f in changed if f is not None]
    out["changed_fraction"] = (sum(flags)/(M - 1) if M > 1 else None)
    return out


def partial_kappas(series, area_series, tau):
    """時間の 3 分けの和の kappa と、始めの 3 段だけの kappa（j = 1,2,3）。"""
    s, a = np.asarray(series, float), np.asarray(area_series, float)
    parts = {f"third{i + 1}": idx for i, idx in enumerate(np.array_split(np.arange(len(s)), 3))}
    parts["first3"] = np.arange(min(3, len(s)))
    return {name: [kappa(time_sum(s[idx], tau), time_sum(a[idx], tau), j)[2] for j in JS] for name, idx in parts.items()}


def grid_table(agg, field, ph):
    """agg = {格子: {"area": {相: 7}, 欄: {相: 7}}} -> {格子: (a の 3 つ, kappa の 3 つ)}（36・48・60 のうち在る物）。"""
    out = {}
    for n in GRIDS:
        if n in agg:
            r = [kappa(agg[n][field][ph], agg[n]["area"][ph], j) for j in JS]
            out[n] = ([v[1] for v in r], [v[2] for v in r])
    return out


def value_records(agg, fields):
    """rho・rho/h・a・kappa・B・A と、B_j の h の傾き（記録だけ）。"""
    out = {}
    for f in fields:
        out[f] = {}
        for ph in PHASES:
            d = {}
            for n in sorted(agg):
                d[str(n)] = {}
                for j in JS:
                    rho, a, kp = kappa(agg[n][f][ph], agg[n]["area"][ph], j)
                    d[str(n)][f"j{j}"] = dict(B=float(agg[n][f][ph][j]), A=float(agg[n][f][ph][0]), rho=rho,
                                              rho_over_h=(None if rho is None else rho*n), a=a, kappa=kp)
            for j in JS:
                for n1, n2 in ((36, 60), (36, 48), (48, 60)):
                    if n1 in agg and n2 in agg:
                        b1, b2 = float(agg[n1][f][ph][j]), float(agg[n2][f][ph][j])
                        d[f"B_slope_j{j}_{n1}_{n2}"] = math.log(b2/b1)/math.log(n1/n2) if b1 > 0 and b2 > 0 else None
            out[f][ph] = d
    return out


# ====================================================================================================
# 4. 守り（置き場・版・出力）
# ====================================================================================================
def script_sha():
    with open(os.path.abspath(__file__), "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def check_sha(expect, required):
    sha = script_sha()
    if required and not expect:
        raise SystemExit("止まる：--expect-sha（固定した台本の SHA-256）が要る")
    if expect and expect != sha:
        raise SystemExit(f"止まる：台本の SHA-256 が固定した値と違う（今の台本 {sha}）")
    return sha


def need_flag(allow):
    if not allow:
        raise SystemExit("止まる：走りの置き場を開くには、読みの許しの旗 --hiraku が要る。開いていない")


def check_out(out, inputs):
    """出力は新しいファイルで、入力の置き場の外。"""
    o = os.path.realpath(out)
    if os.path.exists(o):
        raise SystemExit("止まる：--out は新しいファイルにする")
    for d in inputs:
        r = os.path.realpath(d)
        if os.path.commonpath([o, r]) == r:
            raise SystemExit("止まる：--out が走りの置き場の中に在る")
    return o


def write_new(path, obj):
    with open(path, "x", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, default=_json_default)


def _json_default(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    raise TypeError(type(v))


class Deadline:
    def __init__(s, max_sec):
        s.t0, s.max = time.time(), max_sec

    def check(s):
        if s.max and time.time() - s.t0 > s.max:
            raise SystemExit("止まる：--max-sec を超えた（止める線。この組に語を付けない）")


# ====================================================================================================
# 5. 空間・当てはめ・求積の点（crest/step を読む）
# ====================================================================================================
_MOD = None


def load_step(step_dir=STEP_DIR):
    global _MOD
    if _MOD is not None:
        return _MOD
    for v in ("R2ETA", "R2DROPN", "NG", "NGCT", "PAD", "RHO", "RV", "MUL", "MU", "SG", "SGM", "CASE", "WT", "XCROSS", "FCURVE", "SWAP",
              "QF", "Q0", "NONORMAL", "UDIR", "OFF", "M", "N", "NC", "TH", "FQ", "FV", "LS", "NGQ", "NTH", "NST", "TAG"):
        os.environ.pop(v, None)                          # 呼ぶ側の環境で作りが替わらないように、既定に戻す
    sys.path.insert(0, step_dir)
    import fastA                                          # 走りと同じ速い作り（式は同じ）
    import r3o2 as D, r3g as G, r2space as R, t4, curve
    R.Space.PAD = 1

    class NS:
        pass
    _MOD = NS()
    _MOD.D, _MOD.G, _MOD.R, _MOD.t4, _MOD.curve, _MOD.dir = D, G, R, t4, curve, step_dir
    return _MOD


def module_shas(mod):
    """読み込んだ crest/step のファイルの SHA-256（記録）。"""
    out = {}
    root = os.path.realpath(mod.dir) + os.sep
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and os.path.realpath(f).startswith(root):
            with open(f, "rb") as fh:
                out[os.path.realpath(f)[len(root):]] = hashlib.sha256(fh.read()).hexdigest()
    return dict(sorted(out.items()))


def build_space(mod, c, N):
    R = mod.R
    S = R.Space(c, N, {"L": 1.0, "H": 1.0}, ngc=16)      # 粘性は空間と当てはめに入らない
    E, _ = R.build_ext(S, 1)
    Z, _ = R.kernel_ext(S, E)
    return S, Z


def fit_points(mod, c, N, r):
    """当てはめの点と重み（ta.py の始めの当てはめと同じ）。r3g の格子と密度はここで置き直す。"""
    G = mod.G
    G.N, G.H = N, 1.0/N
    G.rho = {"L": 1.0, "H": float(r)}
    q = G.Pts.__new__(G.Pts)
    q.p = G.points(c, [(0, 0)], 6, 24)
    q.w = {ph: np.tile(q.p[ph][2], 2) for ph in q.p}
    q.bad = 0.0
    return q


def project(mod, S, Z, q, targets):
    """targets = [{相: 点の値（u の並びの後に v）}] -> 当てはめた係数の並び（同じ行列）。"""
    B = q.B(S, (0, 0))
    Gm = Z.T @ q.gram(B).toarray() @ Z
    out = []
    for tg in targets:
        tg = tg(B) if callable(tg) else tg
        y, _ = mod.D._solve(Gm, Z, lambda y: q.load(B, {ph: tg[ph] - B[ph] @ y for ph in B}), np.zeros(S.ndof), 5)
        out.append(y)
    return out, q.bad


def exact_target(mod, q, t):
    return {ph: np.concatenate(mod.D.u_tg(q.p[ph][0], q.p[ph][1], t)) for ph in q.p}


def grads_at(S, ph, x, y, coefs, chunk=20000):
    """係数の並び -> それぞれの (ux, uy, vx, vy)（4 x n）。"""
    out = [np.empty((4, len(x))) for _ in coefs]
    for a in range(0, len(x), chunk):
        sl = slice(a, a + chunk)
        _, _, ux, uy, vx, vy, cols = S.evalv(ph, x[sl], y[sl], grads=True)
        for o, c in zip(out, coefs):
            q = c[cols]
            for i, basis in enumerate((ux, uy, vx, vy)):
                o[i, sl] = (basis*q).sum(1)
    return out


def exact_grad(mod, x, y, t):
    D = mod.D
    e, K = D.A*D.amp(t), D.K
    a, b = e*K*np.cos(K*x)*np.cos(K*y), e*K*np.sin(K*x)*np.sin(K*y)
    return np.stack([a, -b, b, -a])


def in_bands(masks, x, y, N):
    i, k = point_cells(x, y, N)
    return [m[i, k] for m in masks]


# ====================================================================================================
# 6. ① 厳密な界面
# ====================================================================================================
def exact_curves(mod, N, M, Nc, shift, T=TEND, R=RAD, center=CENTER):
    """流れの式だけで出る界面：円を u で運び、Nc 個の係数の曲線に最小二乗で当てはめる。段の時刻 (m - 1/2) tau の係数を順に返す。"""
    ctr = complex(center[0] + shift/N, center[1] + shift/N)
    z = ctr + R*np.exp(2j*np.pi*np.arange(1024)/1024)
    sig = Nc*np.arange(1024)/1024
    A = np.stack([mod.t4.pphi(sig - k, Nc) for k in range(Nc)], 1)
    t_prev = 0.0
    for m in range(1, M + 1):
        t = (m - 0.5)*T/M
        z = mod.D.trace(z, t_prev, t)
        t_prev = t
        c, *_ = np.linalg.lstsq(A, z, rcond=None)
        yield m, t, c


def dist_to_curve(mod, c, x, y, per=256):
    from scipy.spatial import cKDTree
    z = mod.curve.evalz(c, np.arange(len(c)*per)/per)
    tree = cKDTree(np.c_[z.real % 1.0, z.imag % 1.0], boxsize=1.0)
    d, _ = tree.query(np.c_[x % 1.0, y % 1.0])
    return d


def exact_state(mod, c, N, r, t):
    """1 段：面積と、道具の 3 つの欄（one・exp・k）の 7 個組。"""
    S, Z = build_space(mod, c, N)
    q = fit_points(mod, c, N, r)
    (p,), bad = project(mod, S, Z, q, [exact_target(mod, q, t)])
    masks = band_masks(S.cut, N)
    out = {key: {} for key in ("area", "one", "exp", "k")}
    for ph in PHASES:
        x, y, w = S.pts[ph]
        inb = in_bands(masks, x, y, N)
        (gp,) = grads_at(S, ph, x, y, [p])
        one = np.ones_like(w)
        out["area"][ph] = sums7(w, one, inb)
        out["one"][ph] = sums7(w, one, inb)
        out["exp"][ph] = sums7(w, np.exp(-2*dist_to_curve(mod, c, x, y)*N), inb)
        out["k"][ph] = sums7(w, grad2(gp - exact_grad(mod, x, y, t)), inb)
    return out, bad


def exact_grid(mod, N, M, Nc, shift, r, deadline, T=TEND, R=RAD, center=CENTER):
    series = {key: {ph: [] for ph in PHASES} for key in ("area", "one", "exp", "k")}
    bad_w, area_ok = 0.0, True
    for m, t, c in exact_curves(mod, N, M, Nc, shift, T, R, center):
        st, bad = exact_state(mod, c, N, r, t)
        bad_w = max(bad_w, bad)
        for key in series:
            for ph in PHASES:
                series[key][ph].append(st[key][ph])
        area_ok &= all(gate_area_sum(st["area"][ph]) for ph in PHASES)
        print(f"genmitsu N={N} step {m}/{M} {time.time() - deadline.t0:.0f}s", flush=True)
        deadline.check()
    tau = T/M
    agg = {key: {ph: time_sum(series[key][ph], tau) for ph in PHASES} for key in series}
    return dict(N=N, M=M, Nc=Nc, agg=agg, bad_w=bad_w, area_sum_ok=bool(area_ok))


def exact_tool_gates(agg):
    """agg = {格子: {"area"・"one"・"exp"・"k": {相: 7}}} -> (門の合否, 傾きの記録)。格子 24 は見ない。"""
    rec = {}
    t1_k, t1_p, t2, ck = [], [], True, True
    for ph in PHASES:
        for f in ("one", "exp", "k"):
            tab = grid_table(agg, f, ph)
            main, conf = slopes3(tab)
            rec[f"{f}_{ph}"] = dict(main=main, conf_j2=conf)
            if f == "one":
                t1_k += [v for n in GRIDS for v in tab.get(n, ([], [None]*3))[1]]
                t1_p += main + conf
            elif f == "exp":
                t2 = gate_tool2(main, conf) and t2
            else:
                ck = gate_control_k(main) and ck
    return {"道具 1（一様）": gate_tool1(t1_k, t1_p), "道具 2（集まる）": t2, "対照 k": ck}, rec


def run_genmitsu(a):
    sha = check_sha(a.expect_sha, False)
    out = check_out(a.out, [])
    mod = load_step()
    r, shift = GROUPS[a.group]
    nc = {36: a.nc36, 48: a.nc48, 60: a.nc60}
    if a.nc24:
        nc[24] = a.nc24
    dl = Deadline(a.max_sec)
    grids = {n: exact_grid(mod, n, STEPS[n], nc[n], shift, r, dl) for n in sorted(nc)}
    agg = {n: g["agg"] for n, g in grids.items()}
    gates, rec = exact_tool_gates(agg)
    write_new(out, dict(head=dict(mode="genmitsu", script_sha256=sha, group=a.group, r=r, shift=shift, module_sha256=module_shas(mod)),
                        grids={str(n): g for n, g in grids.items()}, tool_gates=gates, tool_slopes=rec,
                        records=value_records(agg, ("one", "exp", "k")), secs=time.time() - dl.t0, peak_GB=peak_gb()))
    print("書いた：", out)


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20


# ====================================================================================================
# 7. 走りの置き場（読むだけ）
# ====================================================================================================
def read_head(d, allow):
    """<置き場>/log の 1 行目（頭）だけを読む。後ろの行（走りの記録）は読まない。"""
    need_flag(allow)
    with open(os.path.join(d, "log"), "r", encoding="utf-8") as fh:
        line = fh.readline()
    return json.loads(line)["head"]


def state_numbers(d, allow):
    need_flag(allow)
    return [int(m.group(1)) for m in (re.fullmatch(r"st_(\d+)\.npz", f) for f in os.listdir(d)) if m]


def state_path(d, m):
    return os.path.join(d, f"st_{m:03d}.npz")


def read_time(d, m, allow):
    need_flag(allow)
    with np.load(state_path(d, m)) as z:
        return float(z["t"])


def read_state(d, m, allow):
    need_flag(allow)
    with np.load(state_path(d, m)) as z:
        return np.array(z["cm"]), np.array(z["ym"]), float(z["t"])


def run_state(mod, c, ym, t, N, r, clock=None):
    """1 状態：面積と欄（e・k・ep・em・fl）の 7 個組、切れたセル。"""
    t0 = time.time()
    S, Z = build_space(mod, c, N)
    if len(ym) != S.ndof:
        raise SystemExit(f"止まる：y_m の長さ {len(ym)} が組み直した空間 {S.ndof} と違う")
    t1 = time.time()
    q = fit_points(mod, c, N, r)
    (p, py), bad = project(mod, S, Z, q, [exact_target(mod, q, t), lambda B: {ph: B[ph] @ ym for ph in B}])
    t2 = time.time()
    masks = band_masks(S.cut, N)
    out = {key: {} for key in ("area", "e", "k", "ep", "em", "fl")}
    for ph in PHASES:
        x, y, w = S.pts[ph]
        inb = in_bands(masks, x, y, N)
        gy, gp, gpy = grads_at(S, ph, x, y, [ym, p, py])
        fields = error_fields(gy, gp, exact_grad(mod, x, y, t))
        fields["fl"] = grad2(gpy - gy)
        out["area"][ph] = sums7(w, np.ones_like(w), inb)
        for key, val in fields.items():
            out[key][ph] = sums7(w, val, inb)
    if clock is not None:
        clock.update(space=t1 - t0, fit=t2 - t1, grad_and_sum=time.time() - t2)
    return out, sorted((int(i), int(k)) for i, k in S.cut), bad


def one_state(d, N, m, M, Nc, r, allow):
    """② の中身：返すのは秒・メモリ・床の門の合否だけ。帯の値は返さない。"""
    need_flag(allow)
    mod = load_step()
    c, ym, t = read_state(d, m, allow)
    if len(c) != Nc:
        raise SystemExit("止まる：曲線の係数の数が頭の Nc と違う")
    clock = {}
    t0 = time.time()
    st, _, bad = run_state(mod, c, ym, t, N, r, clock)
    total = time.time() - t0
    fl = gate_floor(st["fl"], st["e"])
    return dict(N=N, state=m, time_ok=bool(abs(t - (m - 0.5)*TEND/M) <= 1e-12), seconds=dict(total=total, **clock), peak_GB=peak_gb(),
                floor_pass=fl, floor_all=all(all(v) for v in fl.values()),
                area_sum_ok=all(gate_area_sum(st["area"][ph]) for ph in PHASES), points_without_node_weight=float(bad))


def run_ichi(a):
    sha = check_sha(a.expect_sha, True)
    need_flag(a.hiraku)
    out = check_out(a.out, [a.dir60])
    r, shift = GROUPS[a.group]
    head = read_head(a.dir60, a.hiraku)
    bad = gate_head(head, 60, r, shift)
    if bad:
        raise SystemExit(f"止まる：走りの頭の設定が表と合わない：{bad}")
    m = a.state or STEPS[60]//2
    res = one_state(a.dir60, 60, m, STEPS[60], head["Nc"], r, a.hiraku)
    obj = dict(head=dict(mode="ichi", script_sha256=sha, group=a.group, module_sha256=module_shas(load_step())), result=res)
    write_new(out, obj)
    print(json.dumps(res, ensure_ascii=False, default=_json_default))
    print("書いた：", out)


def run_grid(d, N, M, Nc, r, allow, deadline):
    mod = load_step()
    keys = ("area", "e", "k", "ep", "em", "fl")
    series = {key: {ph: [] for ph in PHASES} for key in keys}
    cuts, bad_w, area_ok = [], 0.0, True
    for m in range(1, M + 1):
        c, ym, t = read_state(d, m, allow)
        if len(c) != Nc:
            raise SystemExit("止まる：曲線の係数の数が頭の Nc と違う")
        st, cut, bad = run_state(mod, c, ym, t, N, r)
        cuts.append(cut)
        bad_w = max(bad_w, bad)
        area_ok &= all(gate_area_sum(st["area"][ph]) for ph in PHASES)
        for key in keys:
            for ph in PHASES:
                series[key][ph].append(st[key][ph])
        print(f"kumi N={N} step {m}/{M} {time.time() - deadline.t0:.0f}s", flush=True)
        deadline.check()
    return dict(N=N, M=M, Nc=Nc, series=series, cuts=cuts, bad_w=bad_w, area_sum_ok=bool(area_ok))


def aggregate(g, T=TEND):
    tau = T/g["M"]
    return {key: {ph: time_sum(g["series"][key][ph], tau) for ph in PHASES} for key in g["series"]}


def grid_records(g, T=TEND):
    """3.5 節の、段ごとの値から作る記録。"""
    tau = T/g["M"]
    changed = changed_flags(g["cuts"])
    return dict(
        Q_h={f: {ph: q_record(g["series"][f][ph], g["N"], changed) for ph in PHASES} for f in TARGETS},
        partial_kappa={f: {ph: partial_kappas(g["series"][f][ph], g["series"]["area"][ph], tau) for ph in PHASES} for f in TARGETS})


def judge_group(runs, exact_agg, tool_gates, head_gates):
    """runs = {36・48・60: run_grid の返し}（24 は入れない）、exact_agg = {格子: ① の agg}、head_gates = {名: 合否}。"""
    agg = {n: aggregate(g) for n, g in runs.items()}
    run_a, ex_a = {}, {}
    for n in GRIDS:
        for ph in PHASES:
            for j in JS:
                run_a[(n, ph, j)] = kappa(agg[n]["area"][ph], agg[n]["area"][ph], j)[1]
                ex_a[(n, ph, j)] = kappa(exact_agg[n]["area"][ph], exact_agg[n]["area"][ph], j)[1]
    floor = {n: gate_floor(agg[n]["fl"], agg[n]["e"]) for n in GRIDS}
    gates = dict(head_gates)
    gates["帯の面積"] = gate_area_match(run_a, ex_a)
    gates["面積"] = all(runs[n]["area_sum_ok"] for n in GRIDS)
    gates["床"] = all(all(v) for n in GRIDS for v in floor[n].values())
    gates.update(tool_gates)
    dom, words, slopes = {}, {}, {}
    for ph in PHASES:
        dom[ph] = gate_dominance({n: float(agg[n]["k"][ph][0]) for n in GRIDS}, {n: float(agg[n]["e"][ph][0]) for n in GRIDS})
        main, conf = {}, {}
        for f in TARGETS:
            main[f], conf[f] = slopes3(grid_table(agg, f, ph))
        words[ph] = phase_word(main, conf)
        slopes[ph] = dict(main=main, conf_j2=conf)
    final = judge(gates, dom, words)
    ratio = {str(n): {ph: [(float(agg[n]["k"][ph][i]/agg[n]["e"][ph][i]) if agg[n]["e"][ph][i] > 0 else None) for i in range(7)]
                      for ph in PHASES} for n in GRIDS}
    return dict(gates=gates, dominance=dom, floor=floor, words_before_gates=words, slopes=slopes, final=final,
                sentence=group_sentence(final), k_over_e=ratio)


def run_kumi(a):
    sha = check_sha(a.expect_sha, True)
    need_flag(a.hiraku)
    if (a.group == "c0") != bool(a.ta_sha):
        raise SystemExit("止まる：--ta-sha は、組 c0（n60_run の在る組）にだけ、必ず渡す")
    dirs ={36: a.dir36, 48: a.dir48, 60: a.dir60}
    if a.dir24:
        dirs[24] = a.dir24
    out = check_out(a.out, list(dirs.values()))
    r, shift = GROUPS[a.group]
    with open(a.genmitsu, encoding="utf-8") as fh:
        ex = json.load(fh)
    if ex["head"]["script_sha256"] != sha or ex["head"]["group"] != a.group:
        raise SystemExit("止まる：① の出力の台本の版か組が違う")
    exact_agg = {int(n): {key: {ph: np.array(v) for ph, v in d.items()} for key, d in g["agg"].items()} for n, g in ex["grids"].items()}
    # --- 状態を開く前に：頭・数・時刻 ---
    heads = {n: read_head(d, a.hiraku) for n, d in dirs.items()}
    bad_head = {n: gate_head(heads[n], n, r, shift) for n in dirs}
    for n in GRIDS:
        if heads[n]["Nc"] != ex["grids"][str(n)]["Nc"]:
            raise SystemExit(f"止まる：格子 {n} の Nc が ① と違う（① を正しい Nc で作り直す）")
    numbers_ok = all(gate_states(state_numbers(dirs[n], a.hiraku), STEPS[n]) for n in GRIDS)
    times_ok = numbers_ok and all(gate_times([read_time(dirs[n], m, a.hiraku) for m in range(1, STEPS[n] + 1)], STEPS[n]) for n in GRIDS)
    head_gates = {"組のそろい：状態の数": numbers_ok, "組のそろい：段の時刻": times_ok,
                  "組のそろい：頭の設定": not any(bad_head[n] for n in GRIDS),
                  "組のそろい：台本の版": gate_version({n: heads[n]["sha256"] for n in GRIDS}, a.ta_sha)}
    base = dict(head=dict(mode="kumi", script_sha256=sha, group=a.group, r=r, shift=shift, run_sha256={str(n): heads[n]["sha256"] for n in dirs},
                          bad_head_keys={str(n): v for n, v in bad_head.items()}))
    if not all(head_gates.values()):                     # 組がそろわなければ、値を開かない
        final = judge({**head_gates, **ex["tool_gates"]}, {ph: True for ph in PHASES}, {ph: (W_UNREAD, []) for ph in PHASES})
        write_new(out, dict(base, gates={**head_gates, **ex["tool_gates"]}, final=final, sentence=group_sentence(final), opened_values=False))
        print("書いた：", out)
        return
    dl = Deadline(a.max_sec)
    runs = {n: run_grid(dirs[n], n, STEPS[n], heads[n]["Nc"], r, a.hiraku, dl) for n in GRIDS}
    res = judge_group(runs, exact_agg, ex["tool_gates"], head_gates)
    extra = {}
    if 24 in dirs:                                       # 格子 24 は記録だけ
        if bad_head[24] or not gate_states(state_numbers(dirs[24], a.hiraku), STEPS[24]):
            extra["grid24"] = dict(skipped="頭の設定か状態の数が合わない")
        else:
            runs[24] = run_grid(dirs[24], 24, STEPS[24], heads[24]["Nc"], r, a.hiraku, dl)
            extra["grid24"] = dict(bad_w=runs[24]["bad_w"])
    agg = {n: aggregate(g) for n, g in runs.items()}
    write_new(out, dict(
        base, **res, **extra, opened_values=True,
        records=value_records(agg, ("e", "ep", "em", "k")),
        step_records={str(n): grid_records(g) for n, g in runs.items()},
        series={str(n): dict(series=g["series"], cuts=g["cuts"], bad_w=g["bad_w"]) for n, g in runs.items()},
        module_sha256=module_shas(load_step()), secs=time.time() - dl.t0, peak_GB=peak_gb()))
    print("書いた：", out)


def run_matome(a):
    finals, shas = {}, set()
    for path in a.inputs:
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        finals[d["head"]["group"]] = {ph: (d["final"][ph][0], list(d["final"][ph][1])) for ph in PHASES}
        shas.add(d["head"]["script_sha256"])
    if len(a.inputs) != 4 or len(shas) != 1:
        raise SystemExit("止まる：4 組の出力が 1 つずつ要り、台本の版が同じでなければならない")
    for line in four_groups(finals):
        print(line)


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, allow_abbrev=False)
    sub = p.add_subparsers(dest="mode", required=True)

    def common(s):
        s.add_argument("--group", required=True, choices=sorted(GROUPS))
        s.add_argument("--out", required=True)
        s.add_argument("--expect-sha", default=None)
        s.add_argument("--mem-gb", type=float, default=4.0, help="RLIMIT_AS。0 で付けない")
        s.add_argument("--max-sec", type=float, default=0.0)
    s = sub.add_parser("genmitsu", allow_abbrev=False)
    common(s)
    for n in GRIDS:
        s.add_argument(f"--nc{n}", type=int, required=True, help=f"格子 {n} の走りの曲線の係数の数")
    s.add_argument("--nc24", type=int, default=0, help="格子 24 の記録も作る時")
    s = sub.add_parser("ichi", allow_abbrev=False)
    common(s)
    s.add_argument("--dir60", required=True)
    s.add_argument("--state", type=int, default=0, help="既定は真ん中の状態（75）")
    s.add_argument("--hiraku", action="store_true", help="読みの許しの旗")
    s = sub.add_parser("kumi", allow_abbrev=False)
    common(s)
    for n in GRIDS:
        s.add_argument(f"--dir{n}", required=True)
    s.add_argument("--dir24", default=None)
    s.add_argument("--genmitsu", required=True, help="① の出力")
    s.add_argument("--ta-sha", default=None, help="格子 60 が setups/ta.py の版の組（c0）だけ：公開の記録の ta.py の SHA-256")
    s.add_argument("--hiraku", action="store_true", help="読みの許しの旗")
    s = sub.add_parser("matome", allow_abbrev=False)
    s.add_argument("inputs", nargs=4)
    return p


def main(argv=None):
    a = parser().parse_args(argv)
    if getattr(a, "mem_gb", 0):
        lim = int(a.mem_gb*2**30)
        resource.setrlimit(resource.RLIMIT_AS, (lim, resource.getrlimit(resource.RLIMIT_AS)[1]))
    dict(genmitsu=run_genmitsu, ichi=run_ichi, kumi=run_kumi, matome=run_matome)[a.mode](a)


if __name__ == "__main__":
    main()
