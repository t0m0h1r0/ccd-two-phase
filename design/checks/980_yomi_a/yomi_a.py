"""#980 段 1 の読みの台本（a）。yomi_a.py <dan1> <kotei980.json> <表 980_LINES_M4_256.md> <out.json>
根拠：表 design/checks/980_LINES.md（f3e581bf）、元の紙 design/checks/V_980_sen.md（90b9e078）、補い design/checks/980_yomi_hosoku.md（5adf7ccf）。欄の名：980_dai（7b53d457）。
M4 の流し直し（1 区間 256 点）の段 1：固定の表 design/checks/980_LINES_M4_256.md（cda16166）。欄の名と組：980_dai（242c7efd）。読むのは MA の 2 本だけで、S は開かない（下の S の式は字のまま残り、呼ばれない）。
  頭の ten = 256 と hyou = 上の紙の SHA-256 を走りごとに照らし、違う走りは INVALID（died が在っても INVALID が先）。
  この 2 本は「事後」：PASS を合格の支えに数えない。FAIL・INVALID・NOT RUN・読めないは語に数える（未達が先、次に判定不能）。
  FAIL は、線の外れのほか、died と、線 1〜4 に使う欄の有限でない数。
最初に tools/ops/open_gate.py の require_open を組ごとに呼ぶ。許しの無い組の走りのファイルは、在るかも見ない。
記号：歩 n（記録 k = n+1、n = 0..319）。E+_n = その歩の E_step.before（最後の E+ は終わりの欄 E_next[0]）、E-_{n+1} = E_step.after、
  P_n = work、Phi_n = E_step.visc、g = gamma。長さは kn の L0（歩の始めの曲線）と L1（歩の終わりの曲線）：
  L+_n = その歩の L0、L-_{n+1} = その歩の L1、L+_{n+1} = 次の歩の L0（最後の歩は自分の L1）。
  W_n = -g (L+_{n+1} - L+_n)、r_n = E+_{n+1} - E+_n - P_n - W_n + Phi_n、
  d_n = E-_{n+1} - E+_n + dsurf - P_n + Phi_n（dsurf = g (L1 - L0)）、s_{n+1} = (E+_{n+1} - E-_{n+1}) + g (L+_{n+1} - L-_{n+1})、
  K_n = (before + after + g L0 + g L1 + |P| + |Phi|)(n_pts + 2 n_curve) 2^-53 + 2|work_s| + |work_e| + |g mu dA|（g = gamma）、
  V_k = E+_0 + g(L0_0 - 2 sqrt(pi A_0)) + sum_{n<=k} max(P_n, 0)、V = V の終わりの値。
各線の worst（左辺 - 右辺の最大。0 以下なら通り）に入れた物：
  線 1 ：(E+_{n+1} - E+_n) - (P_n + W_n + K_n)、全部の歩の最大。MA だけ。
  線 1a：d_n - K_n、全部の歩の最大。MA だけ。
  線 2 ：sum_{n<=k} r_n - V_k/1000、全部の k の最大。MA だけ。
  線 3 ：-V_k/100 - sum_{n<=k} r_n、全部の k の最大。MA だけ。
  線 4 ：sum_{n<=k} max(s_{n+1}, 0) - V_k/1000、全部の k の最大。MA だけ。
  線 5 ：max(u_rho - 1e-11, max(umax_L, umax_H) - 1e-9)、記録 k = 0..320 の最大。S0・S1 だけ。
  線 6 ：段 1 では読まない（4 つの格子が要る）。pass = null。
  線 7 ：max(u_rho - 1.02 B_N, max(umax_L, umax_H) - U_sigma/1000)、k = 0..320。U_sigma = sqrt(g/(rho_重 R))。B_N はこの台本が 50 桁で数え、bn.json と合わせる。S2 だけ。
  線 8 ：S だけ。3 つの量（定義は 1d9f1128 の design/checks/145_teki_run/read145.py の area・shape・pressure。
         補いの紙が名指す 855620a0 の木にこのファイルは無い。歩の範囲は補いのとおり）：
         面積 |A_n/A_0 - 1|（A は状態の曲線の囲む面積、n = 1..320）<= 1e-12。記録の area は、状態との一致（相対 1e-9）の確かめにだけ使う。
         形  曲線の面積の重心から測った半径と R_A = sqrt(A_n/pi) の差の最大（節点の区間ごとに 64 点）/ R、n = 0..320 <= 1e-5。
         圧力 q_n = (d . g)/(n . d)（c_{n-1}, cm_n, c_n）。|q_n R_A - 1|（R_A は c_{n-1}）と |q_n R - 1|（R = .26）、n = 1..320。
              両方の最大が 1e-6 以下の時だけ内（p_RA_max・p_nominalR_max）。
         c_{n-1} は、cells が替わる歩では c_n の枠へ (cells_n - cells_{n-1})/N だけずらす。worst は 4 つの（量 - 線）の最大（単位は違う）。
  F     ：S0・S1 は全部の歩の e_n の和。S2 は歩 1..80 の和 + 10 x（同じ滴の S0 の k = 0..80 の u_rho の最大）。MA は null。
         e_n = 2 dual_s + dual_e + sqrt(rho_重 max(Phi_n, 0)/(tau mu_小)) (stop.theta + stop.map)。
  ident_dn_max：|d_n - (-2 work_s - work_e - drop + g mu dA)| の最大（合否の線は無い）。
語（段 1）：走り 1 本ごとに表を上から当てる。未達か判定不能の行だけを語にする（組は、未達が先、次に判定不能）。
どれにも当たらなければ「語はまだ出ない」（row・word は null）。合格の語は出さない。
complete でない走りは名指し、FAIL は未達、INVALID・NOT RUN・読めないは判定不能として組の語に数える。
許しの無い組は、出力の runs にも sheets にも出さない。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import json, math, hashlib, importlib.util
from fractions import Fraction as Fr

TABLE_VERSION = "cda161667c80a5208f7cf85c57c653155624541b"
HYOU_SHA = "5079d2778f08b3798aebed0543a518ef2d6b65ffd4033310509ee12358ad7270"
TEN = 256
JIGO = "事後"
GROUPS = {"MA": "980-M4abc-256-dan1"}
NAMES = {"MA": [f"MA_{d}_24_1" for d in "lh"]}
LINES = ("1", "1a", "2", "3", "4", "5", "6", "7", "8")
N, STEPS_PER_TIME = 24, None


def gate():
    """許しの在る組の集まり。抜け道は無い"""
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    spec = importlib.util.spec_from_file_location("open_gate", os.path.join(root, "tools", "ops", "open_gate.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    ok, why = set(), {}
    for sheet, group in GROUPS.items():
        try:
            mod.require_open(TABLE_VERSION, group); ok.add(sheet)
        except SystemExit as e:
            why[sheet] = str(e)
    return ok, why


def sha_file(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


class Bad(Exception):
    kind = "読めない"          # NOT RUN を含む


class Invalid(Bad):
    kind = "INVALID"


class Fail(Bad):
    kind = "FAIL"


def not_finite(rows):
    """線 1〜4 に使う欄（記録 0 の area、歩ごとの欄、E_next）に有限でない数が在るか。ほかの欄は見ない"""
    def vals():
        for r in rows:
            if not isinstance(r, dict): continue
            q = r.get("rec")
            if isinstance(q, dict):
                if q.get("k") == 0: yield q.get("area")
                else:
                    for k in ("work", "dsurf"): yield q.get(k)
                    for box, keys in (("E_step", ("before", "after", "visc")),
                                      ("kn", ("L0", "L1", "work_s", "work_e", "mu", "dA", "n_pts", "n_curve", "sg"))):
                        if isinstance(q.get(box), dict):
                            for k in keys: yield q[box].get(k)
            if isinstance(r.get("E_next"), list) and r["E_next"]: yield r["E_next"][0]
    return any(isinstance(v, float) and not math.isfinite(v) for v in vals())


def num(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x): raise Bad("有限の数でない欄が在る")
    return float(x)


def need(cond, why):
    if not cond: raise Bad(why)


# ---------------- B_N（50 桁） ----------------
def basis():
    """CCD の再構成の 5 次の基底 F[p][a]（区間 [0,1]、a は節点 -2..3）。記号から取った 3 本の型と 5 次の Hermite"""
    val = {0: Fr(8, 15), 1: Fr(2, 9), -1: Fr(2, 9), 2: Fr(1, 90), -2: Fr(1, 90)}
    d1 = {1: Fr(2, 5), -1: Fr(-2, 5), 2: Fr(1, 20), -2: Fr(-1, 20)}
    d2 = {0: Fr(-9, 10), 1: Fr(4, 15), -1: Fr(4, 15), 2: Fr(11, 60), -2: Fr(11, 60)}
    rows = []
    for node in (0, 1):
        for r, st in enumerate((val, d1, d2)):
            h = [Fr(math.perm(p, r)) * (Fr(node) ** (p - r)) if p >= r else Fr(0) for p in range(6)]
            rows.append(h + [st.get(i - node, Fr(0)) for i in range(-2, 4)])
    for c in range(6):
        piv = next(i for i in range(c, 6) if rows[i][c])
        rows[c], rows[piv] = rows[piv], rows[c]
        rows[c] = [v / rows[c][c] for v in rows[c]]
        for i in range(6):
            if i != c and rows[i][c]: rows[i] = [a - rows[i][c] * b for a, b in zip(rows[i], rows[c])]
    return [row[6:] for row in rows]


_NODES = []


def bn_value(c, gamma):
    """sqrt(2 gamma (L_h - 2 sqrt(pi A)))。L_h は半区間ごとに 25 点、A は曲線の面積"""
    import mpmath as mp, numpy as np
    with mp.workdps(50):
        if not _NODES:
            gl = []
            for g in np.polynomial.legendre.leggauss(25)[0]:
                x = mp.mpf(float(g))
                for _ in range(5):
                    p0, p1 = mp.mpf(1), x
                    for k in range(2, 26): p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                    dp = 25 * (x * p1 - p0) / (x * x - 1); x -= p1 / dp
                gl.append(((x + 1) / 2, 1 / ((1 - x * x) * dp * dp)))     # [0,1] の則
            F = [[mp.mpf(v.numerator) / v.denominator for v in row] for row in basis()]
            for half in (0, 1):
                for g, w in gl:
                    x = (g + half) / 2
                    S = [sum(F[p][a] * x ** p for p in range(6)) for a in range(6)]
                    D = [sum(p * F[p][a] * x ** (p - 1) for p in range(1, 6)) for a in range(6)]
                    _NODES.append((w / 2, S, D))
        n = len(c); X = [mp.mpf(float(z.real)) for z in c]; Y = [mp.mpf(float(z.imag)) for z in c]; L = A = mp.mpf(0)
        for j in range(n):
            ix = [(j + a - 2) % n for a in range(6)]
            xs = [X[i] - X[0] for i in ix]; ys = [Y[i] - Y[0] for i in ix]
            for w, S, D in _NODES:
                x = mp.fdot(S, xs); y = mp.fdot(S, ys); u = mp.fdot(D, xs); v = mp.fdot(D, ys)
                L += w * mp.sqrt(u * u + v * v); A += w * (x * v - y * u) / 2      # 原点をずらしても閉曲線の面積は同じ
        d = L - 2 * mp.sqrt(mp.pi * A)
        need(d > -mp.mpf(10) ** -30, "L - 2 sqrt(pi A) が負")
        return float(mp.sqrt(2 * mp.mpf(repr(float(gamma))) * max(d, 0)))


# ---------------- 線 8 の曲線の量（read145.py の Op・area・shape・pressure と同じ式） ----------------
_TAB = {}


def tables(n):
    """節点 n の曲線の表：半区間ごとに 25 点の重み W、基底 P・dP（点 x 係数）、区間ごとに 64 点の基底 E"""
    import numpy as np
    if n not in _TAB:
        F = np.array([[float(v) for v in row] for row in basis()])

        def mat(sig, d):
            j = np.floor(sig).astype(int); x = sig - j
            V = np.stack([math.perm(p, d) * x ** (p - d) if p >= d else 0 * x for p in range(6)], 1) @ F
            M = np.zeros((len(sig), n))
            for a in range(6): np.add.at(M, (np.arange(len(sig)), (j + a - 2) % n), V[:, a])
            return M
        g, w = np.polynomial.legendre.leggauss(25)
        sig = (np.arange(2 * n)[:, None] / 2 + (g + 1)[None, :] / 4).ravel()
        _TAB[n] = np.tile(w / 4, 2 * n), mat(sig, 0), mat(sig, 1), mat(np.arange(64 * n) / 64, 0)
    return _TAB[n]


class Curve:
    def __init__(s, c):
        import numpy as np
        s.W, s.P, s.dP, s.E = tables(len(c))
        s.c = c
        s.X = np.c_[s.P @ c.real, s.P @ c.imag]; s.Xp = np.c_[s.dP @ c.real, s.dP @ c.imag]
        s.Nv = np.c_[s.Xp[:, 1], -s.Xp[:, 0]]; s.sp = np.hypot(*s.Xp.T)
        s.A = .5 * float(s.W @ (s.X * s.Nv).sum(1))


def shape(o, R):
    x, y = o.X.T
    cx = .5 * float(o.W @ (x * x * o.Nv[:, 0])) / o.A; cy = .5 * float(o.W @ (y * y * o.Nv[:, 1])) / o.A
    z = o.E @ o.c.real + 1j * (o.E @ o.c.imag)
    return float(abs(abs(z - cx - 1j * cy) - math.sqrt(o.A / math.pi)).max()) / R


def pressure_q(o, m, a, e):
    """(d . g)/(n . d)：o = c_{n-1}、m = cm_n、a = c_n、e = (c_{n-1} + c_n)/2"""
    import numpy as np
    k = len(o.c); den = o.sp + a.sp
    g, nn, d = (np.zeros(2 * k) for _ in range(3))
    Mg = (m.P * (m.W * m.sp)[:, None]).T @ m.P
    for q in (0, 1):
        g[q::2] = (o.W * (o.Xp[:, q] + a.Xp[:, q]) / den) @ o.dP
        nn[q::2] = (e.W * e.Nv[:, q]) @ e.P
        d[q::2] = np.linalg.solve(Mg, (m.W * m.Nv[:, q]) @ m.P)
    return float((d @ g) / (nn @ d))


def curve_quantities(d, C, areas):
    """保存した状態から、形の外れと圧力の 2 つの外れの最大。cells が替わった歩の番号も返す"""
    import numpy as np
    n_c = 2 * N // 3

    def read(f, key):
        try:
            with np.load(f) as z:
                c = np.array(z[key]); cells = np.array(z["cells"]) if key == "c1" else None
        except Exception:
            raise Bad("状態のファイルが読めない")
        need(c.shape == (n_c,) and c.dtype.kind == "c" and np.isfinite(c).all(), "状態の曲線の形か有限でない数")
        need(cells is None or (cells.shape == (2,) and cells.dtype.kind in "iu"), "状態の cells の形")
        return c, cells

    def same_area(o, k):
        need(o.A > 0 and abs(o.A - areas[k]) <= 1e-9 * areas[k], "記録の面積と状態の曲線が合わない")

    c, cells = read(f"{d}/s_000.npz", "c1")
    prev = Curve(c); same_area(prev, 0)
    worst_shape, p_ra, p_r, moved = shape(prev, C["R"]), 0.0, 0.0, []
    A0, worst_area = prev.A, 0.0
    for k in range(1, C["M"] + 1):
        c1, cells1 = read(f"{d}/s_{k:03d}.npz", "c1"); cm, _ = read(f"{d}/st_{k:03d}.npz", "cm")
        shift = cells1 - cells
        old = prev
        if shift.any():
            moved.append(k); old = Curve(prev.c - complex(int(shift[0]), int(shift[1])) / N)
        new = Curve(c1); same_area(new, k)
        q = pressure_q(old, Curve(cm), new, Curve((old.c + c1) / 2))
        need(math.isfinite(q), "圧力の量が有限でない")
        p_ra = max(p_ra, abs(q * math.sqrt(prev.A / math.pi) - 1)); p_r = max(p_r, abs(q * C["R"] - 1))
        worst_shape = max(worst_shape, shape(new, C["R"]))
        worst_area = max(worst_area, abs(new.A / A0 - 1))
        prev, cells = new, cells1
    need(math.isfinite(worst_shape), "形の量が有限でない")
    return dict(area=worst_area, shape=worst_shape, p_RA=p_ra, p_R=p_r, moved=moved)


# ---------------- 走り 1 本を読む ----------------
def consts(name, kotei):
    kind, drop = name.split("_")[0], name.split("_")[1]
    f = "M" if kind == "MA" else "S"
    v = lambda *k: _get(kotei, k)
    gamma, R, T = v(f, drop, "gamma"), v(f, "R"), v(f, "T")
    heavy = v(f, drop, "rho_omoi"); light = heavy / v("kyotsu", "mitsudohi"); mu = v(f, drop, "mu")
    M = round(T * N * N / v("kyotsu", "tau_h2"))
    return dict(kind=kind, drop=drop, gamma=gamma, R=R, M=M, tau=T / M, rL=light if drop == "l" else heavy,
                rH=heavy if drop == "l" else light, mu=mu, heavy=max(heavy, light))


def _get(d, keys):
    for k in keys: d = d[k]
    return d["v"]


def read_run(d, name, C, hyou_sha, kotei_hyou, kotei_sha):
    """(hyou_ok, data | None, 理由)。data は complete な走りだけ。data が無い時の理由は Bad（kind が区分）"""
    hyou_ok = False
    try:
        with open(os.path.join(d, "log")) as h: raw = h.read().splitlines()
        rows, torn = [], False
        for line in raw:
            try: rows.append(json.loads(line))
            except ValueError: torn = True
        head = rows[0].get("head") if rows and isinstance(rows[0], dict) else None
        if isinstance(head, dict):          # 頭の照らしが先：違う走りは、died が在っても INVALID
            hyou_ok = head.get("hyou") == hyou_sha == kotei_hyou
            if not hyou_ok: raise Invalid("hyou の不一致")
            if head.get("ten") != TEN: raise Invalid("ten の不一致")
        if any(isinstance(r, dict) and "died" in r for r in rows): raise Fail("途中で止まった（died）：表の「止まった」の行に当たる")
        if not_finite(rows): raise Fail("線に使う欄に有限でない数：表の「止まった」の行に当たる")
        need(not torn, "log に読めない行")
        need(isinstance(head, dict), "head が無い")
        need(head.get("name") == name and head.get("kn") is True, "head の名か kn")
        need(head.get("N") == N and head.get("M") == C["M"], "head の格子か歩の数")
        for key, val in (("tau", C["tau"]), ("SGM", C["gamma"]), ("R", C["R"]), ("rL", C["rL"]), ("rH", C["rH"]), ("muL", C["mu"]), ("muH", C["mu"])):
            need(math.isclose(num(head.get(key)), val, rel_tol=1e-12), f"head の {key} が数の紙と違う")
        need(head.get("sha256", {}).get("kotei980.json") == kotei_sha, "head の kotei980.json の SHA-256 が違う")
        need(any("lines" in r for r in rows), "lines の行が無い")
        need("done" in rows[-1] and rows[-1]["done"] is True, "終わりの行 done が無い")
        recs = [r["rec"] for r in rows if "rec" in r]
        need([r.get("k") for r in recs] == list(range(C["M"] + 1)), "歩の欠けか重なり")
        try:
            E_next = num(rows[-1]["E_next"][0])
            state = [dict(u=num(r["u_rho"]), spd=max(num(r["umax_L"]), num(r["umax_H"])), area=num(r["area"])) for r in recs]
            steps = []
            for r in recs[1:]:
                k, e = r["kn"], r["E_step"]
                s = {q: num(k[q]) for q in ("L0", "L1", "work_s", "work_e", "drop", "mu", "dA", "dual_s", "dual_e", "n_pts", "n_curve", "sg")}
                s.update(before=num(e["before"]), after=num(e["after"]), visc=num(e["visc"]), work=num(r["work"]), dsurf=num(r["dsurf"]),
                         theta=num(r["stop"]["theta"]), map=num(r["stop"]["map"]))
                need(math.isclose(s["sg"], C["gamma"], rel_tol=1e-12), "sg が違う")
                steps.append(s)
        except (KeyError, IndexError, TypeError):
            raise Bad("欄の欠け")
        for i in range(C["M"] + 1):
            need(os.path.exists(f"{d}/s_{i:03d}.npz") and (i == 0 or os.path.exists(f"{d}/st_{i:03d}.npz")), "状態のファイルの欠け")
        try:
            with open(d + "/deguchi.json") as h: dg = json.load(h)
            need(dg.get("name") == name and dg.get("steps") == C["M"], "deguchi.json の名か歩の数")
            need(dg.get("log_sha256") == sha_file(d + "/log") and dg.get("gate_sha256") == sha_file(d + "/gate.jsonl"), "deguchi.json の SHA-256 が log・gate と違う")
        except (OSError, ValueError):
            raise Bad("deguchi.json か gate.jsonl が無いか読めない")
        data = dict(state=state, steps=steps, E_next=E_next)
        if C["kind"] != "MA": data["curve"] = curve_quantities(d, C, [q["area"] for q in state])
        if C["kind"] == "S2":
            import numpy as np
            try:
                with np.load(d + "/s_000.npz") as q: c = np.array(q["c1"])
                with open(d + "/bn.json") as h: b = json.load(h)
                other = float(b["B_N"]); bname = b["name"]
            except (OSError, ValueError, KeyError):
                raise Bad("s_000.npz か bn.json が無いか読めない")
            need(c.ndim == 1 and len(c) == 2 * N // 3 and np.isfinite(c).all(), "始めの曲線の形")
            need(hashlib.sha256(c.tobytes()).hexdigest() == head.get("start_sha256"), "s_000.npz の曲線が head の始めと違う")
            data["B_N"] = bn_value(c, C["gamma"])
            need(bname == name and math.isclose(other, data["B_N"], rel_tol=1e-12), "B_N が 2 本の台本で合わない")
        return hyou_ok, data, ""
    except Bad as e:
        return hyou_ok, None, e
    except (OSError, UnicodeDecodeError, AttributeError, TypeError) as e:
        return hyou_ok, None, Bad("読めない：" + type(e).__name__)


def line(worst):
    return {"pass": worst <= 0, "worst": worst}


def energy_lines(data, C):
    g, st = C["gamma"], data["steps"]
    Ep = [s["before"] for s in st] + [data["E_next"]]
    V0 = Ep[0] + g * (st[0]["L0"] - 2 * math.sqrt(math.pi * data["state"][0]["area"]))
    w = {k: -math.inf for k in ("1", "1a", "2", "3", "4")}
    Vk, sr, sp, sK = V0, 0.0, 0.0, 0.0
    for n, s in enumerate(st):
        L_next = st[n + 1]["L0"] if n + 1 < len(st) else s["L1"]          # L+_{n+1}
        P, Phi, W = s["work"], s["visc"], -g * (L_next - s["L0"])
        K = (abs(s["before"]) + abs(s["after"]) + g * (s["L0"] + s["L1"]) + abs(P) + abs(Phi)) * (s["n_pts"] + 2 * s["n_curve"]) * 2.0 ** -53 \
            + 2 * abs(s["work_s"]) + abs(s["work_e"]) + abs(s["sg"] * s["mu"] * s["dA"])
        d = s["after"] - Ep[n] + s["dsurf"] - P + Phi
        seam = (Ep[n + 1] - s["after"]) + g * (L_next - s["L1"])
        r = Ep[n + 1] - Ep[n] - P - W + Phi
        Vk += max(P, 0.0); sr += r; sp += max(seam, 0.0); sK += K
        for key, val in (("1", (Ep[n + 1] - Ep[n]) - (P + W + K)), ("1a", d - K), ("2", sr - Vk / 1000), ("3", -Vk / 100 - sr), ("4", sp - Vk / 1000)):
            w[key] = max(w[key], val)
    extra = dict(sum_phi=math.fsum(s["visc"] for s in st), E_range=max(Ep) - min(Ep), sum_K=sK, V=Vk)
    return {k: line(v) for k, v in w.items()}, extra


def identity(data):
    return max(abs((s["after"] - s["before"] + s["dsurf"] - s["work"] + s["visc"])
                   - (-2 * s["work_s"] - s["work_e"] - s["drop"] + s["sg"] * s["mu"] * s["dA"])) for s in data["steps"])


def residual_sum(data, C, upto):
    return math.fsum(2 * s["dual_s"] + s["dual_e"] + math.sqrt(C["heavy"] * max(s["visc"], 0.0) / (C["tau"] * C["mu"])) * (s["theta"] + s["map"])
                     for s in data["steps"][:upto])


def evaluate(name, data, C, s0):
    """(lines, F, ident, 走りの (row, word) か None)"""
    L = {k: {"pass": None, "worst": None} for k in LINES}
    F = None; st = data["state"]; kind = C["kind"]
    if kind == "MA":
        lines, x = energy_lines(data, C); L.update(lines)
        if x["sum_phi"] < x["V"] / 10 or x["E_range"] < x["V"] / 10: res = (3, "判定不能")
        elif x["sum_K"] > x["V"] / 10000: res = (4, "判定不能")
        elif any(L[k]["pass"] is False for k in ("1", "1a", "2", "3", "4")): res = (5, "未達")
        else: res = None
        return L, F, identity(data), res
    u, spd = max(q["u"] for q in st), max(q["spd"] for q in st)
    if kind in ("S0", "S1"):
        L["5"] = line(max(u - 1e-11, spd - 1e-9))
        F = residual_sum(data, C, C["M"])
        applied = ("5", "8")
    else:
        L["7"] = line(max(u - 1.02 * data["B_N"], spd - math.sqrt(C["gamma"] / (C["heavy"] * C["R"])) / 1000))
        quarter = C["M"] // 4
        if s0 is not None: F = residual_sum(data, C, quarter) + 10 * max(q["u"] for q in s0["state"][:quarter + 1])
        applied = ("7", "8")
    cq = data["curve"]
    L["8"] = line(max(cq["area"] - 1e-12,cq["shape"] - 1e-5, cq["p_RA"] - 1e-6, cq["p_R"] - 1e-6))
    if kind == "S2" and u <= 1e-11: res = (2, "判定不能")
    elif kind in ("S0", "S1") and L["5"]["pass"] is False and F > 1e-11: res = (3, "判定不能")
    elif any(L[k]["pass"] is False for k in applied): res = (4, "未達")
    else: res = None
    return L, F, identity(data), res


def sheet_word(results, incomplete, moved, split):
    listing = "、".join(f"{n}={'未達・判定不能の行に当たらない' if r is None else f'行{r[0]} {r[1]}' if r[0] else r[1]}" for n, r in results.items())
    if incomplete: listing += "。complete でない走り（P 統括へ）：" + "／".join(incomplete)
    if moved: listing += "。cells が替わった歩：" + "、".join(f"{n}（{v}）" for n, v in moved.items())
    if split: listing += "。圧力の 2 つの式が割れた走り（p_RA_max / p_nominalR_max）：" + "、".join(split)
    listing += f"。格子 24 は{JIGO}：PASS を合格の支えに数えない"
    for word in ("未達", "判定不能"):
        hit = [r[0] for r in results.values() if r is not None and r[1] == word]
        if hit: return {"row": min((q for q in hit if q), default=None), "word": word, "note": listing}
    return {"row": None, "word": None, "note": "語はまだ出ない（段 1 は合格の語を出さない。線 6 は読まない）。" + listing}


def main(dan1, kotei_path, table_path, out):
    allowed, why = gate()                      # 走りのファイルを読む前
    if not allowed: raise SystemExit("どの組も開けない：" + " / ".join(why.values()))
    with open(kotei_path, encoding="utf-8") as h: kotei = json.load(h)
    hyou_sha, kotei_sha, kotei_hyou = sha_file(table_path), sha_file(kotei_path), _get(kotei, ("hyou", "M4"))
    if not hyou_sha == kotei_hyou == HYOU_SHA: raise SystemExit("渡した表か kotei980.json の hyou.M4 が、固定の表の SHA-256 と違う：走りを読まずに止まる")
    runs, sheets = {}, {}
    for sheet, names in NAMES.items():
        if sheet not in allowed: continue          # 許しの無い組は出力にも出さない
        loaded, incomplete, results, moved, split = {}, [], {}, {}, []
        for name in names:
            empty = {"hyou_ok": False, "complete": False, "class": None, "jigo": JIGO, "lines": {k: {"pass": None, "worst": None} for k in LINES}, "F": None, "ident_dn_max": None, "p_RA_max": None, "p_nominalR_max": None}
            runs[name] = empty
            C = consts(name, kotei)
            ok, data, reason = read_run(os.path.join(dan1, name), name, C, hyou_sha, kotei_hyou, kotei_sha)
            empty["hyou_ok"] = ok
            if data is None:
                empty["class"] = reason.kind
                incomplete.append(f"{name}（{reason.kind}：{reason}）")
                results[name] = (None, "未達" if reason.kind == "FAIL" else "判定不能")
            else: loaded[name] = (data, C)
        for name, (data, C) in loaded.items():
            s0 = loaded.get(f"S0_{C['drop']}_24_1", (None, None))[0]
            L, F, ident, res = evaluate(name, data, C, s0)
            runs[name].update(complete=True, lines=L, F=F, ident_dn_max=ident); results[name] = res
            cq = data.get("curve")
            if cq:
                runs[name].update(p_RA_max=cq["p_RA"], p_nominalR_max=cq["p_R"])
                if cq["moved"]: moved[name] = f"{len(cq['moved'])} 歩、最初は {cq['moved'][0]}"
                if (cq["p_RA"] <= 1e-6) != (cq["p_R"] <= 1e-6): split.append(f"{name}（{cq['p_RA']:.3e} / {cq['p_R']:.3e}）")
        sheets[sheet] = sheet_word(results, incomplete, moved, split)
    with open(out, "w", encoding="utf-8") as h:
        json.dump({"inputs": {"hyou_sha256": hyou_sha, "kotei_sha256": kotei_sha}, "runs": runs, "sheets": sheets}, h, ensure_ascii=False, indent=1, allow_nan=False)
    print("written")


if __name__ == "__main__":
    if len(sys.argv) != 5: raise SystemExit("使い方：yomi_a.py <dan1> <kotei980.json> <表 980_LINES_M4_256.md> <out.json>")
    main(*sys.argv[1:])
