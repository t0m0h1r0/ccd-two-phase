"""892 の「最初の 1 分の試し」（倍精度・標本。保証でも証明でもない）。1 コア。
まっすぐな界面 σ = a x + b y = 0（0 < a < b、相は σ < 0、横が勝つ相）。長さは h で測る。
表 E_外（線の角を全部外）と余分な式 g1・g2・g3 は 892_suji.md の 1.1 節の手の式。
量：eps_out ＝ 写し（準補間 ＋ E_外）の誤りの本当のノルム、eps_tot ＝ g を 0 に直した後の同じ物、
    m ＝ 角 1 つの直しの大きさ、S ＝ 行の和の上界（道あの eps_g）、
    beta0・beta1 ＝ 2 相の跡の写しの最小の特異値（T 無し・T 有り。w ∝ ρ、w1 ＝ 式の在る相の重み）。
使い方: python 892_suji_tame.py tools | sat | run | run12
"""
import sys, math, time
import numpy as np
from math import comb, factorial
LAM = (1, 63, 321, 1023, 2561, 5503)
KER = np.array([1454/675, -158/225, 311/2250, -44/3375]); KER = np.r_[KER[:0:-1], KER]


def phi(x, d=0):
    x = np.asarray(x, float); o = np.zeros_like(x)
    for k in range(7):
        t = np.clip(x + 3 - k, 0, None); c = (-1)**k*comb(6, k)
        o += c*t**(5 - d)/factorial(5 - d) + c*t**(3 - d)*(t > 0)/factorial(3 - d)/60
    return np.where(np.abs(x) < 3, o, 0.)


def ext(d):
    """列の内の近い 6 点（距離 d, d+1, …, d+5）からの 5 次の値の係数"""
    return [round(math.prod((0 - (-d - m))/((-d - k) - (-d - m)) for m in range(6) if m != k)) for k in range(6)]


def row(j, d): return {(j[0] - d - k, j[1]): c for k, c in enumerate(ext(d))}
def col(j, d): return {(j[0], j[1] - d - k): c for k, c in enumerate(ext(d))}


class Line:
    def __init__(s, a, b, P, Nc):
        s.a, s.b, s.P, s.Nc = a, b, P, Nc; s.q = math.hypot(a, b); s.L = P*s.q; s.r = s.L/Nc; s.S = 2*(a + b)
        s.per = (P*b, -P*a)

    def red(s, j):
        k = (j[0]*s.b - j[1]*s.a)//(s.P*(s.a**2 + s.b**2)); return (j[0] - k*s.per[0], j[1] - k*s.per[1])

    def sig(s, j): return s.a*j[0] + s.b*j[1]

    def tie(s, j, ph=1):
        """E_外 の結び。ph = 1：横が勝つ相。ph = 2：縦が勝つ相（点で折り返した座標）"""
        E = s.sig(j) - s.S; a, b = s.a, s.b
        if E < 0: return {j: 1}
        if ph == 1: return row(j, 1) if E < a else col(j, 1) if E < b else row(j, 2) if E < 2*a else col(j, 2)
        return col(j, 1) if E < b else col(j, 2)

    def lin(s, *T, ph=1):
        o = {}
        for f, d in T:
            for n, c in d.items():
                for m, e in s.tie(n, ph).items(): o[m] = o.get(m, 0) + f*c*e
        return {k: v for k, v in o.items() if v}

    def g(s, N):
        """線の角 N − (2, 2) の余分な式（自由な節点だけの字）"""
        a, b = s.a, s.b; j1, j2, j3 = (N[0] + 1, N[1]), (N[0], N[1] + 1), (N[0] + 2, N[1])
        G = [s.lin((1, row(j1, 1)), (-1, s.tie(j1))), s.lin((1, col(j2, 1)), (-1, s.tie(j2)))]
        if b <= 2*a: G.append(s.lin((1, row(j3, 2)), (-1, s.tie(j3))))
        return G

    def nodes(s, lo, hi):
        """1 周期の中の lo <= σ < hi の節点"""
        a, b = s.a, s.b; o = []
        for v in range(lo, hi):
            for x in range(b):
                if (v - a*x) % b == 0:
                    j = (x, (v - a*x)//b)
                    o += [s.red((j[0] + k*b, j[1] - k*a)) for k in range(s.P)]
        return o

    def quad(s):
        a, b, q = s.a, s.b, s.q; br = [k*q/b for k in range(s.P*b + 1)] + [k*q/a for k in range(s.P*a + 1)] + [k*s.r/2 for k in range(2*s.Nc + 1)]
        br = np.unique(np.round(br, 10)); g, w = np.polynomial.legendre.leggauss(7); h = np.diff(br)
        return (br[:-1, None] + h[:, None]*(g + 1)/2).ravel(), (h[:, None]*w/2).ravel()

    def data(s, t, off, d):
        u = (t[:, None]/s.r - np.arange(s.Nc) - off + s.Nc/2) % s.Nc - s.Nc/2
        return phi(u, d)

    def setup(s, dep=None):
        a, b, q = s.a, s.b, s.q; lo = min(-3*(a + b) + 1, s.S - 7*b); s.free = s.nodes(lo, s.S); s.ix = {j: i for i, j in enumerate(s.free)}
        s.t, s.w = s.quad(); X, Y = s.t*b/q, -s.t*a/q; s.Tr = {}
        for ph in (1, 2):
            V = np.zeros((2*len(s.t), len(s.free))); sg = 1 if ph == 1 else -1
            for j in s.nodes(-3*(a + b) + 1, 3*(a + b)):
                v = np.zeros(2*len(s.t))
                for k in (-1, 0, 1):
                    x, y = sg*X - j[0] - k*s.per[0], sg*Y - j[1] - k*s.per[1]; m = (np.abs(x) < 3) & (np.abs(y) < 3)
                    if not m.any(): continue
                    fx, fy = phi(x[m]), phi(y[m]); i = np.where(m)[0]
                    v[i] += fx*fy; v[i + len(s.t)] += sg*(a*phi(x[m], 1)*fy + b*fx*phi(y[m], 1))/q
                for n, c in s.tie(j, ph).items(): V[:, s.ix[s.red(n)]] += c*v
            s.Tr[ph] = V*np.sqrt(np.r_[s.w, s.w])[:, None]
        s.cor = [s.red((2 + k*b, 2 - k*a)) for k in range(s.P)]; R = []
        for N in s.cor:
            for g in s.g(N):
                v = np.zeros(len(s.free))
                for n, c in g.items(): v[s.ix[s.red(n)]] += c
                R.append(v)
        s.T = np.array(R); s.k = len(R)//s.P
        sw = np.sqrt(s.w)[:, None]; s.U = {}; s.C = {}
        for nm, off, d in (("J", .5, 1), ("M", 0., 1), ("t", 0., 0)):
            B = s.data(s.t, off, d); u, sv, vt = np.linalg.svd(B*sw, full_matrices=False); k = sv > 1e-9*sv[0]; s.U[nm] = u[:, k]; s.C[nm] = (off, d, vt[k].T/sv[k])

    def lift(s, nm, pts):
        """正規直交の跡のデータ (p; ν) → 帯の関数 p + ν d → 準補間の係数（節点 pts）"""
        a, b, q = s.a, s.b, s.q; x = np.array(pts); K = [(i, k) for i in range(-3, 4) for k in range(-3, 4)]; out = 0
        for i, k in K:
            y = x + (i, k); t, d = (b*y[:, 0] - a*y[:, 1])/q, (a*y[:, 0] + b*y[:, 1])/q; o1, d1, c1 = s.C[nm]; o2, d2, c2 = s.C["t"]
            out = out + KER[i + 3]*KER[k + 3]*np.hstack([s.data(t, o1, d1) @ c1, d[:, None]*(s.data(t, o2, d2) @ c2)])
        return out

    def fix(s, dl=1e-10):
        """T c = g を満たす c のうち |跡|^2 + dl |c|^2 が最小の写し"""
        H = s.Tr[1].T @ s.Tr[1] + dl*np.eye(len(s.free)); X = np.linalg.solve(H, s.T.T); return X @ np.linalg.inv(s.T @ X)

    def measure(s, dl=1e-10):
        o = {}; F = s.fix(dl); o["csize"] = np.linalg.norm(F, 2)
        for nm in "JM":
            q = s.lift(nm, s.free); n, k = len(s.t), s.U[nm].shape[1]; tar = np.zeros((2*n, q.shape[1])); tar[:n, :k] = s.U[nm]; tar[n:, k:] = s.U["t"]
            e = s.Tr[1] @ q - tar; o["out" + nm] = np.linalg.norm(e, 2); o["tot" + nm] = np.linalg.norm(e - s.Tr[1] @ (F @ (s.T @ q)), 2)
            o["g" + nm] = np.linalg.norm(s.Tr[1] @ (F @ (s.T @ q)), 2)
        return o

    def schur(s, nm, win, lsq=False, dl=1e-10):
        """角ごとの直し（窓 |t − t_N| <= win の節点だけ）と、台の限られた双対のノルムで、行の和の上界"""
        a, b, q = s.a, s.b, s.q; tt = np.array([(b*j[0] - a*j[1])/q for j in s.free]); c0 = s.cor[0]; tn = (b*c0[0] - a*c0[1])/q
        near = lambda t: np.abs((t - tn + s.L/2) % s.L - s.L/2)
        if win == "priv":                                           # (1,2) の時：ほかの角の行が読まない、列の底の節点だけ（流した後に足した。線は動かしていない）
            I = np.array(sorted({s.ix[s.red((c0[0] + k*b + i, c0[1] - k*a - e))] for k in (-1, 0) for i in (1, 2) for e in (5, 6, 7)}))
        else: I = np.where(near(tt) <= win)[0]
        Q = np.where(np.abs(s.T[:, I]).sum(1) > 0)[0]
        H = s.Tr[1][:, I]; H = H.T @ H + dl*np.eye(len(I)); X = np.linalg.solve(H, s.T[np.ix_(Q, I)].T); K = s.T[np.ix_(Q, I)] @ X
        ev = np.linalg.eigvalsh(K); own = [list(Q).index(i) for i in range(s.k)]
        if ev[0] < 1e-9*ev[-1]:                                     # 窓の端で行が一次従属：階数の分だけ課す（流した後に足した。run の (1,2) は、ここで「値なし」＝ 9 になった）
            u_, sv, vt = np.linalg.svd(s.T[np.ix_(Q, I)], full_matrices=False); kp = sv > 1e-9*sv[0]; e = np.eye(len(Q))[:, own]
            if np.abs(e - u_[:, kp] @ (u_[:, kp].T @ e)).max() > 1e-9 or not lsq: return None
            X = np.linalg.solve(H, vt[kp].T); c = X @ np.linalg.solve(vt[kp] @ X, (u_[:, kp].T @ e)/sv[kp][:, None]); assert np.abs(s.T[np.ix_(Q, I)] @ c - e).max() < 1e-6
            u = s.Tr[1][:, I] @ c
        else: u = s.Tr[1][:, I] @ (X @ np.linalg.inv(K)[:, own])
        n = len(s.t); act = (u[:n]**2 + u[n:]**2).sum(1) > 1e-30; ext_u = 2*near(s.t[act]).max(); m = 0.
        for i in range(s.P):
            nz = np.where(np.abs(s.T[i*s.k:(i + 1)*s.k]).sum(0) > 0)[0]; q_ = s.lift(nm, [s.free[k] for k in nz]); G = s.T[i*s.k:(i + 1)*s.k][:, nz] @ q_
            ci = (b*s.cor[i][0] - a*s.cor[i][1])/q; rel = (tt[nz] - ci + s.L/2) % s.L - s.L/2; lo, hi = rel.min() - 3*(a + b)/q, rel.max() + 3*(a + b)/q
            ne = math.ceil((hi - lo)/s.r) + 5; mid = ci + (lo + hi)/2; J = ne*s.r
            if J > s.L: return None
            on = np.abs((s.t - mid + s.L/2) % s.L - s.L/2) <= J/2; B = np.zeros((2*on.sum(), G.shape[1])); k = s.U[nm].shape[1]; B[:on.sum(), :k] = s.U[nm][on]; B[on.sum():, k:] = s.U["t"][on]
            _, sv, vt = np.linalg.svd(B, full_matrices=False); keep = sv > 1e-6; R = G @ (vt[keep].T/sv[keep]); assert np.linalg.norm(G - R @ (sv[keep][:, None]*vt[keep])) < 1e-4*np.linalg.norm(G)
            m = max(m, np.linalg.norm(u @ R, 2))
        cnt = lambda e: 2*math.ceil(e/q - 1e-9) - 1
        return m, m*math.sqrt(cnt(ext_u)*cnt(J)), cnt(ext_u), cnt(J)

    def beta(s, w1):
        """2 相の跡の写しの最小の特異値（T 無し・T 有り）。λ_J/√(w1 w2)、λ_m、λ_t/√(w1 w2) で測る"""
        w2 = 1 - w1; n = len(s.t); z = math.sqrt(w1*w2); R = {}
        for ph, w, sg in ((1, w1, 1), (2, w2, -1)):
            A = s.Tr[ph]; R[ph] = np.hstack([A[:n].T @ s.U["J"]*sg*z, A[:n].T @ s.U["M"]*w, A[n:].T @ s.U["t"]*sg*z])/math.sqrt(w)
        Qt, _ = np.linalg.qr(s.T.T); f = lambda x: np.linalg.svd(np.vstack([x, R[2]]), compute_uv=False)[-1]
        return f(R[1]), f(R[1] - Qt @ (Qt.T @ R[1]))


def brute(L, lab, ph):
    """190 の 4 節の字のままの表（総当たり）。lab ＝「中」の線の角の番号。戻り：数える外の節点 → 結び"""
    a, b, sg = L.a, L.b, 1 if ph == 1 else -1                       # ph = 2 は点で折り返す（座標 −j）
    def cin(c):                                                     # 本当の座標の角 c が相の中か
        v = sg*(a*c[0] + b*c[1]); return v < 0 or (v == 0 and (c[0]//b) % L.P in lab)
    from functools import lru_cache
    full = lru_cache(None)(lambda c: all(cin((c[0] + i, c[1] + k)) for i in (0, 1) for k in (0, 1)))
    inn = lru_cache(None)(lambda j: any(full((j[0] + i, j[1] + k)) for i in range(-3, 3) for k in range(-3, 3)))
    OFF = sorted((LAM[max(x, 0, -x - 5)]*LAM[max(y, 0, -y - 5)], max(x, 0, -x - 5) + max(y, 0, -y - 5), x, y) for x in range(-10, 6) for y in range(-10, 6)); out = {}
    for j in L.nodes(0, 3*(a + b)):
        p = (sg*j[0], sg*j[1])
        if inn(p): continue
        for _, _, x, y in OFF:
            if all(inn((p[0] + x + i, p[1] + y + k)) for i in (0, 5) for k in (0, 5)):
                assert all(inn((p[0] + x + i, p[1] + y + k)) for i in range(6) for k in range(6))
                lg = lambda t: [round(math.prod((t - m)/(k - m) for m in range(6) if m != k)) for k in range(6)]
                out[j] = {(sg*(p[0] + x + i), sg*(p[1] + y + k)): u*v for i, u in enumerate(lg(-x)) for k, v in enumerate(lg(-y)) if u*v}; break
    return out


def tools():
    rng = np.random.default_rng(1); print("phi(0), phi(1), phi'(1), KER の和:", phi(0.), phi(1.), phi(1., 1), KER.sum())
    for a, b in ((1, 2), (1, 3), (2, 3), (3, 4), (2, 5), (1, 6)):   # 道具 1：手の表 E_外 と一覧 g を、総当たりの表と照らす
        P = 14 if b < 4 else 6; L = Line(a, b, P, 6); L.setup(); bad = [0, 0, 0, 0]
        x = rng.standard_normal(len(L.free)); Q, _ = np.linalg.qr(L.T.T); y = x - Q @ (Q.T @ x)
        for ph in (1, 2):
            for tr in range(9):
                lab = set() if tr == 0 else {k for k in range(P) if rng.random() < .5} if tr > 1 else set(range(P))
                for iv, v in enumerate((x, y) if ph == 1 else (x,)):
                    val = lambda j: sum(c*v[L.ix[L.red(n)]] for n, c in L.tie(j, ph).items()); e = 0.
                    for j, d in brute(L, lab, ph).items(): e = max(e, abs(val(j) - sum(c*val(n) for n, c in d.items())))
                    if tr == 0 or iv == 1 or ph == 2: bad[0 if tr == 0 else 1 if ph == 2 else 2] = max(bad[0 if tr == 0 else 1 if ph == 2 else 2], e)
                    else: bad[3] = max(bad[3], e)
        print("(%d,%d) 全部外の表の差 %.1e | 縦が勝つ相・勝手な札（g 無し）%.1e | 横が勝つ相・勝手な札、g を 0 にした列 %.1e | 同、0 にしない列（落ちるはず）%.1e" % (a, b, *bad))
    L = Line(1, 2, 14, 13); L.setup(); X = np.array(L.free, float); print("g は 5 次式を消すか:", max(abs(sum(c*n[0]**i*n[1]**k for n, c in g.items())) for g in L.g((2, 2)) for i in range(6) for k in range(6 - i)))
    L = Line(1, 6, 6, 15); L.setup(); print("b = 6a の時 g の直しの跡（0 のはず）:", L.measure()["gJ"])
    for Nc in (15, 30, 45, 60):
        L = Line(2, 3, 10, Nc); L.setup(); o = L.measure(); print("間隔を詰めて落ちる例 r = %.2f: beta0, beta1 = %.4f %.4f, eps_out %.3f" % (L.r, *L.beta(.5), max(o["outJ"], o["outM"])))


def sat():
    """45°：g1・g2 の線に沿う記号を z = 1 で飽和させた行 T~ の、波数ごとの最小の特異値（685_corner45_arb.py の saturate を使う）。元の T と、有限の列の射影の裾の例も"""
    import os; from fractions import Fraction as F                    # flint の要らない部分（lag 〜 saturate の行）の字だけを読む
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "685_corner45_arb.py")).read(); M = {"math": math, "F": F, "LAY": 13}
    exec(src[src.index("def lag(t)"):src.index("def mid(W)")], M)
    G = [M["vec"](M["g1"]), M["vec"](M["g2"])]; U, V, n = M["saturate"](*G); om = np.linspace(0, np.pi, 20001)
    def sv(X):
        Y = []
        for W in X:
            W = np.array([[float(c) for c in p] for p in W]); Y.append(W/np.linalg.norm(W) @ np.exp(-1j*np.outer(np.arange(W.shape[1]), om)))
        A, B = Y; aa, bb, ab = (abs(A)**2).sum(0), (abs(B)**2).sum(0), (A.conj()*B).sum(0); return np.sqrt(np.maximum(0, (aa + bb)/2 - np.sqrt((aa - bb)**2/4 + abs(ab)**2)))
    a, b = sv(G), sv([U, V]); print("割った回数", n, "| 元の T の最小", a.min(), "at", om[a.argmin()], "| 飽和 T~ の最小", b.min(), "at", om[b.argmin()])
    for m in (8, 32): D = np.eye(m + 1)[:-1] - np.eye(m + 1)[1:]; print("例：差の行 m =", m, "射影の端から端の成分 x (m + 1) =", (np.linalg.pinv(D) @ D)[0, -1]*(m + 1))


def run():
    t0 = time.process_time(); print("a b r | eps_out eps_g(本当) eps_tot |c| | m S 数A 数B | beta0 beta1 (w1 = .5; .01; .99)")
    for a, b in ((1, 2), (2, 3), (1, 3), (3, 4), (5, 6), (1, 4), (3, 5), (2, 5)):
        for r in (2.35, 2.41, 3.06):
            P = math.ceil(38/math.hypot(a, b)); P = min(range(P, P + 5), key=lambda p: abs(p*math.hypot(a, b)/round(p*math.hypot(a, b)/r) - r)); L = Line(a, b, P, round(P*math.hypot(a, b)/r)); L.setup(); o = L.measure()
            sc = [min((x for x in (L.schur(nm, w) for w in (3., 5., 7.)) if x), key=lambda x: x[1], default=(9, 9, 0, 0)) for nm in "JM"]; sc = max(sc, key=lambda x: x[1]); B = [L.beta(w) for w in (.5, .01, .99)]
            print("%d %d %.3f | %.3f %.4f %.3f %.1e | %.4f %.4f %d %d | %s" % (a, b, L.r, max(o["outJ"], o["outM"]), max(o["gJ"], o["gM"]), max(o["totJ"], o["totM"]), o["csize"], *sc, "; ".join("%.3f %.3f" % x for x in B)), flush=True)
    print("CPU %.0f s" % (time.process_time() - t0))


def run12():
    """流した後に足した行：(1,2) の S（run では値なし）と、直しの大きさを抑えた時の eps_g"""
    for a, b, P, N in ((1, 2, 17, 16), (2, 3, 11, 17), (1, 3, 13, 17)):
        L = Line(a, b, P, N); L.setup(); v = np.linalg.svd(L.T, compute_uv=False); print("%d %d %.3f | T の特異値 %.1f 〜 %.0f |" % (a, b, L.r, v[-1], v[0]), end=" ")
        for dl in (1e-10, 1e-6, 1e-4, 1e-2): o = L.measure(dl); print("緩め %.0e: eps_g %.5f |c| %.2g;" % (dl, max(o["gJ"], o["gM"]), o["csize"]), end=" ")
        print()
    for r, P in ((2.35, 20), (2.41, 27), (3.06, 26)):
        L = Line(1, 2, P, round(P*math.sqrt(5)/r)); L.setup(); print("1 2 %.3f | 窓: (m, S, 数A, 数B)" % L.r)
        for w, dl in [("priv", 1e-10)] + [(w, 1e-10) for w in (4., 6., 8., 12.)]: print("   ", w, dl, *(nm + " " + ("値なし" if x is None else "%.4f %.4f %d %d" % x) for nm in "JM" for x in (L.schur(nm, w, True, dl),)), flush=True)


if __name__ == "__main__": {"tools": tools, "sat": sat, "run": run, "run12": run12}[sys.argv[1]]()
