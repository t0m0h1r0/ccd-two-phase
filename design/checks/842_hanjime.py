"""842_hanjime.md の照らし。1 コア・数秒。
part1: 力の項の下からの限りの定数 min s1^2/(g s2)（一様な節点・まっすぐな線）。
tools / search: まっすぐな界面で、2 つの結びの表の共通の空間が K* の積率を取れるか。
example: 解ける例。使い方: python 842_hanjime.py part1|tools|search|search2|search3|example
"""
import sys
import numpy as np


def phihat(w):
    """φ̃ のフーリエ変換 S^6 (w^-6 - w^-4/60)、S = 2 sin(w/2)。w=0 で 1。"""
    w = np.asarray(w, float)
    out = np.ones_like(w)
    nz = np.abs(w) > 1e-3
    S = 2 * np.sin(w[nz] / 2)
    out[nz] = S**6 * (w[nz] ** -6 - w[nz] ** -4 / 60)
    return out


def symbols(om, K=400):
    k = np.arange(-K, K + 1)
    W = om[:, None] + 2 * np.pi * k[None, :]
    F = phihat(W) ** 2
    return F.sum(1), (W**2 * F).sum(1), (W**4 * F).sum(1)


def part1():
    # 道具の行：節点の値 8/15, 2/9, 1/90 を逆変換で出す
    w = np.linspace(-400, 400, 800001)
    f = phihat(w)
    for x, ref in ((0, 8 / 15), (1, 2 / 9), (2, 1 / 90), (3, 0.0)):
        v = np.trapezoid(f * np.cos(w * x), w) / (2 * np.pi)
        print(f"phi({x}) = {v:.6f}  ref {ref:.6f}")
    om = np.linspace(1e-2, np.pi, 4000)
    g, s1, s2 = symbols(om)
    r = s1**2 / (g * s2)
    print("min g =", g.min(), " min s1^2/(g s2) =", r.min(), "at omega/pi =", om[r.argmin()] / np.pi)


def phi(x, d=0):
    """φ̃ = B + B''/60（B = 5 次の B スプライン）。d = 0, 1, 2 階の微分。"""
    from math import comb, factorial
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    for k in range(7):
        t = np.clip(x + 3 - k, 0, None)
        c = (-1) ** k * comb(6, k)
        out += c * t ** (5 - d) / factorial(5 - d)
        out += c * t ** (3 - d) * (t > 0) / factorial(3 - d) / 60
    return np.where(np.abs(x) < 3, out, 0.0)


LAM = (1, 63, 321, 1023, 2561, 5503)


def lagr(t):
    """節点 0..5 の 5 次 Lagrange の係数（点 t）。"""
    return np.array([np.prod([(t - m) / (k - m) for m in range(6) if m != k]) for k in range(6)])


class Strip:
    """まっすぐな界面 d·s（d = (p, q) の整数の向き、原点を通る）。線に沿って P·d で周期。
    線の上の格子の角の札（中 L か 外 H か）を好きに置く。結びは 190 の 4 節の字のとおり。"""

    def __init__(s, d, P, Nc, s0=0.0, D=7):
        s.d, s.P, s.Nc, s.D = d, P, Nc, D
        s.T = (P * d[0], P * d[1])
        s.len = P * np.hypot(*d)
        s.t = np.array(d) / np.hypot(*d)
        s.n = np.array([-s.t[1], s.t[0]])
        s.r = s.len / Nc
        s.s0 = s0
        R = range(-D * 3 - 3 * max(map(abs, s.T)), D * 3 + 3 * max(map(abs, s.T)))
        s.cells = [(i, j) for i in R for j in R if s.red((i, j)) == (i, j)
                   and min(abs(s.dist((i + a, j + b))) for a in (0, 1) for b in (0, 1)) <= D]

    def dist(s, x):
        return (-s.d[1] * x[0] + s.d[0] * x[1]) / np.hypot(*s.d)

    def red(s, x):
        k = (x[0] * s.T[0] + x[1] * s.T[1]) // (s.T[0] ** 2 + s.T[1] ** 2)
        return (x[0] - k * s.T[0], x[1] - k * s.T[1])

    def side(s, x, lab):
        """角 x の相：-1 = L, +1 = H。線の上は札 lab（周期 P の列）。"""
        v = -s.d[1] * x[0] + s.d[0] * x[1]
        if isinstance(lab, int):      # 対照：線を法線の向きに lab だけずらした表（線の上の角は L）
            return 1 if v > lab else -1
        if v:
            return 1 if v > 0 else -1
        k = x[0] // s.d[0] if s.d[0] else x[1] // s.d[1]
        return lab[k % s.P]

    def table(s, ph, lab):
        """相 ph の結び {外の節点: [(内の節点, 係数)]}。"""
        from functools import lru_cache

        @lru_cache(None)
        def unc(c):
            return all(s.side((c[0] + a, c[1] + b), lab) == ph for a in (0, 1) for b in (0, 1))

        @lru_cache(None)
        def inn(x):
            return any(unc((x[0] + a, x[1] + b)) for a in range(-3, 3) for b in range(-3, 3))

        @lru_cache(None)
        def blk(l):
            return all(inn((l[0] + a, l[1] + b)) for a in range(6) for b in range(6))

        out = {}
        for x in s.nodes[ph]:
            if inn(x):
                continue
            best = None
            for a in range(-10, 6):
                for b in range(-10, 6):
                    dx, dy = max(a, 0, -a - 5), max(b, 0, -b - 5)
                    key = (LAM[dx] * LAM[dy], dx + dy, a, b)
                    if (best is None or key < best) and blk((x[0] + a, x[1] + b)):
                        best = key
            a, b = best[2:]
            cx, cy = lagr(-a), lagr(-b)
            out[x] = [(s.red((x[0] + a + i, x[1] + b + j)), cx[i] * cy[j])
                      for i in range(6) for j in range(6) if cx[i] * cy[j]]
        return out

    def build(s, q=8):
        g, w = np.polynomial.legendre.leggauss(q)
        g, w = (g + 1) / 2, w / 2
        s.nodes, s.idx, s.M = {}, {}, {}
        gx, gy = [a.ravel() for a in np.meshgrid(g, g, indexing="ij")]
        ww = np.outer(w, w).ravel()
        ks = np.arange(-2, 4)
        f = [np.array([phi(gg - k, e) for k in ks]) for e in (0, 1) for gg in (gx, gy)]
        fx, fy, dfx, dfy = f
        U = np.einsum("iq,jq->ijq", fx, dfy).reshape(36, -1)
        V = -np.einsum("iq,jq->ijq", dfx, fy).reshape(36, -1)
        for ph in (-1, 1):
            nd, loc = {}, []
            for c in s.cells:
                m = ph * (s.dist((c[0] + gx, c[1] + gy))) > 0
                if not m.any():
                    continue
                ids = [nd.setdefault(s.red((c[0] + a, c[1] + b)), len(nd)) for a in ks for b in ks]
                loc.append((ids, m))
            s.nodes[ph], s.idx[ph] = list(nd), nd
            M = np.zeros((len(nd),) * 2)
            for ids, m in loc:
                W = ww * m
                np.add.at(M, np.ix_(ids, ids), (U * W) @ U.T + (V * W) @ V.T)
            s.M[ph] = M
        # 線の上の積率：節点の区間 1 つを 10 に割って Gauss 6 点（格子の線の折れは厳密でない）
        g, w = np.polynomial.legendre.leggauss(6)
        ns = 12 * s.Nc
        sig = ((np.arange(ns)[:, None] + (g + 1) / 2) / 12).ravel()
        ws = np.tile(w / 2 / 12, ns)
        per = lambda y: (y + s.Nc / 2) % s.Nc - s.Nc / 2
        m = np.arange(s.Nc)[:, None]
        ph1 = phi(per(sig - m), 1) * ws          # φ_m' dσ
        mu1 = phi(per(sig - m - .5), 1) * ws     # μ_m' dσ
        ph0 = phi(per(sig - m)) * ws * s.r       # φ_m ds
        X = np.outer(sig * s.r + s.s0, s.t)
        s.tr = {}
        for p in (-1, 1):
            Psi = np.zeros((len(sig), len(s.nodes[p])))
            Dn = np.zeros_like(Psi)
            c = np.floor(X).astype(int)
            for a in ks:
                for b in ks:
                    ids = [s.idx[p].get(s.red((i + a, j + b)), -1) for i, j in c]
                    ids = np.array(ids)
                    x, y = X[:, 0] - c[:, 0] - a, X[:, 1] - c[:, 1] - b
                    ok = ids >= 0
                    r = np.arange(len(sig))
                    np.add.at(Psi, (r[ok], ids[ok]), (phi(x) * phi(y))[ok])
                    np.add.at(Dn, (r[ok], ids[ok]),
                              (s.n[0] * phi(x, 1) * phi(y) + s.n[1] * phi(x) * phi(y, 1))[ok])
            s.tr[p] = (ph1 @ Psi, mu1 @ Psi, ph0 @ Dn)
        # b ∈ V の H^{1/2} の重み：|k| を係数の巡回行列で
        G = (phi(per(sig - m)) * ws * s.r) @ phi(per(sig - m)).T
        F = np.fft.fft(np.eye(s.Nc))
        k = np.abs(np.fft.fftfreq(s.Nc) * 2 * np.pi / s.r)
        s.B = np.real(F.conj().T @ np.diag(k * np.real(np.fft.fft(G[0]))) @ F) / s.Nc

    def ties(s, ph, labs):
        rows = []
        for lab in labs:
            for x, c in s.table(ph, lab).items():
                v = np.zeros(len(s.nodes[ph]))
                v[s.idx[ph][x]] = -1
                for y, a in c:
                    v[s.idx[ph][y]] += a
                rows.append(v / np.linalg.norm(v))
        return np.array(rows).reshape(-1, len(s.nodes[ph]))

    def beta(s, labs, wL=.5, rho=(1., 1.), full=False):
        """min_b sup_v ⟨b, {v·n}_w⟩/(‖b‖_{H^1/2}‖v‖)。v は labs の全部の表と跳びの積率 0 を満たす。"""
        Q, cnt = {}, {}
        for i, p in enumerate((-1, 1)):
            C = s.ties(p, labs)
            _, sv, Vt = np.linalg.svd(C, full_matrices=True)
            rk = int((sv > 1e-9).sum())
            sv = np.append(sv, np.inf) if rk == 0 else sv
            Q[p] = Vt[rk:].T
            cnt[p] = (rk, len(s.ties(p, labs[:1])), sv[rk - 1])
        n1 = Q[-1].shape[1]
        S = np.zeros((n1 + Q[1].shape[1],) * 2)
        S[:n1, :n1] = rho[0] * Q[-1].T @ s.M[-1] @ Q[-1]
        S[n1:, n1:] = rho[1] * Q[1].T @ s.M[1] @ Q[1]
        w = (wL, 1 - wL)
        A = np.hstack([w[i] * s.tr[p][0] @ Q[p] for i, p in enumerate((-1, 1))])
        C = np.vstack([np.hstack([-p * s.tr[p][j] @ Q[p] for p in (-1, 1)]) for j in (1, 2)])
        ev, U = np.linalg.eigh(S)
        keep = ev > 1e-10 * ev[-1]
        L = U[:, keep] / np.sqrt(ev[keep])
        A, C = A @ L, C @ L
        _, sc, Vc = np.linalg.svd(C, full_matrices=False)
        Vc = Vc[sc > 1e-9 * sc[0]]
        A = A - (A @ Vc.T) @ Vc
        K = A @ A.T
        # 平均 0 の b の上の一般固有値
        Z = np.linalg.qr(np.eye(s.Nc)[:, 1:] - 1. / s.Nc)[0]
        Li = np.linalg.inv(np.linalg.cholesky(Z.T @ s.B @ Z))
        e, W = np.linalg.eigh(Li @ Z.T @ K @ Z @ Li.T)
        W = Li.T @ W
        return (np.sqrt(max(e[0], 0)), cnt, sc[sc > 1e-9 * sc[0]][-1] / sc[0], Z @ W[:, 0]) if full \
            else np.sqrt(max(e[0], 0))


def tools():
    """道具の行：基底、結びの表が 5 次式を写す事、流れ関数 1 次式（一様な流れ）、対照の表 1 つ。"""
    print("phi(0,1,2) =", phi(np.array([0., 1, 2])), " phi' =", phi(np.array([0., 1, 2]), 1))
    s = Strip((2, 1), 12, 10)
    s.build()
    lab = [1, -1, -1, 1] * 3
    for ph in (-1, 1):
        t = s.table(ph, lab)
        err = 0
        for x, c in t.items():
            f = lambda y: ((y[0] - x[0]) / 3) ** 5 * 1. + ((y[1] - x[1]) / 3) ** 4 * ((y[0] - x[0]) / 3) + 1
            # 周期で畳んだ節点を戻して読む
            v = 0
            for y, a in c:
                k = min(range(-2, 3), key=lambda k: abs(y[0] + k * s.T[0] - x[0]) + abs(y[1] + k * s.T[1] - x[1]))
                v += a * f((y[0] + k * s.T[0], y[1] + k * s.T[1]))
            err = max(err, abs(v - f(x)))
        print("phase", ph, "ties", len(t), " degree-5 reproduction err", err)
    print("beta one table", s.beta([lab]), " same table twice", s.beta([lab, lab]))


def search(seed=0, n=12):
    rng = np.random.default_rng(seed)
    cases = [((1, 0), 14, 5), ((1, 0), 14, 6), ((1, 1), 10, 5), ((1, 1), 10, 6), ((2, 1), 6, 5),
             ((3, 1), 4, 5), ((3, 2), 4, 6), ((4, 1), 4, 6)]
    for d, P, Nc in cases:
        for s0 in (0., .5 * P * np.hypot(*d) / Nc):
            s = Strip(d, P, Nc, s0)
            s.build()
            allL, allH = [-1] * P, [1] * P
            alt, alt2 = [(-1) ** k for k in range(P)], [-(-1) ** k for k in range(P)]
            half = [-1] * (P // 2) + [1] * (P - P // 2)
            one = min(s.beta([l]) for l in (allL, allH, half))
            res = [("LL|HH", s.beta([allL, allH])), ("half|flip", s.beta([half, [-v for v in half]])),
                   ("alt|flip", s.beta([alt, alt2]))]
            o2, worst = one, 9.
            for _ in range(n):
                a, b = (list(rng.choice([-1, 1], P)) for _ in range(2))
                o2 = min(o2, s.beta([a]), s.beta([b]))
                worst = min(worst, s.beta([a, b]))
            print(d, "P", P, "Nc", Nc, f"r {s.r:.3f} s0 {s0:.2f} | one table min {o2:.4f} | two:",
                  " ".join(f"{k} {v:.4f}" for k, v in res), f"rand min {worst:.4f}", flush=True)


def search2(seed=1, n=12):
    """r の両端、K* の重み、密度比、傾き。比 = 2 つの表の最小 / 1 つの表の最小。終わりに対照。"""
    rng = np.random.default_rng(seed)
    for d, P, Nc in [((1, 0), 12, 5), ((1, 0), 15, 5), ((1, 1), 10, 6), ((1, 1), 13, 6), ((2, 1), 8, 6),
                     ((3, 1), 6, 7), ((3, 2), 5, 6), ((5, 2), 3, 6)]:
        s = Strip(d, P, Nc, .3)
        s.build()
        for wL, rho in ((.5, (1., 1.)), (1., (1., 1.)), (0., (1., .01)), (.99, (1., .01))):
            o, t = 9., 9.
            for k in range(n):
                a, b = (list(rng.choice([-1, 1], P)) for _ in range(2))
                if k == 0:
                    a, b = [-1] * P, [1] * P
                if k == 1:
                    a = [(-1) ** j for j in range(P)]
                    b = [-v for v in a]
                o, t = min(o, s.beta([a], wL, rho), s.beta([b], wL, rho)), min(t, s.beta([a, b], wL, rho))
            print(d, f"r {s.r:.3f} wL {wL} rho {rho} one {o:.4f} two {t:.4f} ratio {t / o:.3f}", flush=True)
    for d, P, Nc, ms in (((1, 0), 14, 6, (0, 1, 2, 3)), ((1, 1), 10, 6, (0, 1, 2, 3, 4))):
        s = Strip(d, P, Nc, .3)
        s.build()
        print("control", d, "tables from lines shifted by +-m corner rows:",
              " ".join(f"m={m}: {s.beta([-m, m]):.4f}" for m in ms), flush=True)


def search3():
    """小さい周期で札の組を全部。続けて、道具が「取れない」を見分ける対照（曲線の節点を細かくする）。"""
    from itertools import product
    for d, P, Nc in [((2, 1), 4, 3), ((3, 1), 3, 4), ((3, 2), 3, 4), ((1, 1), 5, 3)]:
        s = Strip(d, P, Nc, .3)
        s.build()
        L = [list(v) for v in product((-1, 1), repeat=P)]
        o = min(s.beta([a]) for a in L)
        t = min((s.beta([a, b]), a, b) for i, a in enumerate(L) for b in L[i + 1:])
        print(d, f"r {s.r:.3f} all pairs {len(L) * (len(L) - 1) // 2}: one {o:.4f} two {t[0]:.4f} at", t[1], t[2], flush=True)
    for d, P, Ncs in [((1, 0), 14, (6, 9, 12, 14, 18, 24)), ((1, 1), 10, (6, 9, 12, 14, 18, 24))]:
        a, b = [-1] * P, [1] * P
        for Nc in Ncs:
            s = Strip(d, P, Nc, .3)
            s.build()
            print("control", d, f"r {s.r:.3f} one {s.beta([a]):.4f} two {s.beta([a, b]):.4f}", flush=True)


def example():
    """7 節の例：速度 R^2、φ = (1,1)、段の空間が e1, e2 と交互、終わりの空間 R^2、2(e-u).v + τγνbar φ.v = 0。
    中点は陰（νbar = ν + τφ.e/2）。2 歩の写しの固有値と、始めの値ごとの E = |u|^2/2 + γν^2/2。"""
    for tg in (.5, .05):
        tau, gam = tg, 1.
        phi_ = np.array([1., 1.])

        def step(x, v):
            u, nu = x[:2], x[2]
            f = phi_ @ v
            a = (2 * u @ v - tau * gam * nu * f) / (2 + tau ** 2 * gam * f ** 2 / 2)
            return np.array([*(2 * a * v - u), nu + tau * f * a])
        e = np.eye(3)
        M = [np.array([step(c, np.eye(2)[k]) for c in e]).T for k in (0, 1)]
        T2 = M[1] @ M[0]
        T1 = M[0] @ M[0]
        c = tau * gam / 2
        print(f"tau {tg}: |eig| two tables", np.round(np.abs(np.linalg.eigvals(T2)), 12), "eig", np.round(np.linalg.eigvals(T2), 5))
        print("   fixed vector (c,-c,1) ->", np.array(T2 @ [c, -c, 1]) - [c, -c, 1])
        for nm, x0 in (("u=0", [0, 0, 1.]), ("fixed", [c, -c, 1.])):
            x = np.array(x0)
            s2 = 0
            Ed = []
            for n in range(4000):
                x = M[n % 2] @ x
                s2 += tau * x[2] ** 2
                Ed.append(x[:2] @ x[:2] / 2 + gam * x[2] ** 2 / 2)
            print(f"   {nm}: mean nu^2 {s2 / (4000 * tau):.4f}, energy min/max {min(Ed):.6f} {max(Ed):.6f}")


if __name__ == "__main__":
    globals()[sys.argv[1]]()
