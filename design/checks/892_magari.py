"""892_magari.md の照らし：閉じた曲線（円・楕円）で、2 つの結びの表の共通の空間が K* の積率を取れるか。
長さの単位は格子の幅。使い方: python 892_magari.py tools|tools2
|search <出力 JSONL> <CPU 秒> <R/h:軸の比:置き方の数> ...|climb（同じ引数）|summary <JSONL> ...
"""
import importlib.util
import json
import os
import sys
import time
import numpy as np
from functools import lru_cache

_f = os.path.join(os.path.dirname(os.path.abspath(__file__)), "842_hanjime.py")
_s = importlib.util.spec_from_file_location("hanjime", _f)
H = importlib.util.module_from_spec(_s)
_s.loader.exec_module(H)
phi, lagr, LAM = H.phi, H.lagr, H.LAM
KS = np.arange(-2, 4)


class Outside(Exception):
    """内の 6x6 のブロックが無い（190 の「仕様の外」）か、帯の外の節点に結ばれる。"""


class Geo:
    """曲線 1 本。cells・red・sd（符号つきの距離、外が正）・X(s)・T(s)（弧長）・unc(c, ph, lab) を子が与える。"""

    def build(s, q=8, ns=12):
        g, w = np.polynomial.legendre.leggauss(q)
        g, w = (g + 1) / 2, w / 2
        gx, gy = [a.ravel() for a in np.meshgrid(g, g, indexing="ij")]
        ww = np.outer(w, w).ravel()
        fx, fy, dfx, dfy = [np.array([phi(gg - k, e) for k in KS]) for e in (0, 1) for gg in (gx, gy)]
        U = np.einsum("iq,jq->ijq", fx, dfy).reshape(36, -1)
        V = -np.einsum("iq,jq->ijq", dfx, fy).reshape(36, -1)
        C = np.array(s.cells)
        SD = s.sd(C[:, :1] + gx, C[:, 1:] + gy)
        s.nodes, s.idx, s.M = {}, {}, {}
        for ph in (-1, 1):
            nd, loc = {}, []
            for c, sd in zip(s.cells, SD):
                m = ph * sd > 0
                if not m.any():
                    continue
                ids = np.array([nd.setdefault(s.red((c[0] + a, c[1] + b)), len(nd)) for a in KS for b in KS])
                loc.append((ids, ww * m))
            s.nodes[ph], s.idx[ph] = list(nd), nd
            M = np.zeros((len(nd),) * 2)
            for ids, W in loc:
                np.add.at(M, np.ix_(ids, ids), (U * W) @ U.T + (V * W) @ V.T)
            s.M[ph] = M
        g, w = np.polynomial.legendre.leggauss(6)
        n = ns * s.Nc
        sig = ((np.arange(n)[:, None] + (g + 1) / 2) / ns).ravel()
        ws = np.tile(w / 2 / ns, n)
        per = lambda y: (y + s.Nc / 2) % s.Nc - s.Nc / 2
        m = np.arange(s.Nc)[:, None]
        ph1, mu1 = phi(per(sig - m), 1) * ws, phi(per(sig - m - .5), 1) * ws
        ph0 = phi(per(sig - m)) * ws * s.r
        X, T = s.X(sig * s.r), s.T(sig * s.r)
        nx, ny = -T[:, 1], T[:, 0]
        c = np.floor(X).astype(int)
        s.tr = {}
        for p in (-1, 1):
            Psi = np.zeros((len(sig), len(s.nodes[p])))
            Dn = np.zeros_like(Psi)
            for a in KS:
                for b in KS:
                    ids = np.array([s.idx[p].get(s.red((i + a, j + b)), -1) for i, j in c])
                    x, y = X[:, 0] - c[:, 0] - a, X[:, 1] - c[:, 1] - b
                    r = np.nonzero(ids >= 0)[0]
                    np.add.at(Psi, (r, ids[r]), (phi(x) * phi(y))[r])
                    np.add.at(Dn, (r, ids[r]), (nx * phi(x, 1) * phi(y) + ny * phi(x) * phi(y, 1))[r])
            s.tr[p] = (ph1 @ Psi, mu1 @ Psi, ph0 @ Dn)
        G = (phi(per(sig - m)) * ws * s.r) @ phi(per(sig - m)).T
        F = np.fft.fft(np.eye(s.Nc))
        k = np.abs(np.fft.fftfreq(s.Nc) * 2 * np.pi / s.r)
        s.B = np.real(F.conj().T @ np.diag(k * np.real(np.fft.fft(G[0]))) @ F) / s.Nc

    def table(s, ph, lab):
        unc = lru_cache(None)(lambda c: s.unc(c, ph, lab))
        inn = lru_cache(None)(lambda x: any(unc((x[0] + a, x[1] + b)) for a in range(-3, 3) for b in range(-3, 3)))
        blk = lru_cache(None)(lambda l: all(inn((l[0] + a, l[1] + b)) for a in range(6) for b in range(6)))
        out = {}
        for x in s.nodes[ph]:
            if inn(x):
                continue
            for a, b in ORDER:
                if blk((x[0] + a, x[1] + b)):
                    break
            else:
                raise Outside("block")
            cx, cy = lagr(-a), lagr(-b)
            out[x] = [(s.red((x[0] + a + i, x[1] + b + j)), cx[i] * cy[j]) for i in range(6) for j in range(6) if cx[i] * cy[j]]
            if any(y not in s.idx[ph] for y, _ in out[x]):
                raise Outside("band")
        return out

    def beta(s, labs, wL=.5, rho=(1., 1.), info=False):
        """1 つめの表で外の節点を消し、2 つめの表は残りの行として課す。842 の Strip.beta と同じ量。"""
        R_, A_, C_, S_, gap = [], [], [], [], []
        for i, p in enumerate((-1, 1)):
            t = [s.table(p, l) for l in labs]
            ix, nn = s.idx[p], len(s.nodes[p])
            inn = np.array([k for k, y in enumerate(s.nodes[p]) if y not in t[0]])
            out = np.array([ix[x] for x in t[0]], int)
            W = np.zeros((len(out), nn))
            for k, c in enumerate(t[0].values()):
                for y, v in c:
                    W[k, ix[y]] += v
            W = W[:, inn]                   # 外の値 = W @ 内の値
            red = lambda m: m[:, inn] + m[:, out] @ W
            rows = [np.zeros((0, len(inn)))]
            for t2 in t[1:]:
                m = np.zeros((len(t2), nn))
                for k, (x, c) in enumerate(t2.items()):
                    m[k, ix[x]] = -1
                    for y, v in c:
                        m[k, ix[y]] += v
                rows.append(red(m / np.linalg.norm(m, axis=1, keepdims=True)))
            rows = np.vstack(rows)
            rows = rows[np.abs(rows).max(1) > 1e-11] if len(rows) else rows
            S = rho[i] * red(red(s.M[p]).T)
            d = np.argmax(np.diag(S))       # ψ の定数を止める
            k = np.arange(len(inn)) != d
            S, rows, tr = S[np.ix_(k, k)], rows[:, k], [red(m)[:, k] for m in s.tr[p]]
            D = 1 / np.sqrt(np.diag(S))
            L = np.linalg.cholesky(D[:, None] * S * D)
            cut = np.cumsum([len(rows)] + [len(m) for m in tr])[:-1]
            r_, a_, n_, t_ = np.split(np.linalg.solve(L, D[:, None] * np.vstack([rows, *tr]).T).T, cut)
            R_.append(r_), A_.append((wL, 1 - wL)[i] * a_), C_.append(np.vstack([-p * n_, -p * t_]))
        z = np.zeros
        nl, nh = R_[0].shape[1], R_[1].shape[1]
        nm = lambda m: m / np.maximum(np.linalg.norm(m, axis=1, keepdims=True), 1e-300)
        C = np.vstack([np.hstack(C_) / np.linalg.norm(np.hstack(C_), axis=1).max(), np.hstack([nm(R_[0]), z((len(R_[0]), nh))]),
                       np.hstack([z((len(R_[1]), nl)), nm(R_[1])])])
        A = np.hstack(A_)
        _, sc, Vc = np.linalg.svd(C, full_matrices=False)
        keep = sc > 1e-8 * sc[0]
        A = A - (A @ Vc[keep].T) @ Vc[keep]
        Z = np.linalg.qr(np.eye(s.Nc)[:, 1:] - 1. / s.Nc)[0]
        Li = np.linalg.inv(np.linalg.cholesky(Z.T @ s.B @ Z))
        e = np.linalg.eigvalsh(Li @ Z.T @ (A @ A.T) @ Z @ Li.T)
        b = float(np.sqrt(max(e[0], 0)))
        if info:
            return b, dict(extra=[len(r) for r in R_], kept=float(sc[keep][-1] / sc[0]), dropped=float((sc[~keep].max() if (~keep).any() else 0) / sc[0]), n=nl + nh)
        return b


ORDER = sorted(((a, b) for a in range(-10, 6) for b in range(-10, 6)),
               key=lambda t: (LAM[max(t[0], 0, -t[0] - 5)] * LAM[max(t[1], 0, -t[1] - 5)],
                              max(t[0], 0, -t[0] - 5) + max(t[1], 0, -t[1] - 5), t[0], t[1]))


class Line(Geo):
    """曲がり 0：842 の Strip と同じ線・同じ札。"""

    def __init__(s, *a, **k):
        s.o = H.Strip(*a, **k)
        s.cells, s.red, s.Nc, s.r = s.o.cells, s.o.red, s.o.Nc, s.o.r
        s.sd = lambda x, y: s.o.dist((x, y))
        s.X = lambda t: np.outer(t + s.o.s0, s.o.t)
        s.T = lambda t: np.tile(s.o.t, (len(t), 1))
        s.unc = lambda c, ph, lab: all(s.o.side((c[0] + a, c[1] + b), lab) == ph for a in (0, 1) for b in (0, 1))


class Oval(Geo):
    """楕円（円）：中心 ctr、同じ面積の円の半径 R、軸の比 al、傾き rot。lab は δ(x, y)（法線の向きのずれ）の関数。"""

    def __init__(s, R, Nc, ctr=(0., 0.), al=1., rot=0., D=7):
        s.a, s.b, s.ctr, s.D = R * al ** .5, R * al ** -.5, np.array(ctr, float), D
        s.c, s.s_ = np.cos(rot), np.sin(rot)
        th = np.linspace(0, 2 * np.pi, 65537)
        g, w = np.polynomial.legendre.leggauss(5)
        sp_ = lambda t: np.hypot(s.a * np.sin(t), s.b * np.cos(t))
        dt = th[1]
        L = np.concatenate([[0], np.cumsum((sp_(th[:-1, None] + dt * (g + 1) / 2) * w / 2 * dt).sum(1))])
        s.len, s.Nc, s.r = L[-1], Nc, L[-1] / Nc
        s.th = lambda t: np.interp(t % s.len, L, th)
        P = s.X(np.linspace(0, s.len, 2001)[:-1])
        s.kmax = al ** 1.5 / R
        m = int(np.ceil(s.a + D + 3))
        c0 = np.floor(s.ctr).astype(int)
        i, j = [v.ravel() for v in np.meshgrid(np.arange(-m, m + 2) + c0[0], np.arange(-m, m + 2) + c0[1], indexing="ij")]
        d = np.min([np.hypot(i[:, None] - q[:, 0], j[:, None] - q[:, 1]).min(1) for q in np.split(P, 8)], axis=0)
        near = {(x, y) for x, y, k in zip(i, j, d) if k <= D}
        s.cells = [(x, y) for x, y in zip(i.tolist(), j.tolist())
                   if any((x + a, y + b) in near for a in (0, 1) for b in (0, 1))]
        e = np.linspace(0, 1, 17)
        o = np.zeros_like(e)
        s.ex, s.ey = np.r_[e, e, o, o + 1], np.r_[o, o + 1, e, e]
        s.red = lambda x: x

    def X(s, t):
        q = s.th(t)
        x, y = s.a * np.cos(q), s.b * np.sin(q)
        return np.c_[s.c * x - s.s_ * y, s.s_ * x + s.c * y] + s.ctr

    def T(s, t):
        q = s.th(t)
        x, y = -s.a * np.sin(q), s.b * np.cos(q)
        v = np.hypot(x, y)
        return np.c_[s.c * x - s.s_ * y, s.s_ * x + s.c * y] / v[:, None]

    def loc(s, x, y):
        x, y = x - s.ctr[0], y - s.ctr[1]
        return s.c * x + s.s_ * y, -s.s_ * x + s.c * y

    def sd(s, x, y):
        """1 次の近似の距離（円では厳密。符号はいつも厳密）。"""
        x, y = s.loc(x, y)
        g = np.hypot(x / s.a, y / s.b)
        return g * (g - 1) / np.maximum(np.hypot(x / s.a ** 2, y / s.b ** 2), 1e-12) - 1e-9 * (g < 1e-9)

    def unc(s, c, ph, lab):
        x, y = c[0] + s.ex, c[1] + s.ey
        return bool((ph * (s.sd(x, y) - lab(x, y)) > 0).all())


def fields(kind, dm, rng):
    """表の組（δ の関数 2 つ）。dm = δ_max。"""
    if kind == "const":
        return (lambda x, y: dm), (lambda x, y: -dm)
    if kind == "shift":      # 平行移動 ±dm·e
        t = rng.uniform(0, 2 * np.pi)

        def mk(sg):
            def f(x, y):
                a = np.arctan2(y - f.ctr[1], x - f.ctr[0])
                return sg * dm * np.cos(a - t)
            return f
        return mk(1), mk(-1)
    # 角ごと：点に一番近い格子の角の符号で決める
    z = rng.choice([-1., 1.], (2, 64, 64))
    par = np.add.outer(np.arange(64), np.arange(64)) % 2 * 2. - 1
    pick = lambda t: (lambda x, y: dm * t[np.rint(x).astype(int) % 64, np.rint(y).astype(int) % 64])
    return {"alt": (pick(par), pick(-par)), "flip": (pick(z[0]), pick(-z[0])), "rand": (pick(z[0]), pick(z[1]))}[kind]


WTS = {"1": (.5, (1., 1.)), "100": (1 / 101, (.01, 1.))}


def pair(g, kind, dm, rng, wt):
    f = fields(kind, dm, rng)
    for k in f:
        k.ctr = g.ctr
    b = [g.beta([k], *WTS[wt]) for k in f]
    b2, inf = g.beta(list(f), *WTS[wt], info=True)
    return min(b), b2, inf


def tools():
    print("1. 曲がり 0：842 の台本の値 と この台本の値")
    rng = np.random.default_rng(0)
    for d, P, Nc, s0 in [((1, 0), 14, 6, 0.), ((1, 1), 10, 6, .3), ((2, 1), 6, 5, 0.)]:
        g = Line(d, P, Nc, s0)
        g.o.build(), g.build()
        for wL, rho in ((.5, (1., 1.)), (1 / 101, (.01, 1.))):
            for k in range(3):
                a, b = ([-1] * P, [1] * P) if k == 0 else (list(rng.choice([-1, 1], P)) for _ in range(2))
                o = [g.o.beta([a], wL, rho), g.o.beta([a, b], wL, rho)]
                n = [g.beta([a], wL, rho), g.beta([a, b], wL, rho)]
                print(d, f"r {g.r:.3f} wL {wL:.3f} old {o[0]:.6f} {o[1]:.6f}  new-old {n[0] - o[0]:.1e} {n[1] - o[1]:.1e}  ratio {n[1] / n[0]:.4f}", flush=True)


def tools2():
    """2. 結びの表が crest/step の build_ext と同じ物か。3. 積分の点・帯の幅を替える。4. 対照：節点を (N) の外まで細かくする。"""
    src = open(os.path.join(os.path.dirname(_f), "../../crest/step/r2space.py")).read()
    ns = dict(np=np)
    exec(src[src.index("from fractions import"):src.index("def kernel_ext")], ns)
    zero = lambda x, y: 0. * x
    for R, al, rot, ctr in [(6, 1., 0., (12.3, 12.1)), (6, 2., .5, (12.3, 11.7)), (9, 1.2, .8, (18., 18.))]:
        g = Oval(R, 16, ctr, al, rot, D=9)
        g.build()
        N = 4 * R
        S = type("S", (), {})()
        q = (np.arange(8) + .5) / 8
        cells = [(i, j) for i in range(N) for j in range(N)]
        S.N, S.PAD, S.cut = N, 1, [c for c in cells if not (g.unc(c, 1, zero) or g.unc(c, -1, zero))]
        S.pts, S.nodes, S.off, n = {}, {}, {}, 0
        for ph, k in (("L", -1), ("H", 1)):
            P = np.array([(i + a, j + b) for i, j in cells for a in q for b in q])
            P = P[k * g.sd(P[:, 0], P[:, 1]) > 0]
            S.pts[ph] = (P[:, 0] / N, P[:, 1] / N, None)
            S.nodes[ph] = {x: m for m, x in enumerate(sorted({(x[0] % N, x[1] % N) for x in g.nodes[k]}))}
            S.off[ph] = n
            n += len(S.nodes[ph]) + (2 if ph == "H" else 0)
        S.ndof = n
        E = ns["build_ext"](S)[0]
        err = cnt = 0
        for ph, k in (("L", -1), ("H", 1)):
            t = g.table(k, zero)
            f = np.random.default_rng(1).standard_normal((N, N))
            x = np.zeros(n)         # 内の節点に乱数を置いて、外の値を比べる
            for y, m in S.nodes[ph].items():
                x[S.off[ph] + m] = f[y]
            inner = np.nonzero((E != 0).sum(1) == 1)[0]
            col = {np.nonzero(E[m])[0][0]: m for m in inner}
            v = E @ np.array([x[col[c]] for c in range(E.shape[1])])
            for y, c in t.items():
                w = sum(a * f[z[0] % N, z[1] % N] for z, a in c)
                err, cnt = max(err, abs(w - v[S.off[ph] + S.nodes[ph][(y[0] % N, y[1] % N)]]) / (1 + abs(w))), cnt + 1
        print("2.", R, al, "ties", cnt, "max rel diff", err, flush=True)
    for q, m, D in ((8, 12, 7), (16, 12, 7), (24, 12, 7), (8, 24, 7), (8, 12, 9)):
        r = []
        for R, al in ((6, 1.), (6, 2.), (3, 1.)):
            g = Oval(R, round(8 * R / 3), (.1, .2), al, .3, D)
            g.build(q, m)
            for wt in WTS:
                r += pair(g, "flip", 1 / R, np.random.default_rng(3), wt)[:2]
        print("3. q", q, "ns", m, "D", D, " ".join(f"{v:.5f}" for v in r), flush=True)
    for Nc in (16, 24, 32, 38, 48, 60):
        g = Oval(6, Nc, (.1, .2))
        g.build()
        print("4. control R 6", f"r {g.r:.3f}", " ".join("%.5f" % v for v in pair(g, "const", 1 / 6, np.random.default_rng(3), "1")[:2]), flush=True)


KINDS = ("const", "shift", "alt", "flip", "rand")


def search(out, budget, *groups):
    """groups = "R:al:置き方の数"。1 行 = 1 組。budget は CPU 秒（越えたら次の置き方に入らない）。"""
    done = {tuple(json.loads(l)["key"]) for l in open(out)} if os.path.exists(out) else set()
    f = open(out, "a")
    for gr in groups:
        R, al, n = gr.split(":")
        R, al, n = float(R), float(al), int(n)
        for k in range(n):
            rng = np.random.default_rng([int(R * 100), int(al * 100), k])
            ctr = [(0., 0.), (.5, .5), (.5, 0.), (0., 0.)][k] if k < 4 else tuple(rng.random(2))
            rot = (0., 0., np.pi / 4, np.pi / 4)[k] if k < 4 else rng.uniform(0, np.pi)
            for big in ((0, 1) if k < 4 and R < 20 else (k % 2,)):
                key = (R, al, k, big)
                if key in done:
                    continue
                if time.process_time() > float(budget):
                    print("budget"), sys.exit()
                Nc = round(8 * R / 3)
                g = Oval(R, max(Nc, 6), ctr, al, rot)
                if big:
                    Nc = int(np.ceil(g.len / 3.066))
                    g = Oval(R, max(Nc, 6), ctr, al, rot)
                res = []
                if Nc >= 6:
                    g.build()
                    for lv, dm in (("q", .25 / R), ("1", 1 / R), ("ref", .25)):
                        for kind in KINDS if lv != "ref" else ("const", "rand"):
                            s = int(rng.integers(1 << 30))
                            for wt in WTS:
                                try:
                                    b1, b2, i = pair(g, kind, dm, np.random.default_rng(s), wt)
                                    res.append((lv, kind, wt, b1, b2, i["kept"], i["dropped"], sum(i["extra"])))
                                except Outside as e:
                                    res.append((lv, kind, wt, str(e)))
                                except np.linalg.LinAlgError:
                                    res.append((lv, kind, wt, "linalg"))
                print(json.dumps(dict(key=key, Nc=Nc, r=g.r, ctr=ctr, rot=rot, res=res)), file=f, flush=True)


def climb(out, budget, *groups):
    """角ごとの札を 1 つずつ替えて、2 つの表の下限を下げる（δ_max = κh、重み ½）。groups = "R:al:始めの数"。"""
    f = open(out, "a")
    for gr in groups:
        R, al, n = [float(v) for v in gr.split(":")]
        for k in range(int(n)):
            if time.process_time() > float(budget):
                print("budget"), sys.exit()
            rng = np.random.default_rng([7, int(R * 100), int(al * 100), k])
            ctr = [(0., 0.), (.5, .5)][k] if k < 2 else tuple(rng.random(2))
            rot = 0. if k < 2 else rng.uniform(0, np.pi)
            g = Oval(R, round(8 * R / 3), ctr, al, rot)
            g.build()
            i, j = [v.ravel() for v in np.meshgrid(*[np.arange(-40, 41)] * 2, indexing="ij")]
            m = np.abs(g.sd(i * 1., j * 1.)) <= 1 / R
            free = [(e, a % 64, b % 64) for e in (0, 1) for a, b in zip(i[m], j[m])]
            z = rng.choice([-1., 1.], (2, 64, 64))
            lab = lambda e: (lambda x, y: z[e][np.rint(x).astype(int) % 64, np.rint(y).astype(int) % 64] / R)
            val = lambda: g.beta([lab(0), lab(1)])
            best = first = val()
            cnt = 1
            while True:
                moved = False
                for q in rng.permutation(len(free)):
                    c = free[q]
                    z[c] *= -1
                    v = val()
                    cnt += 1
                    if v < best - 1e-7:
                        best, moved = v, True
                    else:
                        z[c] *= -1
                if not moved or cnt > 5 * len(free):
                    break
            r = {w: [min(g.beta([lab(e)], *WTS[w]) for e in (0, 1)), g.beta([lab(0), lab(1)], *WTS[w])] for w in WTS}
            g.build(24)
            r24 = {w: [min(g.beta([lab(e)], *WTS[w]) for e in (0, 1)), g.beta([lab(0), lab(1)], *WTS[w])] for w in WTS}
            print(json.dumps(dict(R=R, al=al, k=k, r=g.r, free=len(free), evals=cnt, first=first, q8=r, q24=r24)), file=f, flush=True)


def summary(*files):
    """探しの記録を、組ごとにまとめる。"""
    from collections import defaultdict
    a, bad, same = defaultdict(list), defaultdict(int), defaultdict(int)
    drop, keep = 0, 9
    for l in (l for fn in files for l in open(fn)):
        d = json.loads(l)
        R, al, k, big = d["key"]
        if not d["res"]:
            bad[R, al, "Nc<6"] += 1
        for v in d["res"]:
            lv, kind, wt = v[:3]
            if not 2.346 <= d["r"] <= 3.066:
                bad[R, al, "(N) の外"] += 1
            elif len(v) == 4:
                bad[R, al, v[3]] += 1
            else:
                a[R, al, lv, wt].append((v[4] / v[3], v[4], v[3], kind, k, big))
                same[R, al, lv, wt] += v[7] == 0
                keep, drop = min(keep, v[5]), max(drop, v[6])
    for q in sorted(a):
        v = a[q]
        w = min(v)
        print(*q, "| n", len(v), "same", same[q], f"| one min {min(x[2] for x in v):.4f} | two min {min(x[1] for x in v):.4f} | ratio min {w[0]:.4f}", w[3:])
    print("kept min", keep, "dropped max", drop)
    print("not counted", dict(bad))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
