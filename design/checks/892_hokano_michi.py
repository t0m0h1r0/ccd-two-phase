"""892_hokano_michi.md の小さい例。まっすぐな界面で、歩ごとに数える数を 1 つの表・2 つの表で出す。1 分以内。
未知 x ＝相ごとの流れ関数の節点の値（h = 1 の尺度、全部の節点）。行：
T ＝結びの行（長さ 1 に直す）、B ＝値の跳び ∮𝔨_m[ψ]、重みつきの平均 ∮𝔨_m{ψ}_w、微分の跳び ∮φ_m[∂_nψ]。
beta = σ_min(B を ker T に限った物)、sT = T の 0 でない最小の特異値、G = [T の独立な行; B]。
"""
import importlib.util
import pathlib
import sys
import time
import numpy as np

p = pathlib.Path(__file__).with_name("842_hanjime.py")
spec = importlib.util.spec_from_file_location("hanjime", p)
H = importlib.util.module_from_spec(spec)
spec.loader.exec_module(H)
phi = H.phi


def kk(y):
    """𝔨(y) = Σ_{k>=0} φ̃'(y - 1/2 - k)。"""
    return sum(phi(y - .5 - k, 1) for k in range(8)) * (np.abs(y) < 3)


def rows(s, w):
    g, wq = np.polynomial.legendre.leggauss(6)
    ns = 12 * s.Nc
    sig = ((np.arange(ns)[:, None] + (g + 1) / 2) / 12).ravel()
    ws = np.tile(wq / 2 / 12, ns)
    per = lambda y: (y + s.Nc / 2) % s.Nc - s.Nc / 2
    m = np.arange(s.Nc)[:, None]
    Kh, Ki = kk(per(sig - m - .5)) * ws, kk(per(sig - m)) * ws
    ph = phi(per(sig - m)) * ws
    X = np.outer(sig * s.r + s.s0, s.t)
    c = np.floor(X).astype(int)
    out = []
    for q in (-1, 1):
        P = np.zeros((len(sig), len(s.nodes[q])))
        N = np.zeros_like(P)
        for a in range(-2, 4):
            for b in range(-2, 4):
                ids = np.array([s.idx[q].get(s.red((i + a, j + b)), -1) for i, j in c])
                x, y = X[:, 0] - c[:, 0] - a, X[:, 1] - c[:, 1] - b
                v = phi(x) * phi(y)
                dv = s.n[0] * phi(x, 1) * phi(y) + s.n[1] * phi(x) * phi(y, 1)
                r = np.flatnonzero(ids >= 0)
                assert np.abs(v[ids < 0]).sum() + np.abs(dv[ids < 0]).sum() < 1e-12   # 無い節点は台の端だけ
                np.add.at(P, (r, ids[r]), v[r])
                np.add.at(N, (r, ids[r]), dv[r])
        out.append((P, N))
    (PL, NL), (PH, NH) = out
    # μ' は 𝔨 の整数の位置、φ' は半整数の位置
    return np.vstack([np.hstack([Ki @ PL, -Ki @ PH]), np.hstack([w * Kh @ PL, (1 - w) * Kh @ PH]),
                      np.hstack([ph @ NL, -ph @ NH])])


def indep(R, prime=2147483647):
    """整数の行 R から、始めから順に独立な行の番号（素数を法として消去）。"""
    piv, keep = {}, []
    for i, r in enumerate(R):
        r = {j: int(v) % prime for j, v in enumerate(r) if v}
        for j in sorted(piv):
            if r.get(j, 0):
                f = r[j]
                for k, v in piv[j].items():
                    r[k] = (r.get(k, 0) - f * v) % prime
        r = {k: v for k, v in r.items() if v}
        if not r:
            continue
        j = min(r)
        inv = pow(r[j], prime - 2, prime)
        r = {k: v * inv % prime for k, v in r.items()}
        for k0 in piv:
            f = piv[k0].get(j, 0)
            if f:
                for k, v in r.items():
                    piv[k0][k] = (piv[k0].get(k, 0) - f * v) % prime
        piv[j] = r
        keep.append(i)
    return keep


def ties(s, labs):
    nL = len(s.nodes[-1])
    n = nL + len(s.nodes[1])
    seen, R = set(), []
    for lab in labs:
        for q, off in ((-1, 0), (1, nL)):
            for x, c in s.table(q, lab).items():
                v = np.zeros(n)
                v[off + s.idx[q][x]] -= 1
                for y, a in c:
                    v[off + s.idx[q][y]] += round(a)
                k = v.tobytes()
                if k not in seen:
                    seen.add(k)
                    R.append(v)
    return np.array(R)


def count(s, labs, w=.5):
    B, R = rows(s, w), ties(s, labs)
    keep = indep(R)
    n1 = len(ties(s, labs[:1]))
    T = R[keep] / np.linalg.norm(R[keep], axis=1)[:, None]
    t0 = time.time()
    Q = np.linalg.qr(T.T)[0]
    BU = B - (B @ Q) @ Q.T
    beta = np.linalg.svd(BU, compute_uv=False)[-1]
    sT = np.linalg.svd(T, compute_uv=False)[-1]
    G = np.vstack([T, B])
    sv = np.linalg.svd(G, compute_uv=False)
    return dict(beta=beta, sT=sT, sG=sv[-1], LG=sv[0], extra=len(keep) - n1, dep=len(R) - len(keep),
                shape=G.shape, sec=time.time() - t0)


def small(s, labs, w=.5, Rs=()):
    """足された行 D だけの小さい行列の s_D = σ_min(D(I - P_1))。P_1 ＝表 1 つの行 [T_1; B] の空間への射影。
    σ_min(G) >= s a/√((s+d)²+a²) の照らし、窓 R の内の行だけで P_1 を作った時の s_D。"""
    B, R1, R = rows(s, w), ties(s, labs[:1]), ties(s, labs)
    keep = [i for i in indep(R) if i >= len(R1)]
    nz = lambda M: M / np.linalg.norm(M, axis=1)[:, None]
    A, D = np.vstack([nz(R1), B]), nz(R[keep])
    Q = np.linalg.qr(A.T)[0]
    sd = np.linalg.svd(D - (D @ Q) @ Q.T, compute_uv=False)[-1]
    a = np.linalg.svd(A, compute_uv=False)[-1]
    d = np.linalg.svd(D, compute_uv=False)[0]
    sG = np.linalg.svd(np.vstack([A, D]), compute_uv=False)[-1]
    out = dict(sD=sd, a=a, d=d, low=sd * a / np.hypot(sd + d, a), sG=sG)
    # 札を替えた角（線の上の始めの点）から、線に沿う距離で行を切る
    al = np.array([(x[0] * s.t[0] + x[1] * s.t[1]) for q in (-1, 1) for x in s.nodes[q]])
    dist = np.abs((al + s.len / 2) % s.len - s.len / 2)
    far = np.array([dist[np.abs(r) > 1e-9].max() for r in A])
    for R0 in Rs:
        Q = np.linalg.qr(A[far <= R0].T)[0]
        out[f"R{R0}"] = np.linalg.svd(D - (D @ Q) @ Q.T, compute_uv=False)[-1]
    return len(keep), {k: float(f"{v:.5g}") for k, v in out.items()}


if __name__ == "__main__":
    for d, P, Nc in (((1, 1), 20, 12), ((2, 1), 12, 10), ((3, 2), 8, 12)):
        s = H.Strip(d, P, Nc, .3)
        s.build()
        b = [1] * P
        e = list(b)
        e[0] = -1
        print("small", d, f"r={s.r:.2f} len={s.len:.1f}", small(s, [b, e], .01, (7, 9, 11, 13)))
    for d, P, Nc in (((1, 0), 14, 18), ((1, 1), 10, 18), ((1, 0), 14, 24)):
        s = H.Strip(d, P, Nc, .3)
        s.build()
        print("control", d, f"r={s.r:.2f}", *[f"{count(s, l)['beta']:.2e}" for l in ([[1] * P], [[1] * P, [-1] * P])])
    # 道具の行：𝔨 の和 = 1、𝔨(y+1/2) - 𝔨(y-1/2) = φ̃'
    y = np.linspace(-1, 1, 7) * .9
    print("tool sum k =", sum(kk(y - m) for m in range(-6, 7)).round(12)[:3],
          " diff", np.abs(kk(y + .5) - kk(y - .5) - phi(y, 1)).max())
    rng = np.random.default_rng(0)
    for d, P, Nc in (((1, 0), 14, 6), ((1, 1), 10, 6), ((2, 1), 6, 5), ((3, 2), 4, 6)):
        s = H.Strip(d, P, Nc, .3)
        s.build()
        for w in (.5, .01):
            a, b = [-1] * P, [1] * P
            one = [count(s, [l], w) for l in (a, b)]
            e = list(b)
            e[0] = -1
            pairs = [("1 corner", [b, e]), ("all", [a, b])] + \
                    [("rand", [list(rng.choice([-1, 1], P)) for _ in range(2)]) for _ in range(3)]
            print(d, f"r={s.r:.2f} wL={w} one:", [{k: round(float(o[k]), 4) for k in ('beta', 'sT', 'sG', 'LG')} for o in one])
            for nm, l in pairs:
                o = count(s, l, w)
                print("   ", nm, {k: round(float(o[k]), 4) for k in ('beta', 'sT', 'sG', 'LG', 'extra', 'dep', 'sec')}, o['shape'], flush=True)
