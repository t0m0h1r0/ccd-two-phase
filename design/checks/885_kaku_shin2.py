"""②の照らし：(ア) 190 の 4 節の規則を乱数の札（角の列の中・外）で実行し、余分な式が 2 つの型 g₁・g₂ の平行移動だけな事（整数）。
(イ) 周期の有限の行列（r = 5√2/3・2√2。Fourier を使わない）の、角度つきの下限・s₀・余弦の真の値と、上下の界。"""
import json
import sys
from importlib import import_module
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
L = import_module('885_kaku_lib')
B = import_module('885_kaku_2')
Q2 = np.sqrt(2)
LAM = [1, 63, 321, 1023, 2561, 5503]


def kisoku(pat, i):
    """札 pat（q₁ → 類 0 の角 (q₁, −q₁) が中か）の時の、節点 i（角 q = i + (2,2)）の選び。内なら None、外なら (向き, 距離) か ブロック。"""
    def naka(x, y):                      # 角が中か
        return x+y > 0 or (x+y == 0 and pat(x))

    def nai(x, y):                       # 節点が内か（台のセルに、角 4 つとも中の物が在る）
        return any(naka(a, b) and naka(a+1, b) and naka(a, b+1) and naka(a+1, b+1)
                   for a in range(x-3, x+3) for b in range(y-3, y+3))
    x, y = i
    if nai(x, y):
        return None
    best = None
    memo = {}

    def nn(a, b):
        if (a, b) not in memo:
            memo[a, b] = nai(a, b)
        return memo[a, b]
    for lx in range(x-9, x+5):
        for ly in range(y-9, y+5):
            dx, dy = max(lx-x, 0, x-lx-5), max(ly-y, 0, y-ly-5)
            if dx > 5 or dy > 5:
                continue
            k = (LAM[dx]*LAM[dy], dx+dy, lx-x, ly-y)
            if (best is None or k < best) and all(nn(a, b) for a in range(lx, lx+6) for b in range(ly, ly+6)):
                best = k
    return best


def a_():
    g = np.random.default_rng(3)
    kinds = {}
    for _ in range(60):
        m = g.integers(0, 2, 64)
        pat = lambda x, m=m: bool(m[x % 64])
        for nu in (0, -1, -2):
            x = int(g.integers(-3, 4))
            q = (x, nu-x)
            k = kisoku(pat, (q[0]-2, q[1]-2))
            in_y = pat(q[0]) if nu == 0 else None
            if k is None:
                assert nu == 0 and in_y
                kinds.setdefault((nu, '内'), 0)
                kinds[nu, '内'] += 1
                continue
            dx, dy = max(k[2], 0, -k[2]-5), max(k[3], 0, -k[3]-5)
            assert min(dx, dy) == 0
            nm = ('列', dy) if dx == 0 else ('行', dx)
            # 紙の数え：類 0 の外は 列 1。類 −1 は 列 1（q+e_y が中）→ 行 1（q+e_x が中）→ 列 2。類 −2 は 列 2 → 行 2 → 列 3
            Y = pat(q[0]) if nu == -1 else pat(q[0]) if nu == -2 else None
            if nu == 0:
                w = ('列', 1)
            else:
                d = -nu
                yi, xi = pat(q[0]), pat(q[0]+d)
                w = ('列', d) if yi else ('行', d) if xi else ('列', d+1)
            assert nm == w, (nu, nm, w, Y)
            kinds[nu, nm] = kinds.get((nu, nm), 0)+1
    print('(ア) 規則の選び（類, (向き, 距離)）: 回数', kinds, '→ 行の向きは類 −1 で距離 1（g₁）・類 −2 で距離 2（g₂）だけ')


def b_(ns, nl, c, rep):
    """ns 個のスプライン（間隔 r）と nl 個の節点（間隔 √2）の周期。"""
    ns, nl = ns*rep, nl*rep
    per = nl*Q2
    r = per/ns
    x, w = np.polynomial.legendre.leggauss(10)
    kn = np.unique(np.round(np.concatenate([np.arange(0, 2*nl+1)/Q2, (np.arange(0, 2*nl)+(2*c) % 1)/Q2,
                                            (np.arange(0, 2*nl)+(c % 1))/Q2, (np.arange(0, 2*nl)+(-c % 1))/Q2,
                                            np.arange(0, 2*ns+1)*r/2]) % per, 12))
    kn = np.append(kn[np.append(True, np.diff(kn) > 1e-10)], per)
    s = ((kn[1:]+kn[:-1])/2)[:, None]+((kn[1:]-kn[:-1])/2)[:, None]*x
    W = (((kn[1:]-kn[:-1])/2)[:, None]*w).ravel()
    s = s.ravel()
    wr = lambda z, p: (z+p/2) % p-p/2
    # 節点 q：類 ν、番号 k。q = (k + ν, −k)、s_q = (q₁ − q₂)/√2 = (2k + ν)/√2
    def tr(nu, k):
        z = wr(s-(2*k+nu)/Q2, per)
        X, Y = ((c-(nu-4))+Q2*z)/2, ((c-(nu-4))-Q2*z)/2
        return np.concatenate([L.phi(X)*L.phi(Y), (L.phi(X, 1)*L.phi(Y)+L.phi(X)*L.phi(Y, 1))/Q2])
    F = {(nu, k): tr(nu, k) for nu in range(-1, 11) for k in range(nl)}
    R = {(nu, k): F[nu, k].copy() for nu in range(1, 11) for k in range(nl)}
    for nu, d in ((0, 1), (-1, 2)):
        for k in range(nl):
            for a, v in B.ext(d).items():         # q + a e_y：k → k − a、類 → ν + a
                R[nu+a, (k-a) % nl] += v*F[nu, k]
    Psi = np.array([R[nu, k] for nu in range(1, 11) for k in range(nl)])
    ma = wr(s[:, None]/r-np.arange(ns)-.5, ns)
    mb = wr(s[:, None]/r-np.arange(ns), ns)
    Z = np.zeros((len(s), ns))
    La = np.concatenate([np.c_[L.phi(ma, 1), Z], np.c_[Z, L.phi(mb)]])
    WW = np.concatenate([W, W])[:, None]
    Gm = La.T @ (WW*La)
    e, U = np.linalg.eigh(Gm)
    e_ok = e > 1e-10*e.max()
    H = U[:, e_ok]/np.sqrt(e[e_ok])
    As = Psi @ (WW*La) @ H
    T = np.zeros((10*nl, 2*nl))
    for j, (g, nu) in enumerate(B.gyo()):
        for k in range(nl):
            for (a, b), v in g.items():           # q + (a, b)：q₂ = −k + b → k − b
                T[(nu+a+b-1)*nl+(k-b) % nl, j*nl+k] += v
    u, sv, _ = np.linalg.svd(T, full_matrices=False)
    u = u[:, sv > 1e-9*sv.max()]
    s0 = np.linalg.svd(As, compute_uv=False)[-1]
    RR = np.linalg.svd(As-u @ (u.T @ As), compute_uv=False)[-1]
    q, _ = np.linalg.qr(As)
    rh = np.linalg.svd(u.T @ q, compute_uv=False)[0]
    return RR, s0, rh


if __name__ == '__main__':
    a_()
    ref = json.load(open(sys.argv[1]))
    bad = 0
    for nm, ns, nl, rep in (('5√2/3', 3, 5, 6), ('2√2', 1, 2, 16)):
        v = np.array([b_(ns, nl, c, rep) for c in np.linspace(0, 1, 9)])
        a = v[:, 0].min(), v[:, 1].min(), v[:, 2].max()
        r = Q2*nl/ns
        q = next(q for q in ref['rec'] if q['r'][0] <= r <= q['r'][1])
        f = lambda z: np.sqrt(max(z, 0))
        ok = a[0] >= f(q['R'][0]) and a[1] >= f(q['s'][0]) and a[2] <= ref['rho1']
        bad += not ok
        print(f'(イ) r = {nm}: 角度つき 真 {a[0]:.4f} ≥ {f(q["R"][0]):.4f}   s₀ 真 {a[1]:.4f} ≥ {f(q["s"][0]):.4f}   余弦 真 {a[2]:.4f} ≤ {ref["rho1"]:.4f}', '可' if ok else '外れ')
    print('外れの数', bad)
