"""①の式の照らし：190 の 4 節の規則（内・外、6×6 のブロックの選び）をそのまま実行した有限の行列の大きさと、885_kaku_1.py の上界。
窓（線の長さ約 24r）の中の標本なので、大きさは真の上限の下からの値。上界を超えたら「外れ」。"""
import json
import sys
from importlib import import_module
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
L = import_module('885_kaku_lib')
A = import_module('885_kaku_ia')
LAM = [1, 63, 321, 1023, 2561, 5503]
K = np.array([A.KL[3], A.KL[2], A.KL[1], A.KL[0], A.KL[1], A.KL[2], A.KL[3]])


def ext(d_from, x):
    """節点 0..5 の 5 次の Lagrange の、位置 x での重み。"""
    n = np.arange(6)
    return np.array([np.prod([(x-m)/(k-m) for m in n if m != k]) for k in n])


def hitotsu(ang, off, r, Ms=18, fuda=None, half=.5):
    """線：n = (sin, cos)(ang)、n·p = off、相は n·p > off。戻り：（結び、補間、和）の作用素の大きさ。"""
    n = np.array([np.sin(ang), np.cos(ang)])
    t = np.array([n[1], -n[0]])
    n[np.abs(n) < 1e-14] = 0
    t[np.abs(t) < 1e-14] = 0
    len_ = (Ms+7)*r
    R = int(len_)+16
    g = np.arange(-R, R+1)
    X, Y = np.meshgrid(g, g, indexing='ij')
    s = X*t[0]+Y*t[1]
    dep = X*n[0]+Y*n[1]-off
    inn = dep > 0
    if fuda is not None:
        on = np.abs(dep) < 1e-9
        inn = np.where(on, fuda(s), inn)
    full = inn[:-1, :-1] & inn[1:, :-1] & inn[:-1, 1:] & inn[1:, 1:]      # セル (i, k)
    N = len(g)
    nai = np.zeros((N, N), bool)
    for a in range(-3, 3):
        for b in range(-3, 3):
            q = np.zeros((N, N), bool)
            i0, i1 = max(0, -a), min(N, N-1-a)
            k0, k1 = max(0, -b), min(N, N-1-b)
            q[i0:i1, k0:k1] = full[i0+a:i1+a, k0+b:k1+b]
            nai |= q
    # 線の上の点と、使う節点
    ds = .125
    sg = np.arange(-len_/2-9, len_/2+9, ds)
    P = sg[:, None]*t[None]+off*n[None]
    near = (np.abs(dep) < 3*(abs(n[0])+abs(n[1]))+1e-9) & (np.abs(s) < len_/2+14)
    nd = np.argwhere(near)
    fx, fy = L.phi(P[:, :1]-(nd[:, 0]-R)), L.phi(P[:, 1:]-(nd[:, 1]-R))
    gx, gy = L.phi(P[:, :1]-(nd[:, 0]-R), 1), L.phi(P[:, 1:]-(nd[:, 1]-R), 1)
    Tr = np.concatenate([fx*fy, n[0]*gx*fy+n[1]*fx*gy])*np.sqrt(ds)
    # 入力：値 a ∈ φ̃′（半分ずらし）、法線の微分 b ∈ φ̃
    m = np.arange(Ms)-(Ms-1)/2
    fa = lambda z: L.phi(np.asarray(z)[..., None]/r-m-half, 1)
    fb = lambda z: L.phi(np.asarray(z)[..., None]/r-m)
    Oa, Ob = fa(sg), fb(sg)
    Z = np.zeros_like(Oa)
    In = np.concatenate([np.c_[Oa, Z], np.c_[Z, Ob]])*np.sqrt(ds)
    use = (np.abs(dep) < 16) & (np.abs(s) < len_/2+20)
    F = np.zeros((N, N, 2*Ms))
    F[use] = np.c_[fa(s[use]), fb(s[use])*dep[use][:, None]]
    c = sum(K[a+3]*np.roll(F, -a, 0) for a in range(-3, 4))
    c = sum(K[b+3]*np.roll(c, -b, 1) for b in range(-3, 4))
    C0 = c[near]
    E1 = Tr @ C0-In
    D = np.zeros_like(C0)
    tp = Tr[:, :]
    used = np.abs(tp).max(0) > 0
    tan = 0
    for q, (i, k) in enumerate(nd):
        if nai[i, k] or not used[q] or abs(s[i, k]) > len_/2+9:
            continue
        best = None
        for lx in range(i-7, i+4):
            for ly in range(k-7, k+4):
                dx, dy = max(lx-i, 0, i-lx-5), max(ly-k, 0, k-ly-5)
                if dx > 3 or dy > 3:
                    continue
                key = (LAM[dx]*LAM[dy], dx+dy, lx-i, ly-k)
                if (best is None or key < best[0]) and nai[lx:lx+6, ly:ly+6].all():
                    best = (key, lx, ly)
        _, lx, ly = best
        w = np.outer(ext(0, i-lx), ext(0, k-ly))
        D[q] = np.tensordot(w, c[lx:lx+6, ly:ly+6], 2)-C0[q]
    E2 = Tr @ D
    e, U = np.linalg.eigh(In.T @ In)
    H = U/np.sqrt(e)
    return [float(np.linalg.norm(M @ H, 2)) for M in (E2, E1, E1+E2)]


if __name__ == '__main__':
    ref = json.load(open(sys.argv[1]))
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    ncase = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    bad, mx = 0, np.zeros(3)
    rec = ref['rec']

    def kai(th):
        q = min(rec[1:], key=lambda q: abs(sum(q['th'])/2-th))      # θ が入る箱
        assert len(rec) < 100 or q['th'][0] <= th <= q['th'][1]
        return q['T'], q['I']
    for q in range(ncase):
        th = rng.uniform(0, np.pi/4) if q % 2 else rng.uniform(0, .12)
        ang = rng.integers(0, 4)*np.pi/2+(1 if rng.integers(2) else -1)*th
        r = [2.346, 2.4, 3.0][q % 3]
        v = hitotsu(ang, rng.uniform(0, 1), r)
        T, J = kai(th)
        ok = v[0] <= T and v[1] <= J and v[2] <= T+J
        bad += not ok
        mx = np.maximum(mx, v)
        if q < 12 or not ok:
            print(f'θ={np.degrees(th):6.2f} r={r} 結び {v[0]:.4f} ≤ {T:.4f}  補間 {v[1]:.4f} ≤ {J:.4f}  和 {v[2]:.4f} ≤ {T+J:.4f}', '可' if ok else '外れ')
    print('最大（結び・補間・和）', mx.round(4))
    T, J = rec[0]['T'], rec[0]['I']
    for ang in (0, 1, 2, 3):
        for gap in (1, 2, 3, 5, 8, 12):
            f = lambda s, gap=gap: ~((s > 0) & (s < 6+gap)) & (s < 6+gap+14)      # 中・外・中・外
            v = hitotsu(ang*np.pi/2, 0.0, 2.346, fuda=f)
            ok = v[0] <= T and v[1] <= J and v[2] <= T+J
            bad += not ok
            if gap in (1, 5) or not ok:
                print(f'平行 {ang} 外の長さ {5+gap} 結び {v[0]:.4f} ≤ {T:.4f}  補間 {v[1]:.4f} ≤ {J:.4f}  和 {v[2]:.4f}', '可' if ok else '外れ')
    print('外れの数', bad)
