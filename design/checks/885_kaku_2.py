"""② 45° の (R)：min_x ‖A*λ + T*x‖ の下限（角度つき）、s₀（跡の行だけ）、ρ₁（余弦）。
式は 885_kaku.md の 4 節。倍精度で、箱の中の替わりを Lipschitz の定数で外へ取る（許しは 1e-9）。
線 x + y = c（c ∈ [0, 1]）、相 x + y > c、角の列 x + y = 0 は全部外。節点 i は角 q = i + (2,2) で呼び、類 ν = q₁ + q₂。
使い方：885_kaku_2.py 出力.json [c の箱の数 ω の箱の幅 r の箱の数 κ の箱の数]
"""
import json
import sys
from importlib import import_module
from fractions import Fraction
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
L = import_module('885_kaku_lib')
K = import_module('885_kaku_1')
PI = np.pi
Q2 = np.sqrt(2)
P = Q2*PI                       # 類の中の節点の間隔 √2 → 波の折り返しの周期
NU = np.arange(-1, 11)          # 線に台が掛かる類
R0, R1 = 2.346, 3.066
ALW = 1e-9


def ext(d):
    """距離 d の 5 次の外挿：{ずれ k: 重み}（k = d..d+5）。整数。"""
    n = range(d, d+6)
    out = {}
    for k in n:
        a, b = 1, 1
        for m in n:
            if m != k:
                a *= -m
                b *= k-m
        assert a % b == 0
        out[k] = a//b
    return out


def gyo():
    """余分な式の 2 つの型を、自由な節点（類 ≥ 1）だけの行に縮めた物。{(a, b): 整数}（角 q からのずれ）と、q の類。"""
    e1, e2, e3 = ext(1), ext(2), ext(3)
    g1, g2 = {}, {}

    def add(g, k, v):
        g[k] = g.get(k, 0)+v
    for k, v in e1.items():
        if k == 1:              # q + e_x は類 0 → 列の向きの外挿
            for k2, v2 in e1.items():
                add(g1, (1, k2), v*v2)
        else:
            add(g1, (k, 0), v)
    for k, v in e2.items():
        add(g1, (0, k), -v)
    for k, v in e2.items():
        if k == 2:
            for k2, v2 in e1.items():
                add(g2, (2, k2), v*v2)
        else:
            add(g2, (k, 0), v)
    for k, v in e3.items():
        add(g2, (0, k), -v)
    assert all(a+b-1 >= 1 for a, b in g1) and all(a+b-2 >= 1 for a, b in g2)
    return (g1, -1), (g2, -2)


def wari1(co):
    """{(類, 冪): 数} の全部の類が z² − 1 で割り切れるなら割った物、でなければ None。"""
    q = {}
    for c in {k[0] for k in co}:
        r = {m: v for (cc, m), v in co.items() if cc == c}
        for m in range(max(r), min(r)+1, -1):              # z^m を z^{m−2}(z² − 1) で消す
            v = r.pop(m, 0)
            if v:
                q[(c, m-2)] = v
                r[m-2] = r.get(m-2, 0)+v
        if any(r.values()):
            return None
    return {k: v for k, v in q.items() if v}


def waru():
    """T* の列の記号は z = e^{−iω/√2} の Laurent 多項式で、z² = 1（ω = 0, ±√2π）で 0 になる（行と列の外挿が、類の関数には
    同じ値を返すので）。ほとんど全部の ω で像の空間を替えない組み替え（z² − 1 で割る・列 2 から λz^s × 列 1 を引く）を、
    z² = 1 で 1 次独立になるまで、有理数で厳密に行う。戻り：2 列の {(類, 冪): 数} と、した事の記録。"""
    co = []
    for g, nu in gyo():
        d = {}
        for (a, b), v in g.items():
            d[(nu+a+b, a-b)] = d.get((nu+a+b, a-b), 0)+Fraction(v)
        co.append({k: v for k, v in d.items() if v})
    log = []
    while True:
        for i in (0, 1):
            while (q := wari1(co[i])) is not None:
                co[i] = q
                log.append(('割る', i))
        # z = 1 での値（z = −1 は、冪の偶奇が類ごとに決まるので符号だけ）
        at = [[sum(v for (c, _), v in x.items() if c == n) for n in range(1, 11)] for x in co]
        k = next(n for n in range(10) if at[0][n])
        lam = at[1][k]/at[0][k]
        if any(at[1][n] != lam*at[0][n] for n in range(10)):
            break
        pa = [{(c+m) % 2 for (c, m) in x} for x in co]
        assert len(pa[0]) == len(pa[1]) == 1
        s = (pa[0].pop()+pa[1].pop()) % 2
        for (c, m), v in co[0].items():
            co[1][(c, m+s)] = co[1].get((c, m+s), 0)-lam*v
        co[1] = {k: v for k, v in co[1].items() if v}
        log.append(('引く', str(lam), s))
        assert wari1(co[1]) is not None
    return [{k: float(v) for k, v in x.items()} for x in co], log


WARU, KIROKU = waru()


def T_(w):
    """割った後の T* の列の記号（…, 類 1..10, 2）、その ω の微分、2 階の微分の大きさの上限（定数）。"""
    out = np.zeros(w.shape+(10, 2), complex)
    der = np.zeros(w.shape+(10, 2), complex)
    dm = 0
    for c, co in enumerate(WARU):
        s = 0
        for (nu, m), v in co.items():
            z = v*np.exp(-1j*w*m/Q2)
            out[..., nu-1, c] += z
            der[..., nu-1, c] += -1j*m/Q2*z
            s += abs(v)*m*m/2
        dm += s*s
    return out, der, np.sqrt(dm)


def ten(c, NG=12):
    """線の上の点：X ∈ [−3, 3] を、X・Y の整数で切って Gauss。戻り：X, 重み（弧長）。"""
    x, w = np.polynomial.legendre.leggauss(NG)
    f = c-np.floor(c)
    e = np.unique(np.round(np.concatenate([np.arange(-3, 4), np.arange(-3, 3)+f]), 14))
    m, h = (e[1:]+e[:-1])/2, (e[1:]-e[:-1])/2
    return (m[:, None]+h[:, None]*x).ravel(), (h[:, None]*w).ravel()*Q2


def Iv(c, w):
    """Ĩ_ν(ω)（値）・J̃_ν（法線の微分）：(ω, ν, 2)。ν ごとの Σ|…| の L1 の数も。"""
    X, W = ten(c)
    out = np.zeros((len(w), len(NU), 2), complex)
    l1 = np.zeros((len(NU), 2, 2))              # [ν][成分][ω の微分, c の微分]
    for q, nu in enumerate(NU):
        Y = c-(nu-4)-X
        fx, fy, gx, gy = L.phi(X), L.phi(Y), L.phi(X, 1), L.phi(Y, 1)
        s = (X-Y)/Q2
        v, d = fx*fy, (gx*fy+fx*gy)/Q2
        E = np.exp(1j*w[:, None]*s)*W
        out[:, q, 0], out[:, q, 1] = E @ v, E @ d
        l1[q, 0, 0], l1[q, 1, 0] = np.sum(W*np.abs(s*v)), np.sum(W*np.abs(s*d))
        l1[q, 0, 1], l1[q, 1, 1] = np.sum(W*np.abs(d))/Q2, np.sum(W*np.abs(dnn(X, Y)))/Q2
    return out, l1


def dphi2(x):
    ax = np.abs(x)
    k = np.minimum(ax.astype(int), 2)
    t, c = ax-k, L.C[np.minimum(ax.astype(int), 2)]
    return np.where(ax < 3, 2*c[..., 2]+6*c[..., 3]*t+12*c[..., 4]*t*t+20*c[..., 5]*t**3, 0.0)


def dnn(X, Y):
    """∂_n² (φ̃φ̃)、n = (1,1)/√2。"""
    return (dphi2(X)*L.phi(Y)+2*L.phi(X, 1)*L.phi(Y, 1)+L.phi(X)*dphi2(Y))/2


def Vs(c, w):
    """縮めた跡の記号 V（ω, 類 1..10, 2）と、‖∂_ωV‖・‖∂_cV‖ の上限（Frobenius。L1 の数から）。"""
    F, l1 = Iv(c, w)
    V = F[:, 2:].copy()
    D = l1[2:].copy()
    e1, e2 = ext(1), ext(2)
    for nu in range(1, 11):
        for k, tab, col in ((nu, e1, 1), (nu+1, e2, 0)):      # 類 0（列 1）・類 −1（列 0）の外の節点から
            if k in tab:
                V[:, nu-1] += tab[k]*np.exp(1j*w*k/Q2)[:, None]*F[:, col]
                D[nu-1, :, 0] += abs(tab[k])*(l1[col, :, 0]+k/Q2*l0(c, col))
                D[nu-1, :, 1] += abs(tab[k])*l1[col, :, 1]
    return V, np.sqrt((D[..., 0]**2).sum()), np.sqrt((D[..., 1]**2).sum())


def l0(c, col):
    X, W = ten(c)
    Y = c-(NU[col]-4)-X
    return np.array([np.sum(W*np.abs(L.phi(X)*L.phi(Y))),
                     np.sum(W*np.abs(L.phi(X, 1)*L.phi(Y)+L.phi(X)*L.phi(Y, 1)))/Q2])


def hyo(NC=200, dw=.005, Wm=4.1):
    """表：ω の箱ごと（c の全部で）。b[mode] ＝ λ_min(V*(ρ² − Π)V)/√2 の下限、v ＝ ‖V‖ の上限。
    mode：'R'（ρ = 1、Π あり）、's'（Π なし）、ρ² の値（余弦の確かめ）。"""
    n = int(np.ceil(Wm/dw))
    w = (np.arange(-n, n)+.5)*dw
    T, T1, D2 = T_(w)
    G = np.linalg.inv(np.linalg.cholesky(np.einsum('wnc,wnd->wcd', T.conj(), T)))
    Gh = np.conj(np.swapaxes(G, 1, 2))
    Qm = T @ Gh                                # 正規直交の列
    # 射影の替わり：T̃ = T G*（箱の真ん中で正規直交）。‖Π − Π₀‖ ≤ ‖(I−Π₀)T̃(ω)‖/σ_min(T̃(ω))
    t1 = T1 @ Gh
    p1 = np.linalg.norm(t1-Qm @ (np.conj(np.swapaxes(Qm, 1, 2)) @ t1), 2, axis=(1, 2))
    t1 = np.linalg.norm(t1, 2, axis=(1, 2))
    r2 = D2*np.linalg.norm(G, 2, axis=(1, 2))*dw**2/8
    bo = 1-t1*dw/2-r2
    print('組み替え', KIROKU, ' σ_min(T)', np.linalg.svd(T, compute_uv=False)[:, -1].min(), 'D2', D2, 't1', t1.max(), 'r2', r2.max())
    assert np.all(bo > 0), (t1.max(), r2.max())
    dPi = np.minimum((p1*dw/2+r2)/bo, 1.0)
    lo, v = {}, np.zeros(len(w))
    for c in (np.arange(NC)+.5)/NC:
        V, a, b = Vs(c, w)
        a, b = a*1.02, b*1.02             # L1 の数は c の箱の中でも替わる（求積と替わりの許し 2%。kakunin で見る）
        dV = a*dw/2+b/(2*NC)
        nV = np.linalg.norm(V, 2, axis=(1, 2))
        U = np.einsum('wnd,wnk->wdk', Qm.conj(), V)
        S = np.einsum('wnk,wnl->wkl', V.conj(), V)
        Pi = np.einsum('wdk,wdl->wkl', U.conj(), U)
        v = np.maximum(v, nV+dV)
        for m in MODES:
            if m == 's':
                x = np.maximum(np.sqrt(np.maximum(np.linalg.eigvalsh(S)[:, 0], 0))-dV, 0)**2
            elif m == 'R':
                x = np.maximum(np.sqrt(np.maximum(np.linalg.eigvalsh(S-Pi)[:, 0], 0))-dV-(nV+dV)*dPi, 0)**2
            else:
                x = np.linalg.eigvalsh(m*S-Pi)[:, 0]-2*(nV+dV)*dV-(nV+dV)**2*dPi
            lo[m] = np.minimum(lo.get(m, 9.), x)
    return dict(dw=dw, n=n, v=v/2**.25*(1+ALW), lo={m: x/Q2-ALW for m, x in lo.items()}, dPi=float(dPi.max()), p1=float(p1.max()))


MODES = ['R', 's', .20, .25, .30, .35, .40, .50, .60]
JW = 20


def ataih(h, r0, r1, J=JW):
    """r の箱で、κ の箱ごとに λ_min(M_0) − Σ_{m≠0}‖M_m‖。入力の波は j・m の正負の全部。"""
    up_ab = K.omomi_ab()                      # |f_j|/S^{1/2} の上限（値・微分）、j = −30..30
    x = K.I(K.KE[:-1, None], K.KE[1:, None])+K.I(2*PI*K.JS[None])
    lo_ab = shita(x)
    W = np.maximum(*up_ab)
    wl = np.minimum(*lo_ab)
    jj = K.JS
    dw, n = h['dw'], h['n']
    vmax = h['v'].max()

    def rng(a, b, tab, f, out):
        i0, i1 = np.floor(a/dw-1e-7).astype(int)+n, np.floor(b/dw+1e-7).astype(int)+n
        res = np.full(np.shape(a), out)
        ok = (i0 >= 0) & (i1 < 2*n)
        if ok.any():
            t = K._rmax(f*tab, i0[ok], i1[ok])*f
            res[ok] = t
        return res
    # W を x の順の 1 本の表に
    Wx = W.T.ravel()
    xlo, hx = -(2*K.JT+1)*PI, 2*PI/K.NK
    off = np.zeros(K.NK)
    for j in range(-J, J+1):
        xa, xb = K.KE[:-1]+2*PI*j, K.KE[1:]+2*PI*j
        wa, wb = np.minimum(xa/r0, xa/r1), np.maximum(xb/r0, xb/r1)
        va = rng(wa, wb, h['v'], 1, vmax)
        for m in range(-40, 41):
            if m == 0:
                continue
            d = sorted((r0*P*m, r1*P*m))
            ya, yb = xa+d[0], xb+d[1]
            i0, i1 = np.floor((ya-xlo)/hx-1e-6).astype(int), np.floor((yb-xlo)/hx+1e-6).astype(int)
            ok = (i0 >= 0) & (i1 < len(Wx))
            if not ok.any():
                continue
            wy = np.zeros(K.NK)
            wy[ok] = K._rmax(Wx, i0[ok], i1[ok])
            vb = rng(wa+P*m, wb+P*m, h['v'], 1, vmax)
            off += ok*W[:, j+K.JT]*wy*va*vb
    # 尾：|x_j| か |x'| が (2·20 + 1)π 近くより先
    X = (2*J-1)*PI
    tail = vmax**2*4*(K.tail_w(J)+2*K.XJ/(2*r0*P*(X-r0*P)**2))
    out = {}
    for md in MODES:
        s = np.zeros(K.NK)
        for j in range(-J, J+1):
            xa, xb = K.KE[:-1]+2*PI*j, K.KE[1:]+2*PI*j
            wa, wb = np.minimum(xa/r0, xa/r1), np.maximum(xb/r0, xb/r1)
            b = rng(wa, wb, h['lo'][md], -1, 0.0 if md in ('R', 's') else -vmax**2)
            s += np.where(b >= 0, wl[:, j+K.JT]**2*b, W[:, j+K.JT]**2*b)
        z = s-off-tail
        out[md] = (float(z.min()), float(K.KE[:-1][z.argmin()]))
    return out, float(off.max()), float(tail)


def shita(x):
    """|f_j|/S^{1/2} の下限（値の側・微分の側）。"""
    p = K.A.phih(x)[0]
    out = []
    al = np.maximum(np.abs(K.KE[:-1]), np.abs(K.KE[1:]))
    for nm in 'ab':
        f = x*p if nm == 'a' else p
        hi, lo = f.mag(), f.mig()
        S = np.sqrt(np.sum(hi**2, 1))+K.tail_w(K.JT)
        q = lo/S[:, None]
        if nm == 'a':
            nr = al < .2                      # f/κ で：Σ_{j≠0}(f_j/κ)² ≤ 1e-6 の内、f_0/κ ≥ φ̂ の下
            q0 = np.zeros_like(q)
            q0[:, K.JT] = p.lo[:, K.JT]/np.sqrt(1+1e-6)
            q = np.where(nr[:, None], q0, q)
        out.append(q*(1-1e-9))
    return out


def kakunin():
    """道具の確かめ：余分な式が 5 次式で 0、縮めた跡が 5 次式で元の値、L1 の数の替わり。"""
    for g, nu in gyo():
        for a in range(6):
            for b in range(6):
                assert sum(v*(x+3)**a*(y-2)**b for (x, y), v in g.items()) == 0
    w = np.array([.7, 1.9, -2.6])
    T = T_(w)[0]
    t = np.zeros((3, 10, 2), complex)          # 組み替える前の列が、後の列の張る空間に在る
    for c, (g, nu) in enumerate(gyo()):
        for (a, b), v in g.items():
            t[:, nu+a+b-1, c] += v*np.exp(-1j*w*(a-b)/Q2)
    for q in range(3):
        x = np.linalg.lstsq(T[q], t[q], rcond=None)[0]
        assert np.linalg.norm(T[q] @ x-t[q]) < 1e-9*np.linalg.norm(t[q]) and np.linalg.matrix_rank(t[q]) == 2
    # Lipschitz の数を、差で確かめる
    w = np.linspace(-4, 4, 41)
    r = 0
    for c in np.linspace(.003, .99, 23):
        V, a, b = Vs(c, w)
        V2 = Vs(c+1e-5, w)[0]
        V3 = Vs(c, w+1e-5)[0]
        r = max(r, np.linalg.norm(V2-V, 2, axis=(1, 2)).max()/1e-5/b, np.linalg.norm(V3-V, 2, axis=(1, 2)).max()/1e-5/a)
        _, a2, b2 = Vs(min(c+1/400, 1.), w)
        assert abs(a2/a-1) < .02 and abs(b2/b-1) < .02, (a2/a, b2/b)
    assert r <= 1.0001, r
    print('道具：可（余分な式は 5 次で 0、Lipschitz の数は差の', round(1/r, 2), '倍）')


if __name__ == '__main__':
    kakunin()
    NC, dw = (int(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (100, .01)
    if len(sys.argv) > 5:                      # κ の箱の数
        K.NK = int(sys.argv[5])
        K.KE = np.linspace(-PI, PI, K.NK+1)
        K.KE[0], K.KE[-1] = np.nextafter(-PI, -9), np.nextafter(PI, 9)
    h = hyo(NC, dw)
    print('射影の替わり（箱の半分）', h['dPi'], ' 微分', h['p1'], ' ‖V‖ の最大', h['v'].max())
    mid = np.arange(-h['n'], h['n'])*dw
    for t in (0, .5, 1., 1.2, 1.4, 1.6, 2., 3.):
        k = int(t/dw)+h['n']
        print('ω', t, {m: round(float(x[k]), 4) for m, x in h['lo'].items()}, 'v', round(float(h['v'][k]), 3))
    NRb = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    e = np.linspace(R0, R1, NRb+1)
    rec = []
    for a, b in zip(e[:-1], e[1:]):
        o, of, tl = ataih(h, a, b)
        rec.append(dict(r=[a, b], off=of, tail=tl, **{str(k): v for k, v in o.items()}))
    for q in rec[::max(1, NRb//8)]:
        print(np.round(q['r'], 3), 'R', np.round(q['R'], 4), 's', np.round(q['s'], 4), [(m, round(q[str(m)][0], 4)) for m in MODES[2:]], 'off', round(q['off'], 4))
    R = min(q['R'][0] for q in rec)
    s = min(q['s'][0] for q in rec)
    ok = [m for m in MODES[2:] if min(q[str(m)][0] for q in rec) >= 0]
    rh = np.sqrt(ok[0]) if ok else 1.0
    f = lambda z: float(np.sqrt(max(z, 0)))
    print(f'角度つきの下限（直に） {f(R):.4f}   s₀ ≥ {f(s):.4f}   ρ₁ ≤ {rh:.4f}   √(1−ρ₁²)s₀ = {np.sqrt(1-rh**2)*f(s):.4f}')
    json.dump(dict(R=f(R), s0=f(s), rho1=float(rh), rec=rec), open(sys.argv[1], 'w'))
