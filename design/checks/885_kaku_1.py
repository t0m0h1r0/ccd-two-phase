"""① (N)：結び ＋ 補間の和の上界（間隔の比 r ∈ [2.346, 3.066]、線の角 θ ∈ [0, π/4]、線の置き方・札・波の角の全部）。
式は 885_kaku.md の 2・3 節。区間演算（885_kaku_ia.py）。使い方：885_kaku_1.py 出力.json [θ の箱の数]
波の番号 j・m は、いつも正負の全部（−J..J）。片側だけにして 2 倍する所は無い。
"""
import json
import sys
from importlib import import_module
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
A = import_module('885_kaku_ia')
L = import_module('885_kaku_lib')
I, iv, PI = A.I, A.iv, np.pi
R0, R1 = 2.346, 3.066
NK = 320                       # κ ∈ [−π, π] の箱の数
JT = 30                        # 表を持つ |j|
KE = np.linspace(-PI, PI, NK+1)
KE[0], KE[-1] = np.nextafter(-PI, -9), np.nextafter(PI, 9)
JS = np.arange(-JT, JT+1)
DW = .01                       # ω の箱の幅
F9 = 1+1e-9
K1M, K1PM = 3.862, 1.7         # |K1|・|K1′| の上限（kakunin で確かめる）
JF = 3                         # 補間で、2 次元の表を作る |j|
JN = list(range(-JF, JF+1))
XJ = 6.105                     # |j| ≥ 1 で w_j ≤ XJ/|x|³（kakunin の注）


def omomi_ab():
    """w_j(κ) ＝ |f_j|/(Σ_k f_k²)^{1/2} の上限、κ の箱 × j。f ＝ φ̂(x)（微分の側）と xφ̂(x)（値の側）の大きい方。x = κ + 2πj。"""
    x = I(KE[:-1, None], KE[1:, None])+I(2*PI*JS[None])
    p = A.phih(x)[0]
    al = np.maximum(np.abs(KE[:-1]), np.abs(KE[1:]))
    out = []
    for nm in 'ab':
        f = x*p if nm == 'a' else p
        hi, lo = f.mag(), f.mig()
        if nm == 'a':          # κ → 0 で f_0 ~ κ。f/κ で組み直す：|sin(κ/2)/κ| ≤ 1/2
            nr = al < 1.0
            y = np.maximum(x.mig(), 1.0)
            q = np.abs((I(x.mig(), x.mag()).pw(2)/60.0-1).mag())
            far = .5*np.sin(al[:, None]/2)**5*64/y**5*q*F9
            hi = np.where(nr[:, None], np.where(JS == 0, 1.0, far), hi)
            lo = np.where(nr[:, None], np.where(JS == 0, p.lo, 0.0), lo)
        out.append(np.minimum(hi/np.sqrt(np.sum(lo**2, 1))[:, None]*F9, 1.0))
    # w_j ≤ 1 はどの j でも自明
    return out


def omomi():
    return np.maximum(*omomi_ab())


def omomi1():
    """|j| ≤ 1 をまとめる重み W²：Σ_{|j|≤1} |f_j|²/W_j² ≤ Σ_k f_k²（κ ごと）。W_j² = |f_j| Σ_{|k|≤1}|f_k|ρ_k /(S ρ_j)、
    ρ = .1 + min(|x|/π, 3)⁶。x の順（−3π から 3π）の表を、値の側・微分の側の順に。"""
    js = np.array([-1, 0, 1])
    x = I(KE[:-1, None], KE[1:, None])+I(2*PI*js[None])
    r = lambda v, f: .1+np.minimum(v/PI, 3)**6*f
    rl, rh = r(x.mig(), 1-1e-13), r(x.mag(), 1+1e-13)
    w = omomi_ab()
    out = []
    for q in w:                     # q = |f_j|/S^{1/2} の上限
        q = q[:, JT-1:JT+2]
        out.append(q*np.sum(q*rh, 1)[:, None]/rl*F9)
    return [q.T.ravel() for q in out]


def _rmax(tab, i0, i1):
    """tab の [i0, i1] の最大（i0, i1 は配列）。tab は (n, …)。"""
    sp = [tab]
    while 2**len(sp) <= len(tab):
        q, s = sp[-1], 2**(len(sp)-1)
        sp.append(np.maximum(q[:-s], q[s:]))
    k = np.floor(np.log2(i1-i0+1)).astype(int)
    out = np.empty(i0.shape+tab.shape[1:])
    for kk in np.unique(k):
        m = k == kk
        out[m] = np.maximum(sp[kk][i0[m]], sp[kk][i1[m]-2**kk+1])
    return out


def bango(j, om0, ra, rb):
    """κ の箱ごとに、ω = (κ + 2πj)/r（r ∈ [ra, rb]）が入る ω の箱の番号の端。"""
    a, b = KE[:-1]+2*PI*j, KE[1:]+2*PI*j
    lo = np.minimum(a/ra, a/rb)
    hi = np.maximum(b/ra, b/rb)
    return np.floor((lo-om0)/DW-1e-6).astype(int), np.floor((hi-om0)/DW+1e-6).astype(int)


def osi(w, tab, om0, js, ra=R0, rb=R1):
    """Σ_{j ∈ js} sup_κ w_j(κ)·tab(ω_j)。"""
    s = 0.0
    for j in js:
        i0, i1 = bango(j, om0, ra, rb)
        s = s+np.max(w[:, j+JT]*_rmax(tab, i0, i1))
    return s*F9


def omega(J):
    n = int(np.ceil((2*J+1)*PI/R0/DW))+2
    e = np.arange(-n, n+1)*DW
    return e[0], I(e[:-1], e[1:])


# ---------------- 結び
def kigo(n1, n2, ax, w):
    """外挿 1 つの記号：64|K S⁶|（A）と 64|S⁵(κ′S + 3n_ax K C)|（B）。t = (n2, −n1)。"""
    t, n = (n2, -n1), (n1, n2)
    a, b = w*t[0], w*t[1]
    k1, k2 = A.K1(a), A.K1(b)
    K = k1*k2
    kp = n1*(A.K1p(a)*k2)+n2*(k1*A.K1p(b))
    u = w*t[ax]*0.5
    s, c = A.sin(u), A.cos(u)
    s5 = 64*s.pw(5).mag()
    return s5*s.mag()*K.mag()*F9, s5*(kp*s+3.0*n[ax]*(K*c)).mag()*F9


def retsu_G(n1, n2, dl, NX=300, NM=16):
    """外の節点の基底の、線の上の (値, 法線の微分) の Gram の行の和 sup_i Σ_j |G_ij| の上限（≥ 最大の固有値）。
    類の節点は、深さ δ が閉じた範囲 dl に在る物の全部。相手 j は格子の点を全部見る（|c|, |e| ≤ 5 の外は台が離れる）。"""
    e = np.linspace(-3, 3, NX+1)
    X = I(e[:-1], e[1:])
    me = np.linspace(dl.lo, dl.hi, NM+1)
    dm = I(me[:-1, None], me[1:, None])
    Y = (2.0*(n1+n2)-dm-n1*X)/n2
    def f(c, q):
        fx, gx = _phi(X-float(c))
        fy, gy = _phi(Y-float(q))
        return fx*fy, n1*(gx*fy)+n2*(fx*gy)
    f0, g0 = f(0, 0)
    tot = np.zeros(NM)
    for c in range(-5, 6):
        for q in range(-5, 6):
            d2 = dm+float(c)*n1+float(q)*n2
            ok = ((d2.hi >= dl.lo) & (d2.lo <= dl.hi))[:, 0]
            if not ok.any():
                continue
            f1, g1 = f(c, q)
            tot += ok*np.sum((f0*f1+g0*g1).mag(), 1)*(6/NX)*F9/float(n2.lo)
    return float(tot.max())


def _phi(x):
    """φ̃・φ̃′ の区間の値（中点 ± 半幅 × 1 階・2 階の上限 .46・1.0。kakunin で確かめる）。"""
    m, h = (x.lo+x.hi)/2, (x.hi-x.lo)/2*(1+1e-12)+1e-15
    v, d = L.phi(m), L.phi(m, 1)
    out = (np.minimum(np.abs(x.lo), np.abs(x.hi)) >= 3) & (x.lo*x.hi > 0)
    e, k = np.where(out, 0, h*.46+1e-15), np.where(out, 0, h*1.0+1e-15)
    return I(v-e, v+e), I(d-k, d+k)


def tail_w(J):
    """Σ_{|j| > J} sup w_j ≤ 2 Σ XJ/((2j−1)π)³。"""
    return 2*XJ/(4*PI*((2*J-1)*PI+0)**2)*F9


def sou(g, eta, NL=80):
    """間隔 η 以上の点での標本の 2 乗和の上限 λ_max(H)、H_ij = (1/2π)∫g e^{iω(s_i−s_j)}dω。
    大きなふるい（長さ B の帯に Fourier の台が在る F で Σ|F(s_i)|² ≤ (B/2π + 1/η)‖F‖²）を、g の高さごとの層で足す。
    g は、ω の正の側・負の側を別々に、1 山の物で上から抑えてから使う（両側とも数える）。"""
    n = len(g)//2
    G = []
    for h in (g[:n], g[n:]):
        k = int(np.argmax(h))
        G.append(np.concatenate([np.maximum.accumulate(h[:k+1]), np.maximum.accumulate(h[k:][::-1])[::-1][1:]]))
    u = np.concatenate(G)
    top = u.max()
    if top == 0:
        return 0.0
    lv = np.concatenate([[0.0], top*np.geomspace(1e-7, 1, NL)])
    tot = 0.0
    for q in range(NL):
        on = u > lv[q]
        ix = np.flatnonzero(on)
        ryo = int(on[:n].any())+int(on[n:].any())
        b1 = on.sum()*DW/(2*PI)+ryo/eta
        b2 = (ix[-1]-ix[0]+1)*DW/(2*PI)+1/eta
        tot += (lv[q+1]-lv[q])*min(b1, b2)
    return tot*F9


def omote(om0, W, W1):
    """|j| ≤ 1 の重み W² を、ω の箱ごとに r ∈ [R0, R1] の全部で上から（|x| > 3π では 0）。"""
    lo, h = -3*PI, 2*PI/NK
    xl, xh = np.minimum(W.lo*R0, W.lo*R1), np.maximum(W.hi*R0, W.hi*R1)
    t = np.concatenate([[0.0], W1, [0.0]])
    i0 = np.clip(np.floor((xl-lo)/h-1e-6).astype(int)+1, 0, len(t)-1)
    i1 = np.clip(np.floor((xh-lo)/h+1e-6).astype(int)+1, 0, len(t)-1)
    return _rmax(t, i0, i1)


def yomi(ta, tb, w, om0, WM, eta, top):
    """列 (t_i(f)) の ℓ² の大きさの上限：|j| ≤ 1 は層、|j| ≥ 2 は帯ごとに sup × (1/r + 1/η)^{1/2} の三角不等式。"""
    J2 = [j for j in JS if abs(j) >= 2]
    tab = np.sqrt(ta**2+tb**2)          # ta ＝値の側の記号、tb ＝微分の側の記号
    if eta > 1e17:                      # 点 1 つ：積分そのもの（帯ごと）
        s = np.sqrt(np.sum(ta**2*WM[0]+tb**2*WM[1])*DW/(2*PI))+top*tail_w(JT)/np.sqrt(R0)
        for j in J2:
            v = w[:, j+JT]*_rmax(tab, *bango(j, om0, R0, R1))
            s += np.sqrt(np.sum(v**2)/NK/R0)
        return s*F9
    return (np.sqrt(sou(ta**2*WM[0]+tb**2*WM[1], eta))+np.sqrt(1/R0+1/eta)*(osi(w, tab, om0, J2)+top*tail_w(JT)))*F9


def musubi(th, w, om0, W, WM):
    """1 つの θ の箱で、結びの分の上界。選びの場合 1（大きい向き y が勝つ）：y1 ＋ y2、
    場合 2（小さい向き x が、使える時は勝つ）：x1 ＋ y1′ ＋ x2 ＋ y2。"""
    n1, n2 = A.sin(th), A.cos(th)
    n1 = I(np.maximum(n1.lo, 0), n1.hi)
    s1, s2 = float(n1.hi), float(n2.hi)
    l1, l2 = float(n1.lo), float(n2.lo)
    kg = [kigo(n1, n2, ax, W) for ax in (0, 1)]
    r = {}
    for kind, ax, dl, eta in (
            ('x1', 0, I(-s1, 0.0), (1-s1*s2)/s1 if s1 > 0 else 1e18),
            ('x2', 0, I(-2*s1, -l2), (1-s2*max(2*s1-l2, 0))/s1 if s1 > 0 else 1e18),
            ('y1', 1, I(-s2, 0.0), (1-s1*s2)/s2),
            ("y1'", 1, I(-s2, -l1), (1-s1*(s2-l1))/s2),
            ('y2', 1, I(-(s1+s2)*F9, -l2), (1-s1*(s1+s2-l2))/s2)):
        if float(dl.lo) > float(dl.hi):
            r[kind] = 0.0
            continue
        assert eta > 0
        na = (n1, n2)[ax]
        a, b = kg[ax]
        G = retsu_G(n1, n2, dl)
        tot = 0
        for sh, co in (((0.0, 1.0),) if kind[1] == '1' else ((0.0, 1.0), (1.0, 6.0))):
            db = dl-2.0*(n1+n2)+3.0*na+sh*na
            dc, dh = float(db.lo+db.hi)/2, float(db.hi-db.lo)/2*F9
            tA, tB = 64*K1M**2, 64*(2*K1M*K1PM+3*K1M**2)
            tot += co*(yomi(a, np.sqrt(a*a*dc*dc+b*b), w, om0, WM, eta, tA*(1+abs(dc))+tB)
                       + dh*yomi(0*a, a, w, om0, WM, eta, tA))
        r[kind] = np.sqrt(G)*tot*F9
        r['G_'+kind] = G
    r['T1'] = (r['y1']+r['y2'])*F9
    r['T2'] = (r['x1']+r["y1'"]+r['x2']+r['y2'])*F9
    r['T'] = max(r['T1'], r['T2'])
    return r


def musubi0(w, om0, W, WM):
    """θ = 0（格子に平行、線が角にちょうど乗る）：札の替わり 3 回まで → 横の外挿は 3 本まで。
    向かい合う 2 本は、間に内の節点が 6 つ以上在るので（外挿の元）、線の上で台が重ならない。重なり得るのは 1 組だけ：
    ‖T‖² ≤ λ(Ĝ)λ(Ĥ) ≤ 2·3·(1 本)²。1 本：‖t‖² ≤ (1/2π)∫g dω（|j| ≤ 1）、|j| ≥ 2 は帯ごとに。d̄ = −2。"""
    z, o = I(0.0), I(1.0)
    a, b = kigo(z, o, 0, W)
    t = yomi(a, np.sqrt(a*a*4+b*b), w, om0, WM, 1e18, 64*K1M*3)
    g = np.sqrt(retsu_G1(z, o))
    return dict(g=float(g), t=float(t), hitotsu=float(g*t), T=float(np.sqrt(6)*g*t*F9*F9))


def retsu_G1(z, o, NX=6000):
    """節点 1 つ、δ = 0、θ = 0 の Gram：(φ̃(2)² + φ̃′(2)²)∫φ̃²。"""
    e = np.linspace(-3, 3, NX+1)
    f = _phi(I(e[:-1], e[1:]))[0]
    return float(np.sum(f.mag()**2)*(6/NX)*((1/90)**2+(1/20)**2)*F9)


# ---------------- 補間
def hokan(th, w, om0, W, om0s, Ws, M=8):
    """補間の誤りの上界：Σ_m sup_κ (Σ_{|j|≤JF} w_j²‖M_m(ω_j)‖²)^{1/2} ＋ Σ_{|j|>JF} Σ_m sup_κ w_j‖M_m(ω_j)‖（1 次元の和の積。w_j は √w_j ずつ 2 つの因子へ）。"""
    n1, n2 = A.sin(th), A.cos(th)
    n1 = I(np.maximum(n1.lo, 0), n1.hi)
    n2 = I(n2.lo, np.minimum(n2.hi, 1.0))
    t = (n2, -n1)
    # (i) |j| ≤ JF：m ∈ [−M, M]² を全部
    ms = np.arange(-M, M+1)
    fac = []
    for q in (0, 1):
        k = Ws*t[q]
        y = I(k.lo[:, None], k.hi[:, None])+I(2*PI*ms[None])
        p, d = A.phih(y)
        kk, kp = A.K1(k), A.K1p(k)
        kk, kp = I(kk.lo[:, None], kk.hi[:, None]), I(kp.lo[:, None], kp.hi[:, None])
        fac.append((kk*p, kp*p+kk*d))
    s = 0.0
    idx = [bango(j, om0s, R0, R1) for j in JN]
    for i1, m1 in enumerate(ms):
        u1, v1 = fac[0][0][:, i1:i1+1], fac[0][1][:, i1:i1+1]
        u2, v2 = fac[1]
        G = u1*u2
        D = n1*(v1*u2)+n2*(u1*v2)
        nu = 2*PI*(float(m1)*n1+I(ms.astype(float))*n2)
        e0 = (ms == 0)*(1.0 if m1 == 0 else 0.0)
        e11, e12, e21 = (G-I(e0)).mag(), D.mag(), (nu*G).mag()
        e22 = (G-I(e0)+nu*D).mag()
        fr = e11**2+e12**2+e21**2+e22**2
        dt = np.abs(e11*e22+e12*e21)              # |行列| の大きさ（各成分の絶対値の行列のノルム以下を使う）
        dd = np.abs(e11*e22-e12*e21)
        nm = np.sqrt((fr+np.sqrt(np.maximum(fr*fr-4*dd*dd, 0)))/2)*F9
        tot = 0
        for c, j in enumerate(JN):
            tot = tot+(w[:, j+JT][:, None]*_rmax(nm, *idx[c]))**2
        s += np.sum(np.sqrt(np.max(tot, 0)))
    # |m_i| > M の尾：|y| ≥ 2π(M+1) − max|ω|。どの項にも |sin(k_i/2)|⁵ が残る。ほかの向きの和は SM（far_env の 1 次元の和）以下
    y0 = 2*PI*(M+1)-(2*JF+1)*PI/R0-.02
    tl = 2/(4*PI*y0**2)*(1.15*K1PM+3.7*K1M)
    s5 = sum(np.max(w[:, j+JT]*_rmax(np.sin(np.minimum(np.maximum(np.abs(Ws.lo), np.abs(Ws.hi)), PI)/2)**5, *idx[c]))
             for c, j in enumerate(JN))
    s += 2*11*tl*s5*SM
    naka = s
    # (ii) JF < |j| ≤ JT：1 次元の和の積
    n1h, n2h = float(n1.hi), float(n2.hi)
    f1 = []
    for q in (0, 1):
        k = W*t[q]
        c = np.round(-(k.lo+k.hi)/2/(2*PI))
        mm = np.arange(-24, 25)
        assert np.max(np.abs(c))+8 <= 24
        y = I(k.lo[:, None], k.hi[:, None])+I(2*PI*mm[None])
        p, d = A.phih(y)
        kk, kp = A.K1(k), A.K1p(k)
        kk, kp = kk.mag()[:, None], kp.mag()[:, None]
        u = kk*p.mag()
        v = kp*p.mag()+kk*d.mag()
        f1.append(np.stack([u, v, y.mag()*u, y.mag()*v], 2))
    far = 0.0
    re = np.linspace(R0, R1, 13)
    for ra, rb in zip(re[:-1], re[1:]):
        q = 0.0
        for j in JS:
            if abs(j) <= JF:
                continue
            i0, i1 = bango(j, om0, ra, rb)
            a, b = i0.min(), i1.max()+1
            ww = np.zeros(b-a)
            for c in range(NK):              # ω の箱ごとの w_j の上限
                ww[i0[c]-a:i1[c]+1-a] = np.maximum(ww[i0[c]-a:i1[c]+1-a], w[c, j+JT])
            ww = np.sqrt(ww)[:, None, None]
            sm = np.sqrt(w[:, j+JT].max())
            S1 = (ww*f1[0][a:b]).max(0).sum(0)+.002*sm
            S2 = (ww*f1[1][a:b]).max(0).sum(0)+.002*sm
            (U1, V1, X1, Z1), (U2, V2, X2, Z2) = S1, S2
            tt = (2*U1*U2+n1h*V1*U2+n2h*U1*V2+n1h*X1*U2+n2h*U1*X2
                  + n1h**2*Z1*U2+n1h*n2h*(X1*V2+V1*X2)+n2h**2*U1*Z2)
            q += tt
        far = max(far, q)
    return naka, far


SM = None


def far_env():
    """|j| > JT：r を止めて、ω の範囲の長さ 2π/r ≤ 2.68。1 次元の和 Σ_m sup |φ̂| ほかの一様な上限。"""
    y = np.arange(0, 400, .002)
    p, d = A.phih(I(y, y+.002))
    u, v = p.mag(), d.mag()
    out = []
    for f in (K1M*u, K1PM*u+K1M*v, (y+.002)*K1M*u, (y+.002)*(K1PM*u+K1M*v)):
        env = np.maximum.accumulate(f[::-1])[::-1]
        ii = ((2*PI*np.arange(1, 60)-2.68)/.002).astype(int)
        out.append(env[0]+2*env[ii].sum()+.01)
    U, V, X, Z = out
    global SM
    SM = max(out)
    return (2*U*U+2*V*U+2*X*U+2*Z*U+2*X*V)*tail_w(JT)*F9


def kakunin():
    """使った定数の確かめ（細かい箱で）。"""
    e = np.linspace(-PI, PI, 20001)
    z = I(e[:-1], e[1:])
    assert A.K1(z).mag().max() < K1M and A.K1p(z).mag().max() < K1PM, (A.K1(z).mag().max(), A.K1p(z).mag().max())
    c = L.C
    t = np.linspace(0, 1, 2001)
    d1 = np.abs(sum(q*c[:, q:q+1]*t**(q-1) for q in range(1, 6)))
    d2 = np.abs(sum(q*(q-1)*c[:, q:q+1]*t**(q-2) for q in range(2, 6)))
    d3 = np.abs(sum(q*(q-1)*(q-2)*c[:, q:q+1]*t**(q-3) for q in range(3, 6)))
    assert d2.max()+d3.max()*1.5e-3 < 1.0 and d1.max()+1e-3 < .46, (d1.max(), d2.max())
    # φ̃ の 2 つの形（節点の値から作る物と、Fourier の式）が同じ物
    x, wt = np.polynomial.legendre.leggauss(20)
    for q in (.7, 2.3, 9.1):
        s = sum(np.sum(wt/2*L.phi(k+(x+1)/2)*np.cos(q*(k+(x+1)/2))) for k in range(3))*2
        assert abs(s-L.ph(q)) < 1e-12
    # w_j ≤ (π/|x|)⁵·(x²/60)/(1 − π²/60) ＝ 6.105/|x|³（|j| ≥ 1、|x| ≥ √60 の時。|sin| が同じで |x_0| ≤ π）
    assert PI**5/60/(1-PI**2/60) < XJ+.01
    w = omomi()
    return w


if __name__ == '__main__':
    NT = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    w = kakunin()
    print('w_j の最大 j=0,±1,±2,±3:', [w[:, JT+q].max().round(5) for q in (0, 1, -1, 2, -2, 3, -3)])
    om0, W = omega(JT)
    om0s, Ws = omega(JF)
    env = far_env()
    WM = [omote(om0, W, q) for q in omomi1()]
    z = musubi0(w, om0, W, WM)
    print('θ=0：', z, ' |j|>30 の補間の尾', env)
    te = np.linspace(0, PI/4, NT+1)
    te[-1] = np.nextafter(PI/4, 1)
    rec = [dict(th=[0., 0.], x1=z['T'], y1=0., y2=0., x2=0., T=z['T'], I=sum(hokan(I(0., 0.), w, om0, W, om0s, Ws))+env)]
    sel = range(NT) if len(sys.argv) < 4 else range(0, NT, int(sys.argv[3]))
    NH = max(1, NT//9)                   # 補間は θ を NH 等分した広い箱で 1 度ずつ（結びの箱に掛かる物の最大を使う）
    he = np.linspace(0, PI/4, NH+1)
    he[-1] = te[-1]
    memo = {}
    for q in sel:
        th = I(te[q], te[q+1])
        r = musubi(th, w, om0, W, WM)
        k0 = max(int(np.searchsorted(he, te[q], 'right'))-1, 0)
        k1 = min(max(int(np.searchsorted(he, te[q+1], 'left')), k0+1), NH)
        for k in range(k0, k1):
            if k not in memo:
                memo[k] = hokan(I(he[k], he[k+1]), w, om0, W, om0s, Ws)
        a, b = max((memo[k] for k in range(k0, k1)), key=sum)
        r = {k: float(v) for k, v in r.items()}
        r.update(I=float(a+b+env), Inaka=float(a), Ifar=float(b), th=[float(te[q]), float(te[q+1])])
        rec.append(r)
    for r in rec:
        r['wa'] = r['T']+r['I']
    st = max(1, len(rec)//40)
    for r in rec[:3]+rec[3::st]:
        print(np.round(np.degrees(r['th']), 3), ' '.join(f'{k}={r.get(k, 0):.4f}' for k in ('x1', "y1'", 'x2', 'y2', 'y1', 'T', 'Inaka', 'Ifar', 'I', 'wa')))
    m = max(rec, key=lambda r: r['wa'])
    print('最大の和', m['wa'], 'θ の箱（度）', np.degrees(m['th']), ' 線 .70710678 との余り', 2**-.5-m['wa'], '可' if m['wa'] < 2**-.5 else '否')
    assert all(a['th'][1] == b['th'][0] for a, b in zip(rec[1:], rec[2:])) or len(sel) < NT
    json.dump(dict(NT=NT, sel=len(sel), theta0=z, env=env, max=m, rec=[{k: round(v, 6) if isinstance(v, float) else v for k, v in r.items() if k[0] != 'G'} for r in rec]), open(sys.argv[1], 'w'))
