"""区間演算（numpy の配列）。加減乗は 1 演算ごとに nextafter で外へ、sin・cos は 4 ulp ずつ外へ広げる（libm の誤りの許し）。"""
import numpy as np
INF = np.inf
PI = np.pi


def dn(x): return np.nextafter(x, -INF)
def up(x): return np.nextafter(x, INF)


class I:
    __slots__ = ('lo', 'hi')
    __array_ufunc__ = None

    def __init__(s, lo, hi=None):
        s.lo = np.asarray(lo, float)
        s.hi = s.lo if hi is None else np.asarray(hi, float)

    def __add__(a, b):
        b = iv(b)
        return I(dn(a.lo+b.lo), up(a.hi+b.hi))
    __radd__ = __add__
    def __neg__(a): return I(-a.hi, -a.lo)
    def __sub__(a, b): return a+(-iv(b))
    def __rsub__(a, b): return iv(b)+(-a)

    def __mul__(a, b):
        b = iv(b)
        p, q, r, t = a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi
        return I(dn(np.minimum(np.minimum(p, q), np.minimum(r, t))), up(np.maximum(np.maximum(p, q), np.maximum(r, t))))
    __rmul__ = __mul__

    def inv(a):
        assert np.all((a.lo > 0) | (a.hi < 0))
        return I(dn(1/a.hi), up(1/a.lo))
    def __truediv__(a, b): return a*iv(b).inv()
    def __rtruediv__(a, b): return iv(b)*a.inv()

    def mag(a): return np.maximum(np.abs(a.lo), np.abs(a.hi))
    def mig(a): return np.where((a.lo <= 0) & (a.hi >= 0), 0.0, np.minimum(np.abs(a.lo), np.abs(a.hi)))

    def pw(a, n):
        """整数の冪（n ≥ 1）。偶数の冪は 0 をまたいでも負にならない。"""
        if n % 2:
            l, h = a.lo, a.hi
        else:
            l, h = a.mig(), a.mag()
        pl, ph_ = l, h
        for _ in range(n-1):       # 符号つきの単調な冪
            pl = np.where(l*pl >= 0, dn(pl*l), dn(pl*l))
            ph_ = up(ph_*h)
        if n % 2:
            # 負の側は、大きさで外へ
            f = 1+4e-16*n
            pl = np.where(l < 0, -(np.abs(l)**n)*f, np.abs(l)**n/f)
            ph_ = np.where(h < 0, -(np.abs(h)**n)/f, np.abs(h)**n*f)
            pl, ph_ = pl-np.abs(pl)*1e-15, ph_+np.abs(ph_)*1e-15
        return I(np.maximum(pl, 0) if n % 2 == 0 else pl, ph_)

    def __getitem__(a, k): return I(a.lo[k], a.hi[k])
    def sh(a): return np.broadcast(a.lo, a.hi).shape


def iv(x): return x if isinstance(x, I) else I(x)


def _ext(lo, hi, c):
    """[lo, hi] が c + 2πk を含むか（少し広めに「含む」と言う）。"""
    k = np.ceil((lo-c)/(2*PI)-1e-9)
    return c+2*PI*k <= hi+1e-9*(1+np.abs(hi))


def cos(a):
    p, q = np.cos(a.lo), np.cos(a.hi)
    e = 1e-15
    lo = np.where(_ext(a.lo, a.hi, PI), -1.0, np.maximum(np.minimum(p, q)-e, -1))
    hi = np.where(_ext(a.lo, a.hi, 0.0), 1.0, np.minimum(np.maximum(p, q)+e, 1))
    return I(lo, hi)


def sin(a):
    p, q = np.sin(a.lo), np.sin(a.hi)
    e = 1e-15
    lo = np.where(_ext(a.lo, a.hi, -PI/2), -1.0, np.maximum(np.minimum(p, q)-e, -1))
    hi = np.where(_ext(a.lo, a.hi, PI/2), 1.0, np.minimum(np.maximum(p, q)+e, 1))
    return I(lo, hi)


def hull(a, b): return I(np.minimum(a.lo, b.lo), np.maximum(a.hi, b.hi))


KL = [162863/75600, -70799/100800, 34847/252000, -19727/1512000]


def K1(w):
    r = iv(KL[0])
    for l in (1, 2, 3):
        r = r+2*KL[l]*cos(l*w)
    return r


def K1p(w):
    r = iv(0.0)
    for l in (1, 2, 3):
        r = r-(2*l*KL[l])*sin(l*w)
    return r


def _ph0(x):
    """|x| ≤ 4 の点（倍精度。相対 1e-14 の許しは呼ぶ側で）。"""
    return np.sinc(x/(2*PI))**6*(1-x*x/60)


def _lg(u):
    """3(cot u − 1/u)、0 ≤ u ≤ 2。0 の近くは級数。"""
    s = np.where(u < .3, u, .3)
    ser = -3*(s/3+s**3/45+2*s**5/945+s**7/4725+2*s**9/93555+1382*s**11/638512875)
    v = np.where(u < .3, 1.0, u)
    return np.where(u < .3, ser, 3*(np.cos(v)/np.sin(v)-1/v))


def phih(x):
    """φ̂ の区間の値と、その微分の区間の値。
    |x| ≤ 4（全部）では φ̂ は |x| で減り、φ̂′ = φ̂·3(cot u − 1/u) − (x/30) sinc⁶（u = x/2、各因子が単調）。
    ほかは (s/u)⁶(1 − x²/60) を区間でそのまま。x は 0 を含む箱でもよい。"""
    a, b = x.mig(), x.mag()
    near = b <= 4.0
    A, B = np.where(near, a, 0.0), np.where(near, b, 0.0)
    f = 2e-14
    v = I(_ph0(B)*(1-f), _ph0(A)*(1+f))
    lg = I(_lg(B/2)*(1+1e-13)-1e-15, _lg(A/2)*(1-1e-13)+1e-15)
    sc = I(np.sinc(B/(2*PI))**6*(1-f), np.sinc(A/(2*PI))**6*(1+f))
    d = v*lg-I(A, B)*sc/30.0                    # x > 0 での φ̂′（≤ 0）
    d = I(np.where(x.lo >= 0, d.lo, np.where(x.hi <= 0, -d.hi, -d.mag())),
          np.where(x.lo >= 0, d.hi, np.where(x.hi <= 0, -d.lo, d.mag())))
    # 遠い側：0 を含まない
    nz = ~near
    L_ = np.where(nz & (a > 0), x.lo, 5.0)
    H_ = np.where(nz & (a > 0), x.hi, 5.0)
    u = I(L_/2, H_/2)
    s, c, ui = sin(u), cos(u), u.inv()
    q = 1-(I(L_, H_).pw(2))/60.0
    s5, ui6 = s.pw(5), ui.pw(6)
    s6 = s.pw(6)
    vf = s6*ui6*q
    df = 3.0*(s5*c*ui6-s6*ui6*ui)*q-s6*ui6*I(L_, H_)/30.0
    bad = nz & (a == 0)
    assert not np.any(bad), '箱が広すぎる'
    return (I(np.where(near, v.lo, vf.lo), np.where(near, v.hi, vf.hi)),
            I(np.where(near, d.lo, df.lo), np.where(near, d.hi, df.hi)))


def tamesi():
    """道具の確かめ：乱数の箱の中の点の値が、区間に入る。"""
    g = np.random.default_rng(0)
    m = g.uniform(-30, 30, 200000)
    w = 10**g.uniform(-6, -1.3, m.size)
    X = I(m-w, m+w)
    p = m+w*g.uniform(-1, 1, m.size)
    v, d = phih(X)
    f = lambda z: np.sinc(z/(2*PI))**6*(1-z*z/60)
    e = 1e-5
    fd = (f(p-2*e)-8*f(p-e)+8*f(p+e)-f(p+2*e))/(12*e)
    assert np.all((f(p) >= v.lo-1e-18) & (f(p) <= v.hi+1e-18))
    assert np.all((fd >= d.lo-1e-9) & (fd <= d.hi+1e-9))
    for F, G in ((sin, np.sin), (cos, np.cos)):
        r = F(X)
        assert np.all((G(p) >= r.lo) & (G(p) <= r.hi))
    for n in (2, 3, 5, 6):
        r = X.pw(n)
        assert np.all((p**n >= r.lo-abs(p**n)*1e-15) & (p**n <= r.hi+abs(p**n)*1e-15)), n
    # 核：1/φ̂ と 6 次まで合う
    z = np.array([.05, .1, .2])
    k = KL[0]+2*sum(KL[l]*np.cos(l*z) for l in (1, 2, 3))
    r = (k*f(z)-1)/z**8
    assert np.all(np.abs(r[1:]-r[2]) < .01) and abs(r[2]) < .1, r
    print('区間の道具：可')


if __name__ == '__main__':
    tamesi()
