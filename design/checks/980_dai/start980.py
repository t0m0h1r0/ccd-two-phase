"""#980 の始めの形と速さ。S0・S1・S2 は start145.py（045f9d66 の写し、1 字も替えない）を、中心だけ替えて使う。
P0・PS・PL は一様な流れ U に乗った等間隔の円。**擾乱の形の数（PS・PL、U）は案で、固定の表に無い**（KARI）。走りの head に kari と書く。"""
import numpy as np, start145 as ST
R, GAM, MU = ST.R, ST.GAM, ST.MU; POS = {"1": (0., 0.), "2": (.31, .17), "3": (.5, .23)}
UP = np.array([1.2, .6]); EPS = 1e-3; KARI = dict(U=UP.tolist(), eps=EPS, PS=dict(k=6), PL=dict(d=.05, w=.045, m=6))      # 案。U：斜めで、時刻 1 までに箱を 1 回より多く横切る
KINDS = ("S0", "S1", "S2", "P0", "PS", "PL")
def rel(x, c): return (np.asarray(x) - c + .5) % 1 - .5
def ps(X, Y, k=KARI["PS"]["k"]): a = 2*np.pi*k; return np.sin(a*X)*np.cos(a*Y), -np.cos(a*X)*np.sin(a*Y)
def pl(X, Y, side, d=KARI["PL"]["d"], w=KARI["PL"]["w"], m=KARI["PL"]["m"]):
    """rot of (1 - q^2)^4 cos(m th), q = (r - rc)/w, rc = R - d (light inside) or R + d (light outside): zero at the interface, width fixed; largest speed about 1"""
    r, t = np.hypot(X, Y), np.arctan2(Y, X); q = (r - R - side*d)/w; b = np.where(np.abs(q) < 1, 1 - q*q, 0.); f, g = b**4*np.cos(m*t), -8*q*b**3/w*np.cos(m*t); h = -m*np.sin(m*t)*b**4/np.maximum(r, 1e-9); n = w/(8*7**-.5*(6/7)**3); return n*(g*np.sin(t) + h*np.cos(t)), -n*(g*np.cos(t) - h*np.sin(t))
def start(kind, drop, n, N, pos):
    """(center, curve coefficients, U, start velocity (phase, x, y) or None)"""
    ctr = .5 + np.array(POS[pos])/N; ST.CTR = ctr; ST.Z0 = ctr[0] + 1j*ctr[1]
    if kind[0] == "S": c, f = ST.start(kind, n); return ctr, c, np.zeros(2), f
    light = {"l": "L", "h": "H"}[drop]; e = EPS*float(np.hypot(*UP))
    def f(ph, x, y):
        X, Y = rel(x, ctr[0]), rel(y, ctr[1]); u = v = 0*X
        if kind == "PS": u, v = ps(X, Y)
        if kind == "PL" and ph == light: u, v = pl(X, Y, -1 if drop == "l" else 1)
        return UP[0] + e*u, UP[1] + e*v
    return ctr, ST.even(n), UP, f
