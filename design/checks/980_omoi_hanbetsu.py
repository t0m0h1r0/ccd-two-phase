"""#980：中が重い滴の、外の固有の形の速度の差 1.0e-5 の判別。980_omoi_hanbetsu.py <N の台本の写し（469b1cde）> <980_nami_terashi.py の場所> <980_omoi_chi.py・980_omoi_suu.py の場所（t/980-omoi の f0f646e2）>。歩は流さない"""
import sys, os, importlib, numpy as np
sys.path[:0] = [os.path.abspath(p) for p in sys.argv[1:4]]
import nami_omoi980 as NO; C = importlib.import_module("980_omoi_chi"); S = C.S
R, TH0, CTR = .26, .1, np.array([.5, .5]); mx = lambda a: float(np.abs(a).max())
w = NO.NamiO(24, R, .02, 1., 1e-3, .01, .1, CTR); q = np.linspace(0, 2*np.pi, 61)[:-1]
RR = [.247, .26, .30, .35, .40, .44, .47]
def g(F, p, r):
    r = 0*q + r; ur, ut = F.psith(p, r, q, 0)/r, -F.psi(p, r, q, 1); return np.array([ur*np.cos(q) - ut*np.sin(q), ur*np.sin(q) + ut*np.cos(q)])/R
def kv2(n, z, t=np.arange(0, 12, .0125)):      # 積分の刻みを 1/4 に
    n = abs(int(n)); z = np.asarray(z, complex); sh = z.shape; z = z.reshape(-1, 1); W = np.full(t.size, .0125); W[0] /= 2
    e = -z*np.cosh(t); return (.5*((np.exp(e + n*t) + np.exp(e - n*t)) @ W)).reshape(sh)
def iv2(n, z):
    n = abs(int(n)); z = np.asarray(z, complex); t = np.ones_like(z)
    for j in range(1, n + 1): t = t*z/2/j
    o = t.copy(); u = z*z/4
    for j in range(1, 160): t = t*u/(j*(j + n)); o = o + t
    return o
a = {r: w.direct("H", r*np.exp(1j*q))[1:3] for r in RR}; m = max(mx(v) for v in a.values())
print("外の u の差 / 最大。欄は r =", RR)
def row(nm, M): e = S.Eig(1., 1e-3, M=M, mean="b"); z = e.find(); F = C.Field(e, TH0); v = {r: g(F, "H", r) for r in RR}; print(f"{nm:24s}", *[f"{mx(v[r] - a[r])/m:.1e}" for r in RR], "根の差 %.1e" % abs(z - w.s), flush=True); return v
v = {M: row(f"山 {M}", M) for M in (11, 23, 35)}
print("山 35 と 23 の差", *[f"{mx(v[35][r] - v[23][r])/m:.1e}" for r in RR])
k0, i0 = S.kv, S.iv; S.kv, S.iv = kv2, iv2; u = row("山 35、積分 1/4・冪 2 倍", 35); S.kv, S.iv = k0, i0
print("その差（自分どうし）", *[f"{mx(u[r] - v[35][r])/m:.1e}" for r in RR])
# S_j：正方形の和の切り口。G8 = 3/7 G4^2
print("S8 と 3 S4^2/7 の差", S.lattice(.65+.8j, 24)[0][8] - 3*3.1512120021538975**2/7)
