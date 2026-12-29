"""#949 の小さい照らし（紙の外。走りも走りの記録も使わない）。枝 t/949-tsugime、紙は 949_tsugime.md の 7 節。
流す前に固定した見込み（紙の表の A〜F。C〜E は、次数の数えを見分けるために点の数 n を振る分をここで足した）：
 A  n = 8, 12, 16, 24：sup_d |E[(d-x)_+^2]|/d^3 = 1/3、x_{k+1}/x_k の最大は x_2/x_1 で約 5.3
 B  M(d) = max_{d' <= d}|E_12(d')|、d = 1.8/N：和 N^2 M の倍率 36 -> 48 は 1.78 以下（1.15 の近く）。N > 196 では和は 1/N に比例
 C  切れていないセル、(5,5) 次の乱数の流れ関数、中点の写し：誤差の theta の傾きは n = 6, 8, 10, 12 で 1, 2, 3, 4（10 + 4k <= 2n - 1）
 D  まっすぐな斜めの辺：n = 10, 14, 18, 22, 24 で 1, 2, 3, 4, 4（19 + 8k <= 2n - 1）
 E  曲がった辺、|v|^2：q の傾きは n = 10, 11, 12 で 1, 3, 5（2n - 19）。薄くしても、短い区間でも、誤差 / q^(2n-19) は大きくならない
 F  1 次元の周期の並進、v = sum a_j phi'(x - j)：eps の d の傾きは d < x_1 で 3
計算は longdouble。使い方： python 949_terashi.py 出力.json"""
import sys, json, numpy as np
L = np.longdouble
def gauss(n):
    x = np.polynomial.legendre.leggauss(n)[0].astype(L)
    for _ in range(4):
        p0, p1 = np.ones_like(x), x.copy()
        for k in range(2, n + 1): p0, p1 = p1, ((2*k - 1)*x*p1 - (k - 1)*p0)/L(k)
        dp = n*(x*p1 - p0)/(x*x - 1); x = x - p1/dp
    p0, p1 = np.ones_like(x), x.copy()
    for k in range(2, n + 1): p0, p1 = p1, ((2*k - 1)*x*p1 - (k - 1)*p0)/L(k)
    dp = n*(x*p1 - p0)/(x*x - 1); w = 2/((1 - x*x)*dp*dp); return (x + 1)/2, w/2
def E(n, d): x, w = gauss(n); t = np.maximum(d[:, None] - x[None, :], 0); return (w*t*t).sum(1) - d**3/3
def slope(x, y): return [round(float(np.log(abs(y[i]/y[i + 1]))/np.log(x[i]/x[i + 1])), 2) for i in range(len(x) - 1)]
out = {}
# A
A = {}
for n in (8, 12, 16, 24):
    x, w = gauss(n); d = np.linspace(0, 1, 100001).astype(L)[1:]; r = np.abs(E(n, d))/d**3; q = x[1:]/x[:-1]
    A[n] = dict(sup=float(r.max()), x1=float(x[0]), ratio_max=float(q.max()), ratio_first=float(q[0]), inside_max=float(r[d > x[0]].max()))
out["A"] = A
# B
B = []
for N in (24, 36, 48, 60, 96, 150, 192, 256, 384, 768):
    d = (np.linspace(0, 1, 40001).astype(L)[1:])*L(1.8)/N; m = float(np.abs(E(12, d)).max()); m24 = float(np.abs(E(24, d)).max()); B.append(dict(N=N, d=1.8/N, M12=m, sum12=m*N*N, M24=m24, sum24=m24*N*N))
out["B"] = dict(rows=B, ratio_36_48=[B[2][k]/B[1][k] for k in ("sum12", "sum24")])
# 2 次元の多項式：流れ関数の係数 c[i, j]（x^i y^j、(5,5) 次、区間の真ん中を原点に）
rng = np.random.default_rng(949)
def field(c):
    i = np.arange(6)
    def f(x, y):
        X = np.stack([(x - L(.5))**k for k in range(6)]); Y = np.stack([(y - L(.5))**k for k in range(6)])
        dX = np.stack([k*(x - L(.5))**max(k - 1, 0) for k in range(6)]); dY = np.stack([k*(y - L(.5))**max(k - 1, 0) for k in range(6)])
        return np.einsum("ij,i...,j...->...", c, X, dY), -np.einsum("ij,i...,j...->...", c, dX, Y)
    return f
def rnd():
    c = rng.standard_normal((6, 6)).astype(L)*L(2)**(np.add.outer(np.arange(6), np.arange(6))); g = np.linspace(0, 1, 21).astype(L); x, y = np.meshgrid(g, g); u, v = field(c)(x, y); return c/np.sqrt((u*u + v*v).max())
def moved(F, V, th, x, y):
    X, Y = x.copy(), y.copy()
    for _ in range(80): u, v = V((x + X)/2, (y + Y)/2); X, Y = x + th*u, y + th*v
    a, b = F(X, Y); return a*a + b*b
def cell(n, f):
    g, w = gauss(n); x, y = np.meshgrid(g, g, indexing="ij"); return (np.outer(w, w)*f(x, y)).sum()
def cut(n, f, g_, a=0.0, b=1.0):
    g, w = gauss(n); o = L(a) + (L(b) - L(a))*g; t = g_(o); x = np.repeat(o[:, None], n, 1); y = t[:, None]*g[None, :]; return ((L(b) - L(a))*w[:, None]*t[:, None]*w[None, :]*f(x, y)).sum()
ths = [L(.08), L(.04), L(.02), L(.01)]; pairs = [(field(rnd()), field(rnd())) for _ in range(6)]
def sweep(rule, ns, nref):
    o = {}
    for n in ns:
        e = np.array([[abs(rule(n, lambda x, y: moved(F, V, th, x, y)) - rule(nref, lambda x, y: moved(F, V, th, x, y))) for th in ths] for F, V in pairs]).max(0); o[n] = dict(err=[float(z) for z in e], slope=slope(ths, e))
    return o
out["C"] = sweep(cell, (6, 8, 10, 12), 30)
out["D"] = sweep(lambda n, f: cut(n, f, lambda o: L(.3) + L(.5)*o), (10, 14, 18, 22, 24), 40)
# E
Eo = {}; qs = [L(.4), L(.2), L(.1), L(.05)]
for n in (10, 11, 12):
    f0 = lambda F: (lambda x, y: sum(z*z for z in F(x, y))); er = lambda w, s, q, l: max(abs(cut(n, f0(F), lambda o: L(w) + L(s)*o + q*o*o/2, 0, l) - cut(40, f0(F), lambda o: L(w) + L(s)*o + q*o*o/2, 0, l)) for F, _ in pairs)
    e = [er(.3, .5, q, 1) for q in qs]; p = 2*n - 19
    Eo[n] = dict(err=[float(z) for z in e], slope=slope(qs, e), thin={f"w={w:g},s={s:g},l={l:g}": float(er(w, s, L(.2), l)/L(.2)**p) for w, s, l in ((.3, .5, 1), (.3, .5, .1), (.3, .5, .01), (1e-2, .5, 1), (1e-6, .5, 1), (1e-2, 0, 1), (1e-6, 0, 1), (1e-6, 0, .01))})
out["E"] = Eo
# F：phi の節点の値・1 階・2 階（190 の 2 節）から、区間ごとの 5 次の Hermite
val = {0: (8/L(15), 0, -L(9)/10), 1: (L(2)/9, -L(2)/5, L(4)/15), 2: (L(1)/90, -L(1)/20, L(11)/60), 3: (0, 0, 0)}
def nd(k): a = val.get(abs(k), (0, 0, 0)); return (a[0], a[1]*(1 if k >= 0 else -1), a[2])
M6 = np.array([[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 2, 0, 0, 0], [1, 1, 1, 1, 1, 1], [0, 1, 2, 3, 4, 5], [0, 0, 2, 6, 12, 20]], float); Mi = np.rint(np.linalg.inv(M6)*2).astype(L)/2
P = {k: Mi @ np.array([*nd(k), *nd(k + 1)], dtype=L) for k in range(-3, 3)}
def dphi(t): k = np.floor(t).astype(int); s = t - k; o = np.zeros_like(t); [o.__iadd__(np.where(k == j, sum(m*P[j][m]*s**(m - 1) for m in range(1, 6)), 0)) for j in P]; return o
xi = np.linspace(0, np.pi, 129).astype(L)
def quad(n, d):
    g, w = gauss(n); s = g + d; js = np.arange(-4, 6); V = np.stack([dphi(s - j) for j in js]); c = np.cos(np.outer(xi, js)) @ V; z = np.sin(np.outer(xi, js)) @ V; return (c*c + z*z) @ w
ex = quad(12, L(0)); ds = [L(.008), L(.004), L(.002), L(.001)]; eps = lambda d: float(np.abs(quad(12, d)[1:]/ex[1:] - 1).max()); e = [eps(d) for d in ds]
env = []
for N in (24, 36, 48, 60, 96, 192, 384, 768): m = max(eps(L(1.8)/N*k/60) for k in range(1, 61)); env.append(dict(N=N, eps=m, sum=m*N*N, over_d3=m/(1.8/N)**3))
out["F"] = dict(err=e, slope=slope(ds, e), env=env, ratio_36_48=env[2]["sum"]/env[1]["sum"])
json.dump(out, open(sys.argv[1], "w"), indent=1, ensure_ascii=False); print(json.dumps(out, indent=1))
