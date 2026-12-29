"""#949 の小さい照らしの 2 本め。1 本め（949_terashi.py）の C〜E は、傾きが頭打ちの前で次数の数えを見分けず、F は見込み 3 に対し 4 だった。
その 2 つを分けて見る。流す前に固定した見込み：
 C2 切れていないセル、写しの誤差を theta のべきに分けた係数 e_k（複素の円の上の値から）：10 + 4k <= 2n - 1 なら丸め、超えた最初の k で 0 でない
    （n = 6, 8, 10, 12 で最初の k = 1, 2, 3, 4）
 D2 まっすぐな斜めの辺：19 + 8k <= 2n - 1 なら丸め、最初の k = 1, 2, 3（n = 10, 14, 18）
 E2 曲がった辺、|v|^2：q のべき j の係数は j < 2n - 19 で丸め、j = 2n - 19 で 0 でない（n = 10, 11, 12 で 1, 3, 5）
 H  曲がった辺と写し、n = 14：theta^k q^j の係数は 19 + 8k + j <= 27 で丸め。(1,0) は丸め、(1,1)・(2,0) は 0 でない
 G  F が 4 になる訳＝面の打ち消し（1 次元の一様な並進では、面の和 sum v[v''] が反対称で消える）なら、面の数が有限で端の在る時（両端の外の面を足さない）は 3 に戻る。
    周期の側の sum v[v''] の対称な部分は丸め
使い方： python 949_terashi2.py 出力.json"""
import sys, json, numpy as np
L = np.longdouble; CL = np.clongdouble
def gauss(n):
    x = np.polynomial.legendre.leggauss(n)[0].astype(L)
    def leg(x):
        p0, p1 = np.ones_like(x), x.copy()
        for k in range(2, n + 1): p0, p1 = p1, ((2*k - 1)*x*p1 - (k - 1)*p0)/L(k)
        return p1, n*(x*p1 - p0)/(x*x - 1)
    for _ in range(4): p, dp = leg(x); x = x - p/dp
    dp = leg(x)[1]; return (x + 1)/2, 1/((1 - x*x)*dp*dp)
rng = np.random.default_rng(949)
def field(c):
    def f(x, y):
        X = np.stack([(x - L(.5))**k for k in range(6)]); Y = np.stack([(y - L(.5))**k for k in range(6)])
        dX = np.stack([k*(x - L(.5))**max(k - 1, 0) for k in range(6)]); dY = np.stack([k*(y - L(.5))**max(k - 1, 0) for k in range(6)])
        return np.einsum("ij,i...,j...->...", c, X, dY), -np.einsum("ij,i...,j...->...", c, dX, Y)
    return f
def rnd():
    c = rng.standard_normal((6, 6)).astype(L)*L(2)**(np.add.outer(np.arange(6), np.arange(6))); g = np.linspace(0, 1, 21).astype(L); x, y = np.meshgrid(g, g); u, v = field(c)(x, y); return c/np.sqrt((u*u + v*v).max())
def moved(F, V, th, x, y):
    X, Y = x + 0j, y + 0j
    for _ in range(45): u, v = V((x + X)/2, (y + Y)/2); X, Y = x + th*u, y + th*v
    a, b = F(X, Y); return a*a + b*b
def cell(n, f): g, w = gauss(n); x, y = np.meshgrid(g, g, indexing="ij"); return (np.outer(w, w)*f(x, y)).sum()
def cut(n, f, g_): o, w = gauss(n); t = g_(o); x = np.repeat(o[:, None], n, 1); y = t[:, None]*o[None, :]; return (w[:, None]*t[:, None]*w[None, :]*f(x, y)).sum()
m = 16; om = np.exp(2j*np.pi*np.arange(m)/m).astype(CL); ang = 2*np.pi*L(1)*np.arange(m).astype(L)/m; om = np.cos(ang) + 1j*np.sin(ang)
def coef(v, r, k): return (v*om**(-k)).sum()/m/r**k
F, V = field(rnd()), field(rnd()); r = L(.05); out = {}
def series(rule, n, nref, K): v = np.array([rule(n, lambda x, y: moved(F, V, r*z, x, y)) - rule(nref, lambda x, y: moved(F, V, r*z, x, y)) for z in om]); return [float(abs(coef(v, r, k))*r**k) for k in range(K)]
out["C2"] = {n: series(cell, n, 30, 6) for n in (6, 8, 10, 12)}
out["D2"] = {n: series(lambda n, f: cut(n, f, lambda o: L(.3) + L(.5)*o), n, 40, 5) for n in (10, 14, 18)}
f0 = lambda x, y: sum(z*z for z in F(x, y)); rq = L(.4); gq = lambda q: (lambda o: L(.3) + L(.5)*o + q*o*o/2)
out["E2"] = {n: [float(abs(coef(np.array([cut(n, f0, gq(rq*z)) - cut(40, f0, gq(rq*z)) for z in om]), rq, j))*rq**j) for j in range(8)] for n in (10, 11, 12)}
W = np.array([[cut(14, lambda x, y: moved(F, V, r*a, x, y), gq(rq*b)) - cut(40, lambda x, y: moved(F, V, r*a, x, y), gq(rq*b)) for b in om] for a in om])
out["H"] = {f"k={k},j={j}": float(abs((W*om[:, None]**(-k)*om[None, :]**(-j)).sum())/m**2) for k in range(3) for j in range(5)}
# G：phi の区間ごとの 5 次の Hermite（190 の 2 節の節点の値）
val = {0: (8/L(15), L(0), -L(9)/10), 1: (L(2)/9, -L(2)/5, L(4)/15), 2: (L(1)/90, -L(1)/20, L(11)/60)}
def nd(k): a = val.get(abs(k), (L(0),)*3); return (a[0], a[1]*(1 if k >= 0 else -1), a[2])
M6 = np.array([[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 2, 0, 0, 0], [1]*6, [0, 1, 2, 3, 4, 5], [0, 0, 2, 6, 12, 20]], float); Mi = np.rint(np.linalg.inv(M6)*2).astype(L)/2
P = {k: Mi @ np.array([*nd(k), *nd(k + 1)], dtype=L) for k in range(-3, 3)}
def bas(cellno, s, js): return np.stack([sum(k*P[cellno - j][k]*s**(k - 1) for k in range(1, 6)) if -3 <= cellno - j < 3 else 0*s for j in js])   # phi'(x - j)、セル cellno の多項式を s = x - cellno で
def d2(cellno, s, js): return np.array([sum(k*(k - 1)*(k - 2)*P[cellno - j][k]*s**(k - 3) for k in range(3, 6)) if -3 <= cellno - j < 3 else L(0) for j in js])
Mc = 8; js = np.arange(-2, Mc + 3); g, w = gauss(12); g40, w40 = gauss(40)
def fold(d):
    """面 1..Mc-1 だけの折れの分：セル k の則 - 積分を、(F - F_k)(x + d) に当てる"""
    A = np.zeros((len(js),)*2, L)
    for k in range(Mc - 1):
        for s, ww, sg in ((g, w, 1), (1 - d + d*g40, d*w40, -1)):
            on = s + d > 1; t = s[on] + d; a, b = bas(k + 1, t - 1, js), bas(k, t, js); A += sg*((a*ww[on]) @ a.T - (b*ww[on]) @ b.T)
    return A
Mass = sum((bas(k, g, js)*w) @ bas(k, g, js).T for k in range(Mc)).astype(float); ev, U = np.linalg.eigh(Mass); keep = ev > 1e-8*ev[-1]; T = U[:, keep]/np.sqrt(ev[keep])
ds = [L(.008), L(.004), L(.002), L(.001)]; e = [float(np.abs(np.linalg.eigvalsh(T.T @ fold(d).astype(float) @ T)).max()) for d in ds]
J = sum(np.outer(bas(k, np.zeros(1, L), js)[:, 0], d2(k, L(0), js) - d2(k - 1, L(1), js)) for k in range(1, Mc))
jp = np.arange(-40, 41); v0 = bas(0, np.zeros(1, L), jp)[:, 0]; j0 = d2(0, L(0), jp) - d2(-1, L(1), jp); xi = np.linspace(0, np.pi, 65).astype(L); ph = np.cos(np.outer(xi, jp)) + 1j*np.sin(np.outer(xi, jp))
out["G"] = dict(err=e, slope=[round(float(np.log2(e[i]/e[i + 1])), 2) for i in range(3)], over_d3=[e[i]/float(ds[i])**3 for i in range(4)], kept=int(keep.sum()), free_end_sym=float(np.abs(J + J.T).max()), periodic_sym=float(np.abs((np.conj(ph @ v0)*(ph @ j0)).real).max()), periodic_size=float(np.abs(np.conj(ph @ v0)*(ph @ j0)).max()))
json.dump(out, open(sys.argv[1], "w"), indent=1, ensure_ascii=False); print(json.dumps(out, indent=1))
