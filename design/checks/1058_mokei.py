"""#1058 の小さい独立の模型。写しの台本 crest/step/theta.py（main 8baa8f15 と同じ字。替えない）を、紙で作った隙間だけで呼ぶ。
流れ・段・粘性・密度は無い。CREST の走り・記録・保存した状態は読まない。使い方：python 1058_mokei.py <出力 JSON>（リポジトリの根で、台帳を通す）

作り：c1 = 円のスプライン（節点 Nc）。像 z(sigma) = c1(sigma) + (f(sigma) + b) n(sigma)、f ＝弧長の 2 階が a_j だけ跳ぶ折れの和（周期の B3）。
b は、像と c1 の囲む面積が等しくなる定数。標本は sigma_i = (i + delta) Nc/M。top ＝番号 M/2 の成分、chat = top/平均|z'|。

見込みと読みの線（流す前に commit。外れたら外れと書く）
P1 (1a) c0(delta+1) = -c0(delta) が、折れ 12 個・乱数 2 組・delta 9 つで、|和| <= 1e-3 * max|c0| かつ <= 1e-14。
        補間の曲線は delta -> delta+1 で平行移動 2C だけ（外れ <= 1e-14）。c0 = 0 の delta_* は [0,1] に在り、二分法で |c0| <= 1e-4 max|c0|。
P2 (1b) 写し 1 回の後の和 D1 = c1(delta) + c1(delta+1) は 0 でない：隙間の大きさを 2 倍にすると、max|D1| は 3〜9 倍（1 次なら 2 倍）。
        delta_* での |chat_1| は 0 でなく、丸め（1e-15）の 10 倍を超え、|chat_1| <= 3 (kappa v + slope + X) F（F = sum|chat_j|）。
P3 (1c) 円、e_i = a(2 + (-1)^i) と、番号を 1 つずらした e_i = a(2 - (-1)^i)：max|e|/a は 3,2,1,2,3 と 3,4,5,6,7（2% の内）。線 1.5a なら片方だけ届く。
P4 (2)  折れ 12 個・2 組。k >= 3 で：delta_* の max|e| は |mu| + k|chat_1| の 10% の内（mu = (A(c1) - A(補間の曲線))/|Gamma|）、
        (ア) 番号 M/2 を隙間の側で cos・sin のまま運ぶ形は |mu| の 5% の内で動かない、(捨てる) 番号 M/2 を捨てる形は |mu| + |chat| の 10% の内で動かない。
        今の形（delta = 0）は 1 回ごとに |chat| ずつ平均が動く（10% の内）。
P5 (2c) 折れ 2 つ（+a, -a、間隔 (n + 1/2) h_s、n 奇数）：c0 = 0 の delta は [0,1) に 1 つだけで、そこの底は h_s^3 a/(64 |Gamma|) の 10% の内。
P6      曲線の空間の元（乱数の係数）の番号 M/2 の成分は、m が偶数ならどの delta でも 1e-15 以下、m が奇数なら 0 でない。"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "crest", "step"))
import theta as TH
from curve import evalz, area_quad
OUT = {}; W = .08; R0 = .26; CTR = .5473 + .5119j; NC = 32; M = 512
C1 = CTR + R0*np.exp(2j*np.pi*np.arange(NC)/NC); A1 = area_quad(C1); RC = np.sqrt(A1/np.pi); L = 2*np.pi*RC; HS = L/M


def top(f): return complex((f*(-1.)**np.arange(len(f))).mean())
def B3(x): x = x - np.floor(x); return x**3 - 1.5*x**2 + .5*x


class Img:
    """像の曲線：sigma -> z。折れの位置 u_j（番号 delta = 0 の標本の単位、0..M）、跳び a_j。"""
    def __init__(s, u, a, wave=0.):
        s.u, s.a, s.w = np.asarray(u, float), np.asarray(a, float), wave; q = np.arange(1 << 16)*NC/(1 << 16); sp = np.abs(evalz(C1, q, 1)); k = 1/RC; s.b = 0.
        for _ in range(4): f = s.f(q); s.b -= ((f + k*f*f/2)*sp).mean()/((1 + k*f)*sp).mean()
        s.v = float(np.abs(s.f(q)).max()); s.slope = float(np.abs(np.diff(s.f(q))).max()/(L/(1 << 16)))
    def f(s, sig): t = sig/NC; return sum(-a*L*L*B3(t - u/M)/6 for u, a in zip(s.u, s.a)) + s.w*np.cos(6*np.pi*t) + s.b
    def z(s, dl, n=M): sig = (np.arange(n) + dl)*NC/n; T = evalz(C1, sig, 1); return evalz(C1, sig) + s.f(sig)*(-1j*T/np.abs(T))
    def law(s, dl):
        """補題 3 の 1 次の式（delta 入り）：chat, mu, F = sum|chat_j|。隙間 e = -f なので跳びは -a。"""
        w = s.u - dl; i = np.ceil(w); x = i - w; g = HS**3/L; cj = -g/4*(-1.)**i*s.a*(x*x - x); return float(cj.sum()), float(g/6*(s.a*(x**3 - 1.5*x*x + .5*x)).sum()), float(np.abs(cj).sum())


def st(z):
    G = TH.Curve(z); e = TH.offset(G, C1); a = np.abs(G.d1); eb = (e*a).sum()/a.sum(); return G, e, float(eb), top((e - eb)*a).real/a.mean()
def mu_area(G): return float((A1 - np.pi*(s_k(G)*np.abs(G.F)**2).sum())/L)
def s_k(G): return G.k                                                  # 番号 M/2 の波数は 0（台本のまま）


def one2(G, e, x, keep):
    """theta.one と同じ式で、番号 M/2 の扱いだけを替えた写し。keep=True：c cos(Mp/2) と (2c/M) sin(Mp/2)。False：捨てる。"""
    n = G.n; ds = np.abs(G.d1); ep = (e - (e*ds).sum()/ds.sum())*ds; Fe = np.fft.fft(ep)/n; c = Fe[n//2].real if keep else 0.; Fe[n//2] = 0; k = np.fft.fftfreq(n, 1/n); FE = np.zeros_like(Fe); q = (k != 0); FE[q] = Fe[q]/(1j*k[q]); mem = {}
    def u(z):
        p, d, a, kp = G.near(z, mem.get("p")); mem["p"] = p; q = np.abs(d) < W; ex = np.where(q, (1 - np.minimum((d/W)**2, 1))**3, 0); dx = np.where(q, -6*d/W**2*(1 - np.minimum((d/W)**2, 1))**2, 0)
        g = G.ev(p, 0, Fe).real + c*np.cos(n*p/2); E = G.ev(p, 0, FE).real + 2*c/n*np.sin(n*p/2); return -1j*(g*ex*a/(np.abs(a)**2*(1 + kp*d)) + E*dx*G.normal(a))
    X = x.copy()
    for _ in range(40):
        Xn = x + u((x + X)/2); ch = np.abs(Xn - X).max(); X = Xn
        if ch < 1e-15: break
    return X


def run(z, k, how="now"):
    r = []; mu = None
    for it in range(k + 1):
        G, e, eb, ch = st(z); mu = mu_area(G) if mu is None else mu; r.append([float(np.abs(e).max()), eb, ch])
        if it < k: z = TH.one(G, e, W, z) if how == "now" else one2(G, e, z, how == "keep")
    return dict(mu=mu, rec=r)


def zero(I):
    a, b = 0., 1.; fa = st(I.z(a))[3]; fb = st(I.z(b))[3]; s = max(abs(fa), abs(fb))
    for _ in range(34):
        c = (a + b)/2; fc = st(I.z(c))[3]
        if fa*fc <= 0: b, fb = c, fc
        else: a, fa = c, fc
    return (a + b)/2, st(I.z((a + b)/2))[3], s


def folds(seed, amp): g = np.random.default_rng(seed); return g.random(12)*M, amp*g.standard_normal(12)


def p1():
    o = {}
    for sd in (1, 2):
        I = Img(*folds(sd, .01)); dl = np.arange(9)/8; r = []; tr = []; p = np.linspace(0, 6, 101)
        for d in dl:
            G, e, eb, ch = st(I.z(d)); H, e2, eb2, ch2 = st(I.z(d + 1)); C = G.F[M//2]; r.append([d, ch, ch2, I.law(d)[0], abs(C), eb, eb2, mu_area(G), I.law(d)[1]]); tr.append(float(np.abs(H.ev(p) - G.ev(p + 2*np.pi/M) + 2*C).max()))
        r = np.array(r); ds, c0, s = zero(I); o[f"seed{sd}"] = dict(table_delta_chat_chatnext_law_absC_ebar_ebarnext_muarea_mulaw=r.tolist(), max_sum=float(np.abs(r[:, 1] + r[:, 2]).max()), max_c0=float(np.abs(r[:, 1]).max()), translate_miss=max(tr), delta_star=ds, c0_at_star=c0, v=I.v)
    OUT["P1"] = o


def p2():
    o = {}
    for sd in (1, 2):
        for amp in (.01, .02):
            I = Img(*folds(sd, amp)); D = []
            for d in (0., .25, .5, .75):
                c = []
                for q in (d, d + 1): G, e, _, _ = st(I.z(q)); c.append(st(TH.one(G, e, W, G.z))[3])
                D.append([d, c[0], c[1], c[0] + c[1]])
            ds = zero(I)[0]; G, e, _, c0 = st(I.z(ds)); c1 = st(TH.one(G, e, W, G.z))[3]; X = .5*(np.pi*I.v/HS)**2; F = I.law(ds)[2]
            o[f"seed{sd}_a{amp:g}"] = dict(D1=D, max_D1=float(np.abs(np.array(D)[:, 3]).max()), delta_star=ds, chat0=c0, chat1=c1, F=F, v=I.v, slope=I.slope, X=X, bound=3*(I.v/RC + I.slope + X)*F)
    OUT["P2"] = o


def p3():
    a = 1e-7; i = np.arange(M); p = 2*np.pi*i/M; n = -1j*evalz(C1, i*NC/M, 1); n = n/np.abs(n); o = {}
    for nm, s in (("as_is", 1.), ("renumbered", -1.)): o[nm] = [x[0]/a for x in run(evalz(C1, i*NC/M) - a*(2 + s*(-1.)**i)*n, 4)["rec"]]
    OUT["P3"] = o


def p4():
    o = {}
    for sd in (1, 2):
        I = Img(*folds(sd, .01)); ds = zero(I)[0]; o[f"seed{sd}"] = dict(delta_star=ds, now_delta0=run(I.z(0.), 6), now_star=run(I.z(ds), 6), keep_delta0=run(I.z(0.), 6, "keep"), drop_delta0=run(I.z(0.), 6, "drop"))
    OUT["P4"] = o


def p5():
    n = 201; a = .01; I = Img([100.25, 100.25 + n + .5], [a, -a]); t = [[d, st(I.z(d))[3]] for d in np.arange(16)/16 + 1/64]; ds, c0, s = zero(I)
    OUT["P5"] = dict(formula=float(HS**3*a/(64*L)), delta_star=ds, c0=c0, max_c0=s, sign_table=t, star=run(I.z(ds), 5), delta0=run(I.z(0.), 5))


def p6():
    c = np.random.default_rng(3).standard_normal(NC) + 0j; o = {}
    for m in (15, 16): o[f"m{m}"] = [abs(top(evalz(c, (np.arange(m*NC) + d)/m))) for d in (0., .3, .5, .8)]
    OUT["P6"] = o


if __name__ == "__main__":
    for t in (p6, p3, p1, p5, p2, p4): t()
    json.dump(OUT, open(sys.argv[1], "w"), indent=1); print(json.dumps(OUT))
