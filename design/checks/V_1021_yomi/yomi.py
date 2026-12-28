"""#1021 数えの読み合わせ（V 検証の副）。N の台本と値を開く前に、V_1021_sen.md の 6 節と 1021_r4.md の 3.1・4.1 節だけから書いた物。
使い方：yomi.py 木の根 出力.json N:k,k,... [N:all ...]
- F~ ：exact_quad・jump・amp・theta.Curve・fastpy.ev は crest/step の字をそのまま切り出して流す（1 字も替えない）。
       **追う点だけは走りと違う**：仮想環境に scipy が無いので DOP853 を流せない。始めの 1024 点（倍精度の z0）を、3.1 節の閉じた式を
       拡張倍精度で数えて運ぶ。だから走りの F~ とは、追跡の誤差（許し 1e-13）の分だけ違ってよい。
- F・E ：mpmath の区間（mpi_*。外向きの丸め）200 ビット、n = 256、60 項。
- 和・差・delta ：有理数。pi と e^ を含む物だけ区間の上の端。"""
import sys, os, ast, json, time
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv, mp, mpf
from mpmath.libmp import mpi_mul, mpi_add, mpi_sub, mpi_div, mpi_neg, to_rational
T0 = time.time(); ROOT, OUT = sys.argv[1], sys.argv[2]; STEP = os.path.join(ROOT, "crest/step"); PREC = 200; iv.prec = PREC; mp.prec = PREC
LD = np.longdouble; PI = LD("3.14159265358979323846264338327950288"); u53 = Fr(1, 2**53)

# ---------- 台本の字を切り出す ----------
def pick(name, want, ns):
    src = open(os.path.join(STEP, name)).read(); tree = ast.parse(src); got = []
    for nd in tree.body:
        if isinstance(nd, (ast.FunctionDef, ast.ClassDef)) and nd.name in want: exec(ast.get_source_segment(src, nd), ns); got.append(nd.name)
    assert sorted(got) == sorted(want), (name, got)
nf = {"np": np, "W_": 16, "BETA": 2.30*16, "DEC": {}, "COEF": None, "MID": "old"}; nf["_g"], nf["_w"] = np.polynomial.legendre.leggauss(80); pick("fastpy.py", ["_ker", "_coef", "ev"], nf)
nt = {"np": np}; pick("theta.py", ["Curve"], nt); nt["Curve"].ev = nf["ev"]
A = 1.0; r = 100.0; mm = 1.0; K = 2*np.pi; muH = 0.01; muL = muH/mm; rH = 1.0; rL = 1.0/r; NU0 = muH/rH; WL = rL/(rL + rH); WHH = 1 - WL; LS = 1.0
no = {"np": np, "FC": nt["Curve"], "FQ": 1.0, "A": A, "K": K, "muH": muH, "muL": muL, "rL": rL, "rH": rH, "NU0": NU0, "SGM": 0.1}; pick("r3o2.py", ["exact_quad", "jump", "amp"], no)

# ---------- 追う点（閉じた式。拡張倍精度） ----------
CTR = np.array([.5473, .5119]) + 0.0; R = .26
z0 = CTR[0] + 1j*CTR[1] + R*np.exp(2j*np.pi*np.arange(1024)/1024)
def scd_coef(m, zero, one, add, mul, div, neg, J=30):
    s, c, d = [], [one], [one]
    for i in range(J):
        t = zero
        for a in range(i + 1): t = add(t, mul(c[a], d[i - a]))
        s.append(div(t, 2*i + 1))
        if i + 1 == J: break
        p = q = zero
        for a in range(i + 1): p = add(p, mul(s[a], d[i - a])); q = add(q, mul(s[a], c[i - a]))
        c.append(neg(div(p, 2*i + 2))); d.append(neg(div(mul(m, q), 2*i + 2)))
    return s, c, d
class Drop:
    def __init__(o, z):
        x, y = LD(1)*z.real, LD(1)*z.imag; o.X, o.Y, o.sx, o.sy = np.cos(2*PI*x), np.cos(2*PI*y), np.sin(2*PI*x), np.sin(2*PI*y); o.m = 1 - (o.sx*o.sy)**2; I = np.ones_like(o.m)
        o.co = scd_coef(o.m, 0*I, I, lambda a, b: a + b, lambda a, b: a*b, lambda a, n: a/LD(n), lambda a: -a)
    def scd(o, t):
        c = 2*LD("0.01")*(2*PI)**2; s = -np.expm1(-c*t)/c; w = 2*PI*s; v = w*w; q = []
        for co in o.co:
            p = co[-1]
            for a in co[-2::-1]: p = p*v + a
            q.append(p)
        return w*q[0], q[1], q[2]
    def at(o, t):
        S, C, D = o.scd(LD(t)); X, Y = o.X, o.Y; dx, dy = 1 - (X*S)**2, 1 - (Y*S)**2
        cx, sx = (X*C*D - Y*(1 - X*X)*S)/dx, o.sx*(D + X*Y*S*C)/dx; cy, sy = (Y*C*D + X*(1 - Y*Y)*S)/dy, o.sy*(D - X*Y*S*C)/dy
        th = lambda s, c: (np.arctan2(s, c) % (2*PI))/(2*PI)          # 滴は箱の中（0 と 1 をまたがない）
        return th(sx, cx).astype(float) + 1j*th(sy, cy).astype(float)
    def U(o, t):
        S, C, D = o.scd(LD(t)); X, Y = o.X, o.Y; g = X*Y*S*C
        return o.sx*(Y*C*D + X*(1 - Y*Y)*S)/(D - g), -o.sy*(X*C*D - Y*(1 - X*X)*S)/(D + g)
DR = Drop(z0)

# ---------- 厳密な側 F（区間） ----------
def fr(t): p, q = to_rational(t); return Fr(int(p), int(q))
def ends(i): a, b = i._mpi_ if hasattr(i, "_mpi_") else i; return fr(a), fr(b)
def q_iv(f): return iv.mpf(f.numerator)/iv.mpf(f.denominator)
def up(i): return ends(i)[1]
RI, CX, CY, NU, DRHO = [q_iv(Fr(s)) for s in (".26", ".5473", ".5119", ".01", ".99")]; PI_ = iv.pi; KI = 2*PI_
mu = lambda a, b: mpi_mul(a, b, PREC); ad = lambda a, b: mpi_add(a, b, PREC); sb = lambda a, b: mpi_sub(a, b, PREC); dv = lambda a, b: mpi_div(a, b, PREC); I_ = lambda n: iv.mpf(n)._mpi_
ONE, ZERO = I_(1), I_(0); NT = {}
def nodes(n):
    if n not in NT:
        L = []
        for j in range(n):
            th = 2*PI_*j/n; ct, st = iv.cos(th), iv.sin(th); kx, ky = KI*(CX + RI*ct), KI*(CY + RI*st); X, Y, sx, sy = iv.cos(kx), iv.cos(ky), iv.sin(kx), iv.sin(ky)
            m = 1 - (sx*sy)**2; dpsi = X*sy*(-RI*st) + sx*Y*(RI*ct); co = scd_coef(m._mpi_, ZERO, ONE, ad, mu, lambda a, k: dv(a, I_(k)), mpi_neg)
            L.append((co, X._mpi_, Y._mpi_, (1 - X*X)._mpi_, (1 - Y*Y)._mpi_, sx._mpi_, sy._mpi_, dpsi._mpi_))
        NT[n] = L
    return NT[n]
def F_exact(t, n=256, J=60):
    """t：有理数。帰り：[(F の中の値, E), ×2]（有理数）と a^2 の区間"""
    ti = q_iv(t); c = 2*NU*KI**2; a2 = iv.exp(-2*c*ti); s = (1 - iv.exp(-c*ti))/c; w = KI*s; W = w._mpi_; V = (w*w)._mpi_
    rho = w/q_iv(Fr("1.2")); rem = up(q_iv(Fr("2.76"))*rho**J/(1 - rho)); B = iv.mpf([-1, 1])*q_iv(rem); B = B._mpi_; sx_ = sy_ = ZERO
    for co, X, Y, X1, Y1, s0, s1, dp in nodes(n):
        q = []
        for cc in co:
            p = cc[-1]
            for a in cc[-2::-1]: p = ad(mu(p, V), a)
            q.append(p)
        S, C, D = ad(mu(W, q[0]), B), ad(q[1], B), ad(q[2], B); CD = mu(C, D); g = mu(mu(X, Y), mu(S, C))
        sx_ = ad(sx_, mu(dp, dv(mu(s0, ad(mu(Y, CD), mu(mu(X, Y1), S))), sb(D, g)))); sy_ = sb(sy_, mu(dp, dv(mu(s1, sb(mu(X, CD), mu(mu(Y, X1), S))), ad(D, g))))
    tr = up(4*PI_*q_iv(Fr("7.2"))/(iv.exp(q_iv(Fr(n, 5))) - 1)); o = []
    f = (-DRHO*a2*2*PI_/n)._mpi_
    for z in (sx_, sy_): lo, hi = ends(mu(f, z)); o.append(((lo + hi)/2, (hi - lo)/2 + tr))
    return o, a2
def F0_bessel(c):
    """t = 0：-drho (pi R/2) sin(2K c) J1(2KR)。J1 は交代級数、切った残りは次の項"""
    h = KI*RI; t = h; s = h
    for k in range(1, 40): t = -t*h*h/(k*(k + 1)); s = s + t
    e = up(abs(t)); s = s + iv.mpf([-1, 1])*q_iv(e); return ends(-DRHO*PI_*RI/2*iv.sin(2*KI*c)*s)

# ---------- 相 L の限り ----------
def basis():
    ns = {}; src = open(os.path.join(STEP, "a14.py")).read().split("L = sp.Matrix")[0].replace("print(", "(lambda *a, **k: None)("); exec(src, ns); M = ns["F"]; import sympy as sp
    return [[Fr(int(sp.Rational(M[p, a]).p), int(sp.Rational(M[p, a]).q)) for a in range(6)] for p in range(6)]
def lam_side(cols):
    """max_xi sum_a |p_a(xi)|：64 等分の区間ごとに Bernstein の係数で上から（有理数）、端と真ん中の点で下から"""
    from math import comb
    hi = lo = Fr(0)
    for c in range(64):
        a, h = Fr(c, 64), Fr(1, 64); tot = Fr(0)
        for p in cols:
            n = len(p) - 1; q = [sum(p[k]*comb(k, i)*a**(k - i) for k in range(i, n + 1))*h**i for i in range(n + 1)]; b = [sum(Fr(comb(k, i), comb(n, i))*q[i] for i in range(k + 1)) for k in range(n + 1)]; tot += max(abs(v) for v in b)
        hi = max(hi, tot)
        for x in (a, a + h/2, a + h): lo = max(lo, sum(abs(sum(v*x**i for i, v in enumerate(p))) for p in cols))
    return lo, hi
gam = lambda k: k*u53/(1 - k*u53)
def deltaL(N, Sn, Lam):
    h = Fr(1, N); D = Fr(".666") + 8*h; W = Fr(".2124") + Fr("6.3")*h + Fr("18.4")*h*h; B = up(2*KI**2*q_iv(Fr(".0099")*W)); w = Fr(WL)
    return D*N*((1 + Fr(1, 2**20))*gam(65536)*Lam*(B + w*Sn) + Fr("35.1")*gam(64)*w*Sn)

# ---------- 1 歩 ----------
def load(z, t):
    x, y, nx, ny, kp = no["exact_quad"](z); j = no["jump"](x, y, nx, ny, t, kap=kp); return j, len(x)
def fsum(v): return sum((Fr(float(q)) for q in v), Fr(0))
def step(N, k, Lam):
    M = {24: 24, 36: 54, 48: 96}[N]; no["N"] = N; TAU = .075/M; t = k*TAU + TAU/2; tq = Fr(75, 1000)*(2*k + 1)/(2*M); tau = Fr(75, 1000)/M
    z = DR.at(t); j, nq = load(z, t); Ft = [fsum(v) for v in j]; Sn = sum(fsum(np.abs(v)) for v in j); Fe, a2 = F_exact(tq); dL = deltaL(N, Sn, Lam); o = dict(N=N, k=k, n_q=nq, S_n=float(Sn), dL=float(dL)); mu_, ml_ = Fr(0), Fr(0); ok = [6144 <= nq <= 8192 and nq % 6 == 0]
    for i, nm in enumerate("xy"):
        H = 0.0
        for v in (LS*WHH)*(1.0*j[i] + 0.0*j[1 - i]): H += float(v)
        Hq = Fr(H); w = Fr(WHH); dH = abs(Hq - w*Ft[i]) + abs(Fr(WL) + w - 1)*abs(Ft[i]) + 3*u53*abs(Hq); f, E = Fe[i]; df = abs(Ft[i] - f); mu_ += df + E + dH + dL; ml_ += max(Fr(0), df - E - dH - dL)
        ok += [df <= Sn/10**4, abs(Hq - w*Ft[i]) <= gam(nq + 3)*w*Sn]; o[nm] = dict(Ft=float(Ft[i]), F=float(f), d=float(Ft[i] - f), E=float(E), dH=float(dH))
    a, b = ends(a2); am = float((a + b)/2); ok.append(abs(no["amp"](t)**2/am - 1) <= 1e-12); o.update(m_up=float(tau*mu_), m_lo=float(tau*ml_), ok=[bool(v) for v in ok]); return o, tau*mu_, tau*ml_
def main():
    B = basis(); co = [[B[p][a] for p in range(6)] for a in range(6)]; de = [[p*B[p][a] for p in range(1, 6)] for a in range(6)]
    l0, l1 = lam_side(co), lam_side(de); Lam = l0[1]*l1[1]; ab = lambda c: sum(abs(v) for q in c for v in q); jet = [[str(v) for v in r] for r in B]
    res = dict(Lam_up=float(Lam), Lam_low=float(l0[0]*l1[0]), side=[[float(v) for v in l0], [float(v) for v in l1]], sum_val=str(ab(co)), sum_der=str(ab(de)), prod=float(ab(co)*ab(de)), B=jet, w_sum_minus_1=float(Fr(WL) + Fr(WHH) - 1)); print("basis", round(time.time() - T0, 1), flush=True)
    f0, _ = F_exact(Fr(0)); c3 = []
    for (f, E), c in zip(f0, (CX, CY)): lo, hi = F0_bessel(c); c3.append(bool(f - E <= hi and lo <= f + E))
    no["N"] = 24; j0, _ = load(z0, 0.0); c6 = []
    for i, dz in enumerate((1e-8, 1e-8j)):
        j1, _ = load(z0 + dz, 0.0); g = float(fsum(j1[i]) - fsum(j0[i])); cc = (Fr(".5473"), Fr(".5119"))[i]; a = F0_bessel(q_iv(cc + Fr(1, 10**8))); b = F0_bessel(q_iv(cc)); e = float((a[0] + a[1] - b[0] - b[1])/2); c6.append(g/e - 1)
    f256, _ = F_exact(Fr(75, 1000)*47/48); f512, _ = F_exact(Fr(75, 1000)*47/48, 512); c3 += [bool(abs(p[0] - q[0]) <= p[1] + q[1]) for p, q in zip(f256, f512)]
    ux, uy = DR.U(.075); z = DR.at(.075); res["U_vs_points"] = float(max(np.abs(np.sin(K*z.real)*np.cos(K*z.imag) - ux).max(), np.abs(np.cos(K*z.real)*np.sin(K*z.imag) + uy).max())); res.update(check3=c3, check6=c6); print("checks", round(time.time() - T0, 1), flush=True); res["steps"] = []; res["grid"] = {}
    for a in sys.argv[3:]:
        N, ks = a.split(":"); N = int(N); M = {24: 24, 36: 54, 48: 96}[N]; ks = range(M) if ks == "all" else [int(q) for q in ks.split(",")]; su = sl = Fr(0); S = []
        for k in ks: o, p, q = step(N, k, Lam); S.append(o); su += p; sl += q
        g = Fr(1, 10)/Fr(N)**4; tau = .075/M; res["steps"] += S
        if len(S) == M: res["grid"][N] = dict(q_up=float(su/g), q_lo=float(sl/g), width=float((su - sl)/g), d=tau*sum(abs(o[c]["d"]) for o in S for c in "xy"), E=tau*sum(o[c]["E"] for o in S for c in "xy"), dH=tau*sum(o[c]["dH"] for o in S for c in "xy"), dL=2*tau*sum(o["dL"] for o in S), steps=M, n_q=[min(o["n_q"] for o in S), max(o["n_q"] for o in S)], ok=all(all(o["ok"]) for o in S))
        print(N, len(S), round(time.time() - T0, 1), flush=True)
    json.dump(res, open(OUT, "w"), indent=0)
main()
