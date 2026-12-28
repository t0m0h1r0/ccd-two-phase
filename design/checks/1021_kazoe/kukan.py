"""区間の側：固定の字（V_1021_sen.md の 6 節、abd337fb）の 6.1 の F と E、6.2 の δ_L。式の正本は 1021_r4.md（68aff598）の 4.1 節。
球の算術（python-flint の arb。外向きの丸め）と有理数だけ。倍精度は使わない。定数は 10 進の値を有理数として読む。"""
import os
from fractions import Fraction as Fr
from flint import arb, fmpq, ctx

CX, CY, R = Fr("0.5473"), Fr("0.5119"), Fr("0.26")
NU0, DRHO, TEND = Fr("0.01"), Fr("0.99"), Fr("0.075")
MS = {24: 24, 36: 54, 48: 96}                                          # 歩の数
BB, MM = Fr("0.2"), Fr("7.2")                                          # 帯の幅 b と、その上の上界 M
U53 = Fr(1, 2**53)

def q(x): return arb(fmpq(x.numerator, x.denominator))                 # 有理数を囲む球
def dy(a):
    """丸めの無い球（中の値・半径）を有理数へ。"""
    m, e = a.man_exp(); m, e = int(m), int(e); return Fr(m)*(Fr(2)**e)
def mid(x): return dy(x.mid())
def rad(x): return dy(x.rad())
def hi(x): return mid(x) + rad(x)                                      # 球の上の端（有理数、厳密）
def lo(x): return mid(x) - rad(x)
def upr(f, bits=100):
    """0 以上の有理数を、2 進 bits 桁へ上に丸める。"""
    if f == 0: return Fr(0)
    e = f.numerator.bit_length() - f.denominator.bit_length() - bits; s = Fr(2)**e; g = f/s; n = -((-g.numerator)//g.denominator); return n*s
def fin(x): return bool(x.is_finite())
def gam(k): return k*U53/(1 - k*U53)

class Setting:
    """始めの円の上の n0 点の表（歩に依らない物）：sin Kx0, sin Ky0, X0, Y0, dpsi0/dtheta と、S, C, D の冪級数の係数。"""
    def __init__(s, n0, J, prec, cx=CX, cy=CY, r=R):
        ctx.prec = prec; s.n0, s.J, s.prec = n0, J, prec; s.K = K = 2*arb.pi(); s.pt = []
        for j in range(n0):
            sn, cs = (2*arb.pi()*q(Fr(j, n0))).sin_cos(); x, y = q(cx) + q(r)*cs, q(cy) + q(r)*sn
            sx, X0 = (K*x).sin_cos(); sy, Y0 = (K*y).sin_cos(); dpsi = X0*sy*(-q(r)*sn) + sx*Y0*(q(r)*cs)      # K^-1 d(sin Kx0 sin Ky0)
            m = 1 - (sx*sy)**2; S, C, D = [arb(0)], [arb(1)], [arb(1)]
            for k in range(J - 1):                                     # S' = CD, C' = -SD, D' = -mSC
                a = b = c = arb(0)
                for i in range(k + 1): a += C[i]*D[k - i]; b += S[i]*D[k - i]; c += S[i]*C[k - i]
                S.append(a/(k + 1)); C.append(-b/(k + 1)); D.append(-m*c/(k + 1))
            s.pt.append((sx, sy, X0, Y0, dpsi, S, C, D))
    def u(s, t):
        """K s(t)、s(t) = (1 - e^{-ct})/c、c = 2 nu0 K^2。t は有理数。"""
        ctx.prec = s.prec; c = 2*q(NU0)*s.K**2; return s.K*(1 - (-c*q(t)).exp())/c
    def a2(s, t): ctx.prec = s.prec; return (-4*q(NU0)*s.K**2*q(t)).exp()
    def vel(s, t, idx):
        """点 idx の U_x, U_y（球）。冪級数の残り 2.76 (Ks/1.2)^J/(1 - Ks/1.2) を S, C, D に足す。"""
        u = s.u(t); z = u/q(Fr("1.2")); assert hi(z) < 1; r = arb(0, (q(Fr("2.76"))*z**s.J/(1 - z)).upper()); o = []
        for j in idx:
            sx, sy, X0, Y0, dpsi, *co = s.pt[j]; v = []
            for c in co:
                w = arb(0)
                for x in reversed(c): w = w*u + x
                v.append(w + r)
            S, C, D = v; g = X0*Y0*S*C
            o.append((sx*(Y0*C*D + X0*(1 - Y0**2)*S)/(D - g), -sy*(X0*C*D - Y0*(1 - X0**2)*S)/(D + g)))
        return o
    def F(s, t, n):
        """F の 2 成分の球：-drho a^2 (2 pi/n) sum U dpsi0/dtheta、台形則の誤差 4 pi M/(e^{bn} - 1) 込み。"""
        ctx.prec = s.prec; assert s.n0 % n == 0; idx = range(0, s.n0, s.n0//n); a = b = arb(0)
        for j, (ux, uy) in zip(idx, s.vel(t, idx)): d = s.pt[j][4]; a += ux*d; b += uy*d
        f = -q(DRHO)*s.a2(t)*2*arb.pi()/n; e = arb(0, (4*arb.pi()*q(MM)/((q(BB)*n).exp() - 1)).upper()); return f*a + e, f*b + e

def bessel(c, r=R, prec=200):
    """t = 0 の閉じた式：-drho (pi R/2) sin(2Kc) J1(2KR)。"""
    ctx.prec = prec; K = 2*arb.pi(); return -q(DRHO)*arb.pi()*q(r)/2*(2*K*q(c)).sin()*(2*K*q(r)).bessel_j(1)

def basis(step):
    """a14.py の F（有理数、6 x 6。行 = 冪、列 = 節点）。ba.py と同じに、「L = sp.Matrix」の前までを流す。"""
    ns = {}; exec(open(os.path.join(step, "a14.py"), encoding="utf-8").read().split("L = sp.Matrix")[0].replace("print(", "(lambda *a, **k: None)("), ns)
    return [[Fr(int(ns["F"][p, a].p), int(ns["F"][p, a].q)) for a in range(6)] for p in range(6)]
def lam(B):
    """(Λ の上界, 値の係数の絶対値の和, 微分の係数の絶対値の和)。[0, 1] を 64 等分した区間の算術（Horner）。"""
    ctx.prec = 200; dB = [[p*B[p][a] for a in range(6)] for p in range(1, 6)]; m = []
    for T in (B, dB):
        top = Fr(0)
        for i in range(64):
            xi = q(Fr(2*i + 1, 128)) + arb(0, q(Fr(1, 128))); s = arb(0)
            for a in range(6):
                w = arb(0)
                for row in reversed(T): w = w*xi + q(row[a])
                s += abs(w)
            top = max(top, hi(s))
        m.append(top)
    return m[0]*m[1], sum(abs(v) for r in B for v in r), sum(abs(v) for r in dB for v in r)
def delta_L(N, wL, S, La):
    """6.2 の式（有理数。K^2 だけ上の端）。"""
    ctx.prec = 200; h = Fr(1, N); D = Fr("0.666") + 8*h; W = Fr("0.2124") + Fr("6.3")*h + Fr("18.4")*h*h; K2 = hi((2*arb.pi())**2); B = 2*K2*Fr("0.0099")*W
    return upr(D*N*((1 + Fr(1, 2**20))*gam(65536)*La*(B + wL*S) + Fr("35.1")*gam(64)*wL*S))
