"""#1058 の結論の紙（ed9058d0）の判定で、疑う所だけの照らし。使い方：python -I -B hantei.py <その版の design/checks> <出力.json>
theta.py の Curve・offset・one をそのまま呼ぶ。κ = 1/R。流れ・段・粘性は無い。走りの記録は読まない。

見込みと線（流す前に commit）
H1 2a の「奇数番の足が 2C ずれる分」：紙は、接線の側と深さの側が同じ向きに足し合わさる（動きの平均の替わり 4B、B = (1/|Γ|)∮κ v C·n ds）と書く。
   こちらの導き：発散 0 の場を平行移動した差も発散 0 なので、閉じた曲線の平均は 0 で、2 つは打ち消す。円でない曲線で |測った値| / |4B| は .05 より下（紙が正しければ 1）。
H2 同じ事を、写し 1 回の ĉ1 で。円の標本に C(-1)^i を足し、隙間 A cos s。こちらの式は ĉ0 = κAC/2、ĉ1 = 0（κAC の .15 より下）。紙の足し算なら κAC の 1 倍だけ外れる。
H3 命題 2 の |D1| ≤ C(|c| + |C|)(π/h_s)F（F ＝番号 M/2 に近い成分）：M = 128、隙間 A cos 24s + A cos(40s + .7) + a cos(Ms/2)、C = 0。
   こちらの見込み：3 次の折り返しで D1 は a に 1 次・A に 2 次（a を 2 倍で 2 ±10 %、A を 2 倍で 4 ±20 %）、a² π/h_s の 100 倍より大きい。
H4 P1 の「平行移動の外れ 1.4e-13」：4 倍長に近い和で直に評価すると 2e-15 より下（評価の丸め）。
H5 P2 の折れ 2 組で、[0, 1] の 101 点の格子の c0 の符号の替わりは 1 回だけ。"""
import sys, json, importlib, numpy as np
sys.path.insert(0, sys.argv[1]); K = importlib.import_module("1058_mokei"); T = K.TH; spline = T.evalz; O = {}
R, W = .25, .08; sg = lambda M: (-1.)**np.arange(M)
class Cv:
    def __init__(s, e, de, n=8): s.e, s.de, s.n = e, de, n
    def __len__(s): return s.n
def ana(c, sig, d=0):
    k = 2*np.pi/c.n; s = np.asarray(sig, float)*k; u = np.exp(1j*s); return (R + c.e(s))*u if d == 0 else (c.de(s) + 1j*(R + c.e(s)))*u*k
def st(z, c):
    G = T.Curve(z); e = T.offset(G, c); a = np.abs(G.d1); eb = (e*a).sum()/a.sum(); return G, e, float((sg(len(z))*(e - eb)*a).mean()/a.mean())
def chat1(z, c): G, e, c0 = st(z, c); return c0, st(T.one(G, e, W, G.z), c)[2]
# H1
M = 64; s = np.arange(M)*2*np.pi/M; z = R*np.exp(1j*s) + .02*np.exp(-1j*s) + .006*np.exp(3j*s); G = T.Curve(z); a = np.abs(G.d1); n = G.normal(G.d1); kp = G.near(z, s.copy())[3]; O["H1"] = []
for A, C in ((1e-5, 1e-6*np.exp(.3j)), (1e-5, 1e-6*np.exp(1.7j)), (2e-5, 1e-6*np.exp(.3j))):
    e = A*(np.cos(s + .2) + .5*np.cos(2*s + 1)); e = e - (e*a).sum()/a.sum(); fl = lambda x: float((((T.one(G, e, W, x) - x)*np.conj(n)).real*a).sum()/a.sum())
    B = float((kp*e*(C*np.conj(n)).real*a).sum()/a.sum()); O["H1"].append(dict(A=A, change=.5*(fl(z - 2*C) - fl(z + 2*C)), four_B=4*B))
# H2
T.evalz = ana; A = 1e-5; c = Cv(lambda s: A*np.cos(s), lambda s: -A*np.sin(s)); r = {}
for C in (3e-9, -3e-9): r[C] = chat1(R*np.exp(1j*s) + C*sg(M), c)
O["H2"] = dict(kAC=A*3e-9/R, chat0=(r[3e-9][0] - r[-3e-9][0])/2, chat1=(r[3e-9][1] - r[-3e-9][1])/2)
# H3
M = 128; s = np.arange(M)*2*np.pi/M; O["H3"] = []
for A, b in ((3e-4, 1e-9), (3e-4, 2e-9), (6e-4, 1e-9)):
    c = Cv(lambda s: A*np.cos(24*s) + A*np.cos(40*s + .7) + b*np.cos(64*s), lambda s: -24*A*np.sin(24*s) - 40*A*np.sin(40*s + .7) - 64*b*np.sin(64*s))
    u = chat1(R*np.exp(1j*s), c); v = chat1(R*np.exp(1j*(s + 2*np.pi/M)), c); O["H3"].append(dict(A=A, a=b, chat0=u[0], chat1=u[1], D0=u[0] + v[0], D1=u[1] + v[1], scale=b*b*M/(2*R)))
T.evalz = spline
# H4
I = K.Img(*K.folds(1, .01)); G, H = T.Curve(I.z(0.)), T.Curve(I.z(1.)); C = G.F[G.n//2]; p = np.linspace(0, 6, 25).astype(np.longdouble); PI = np.longdouble("3.14159265358979323846264338327950288")
def ex(G, p): k = G.k.astype(np.longdouble); q = k[:, None]*p[None, :]; F = G.F.astype(np.clongdouble)[:, None]; return (F*(np.cos(q) + 1j*np.sin(q))).sum(0)
O["H4"] = dict(script=float(np.abs(H.ev(p.astype(float)) - G.ev((p + 2*PI/G.n).astype(float)) + 2*C).max()), long=float(np.abs(ex(H, p) - ex(G, p + 2*PI/G.n) + 2*C).max()))
# H5
O["H5"] = {str(q): int((np.diff(np.sign([K.st(J.z(d))[3] for d in np.linspace(0, 1, 101)])) != 0).sum()) for q in (1, 2) for J in [K.Img(*K.folds(q, .01))]}
json.dump(O, open(sys.argv[2], "w"), indent=1); print(json.dumps(O, indent=1))
