"""#685 M3 の応力の行の、壊す側の最小の模型（C）。薄い相の帯：長い面（格子の線）の下に高さ δ(x)、頂点の流れ関数 ψ=a(x)·y、a は縦の辺の値を結ぶ折れ線（法線の流束の連続）。
エネルギー ½∫(k a² + 4μ δ a'²)、k＝長い面の罰 24μ/h（滑りの跳び a）。荷重は接線の「釣り合わない分」∫ζ a。辺 e の乗数の力 q_e＝片側の残り、応力 p_e＝q_e/δ(x_e)。
界面は半径 R の円が格子の線に下から近づく形：δ(x)=εh+(x−x_c)²/(2R)、x_c は格子の線（頂点）。小片は辺の数だけ並べる。"""
import numpy as np
def run(h, eps, zeta, n=20, R=0.25, mu=1.0, xc_shift=0.0):
    k = 24*mu/h; x = (np.arange(-n, n+1))*h; m = len(x); K = np.zeros((m, m)); f = np.zeros(m); loc = []
    gs, gw = np.polynomial.legendre.leggauss(8); s = (gs+1)/2; w = gw/2
    d = lambda t: eps*h + (t-xc_shift*h)**2/(2*R)
    for i in range(m-1):
        t = x[i] + h*s; N = np.array([1-s, s]); dN = np.array([-1.0, 1.0])/h
        Ke = h*((N*(k*w)) @ N.T + np.outer(dN, dN)*np.sum(w*4*mu*d(t))); fe = h*(N @ (w*zeta(t))); K[i:i+2, i:i+2] += Ke; f[i:i+2] += fe; loc.append((Ke, fe))
    a = np.linalg.solve(K, f)
    q = lambda e: (loc[e][1] - loc[e][0] @ a[e:e+2])[0]          # 辺 e の右の小片の、辺 e の行の残り
    return abs(q(n)), abs(q(n))/d(x[n]), max(d(x[n-1]), d(x[n+1]))
for name, z in (("ζ＝定数", lambda t: 1.0+0*t), ("ζ＝t/R（辺を挟んで符号が替わる。円の対称）", lambda t: t/0.25), ("ζ＝cos(t/R)（偶）", lambda t: np.cos(t/0.25)),
                ("ζ＝(t/R)³（奇・曲がった）", lambda t: (t/0.25)**3), ("ζ＝sin(t/R)＋(t/R)²（非対称）", lambda t: np.sin(t/0.25)+(t/0.25)**2),
                ("ζ＝小片ごとの定数 ±1（辺を挟んで符号が替わる）", lambda t: np.sign(t))):
    print(name)
    for h in (1/32,):
        for eps in (1e-1, 1e-2, 1e-4, 1e-6):
            q, p, dn = run(h, eps, z); print("  h=1/32 ε=%.0e: |q|=%.3e  |p|=%.3e  隣の端の高さ/h=%.3f" % (eps, q, p, dn/h))
    r = [run(h, 1e-4, z)[1] for h in (1/16, 1/32, 1/64)]
    print("  ε=1e-4, h=1/16,32,64: |p| =", " ".join("%.3e" % v for v in r))
