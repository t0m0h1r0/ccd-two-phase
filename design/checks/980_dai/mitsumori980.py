"""#980 の、固定の前の見積もり（歩は流さない。小さい模型だけ）。mitsumori980.py --kazu FILE
M4 d：力 f = C cos(2 pi t/周期 + 位相) c(x)（単位の質量あたり、密度の重みの平均を引く）。密度比 1000 では、f も渦も発散 0 で、軽い相の側の圧力はほとんど 0 と置けるので、
  重い相の速度は u = q(t) c + 渦の残り、q' = C cos - lam q、lam = 2 (2 pi k)^2 mu/rho_重（一様な流体の減り）と置く。界面の動き・表面張力の力・軽い相の引きは入れない。仕事・V・行 3 の 3 つの比を出す。
G7：射影の前の擾乱から E'(0) = 1/2 int rho |eps |U| w|^2。流す前の条件 E'(0) >= 1e4 x 歩の数 x lam_n、lam_n = 2 sigma 2 pi R 2^-53（980_tashikame.md 12.2 節、980_LINES.md 5 節の 3）との比を出す。"""
import sys, os, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import kotei980 as KO, mondai980 as MO
kz = KO.Kazu(sys.argv[sys.argv.index("--kazu") + 1]); n = 1200; g = (np.arange(n) + .5)/n - .5; X, Y = np.meshgrid(g, g, indexing="ij")
def rho(name, R): B = kz.bussei(name); r = np.hypot(X, Y); a = 0.; m = 4; sub = [(i + .5)/m - .5 for i in range(m)]; ins = sum(np.hypot(X + p/n, Y + q/n) < R for p in sub for q in sub)/m**2; return B["rL"]*ins + B["rH"]*(1 - ins), B      # 界面のセルは割合で
K = kz["M.chikara"]; T = kz["M.T"]; w = 2*np.pi/K["shuki"]
for d in "lh":
    ro, B = rho(f"MD_{d}_36_1", kz["M.R"]); s = lambda u, v: float((ro*(u[0]*v[0] + u[1]*v[1])).mean()); M = ro.mean(); ce = lambda u: tuple(a - float((ro*a).mean())/M for a in u); c = ce(MO.cell(X, Y, K["k"], K["a"], K["b"])); u0 = ce([sum(q[0]*MO.cell(X, Y, *q[1:])[i] for q in kz["M.uzu"]) for i in (0, 1)])
    cc, cu, uu = s(c, c), s(c, u0), s(u0, u0); mu = kz[f"M.{d}.mu"]; gam = B["gamma"]
    for lam in (2*(2*np.pi*K["k"])**2*mu/max(B["rL"], B["rH"]), 0.):
        m = 200000; t = (np.arange(m) + .5)*T/m; dt = T/m; ph = K["iso"]; z = K["C"]*np.exp(1j*ph)/(lam + 1j*w); q = (z*np.exp(1j*w*t)).real - z.real*np.exp(-lam*t); f = K["C"]*np.cos(w*t + ph); P = f*(q*cc + np.exp(-lam*t)*cu); E = (q*q*cc + 2*q*np.exp(-lam*t)*cu + np.exp(-2*lam*t)*uu)/2; hyo = gam*np.pi*kz["M.R"]/2*sum(a*a*(j*j - 1) for j, a, _ in kz["M.katachi"])
        V = E[0] + hyo + np.maximum(P, 0).sum()*dt; print(f"MD_{d} 減り {lam:.3g}：E(0) {E[0]:.3g} 表面の余り {hyo:.2g} 正の仕事 {np.maximum(P, 0).sum()*dt:.3g} 負の仕事 {np.minimum(P, 0).sum()*dt:.3g} V {V:.3g}；÷V：負の仕事 {-np.minimum(P, 0).sum()*dt/V:.2f}、E の最大-最小 {np.ptp(E)/V:.2f}、散逸 {2*lam*E.sum()*dt/V:.2f}（線はどれも .1）")
U = float(np.hypot(*kz["P.U"])); R = kz["P.R"]
for name, w_ in (("PS_l", 0), ("PS_h", 0), ("PL_l", -1), ("PL_h", 1), ("PSe_l", 0), ("PSm_l", 0), ("PSm_h", 0)):
    k, d = name.split("_"); ro, B = rho(f"{name}_36_1", R); e = kz["P.epsPLl" if name == "PL_l" else "P.eps2" if k == "PSe" else "P.eps"]*U; u = MO.pl(X, Y, w_, R, **kz["P.PL"]) if w_ else MO.ps(X, Y, **kz["P.PS"]); E = float((ro*(u[0]**2 + u[1]**2)).mean())*e*e/2; lam = 2*B["gamma"]*2*np.pi*R*2.**-53
    print(f"{name}: eps {e/U:g} E'(0) {E:.3g}；条件（1e4 x 歩 x {lam:.2g}）との比 " + "、".join(f"格子 {N} {E/(1e4*round(N*N/1.8)*lam):.3g}" for N in ([24] if k == "PSe" else [36] if k == "PSm" or d == "h" else [24, 36])))
