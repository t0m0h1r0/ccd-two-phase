# 原文の (41) を字のとおりに写した行列式と、周期の正方形の箱（1 辺 L）の根。使い方：python 1024_terashi.py ronbun | hako | hako2
import sys, importlib.util, pathlib
import numpy as np, scipy.special as sp, mpmath as mp
_s = importlib.util.spec_from_file_location("kon", pathlib.Path(__file__).with_name("1024_kon.py")); K = importlib.util.module_from_spec(_s); _s.loader.exec_module(K)

# ---- 原文 arXiv:2301.01665v1 の (41)。gt = gamma~ = gamma rho_d R^2/eta_d、gamma = -s ----
def det41(gt, k, ra, ea, st):
    m = mp.mpf; ra, ea, st = map(m, (ra, ea, st)); md, ma = mp.sqrt(gt), mp.sqrt(gt*ra/ea)     # (33a)。4 象限の gamma で Im ma < 0
    J, H, Jh, Hh = mp.besselj(k, md), mp.hankel2(k, ma), md*mp.besselj(k-1, md), ma*mp.hankel2(k-1, ma); z, x = 2*(k-1)*k, 2*(k+1)*k
    A = mp.matrix([[k*J, 0, k, 0, -gt], [0, k*H, 0, k, -gt], [-Jh+k*J, Hh-k*H, -k, -k, 0],
                   [-2*k*Jh+x*J, ea*(2*k*Hh-x*H), md**2-z, ea*(ma**2-x), st*(k*k-1)], [-2*Jh-(md**2-x)*J, ea*(2*Hh+(ma**2-x)*H), z, -ea*x, 0]])
    for i in range(5): A[i, 0] /= J; A[i, 1] /= H               # 列の大きさだけをそろえる（根は同じ。そろえないと mp.det が特異と見て 0 を返す組が在る）
    return mp.det(A)/k**4
def root41(P, dps=40, guess=None):
    mp.mp.dps = dps; n, R, g, ri, ro, mi, mo = P; R, g, ri, ro, mi, mo = map(mp.mpf, (R, g, ri, ro, mi, mo)); T = ri*R*R/mi
    s = guess; f = lambda s: det41(-s*T, n, ro/ri, mo/mi, g*ri*R/mi**2)
    x, y = mp.mpmathify(s), mp.mpmathify(s)*(1+mp.mpc("1e-3", "1e-3")); fx, fy = f(x), f(y)
    for _ in range(80):
        if fy == fx:                                          # 桁いっぱいまで収束して差が 0 の時だけ許す
            if abs(y-x) < abs(y)*mp.mpf(10)**(12-dps): return y
            raise RuntimeError(f'det41 が 0 {P}')
        z = y - fy*(y-x)/(fy-fx); x, fx, y = y, fy, z
        if abs(y-x) < abs(y)*mp.mpf(10)**(8-dps): return y
        fy = f(y)
    raise RuntimeError("det41")
HYOU1 = {2: ("18788.18393", "390396.1271"), 3: ("53722.95262", "777097.6733"), 4: ("104333.5005", "1223261.977"), 5: ("170139.1932", "1722774.521"), 6: ("250754.7829", "2270070.007")}
def ronbun():
    print("A. 原文の表 1（水の滴・空気、R = sqrt(2) x 10 um。10 桁）と自分の根。gamma = alpha - i nu = -s")
    for n, (al, nu) in HYOU1.items():
        mp.mp.dps = 40; P = (n, float(np.sqrt(2))*1e-5, 7.28e-2, 1e3, 1., 1e-3, 1.813e-5); s = K.root_A(P, 40); q = root41(P, 40, mp.mpc(-mp.mpf(al), mp.mpf(nu)))
        tot, b = K.roots_B(P); w = K.omega0(*P[:5]); lay = K.damp_bl(*P); lamb = 2*n*(n-1)*P[5]/((P[3]+P[4])*P[1]**2)
        d = lambda x, y: mp.nstr((x-mp.mpf(y))/mp.mpf(y), 2)
        print(f"  k={n}: 自分 alpha = {mp.nstr(-s.real, 12)}, nu = {mp.nstr(s.imag, 12)} | 表 {al}, {nu} | 相対の差 {d(-s.real, al)}, {d(s.imag, nu)}"
              f" | (41) の根との差 {mp.nstr(abs(q-s)/abs(s), 2)} | 根の数 {tot}、倍精度との差 {abs(b[0]-complex(s))/abs(complex(s)):.1e} | nu/w0 = {float(s.imag)/w:.5f}、alpha/(内だけの式) = {float(-s.real)/lamb:.4f}")
    print("B. (41) と自分の行列の根（同じ引数）")
    for lab, P in (("軽い滴", K.KARUI), ("重い滴", K.OMOI), ("粘性の比 100・密度比 10", (3, 1., 1., 1., .1, .01, .0001)), ("n=2 密度比 1000・外が重い・粘性の比 100", (2, 1., 1., .001, 1., .0001, .01))):
        s = K.root_A(P, 40); q = root41(P, 40, s*(1+mp.mpc("2e-3", "-1e-3"))); print(f"  {lab} {P}: 自分 {K.f(s)} | (41) {K.f(q)} | 相対の差 {mp.nstr(abs(q-s)/abs(s), 2)}")

    import itertools; w = []                                  # out_soto.txt の 24 組を全部
    for n, (ri, ro), (mi, mo) in itertools.product((2, 3), ((1., 1.), (1., .1), (1., .001), (.001, 1.)), ((.01, .01), (.01, .0001), (.1, .1))):
        P = (n, 1., 1., ri, ro) + ((mi, mo) if ri >= ro else (mo, mi)); s = K.root_A(P, 40); w.append(abs(root41(P, 40, s*(1+mp.mpc("2e-3", "-1e-3")))-s)/abs(s))
    print(f"  ほかの組 {len(w)}：(41) の根と自分の根の相対の差の最大 {mp.nstr(max(w), 2)}")

# ---- 周期の正方形の箱。滴は中心。山の数 m = 3, -1, -5, 7, ...（m = 3 mod 4）が混ざる。外の場は r=0 の特異の分と正則の分の和、周期は縁で最小二乗（トレフツ） ----
def F_hako(s, P, L, M, mode="p", ret=False):
    """m=3 の法線の応力の残り。mode='p'：圧力が周期。mode='u'：平均の速度が 0（圧力は 1 次の分を持つ）"""
    n, R, g, ri, ro, mi, mo = P; ms = [m for m in range(-M, M+1) if m % 4 == 3]; qi, qo = np.sqrt(s*ri/mi+0j), np.sqrt(s*ro/mo+0j); C = L/np.sqrt(2)
    Q = 3*M; y = (np.polynomial.legendre.leggauss(Q)[0]+1)*L/4; wq = np.sqrt(np.polynomial.legendre.leggauss(Q)[1]/2)
    nu, npm = 6, len(ms); rows, rhs = [], []; N = nu*npm + (1 if mode == "u" else 0)
    def I(a, q, r, r0):                                       # f, f', f''（r0 で 1）
        z = q*r; k = np.exp(np.abs(z.real) - abs((q*r0).real))/sp.ive(a, q*r0); f = sp.ive(a, z)*k; d = q*(sp.ive(a-1, z)*k) - a/r*f; return f, d, (a*a/r**2+q*q)*f - d/r
    def Kk(a, q, r, r0):
        z = q*r; k = np.exp(-z + q*r0)/sp.kve(a, q*r0); f = sp.kve(a, z)*k; d = -q*sp.kve(a-1, z)*k - a/r*f; return f, d, (a*a/r**2+q*q)*f - d/r
    pw = lambda a, r, r0: ((r/r0)**float(a), a/r*(r/r0)**float(a), a*(a-1)/r**2*(r/r0)**float(a))
    pin = lambda a: [pw(a, R, R), I(a, qi, R, R), pw(-a, R, R), Kk(a, qo, R, R), pw(a, R, C), I(a, qo, R, C)]
    sel = None
    for j, m in enumerate(ms):
        a = abs(m); e = pin(a); sg = np.array([1, 1, -1, -1, -1, -1]); mu = np.array([mi, mi, mo, mo, mo, mo]); f, f1, f2 = (np.array([x[i] for x in e]) for i in range(3))
        pr = np.array([-ri*s, 0, ro*s, 0, -ro*s, 0])*f
        eq = [sg*f, sg*f1*R, sg*mu*(f2 - f1/R + a*a*f/R**2)*R*R/max(mi, mo), (sg*(pr - 2*mu*a*(f1/R - f/R**2)) - np.where(sg > 0, g*a*(a*a-1)/(s*R**3)*f, 0))/(abs(s)*(ri+ro))]
        for i, c in enumerate(eq):
            row = np.zeros(N, complex); row[nu*j:nu*j+6] = c
            if m == n and i == 3: sel = row
            else: rows.append(row); rhs.append(0)
        if m == n: row = np.zeros(N, complex); row[nu*j:nu*j+2] = 1; rows.append(row); rhs.append(1)
    ed = []                                                   # 縁 x = L/2 の y と -y：u は偶、v_x と p は奇（滴の中心の点対称から、向かいの縁と同じになる条件）
    for sy in (1, -1):
        Y = sy*y; r, t = np.hypot(L/2, Y), np.arctan2(Y, L/2); c, si = np.cos(t), np.sin(t); B = np.zeros((4, Q, N), complex)
        for j, m in enumerate(ms):
            a, E = abs(m), np.exp(1j*m*t); sm = np.sign(m)
            for i, (f, f1, f2) in enumerate((pw(-a, r, R), Kk(a, qo, r, R), pw(a, r, C), I(a, qo, r, C))):
                k = nu*j+2+i
                px, py = (c*f1 - si/r*1j*m*f)*E, (si*f1 + c/r*1j*m*f)*E
                pxx = (c*c*f2 - 2*c*si/r*1j*m*f1 - si*si/r**2*m*m*f + si*si/r*f1 + 2*c*si/r**2*1j*m*f)*E
                B[0, :, k], B[1, :, k], B[2, :, k] = py, -px, -pxx*R; B[3, :, k] = {0: 1, 2: -1}.get(i, 0)*1j*sm*f*E
        if mode == "u": B[3, :, -1] = (r*np.exp(-1j*t))/L      # 一様な圧力の勾配（m = -1 の形）
        ed.append(B)
    for i, sgn in enumerate((-1, -1, 1, 1)): rows += list((ed[0][i] + sgn*ed[1][i])*wq[:, None]); rhs += [0]*Q
    if mode == "u":                                           # 縁を通る流れの和 = 0（90 度の回転の形なので 1 つの縁で足りる）：∫u dy = [psi]
        w2 = wq**2*L/2; rows.append(((ed[0][0] + ed[1][0])*w2[:, None]).sum(0)); rhs.append(0)
    x, _, rk, sv = np.linalg.lstsq(np.array(rows), np.array(rhs, complex), rcond=1e-15)
    if ret: return sel @ x, np.linalg.norm(np.array(rows) @ x - rhs), {m: x[nu*j]+x[nu*j+1] for j, m in enumerate(ms)}
    return sel @ x
def root_hako(P, L, M, s0, mode="p"):
    x, y = s0, s0*(1+1e-4+1e-4j); fx, fy = F_hako(x, P, L, M, mode), F_hako(y, P, L, M, mode)
    for _ in range(40):
        z = y - fy*(y-x)/(fy-fx); x, fx, y = y, fy, z
        if abs(y-x) < 1e-12*abs(y): return y
        fy = F_hako(y, P, L, M, mode)
        if fy == fx: return y
    return y
def hako():
    for name, P, k980 in (("軽い滴", K.KARUI, -3.51323238+9.73412229j), ("重い滴", K.OMOI, -2.572124+10.969089j)):
        s0 = complex(K.root_A(P, 40)); print(f"{name}：無限領域の根 {s0:.12f}")
        s = s0; prev = None
        for L in (1., 1.25, 1.5, 2., 2.5, 3., 4., 6., 8., 12., 16.):
            t = [root_hako(P, L, M, s) for M in ((40, 60, 80) if L == 1 else (40, 60))]; s1 = t[-1]; F, res, z = F_hako(s1, P, L, 60, ret=True); d = s1 - s0
            print(f"  L={L:5g}  s = {s1:.10f}  箱 - 無限 = {d.real:+.3e} {d.imag:+.3e}i  |差|/|s| = {abs(d)/abs(s0):.2e}  次数 = {'  -  ' if prev is None else f'{np.log(prev[1]/abs(d))/np.log(L/prev[0]):5.2f}'}"
                  f"  M を替えた差 = {abs(t[-1]-t[-2]):.0e}  最小二乗の残り = {res:.0e}  m=-1 の分 = {abs(z[-1]):.1e}")
            if L == 1: print(f"         #980 の値 {k980} との差 = {abs(s1-k980):.1e}（載った桁まで）。平均の速度 0 の箱なら s = {root_hako(P, L, 60, s, 'u'):.8f}")
            prev = (L, abs(d)); s = s1 if L < 2 else s0
def hako2():
    """箱 L=1（圧力が周期）の、ほかの組の根。L=8 は無限領域へ戻るかの確かめ"""
    base = {}
    for lab, P in (("軽い滴・密度比 1000", K.KARUI), ("軽い滴・密度比 500", (3, .26, .1, .002, 1., .01, .01)), ("重い滴・密度比 1000", K.OMOI), ("重い滴・密度比 500", (3, .26, .1, 1., .002, .01, .01)),
                   ("軽い滴・密度比 1000・粘性比 100（軽い相 .0001）", (3, .26, .1, .001, 1., .0001, .01)), ("重い滴・密度比 1000・粘性比 100（軽い相 .0001）", (3, .26, .1, 1., .001, .01, .0001))):
        s0 = complex(K.root_A(P, 40)); a, b = root_hako(P, 1., 40, s0), root_hako(P, 1., 60, s0); c = root_hako(P, 8., 60, s0); base[lab] = b
        pc = lambda x, y: f"減衰率 {100*(x.real/y.real-1):+.4f} %、角振動数 {100*(x.imag/y.imag-1):+.4f} %"
        print(f"{lab} {P}\n   無限 {s0:.10f}  箱 L=1 {b:.10f}  M を替えた差 {abs(a-b):.0e}\n   箱/無限 - 1：{pc(b, s0)}   L=8 の箱と無限の差 {abs(c-s0)/abs(s0):.1e}   平均の速度 0 の箱/圧力が周期の箱 - 1：{pc(root_hako(P, 1., 60, b, 'u'), b)}")
    for k in ("軽い", "重い"): x, y = base[f"{k}滴・密度比 500"], base[f"{k}滴・密度比 1000"]; print(f"{k}滴：密度比 500 と 1000 の差（箱 L=1）：{pc(x, y)}")
if __name__ == "__main__": {"ronbun": ronbun, "hako": hako, "hako2": hako2}[sys.argv[1]]()
