# 無限領域の、2 次元の円い滴の微小な振動の根 s（場は e^{st} cos(n theta)）。導きは michibiki.md。
# 使い方：python 1024_kon.py hi | mugen | kyokugen | soto    （mpmath・numpy・scipy）
import sys, itertools
import numpy as np, scipy.special as sp, mpmath as mp

# ---- 解き方 A：mpmath の 4 x 4（片方が非粘性なら 3 x 3、両方なら 2 x 2）の行列式を、割線法で。桁は引数 ----
def det_A(s, n, R, g, ri, ro, mi, mo):
    """未知数は f(r) の係数：内 a r^n + b I_n(li r)、外 c r^-n + d K_n(lo r)。各項は r=R で 1 に割る。"""
    m = mp.mpf; R, g, ri, ro, mi, mo = map(m, (R, g, ri, ro, mi, mo)); vi, vo = mi > 0, mo > 0
    def bes(F, mu, rho):                       # f, f', f'' を直に微分の式から
        l = mp.sqrt(s*rho/mu); f = F(n, l*R)
        lo, hi = F(n-1, l*R), F(n+1, l*R); d = l*(lo+hi)/2 if F is mp.besseli else -l*(lo+hi)/2
        return 1, d/f, (m(n*n)/R**2 + l*l) - d/f/R   # ベッセルの式
    pot = lambda q: (1, q/R, q*(q-1)/R**2)
    cols = [("i", pot(m(n)), True)] + ([("i", bes(mp.besseli, mi, ri), False)] if vi else []) \
         + [("o", pot(m(-n)), True)] + ([("o", bes(mp.besselk, mo, ro), False)] if vo else [])
    rows = []
    sg = lambda side: 1 if side == "i" else -1
    rows.append([sg(c[0])*c[1][0] for c in cols])                                    # 法線の速度
    if vi and vo: rows.append([sg(c[0])*c[1][1]*R for c in cols])                    # 接線の速度
    mu = {"i": mi, "o": mo}; rho = {"i": ri, "o": ro}
    if vi or vo: rows.append([sg(c[0])*mu[c[0]]*(c[1][2] - c[1][1]/R + n*n*c[1][0]/R**2) for c in cols])  # 接線の応力
    row = []
    for side, (f, f1, f2), isp in cols:                                              # 法線の応力（s 倍）
        p = (-rho[side]*s*f if side == "i" else rho[side]*s*f) if isp else 0
        e = p - 2*mu[side]*n*(f1/R - f/R**2)
        row.append(s*sg(side)*e - (g*n*(n*n-1)/R**3*f if side == "i" else 0))
    rows.append(row)
    return mp.det(mp.matrix(rows))

def omega0(n, R, g, ri, ro): return float(np.sqrt(g*n*(n*n-1)/((ri+ro)*R**3)))
def damp_bl(n, R, g, ri, ro, mi, mo):
    """両相に粘性が在る時の、粘性の小さい極限の減衰率（界面の層の先頭。sqrt(mu) の大きさ）"""
    if min(ri, ro, mi, mo) <= 0: return 0.
    ni, no, w = mi/ri, mo/ro, omega0(n, R, g, ri, ro)
    return np.sqrt(2*w*ni*no)*n*ri*ro/((ri+ro)*R*(ro*np.sqrt(no)+ri*np.sqrt(ni)))
def root_A(P, dps=30, s0=None):
    mp.mp.dps = dps; n, R, g, ri, ro, mi, mo = P; w = omega0(n, R, g, ri, ro)
    if s0 is None: d = min(damp_bl(*P), .5*w); s0 = mp.mpc(-d - 2*n*n*(mi+mo)/((ri+ro)*R*R)*.5, w - d)
    s0 = mp.mpmathify(s0); f = lambda s: det_A(s, *P)
    x, y = s0, s0*(1 + mp.mpc("1e-3", "1e-3")); fx, fy = f(x), f(y)      # 割線法。歩みが 10^(8-dps) を切ったら終わり
    for _ in range(80):
        z = y - fy*(y-x)/(fy-fx); x, fx, y = y, fy, z
        if abs(y-x) < abs(y)*mp.mpf(10)**(8-dps): return y
        fy = f(y)
    raise RuntimeError(f"割線法が止まらない {P}")

# ---- 解き方 B：倍精度。b, d を手で消した 1 つの関数を、偏角の原理で数え、箱を割り、1/F の周の積分の比で根を出す（初めの値が要らない） ----
def F_B(s, n, R, g, ri, ro, mi, mo):
    """R=1 に直した形。Li = z I_n'/I_n, Lo = z K_n'/K_n。両相に粘性。"""
    s = np.asarray(s, complex); zi, zo = R*np.sqrt(s*ri/mi), R*np.sqrt(s*ro/mo)
    Li = zi*sp.ive(n-1, zi)/sp.ive(n, zi) - n; Lo = -zo*sp.kve(n-1, zo)/sp.kve(n, zo) - n
    # f(1)=1, f'(1)=q を未知に：b=(q-n)/(Li-n), a=1-b, d=(q+n)/(Lo+n), c=1-d
    Ti = (2*n*n + zi*zi - 2*Li - 2*n*(n-1))/(Li-n); To = (2*n*n + zo*zo - 2*Lo - 2*n*(n+1))/(Lo+n)
    # mi (2n(n-1) + (q-n) Ti) = mo (2n(n+1) + (q+n) To)
    num = mo*(2*n*(n+1) + n*To) - mi*(2*n*(n-1) - n*Ti); den = mi*Ti - mo*To
    # 法線： -s^2 (ri a + ro c) - 2 n s (mi-mo)(q-1)/R^2 - g n (n^2-1)/R^3 = 0（den を掛けて極を除く）
    b = (num/den - n)/(Li-n); d = (num/den + n)/(Lo+n); q = num/den
    return (s*s*(ri*(1-b) + ro*(1-d)) + 2*n*s*(mi-mo)*(q-1)/R**2 + g*n*(n*n-1)/R**3)*den/s
def wind(P, x0, x1, y0, y1, m=400):
    t = np.linspace(0, 1, m+1); c = [complex(x0,y0), complex(x1,y0), complex(x1,y1), complex(x0,y1)]
    z = np.concatenate([(c[k] + (c[(k+1)%4]-c[k])*t)[:-1] for k in range(4)] + [[c[0]]])
    a = np.angle(F_B(z, *P)); d = np.diff(a); d -= 2*np.pi*np.round(d/2/np.pi)
    if abs(d).max() > 2 and m < 400000: return wind(P, x0, x1, y0, y1, 4*m)
    return int(round(d.sum()/2/np.pi))
def roots_B(P, box=None):
    w = omega0(*P[:5]); box = box or (-4.013*w, 1.017*w, 1.13e-3*w, 3.011*w); out = []; tot = wind(P, *box)
    def go(b, k):
        c = wind(P, *b)
        if c == 0: return
        x0, x1, y0, y1 = b
        if c == 1 and max(x1-x0, y1-y0) < .05*w:
            z0, r = complex((x0+x1)/2, (y0+y1)/2), .75*max(x1-x0, y1-y0)
            for _ in range(3):
                e = np.exp(2j*np.pi*(np.arange(64)+.5)/64); h = 1/F_B(z0 + r*e, *P); z0, r = z0 + r*(h*e*e).sum()/(h*e).sum(), r*.2
            out.append(z0); return
        if k > 40: raise RuntimeError("box")
        if x1-x0 > y1-y0: t = x0 + .4871*(x1-x0); go((x0, t, y0, y1), k+1); go((t, x1, y0, y1), k+1)
        else: t = y0 + .4871*(y1-y0); go((x0, x1, y0, t), k+1); go((x0, x1, t, y1), k+1)
    go(box, 0); return tot, out

KARUI = (3, .26, .1, .001, 1., .01, .01)      # 軽い滴（内が軽い）n, R, gamma, rho_i, rho_o, mu_i, mu_o
OMOI  = (3, .26, .1, 1., .001, .01, .01)      # 重い滴
f = lambda z, d=16: f"{mp.nstr(mp.re(z), d)}  {mp.nstr(mp.im(z), d)}"

def line(name, P):
    a30, a60 = root_A(P, 30), root_A(P, 60); tot, b = roots_B(P); w = omega0(*P[:5])
    near = min(b, key=lambda z: abs(z-complex(a60))) if b else complex("nan")
    print(f"{name} {P}\n   Re s, Im s（60 桁の計算）= {f(a60)}   w0 = {w:.10g}  -Re/w0 = {float(-a60.real)/w:.6g}  Im/w0 = {float(a60.imag)/w:.6g}\n"
          f"   |30 桁 - 60 桁|/|s| = {mp.nstr(abs(a30-a60)/abs(a60),3)}   |B - A|/|s| = {abs(near-complex(a60))/abs(complex(a60)):.2e}   上半面の箱の中の根の数（B）= {tot}")
    return a60

def hi():
    """導きの式が、場としてもとの式を満たすか：直交座標の NS・界面の条件を、数値の微分で見る（行列の作り方と別の道）"""
    mp.mp.dps = 40
    for name, P in (("軽い滴", KARUI), ("重い滴", OMOI)):
        n, R, g, ri, ro, mi, mo = P; R, g, ri, ro, mi, mo = map(mp.mpf, map(str, P[1:])); s = root_A((n, R, g, ri, ro, mi, mo), 40)
        li, lo = mp.sqrt(s*ri/mi), mp.sqrt(s*ro/mo); I = lambda r: mp.besseli(n, li*r)/mp.besseli(n, li*R); K = lambda r: mp.besselk(n, lo*r)/mp.besselk(n, lo*R)
        dI, dK = mp.diff(I, R), mp.diff(K, R); d2I, d2K = mp.diff(I, R, 2), mp.diff(K, R, 2)
        # a=1 とし、法線・接線の速度と接線の応力の 3 式から b, c, d
        T = lambda f0, f1, f2: f2 - f1/R + n*n*f0/R**2
        A = mp.matrix([[1, -1, -1], [dI, n/R, -dK], [mi*T(1, dI, d2I), -mo*T(1, -n/R, n*(n+1)/R**2), -mo*T(1, dK, d2K)]])
        b, c, d = mp.lu_solve(A, mp.matrix([-1, -n/R, -mi*T(1, n/R, n*(n-1)/R**2)]))
        fi = lambda r: (r/R)**n + b*I(r); fo = lambda r: c*(R/r)**n + d*K(r)
        psi = {0: lambda x, y: fi(mp.hypot(x, y))*mp.sin(n*mp.atan2(y, x)), 1: lambda x, y: fo(mp.hypot(x, y))*mp.sin(n*mp.atan2(y, x))}
        pr = {0: lambda x, y: -ri*s*(mp.hypot(x, y)/R)**n*mp.cos(n*mp.atan2(y, x)), 1: lambda x, y: ro*s*c*(R/mp.hypot(x, y))**n*mp.cos(n*mp.atan2(y, x))}
        D = lambda F, X, k: mp.diff(F, X, k, h=mp.mpf(10)**-8)
        mp.mp.dps = 60; res = []
        for k, rr, rho, mu in ((0, R*.7, ri, mi), (1, R*1.4, ro, mo)):
            X = (rr*mp.cos(mp.mpf("0.4")), rr*mp.sin(mp.mpf("0.4"))); F = psi[k]
            for comp, sgn in (((0, 1), 1), ((1, 0), -1)):                     # u = psi_y, v = -psi_x
                q = lambda i, j: sgn*D(F, X, (i+comp[0], j+comp[1]))
                gp = D(pr[k], X, (1, 0) if sgn == 1 else (0, 1)); t = rho*s*q(0, 0); res.append(abs(t + gp - mu*(q(2, 0)+q(0, 2)))/abs(t))
        th = mp.mpf("0.4"); X = (R*mp.cos(th), R*mp.sin(th)); N = (mp.cos(th), mp.sin(th)); M = (-N[1], N[0]); tr = []
        for k, mu in ((0, mi), (1, mo)):
            u = [[D(psi[k], X, (1, 1)), D(psi[k], X, (0, 2))], [-D(psi[k], X, (2, 0)), -D(psi[k], X, (1, 1))]]
            S = [[2*mu*u[0][0], mu*(u[0][1]+u[1][0])], [mu*(u[0][1]+u[1][0]), 2*mu*u[1][1]]]; p = pr[k](*X)
            tr.append((-p + sum(N[i]*S[i][j]*N[j] for i in (0, 1) for j in (0, 1)), sum(M[i]*S[i][j]*N[j] for i in (0, 1) for j in (0, 1))))
        eta = n*fi(R)/R/s                                                      # s eta = u_r の振幅
        def kap(e):                                                            # r = R + e eta cos の曲率（媒介の式）の、e の 1 階
            r0, r1, r2 = R + e*mp.cos(n*th), -e*n*mp.sin(n*th), -e*n*n*mp.cos(n*th); return (r0**2 + 2*r1**2 - r0*r2)/(r0**2 + r1**2)**1.5
        dk = mp.diff(kap, 0)*eta
        # 界面の釣り合い： (外の応力 - 内の応力)·n = gamma kappa n
        print(f"{name}: 運動量の残り（内 x,y、外 x,y。rho s u で割る）", [mp.nstr(x, 2) for x in res],
              " 法線の応力の残り", mp.nstr(abs(tr[1][0]-tr[0][0]-g*dk)/abs(g*dk), 2), " 接線の応力の残り", mp.nstr(abs(tr[1][1]-tr[0][1])/abs(tr[0][1]), 2))
        mp.mp.dps = 40

def mugen():
    line("軽い滴", KARUI); line("重い滴", OMOI)

def kyokugen():
    print("① 非粘性の極限：両相の mu を同じ比で小さくする（n=3, R=.26, gamma=.1）。差の比は sqrt(10) に近づくはず")
    for name, P in (("軽い滴", KARUI), ("重い滴", OMOI), ("密度比 1", (3, .26, .1, 1., 1., .01, .01))):
        w = omega0(*P[:5])
        for k in (0, 2, 4, 6, 8):
            Q = P[:5] + (P[5]*10.**-k, P[6]*10.**-k); s = root_A(Q, 40); d = damp_bl(*Q)
            print(f"   {name} mu x 1e-{k}: 1-Im/w0 = {mp.nstr(1-s.imag/omega0(*P[:5]), 6)}  -Re s = {mp.nstr(-s.real, 8)}  層の先頭の式 = {d:.8g}  比 = {mp.nstr(-s.real/d, 7)}")
    print("   両相とも mu=0（2 x 2）: |Im s - w0|/w0 =", [mp.nstr(abs(root_A((n, .26, .1, a, b, 0, 0), 30, 1.02j*omega0(n, .26, .1, a, b)) - 1j*mp.sqrt(mp.mpf(.1)*n*(n*n-1)/((mp.mpf(a)+mp.mpf(b))*mp.mpf(.26)**3)))/omega0(n, .26, .1, a, b), 2) for n, a, b in ((2, 1., .001), (3, .001, 1.), (5, 1., 1.))])
    print("② 片方だけに粘性（もう片方は非粘性で滑る）。比 = -Re s / 式。式：内だけ 2n(n-1)mu/((ri+ro)R^2)、外だけ 2n(n+1)mu/((ri+ro)R^2)")
    for n in (2, 3, 4):
        for lab, ri, ro, i in (("内だけ・外は空", 1., 0., 1), ("内だけ・外に密度", 1., .5, 1), ("外だけ・内は空", 0., 1., 0), ("外だけ・内に密度", .5, 1., 0)):
            r = []
            for m in (1e-4, 1e-6, 1e-8):
                P = (n, .26, .1, ri, ro, m if i else 0, 0 if i else m); L = 2*n*(n-1 if i else n+1)*m/((ri+ro)*.26**2); s = root_A(P, 40, mp.mpc(-L, omega0(*P[:5]))); r.append(mp.nstr(-s.real/L, 9))
            print(f"   n={n} {lab}: mu = 1e-4, 1e-6, 1e-8 で 比 = {r}")
    print("   二相の 4 x 4 で、外の密度と粘性を一緒に 0 へ（nu_o = 10 で固定）→ 内だけ・外は空、と同じになるか（mu_i=.01, n=3）")
    e = root_A((3, .26, .1, 1., 0., .01, 0), 30, mp.mpc(-1.8, 11)); print("   3 x 3：", f(e, 12))
    for k in (3, 5, 7, 9): x = root_A((3, .26, .1, 1., 10.**-k, .01, 10.**(1-k)), 30, e); print(f"   rho_o = 1e-{k}: {f(x, 12)}  差 = {mp.nstr(abs(x-e), 3)}")
    e = root_A((3, .26, .1, 0., 1., 0, .01), 30, mp.mpc(-3.5, 11)); print("   内を 0 へ。3 x 3：", f(e, 12))
    for k in (3, 5, 7, 9): x = root_A((3, .26, .1, 10.**-k, 1., 10.**(1-k), .01), 30, e); print(f"   rho_i = 1e-{k}: {f(x, 12)}  差 = {mp.nstr(abs(x-e), 3)}")

def soto():
    """#980 の外の組：R=1, gamma=1, 重い方の密度 1。mu は重い方の Oh = mu/sqrt(rho gamma R)"""
    for n, (ri, ro), (mi, mo) in itertools.product((2, 3), ((1., 1.), (1., .1), (1., .001), (.001, 1.)), ((.01, .01), (.01, .0001), (.1, .1))):
        if ri < ro: mi, mo = mo, mi
        line(f"n={n}", (n, 1., 1., ri, ro, mi, mo))

if __name__ == "__main__": {"hi": hi, "mugen": mugen, "kyokugen": kyokugen, "soto": soto}[sys.argv[1]]()
