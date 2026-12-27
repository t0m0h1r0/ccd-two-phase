"""run.py TAG : check | main | more.  TAG is the ledger name (T-944-...)."""
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); tag = sys.argv[1]
if tag.endswith("check"): import check
elif tag.endswith("main"):
    import karui as K; Ms = (12, 24, 48, 96, 192, 384)
    for N in (48, 96, 192): K.table(K.swirl, Ms, "A swirl", N=N)
    K.table(K.swirl, Ms, "A swirl, stage curve at R (candidate 1 off)", N=48, stage=False); K.table(K.swirl, Ms, "A swirl, no turning factors", N=48, cosf=False); K.table(K.swirl, Ms, "A swirl, both off = pure midpoint", N=48, stage=False, cosf=False)
    for U in (0., 1.): K.table(K.slab, Ms, "B slab", N=48, Un=U)
    K.table(K.slab, Ms, "B slab, step quadrature split at the crossed grid lines (candidate 5 off)", N=48, Un=1., quad="split")
    for c in (.5, .5063): K.table(K.slab, Ms, "B slab, other placement", N=48, Un=1., c0=c)
    K.table(K.slab, Ms, "B slab", N=96, Un=1.)
elif tag.endswith("more"):
    import karui as K, numpy as np; M4 = (12, 24, 48, 96); ML = tuple(12*2**k for k in range(9))
    print("# 1. long rows"); K.table(K.slab, ML, "B", N=48, Un=1.); K.table(K.slab, ML[:7], "B", N=48, Un=0.)
    print("# 2. crossing times of the grid lines on the step ends of every M (synchronised) or not; R = .25 so both interfaces cross together, Un T/12 = h/4"); K.R = .25
    for n, f in (("synchronised", 1e-6), ("off by .3 of a coarse step", .3/4), ("off by .37 of a coarse step", .37/4)): K.table(K.slab, ML[:8], "B " + n, N=48, Un=12/(48*4*K.TE), c0=.5 + f/48)
    K.R = .26
    print("# 3. wide transition of the heavy profile (.27 -> .5): small space error"); K.R2, K.R1 = .27, .5; K.table(K.slab, ML[:7], "B wide", N=48, Un=1.); K.table(K.slab, ML[:7], "B wide", N=48, Un=0.); K.R2, K.R1 = .32, .45
    print("# 4. heavy phase, same run"); K.table(K.slab, M4, "B heavy", N=48, Un=1., read="H"); K.table(K.slab, M4, "B heavy", N=48, Un=0., read="H")
    print("# 5. no interface"); 
    for nu in (.01, .1):
        for U in (0., 1.): K.table(K.onephase, ML[:6], "C one phase", N=48, Un=U, nu=nu)
    K.table(K.onephase, ML[:6], "C one phase", N=96, Un=1.)
elif tag.endswith("place"):
    import karui as K, numpy as np; M4 = (12, 24, 48, 96)
    for U in (1., 0.):
        for j in range(8): K.table(K.slab, M4, "B placement %d/8" % j, N=48, Un=U, c0=.5119 + j/8/48)
elif tag.endswith("ratio"):
    import karui as K, numpy as np; M4 = (12, 24, 48, 96)
    for rl in (1., .1, .01, .001):
        for ml in (1e-2, 1e-3, 1e-4):
            K.RHO["L"], K.MU["L"] = rl, ml; print("rho_L", rl, "mu_L", ml)
            for U in (1., 0.): K.table(K.slab, M4, "B", N=48, Un=U)
elif tag.endswith("saw"):
    # one crossing (both interfaces together, R = .25) at the fraction th of a step: e(th) = u_M - u_16M against the predicted saw tooth th (th < 1/2), th - 1 (th > 1/2)
    import karui as K, numpy as np; K.R = .25; TT = K.TE/3; U = 1/(48*TT); M = 128; tau = TT/M; o = []
    base = {}
    for j in range(0, 16, 2):
        th = j/16; ts = (M/2 + th)*tau; c0 = .5 + (1e-7 + 1/48) - U*ts                                       # c0 + U ts = grid line + 1e-7
        a = K.slab(M, 48, Un=U, c0=c0, t_end=TT); b = K.slab(16*M, 48, Un=U, c0=c0, t_end=TT); w = a[1]; o.append((th, a[0][-1][1] - b[0][-1][1], a[0][M//2 + 6][1] - b[0][16*(M//2 + 6)][1]))
    nm = lambda v: float(np.sqrt(w @ v**2)); 
    for i, n in ((2, "6 steps after"), (1, "at T/3")):
        z = o[0][i]; q = [e[i] - z for e in o]; r = q[3]; print(n, " |e(0)| %.2e" % nm(z)); print("  th      coefficient of e(th)-e(0) on e(3/8)-e(0) (times 3/8)   saw tooth   rest/|.|")
        for (th, *_), v in zip(o, q): c = (w @ (v*r))/(w @ (r*r)); print("  %.3f  %8.4f  %8.4f   %.2e" % (th, c*.375, th if th < .5 else th - 1, nm(v - c*r)/nm(r)))
elif tag.endswith("symbol"):
    import karui as K, numpy as np
    def mu(th):
        k = th + 2*np.pi*np.arange(-40, 41); s = np.sinc(k/2/np.pi); F = s**6*(1 - k*k/60); m = (k*F)**2; return k, m/m.sum()
    print("# smooth part of the hand-over: G(s) = 2 a(s/2)^2 - a(s), a(s) = sum mu_k exp(-i s kappa_k); error over the way U T/3 against exp(-i s kbar), and the leading term s^3 c3/12"); 
    for th in (.4, .8, 1.2, 1.6, 2.2, np.pi):
        k, m = mu(th); a = lambda s: (m*np.exp(-1j*s*k)).sum(); kb = (m*k).sum(); c2 = (m*(k - kb)**2).sum(); c3 = (m*(k - kb)**3).sum(); c4 = (m*(k - kb)**4).sum() - 3*c2**2; E = []; L = []
        for M in (12, 24, 48, 96, 192, 384): s = .025*48/(M//3); G = 2*a(s/2)**2 - a(s); n = M//3; E.append((G*np.exp(1j*s*kb))**n); L.append(n*abs(-1j*s**3*c3/12 - s**4*(c4/32 + c2**2/16)))
        d = [abs(p - q) for p, q in zip(E[:-1], E[1:])]; print("  kh %.2f  c2 %.2e c3 %.2e c4 %.2e  |G^n - 1| " % (th, c2, c3, c4) + " ".join("%.2e" % abs(e - 1) for e in E) + "  lead " + " ".join("%.2e" % l for l in L) + "  ratio of d " + " ".join("%.2f" % (p/q) for p, q in zip(d[:-1], d[1:])))
    print("# stiff factor: z = 2 pi^2 nu tau/h^2, R, R^n at T/3, 2T/3, T")
    for p, nu in (("L", .1), ("H", .01)):
        for M in (12, 24, 48, 96, 192): z = 2*np.pi**2*nu*.075/M*48**2; R = (1 - z/2)/(1 + z/2); print("  %s M %3d nu tau/h^2 %.4f z %.3f R %.3f  R^n " % (p, M, nu*.075/M*2304, z, R) + " ".join("%.2e" % R**(M*j//3) for j in (1, 2, 3)) + "   U tau/h %.4f  2 pi U tau/h %.3f" % (.075/M*48, 2*np.pi*.075/M*48))
elif tag.endswith("field"):
    # reading of the proposed test: change of the field D3 = u_48 - u_96 (and D1, D2) at T/3 when only the placement of the grid is shifted
    import karui as K, numpy as np
    for rd in "LH":
        for U in (1., 0.):
            F = []
            for j in range(8): r = {M: K.slab(M, 48, Un=U, c0=.5119 + j/8/48, t_end=K.TE/3, read=rd) for M in (4, 8, 16, 32)}; w = r[4][1]; u = [r[M][0][-1][1] for M in (4, 8, 16, 32)]; F.append([a - b for a, b in zip(u[:-1], u[1:])])
            nm = lambda v: float(np.sqrt(w @ v**2)); print("phase", rd, "Un", U)
            for i in range(3): print("   D%d: |D| / |D(placement 0)| " % (i + 1) + " ".join("%.3f" % (nm(f[i])/nm(F[0][i])) for f in F) + "    |D - D(0)| / |D(0)| " + " ".join("%.3f" % (nm(f[i] - F[0][i])/nm(F[0][i])) for f in F))
elif tag.endswith("hanbun"):
    # version 2 (V_944 M4): the four half-cell pairs (j, j+4) of the placement, at T/3 and 2T/3; q = |D3(j+4) - D3(j)| over the larger, the first and the smaller of the two |D3|
    import karui as K, numpy as np; TT = 2*K.TE/3; Ms = (32, 64)
    for rd in "LH":
        for U in (1., 0.):
            F = {1: [], 2: []}
            for j in range(8):
                r = {M: K.slab(M, 48, Un=U, c0=.5119 + j/8/48, t_end=TT, read=rd) for M in Ms}; w = r[32][1]
                for i in (1, 2): F[i].append(r[32][0][16*i][1] - r[64][0][32*i][1])
            nm = lambda v: float(np.sqrt(w @ v**2)); print("phase", rd, "Un", U)
            for i in (1, 2): d = [nm(f) for f in F[i]]; print("   %-4s |D3| " % ("T/3", "2T/3")[i - 1] + " ".join("%.2e" % v for v in d) + "   pairs (j, j+4): " + "  ".join("%.3f/%.3f/%.3f" % tuple(nm(F[i][j + 4] - F[i][j])/x for x in (max(d[j], d[j + 4]), d[j], min(d[j], d[j + 4]))) for j in range(4)))
elif tag.endswith("rest"):
    # (i) reading of a 192-step run at 2T/3 (matome.md section 3): |D3 - 4 D4| / |D2 - 4 D3|; (ii) placement shift of the no-interface model (smooth part of the hand-over)
    import karui as K, numpy as np; TT = 2*K.TE/3; Ms = (16, 32, 64, 128)
    for U in (1., 0.):
        o = []
        for j in range(8): r = {M: K.slab(M, 48, Un=U, c0=.5119 + j/8/48, t_end=TT) for M in Ms}; w = r[16][1]; u = [r[M][0][-1][1] for M in Ms]; d = [a - b for a, b in zip(u[:-1], u[1:])]; nm = lambda v: float(np.sqrt(w @ v**2)); o.append(nm(d[1] - 4*d[2])/nm(d[0] - 4*d[1]))
        print("192-step reading, Un", U, " ".join("%.3f" % v for v in o))
    for nu in (.01, .1):
        F = []
        for j in range(5): r = {M: K.onephase(M, 48, Un=1., nu=nu, c0=.5119 + j/8/48, t_end=K.TE/3) for M in (4, 8, 16, 32)}; w = r[4][1]; u = [r[M][0][-1][1] for M in (4, 8, 16, 32)]; F.append([a - b for a, b in zip(u[:-1], u[1:])])
        nm = lambda v: float(np.sqrt(w @ v**2)); print("no interface, nu", nu, "|D3 - D3(0)|/|D3(0)|", " ".join("%.3f" % (nm(f[2] - F[0][2])/nm(F[0][2])) for f in F))
