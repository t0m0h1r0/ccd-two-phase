"""#980 段 2：N 計算の重い滴の波（nami_omoi980.py）と、流れに乗せた波（Nagare）を、紙の式（980_omoi_kotae.md 段 1）と独立な微分・独立な解で照らす。歩は流さない。
使い方：980_omoi_terashi2.py <N の台本の写し> <980_nami_terashi.py の在る場所> shiki | nagare | chi eps 時刻… | kazoe 上限 eps…
使い回した物（枝 t/980-nami2 の 6ec891f2 の 980_nami_terashi.py）：d1・d2・fd・mine・ut・geo・mx。chi の積みの形も、そこから広げた。"""
import sys, os, json, time, importlib, resource, numpy as np
A = sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [A[1], A[2], HERE]
T = importlib.import_module("980_nami_terashi"); import nami_omoi980 as NO, start145 as S1, mondai980 as MO, nami980 as NA
R, MU, GAM, CTR, TH0 = .26, .01, .1, np.array([.5, .5]), .1; RH = dict(L=1., H=1e-3); T.RHO = RH; mx, d1, d2 = T.mx, T.d1, T.d2
heavy = lambda e, n=24: NO.NamiO(n, R, e, 1., 1e-3, MU, GAM, CTR); light = lambda e, n=24: NA.Nami(n, R, e, 1e-3, 1., MU, GAM, 40., [.33, .49], 9, CTR)
def pr(name, *v): print(f"{name:60s}", *[f"{q:.1e}" if isinstance(q, float) else q for q in v], flush=True)
rng = np.random.default_rng(1980)
def pts(w, t, n):
    th = rng.uniform(0, 2*np.pi, n); r = w.rho_(th, t); L = np.sqrt(rng.uniform(0, 1, n))*r*np.exp(1j*th); X = rng.uniform(-.5, .5, 2*n) + 1j*rng.uniform(-.5, .5, 2*n); y = rng.uniform(-.5, .5, n//4); E = np.r_[.5 + 1j*y, y + .5j, .5 + .5j]
    return dict(L=np.r_[L, r*np.exp(1j*th)], H=np.r_[X[np.abs(X) > w.rho_(np.angle(X), t)], r*np.exp(1j*th), E])
def shiki():
    w = heavy(.02); s = w.s; C = importlib.import_module("980_omoi_chi"); S = C.S
    # ---- 自分の固有の形と
    e = S.Eig(1., 1e-3, M=35, mean="b"); z0 = e.find(); pr("根：N、自分との差 / |s|", complex(np.round(s, 9)), float(abs(s - z0)/abs(s)), "N の残り", w.m.residual)
    ea = S.Eig(1e-3, 1., M=23, mean="b"); z1 = ea.find(); pr("O8 軽い滴 (b)：自分の根と start145.Mode の差", complex(np.round(z1, 8)), float(abs(z1 - S1.Mode().s)/abs(z1)))
    pr("c_m（1, 5, 7, 9）：自分", *[complex(np.round(e.X[4*e.N + e.ix[m]], 7)) for m in (-1, -5, 7, -9)]); pr("          N の eta", *[complex(np.round(w.m.eta[w.m.MS.index(m)], 7)) for m in (1, 5, 7, 9)])
    F = C.Field(e, TH0); q = rng.uniform(0, 2*np.pi, 60)
    for p, r in (("L", R*np.sqrt(rng.uniform(.01, 1.05, 60))), ("H", rng.uniform(.95*R, .47, 60))):
        a = w.direct(p, r*np.exp(1j*q)); ur, ut = F.psith(p, r, q, 0)/r, -F.psi(p, r, q, 1); g = np.array([ur*np.cos(q) - ut*np.sin(q), ur*np.sin(q) + ut*np.cos(q)])/R; pp = F.pr(p, r, q, 0)/R
        pr(f"固有の形の u, v と p（{p}）：自分との差", mx(a[1:3] - g)/mx(g), mx(-RH[p]*s*a[0] - pp)/mx(pp))
    # ---- 自分の直しの場と
    e.find = lambda *a: z0; E0 = S.Eig; S.Eig = lambda a, b, M=0, **k: e
    for t in (.03, .15):
        M = 32; c = C.hako(.02, M, t=t, N=128, th0=TH0, mean="b"); ni = 2 + 4*M
        for p, r in (("L", R*np.sqrt(rng.uniform(.01, 1., 40))), ("H", rng.uniform(1.03*R, .47, 40))):
            q = rng.uniform(0, 2*np.pi, 40); f = lambda th: [np.tensordot(cc, np.array([b[d] for b in bb]), 1) for cc, bb in [(c[:ni], C.basis_in(r, th, M)) if p == "L" else (c[ni:], C.basis_out(r, th, M, "b"))] for d in (0, 1)]
            ut = -f(q)[1]; ur = d1(lambda h: f(q + h)[0], 1e-2)/r; g = np.array([ur*np.cos(q) - ut*np.sin(q), ur*np.sin(q) + ut*np.cos(q)]); W = w.part(p, r*np.exp(1j*q), t); pr(f"直しの場 u_w（{p}, t={t}）：自分の別の解との差 / u_w", mx(W[:2] - g)/mx(g), "N の界面の残り", w.nokori, w.nokori_t)
    S.Eig = E0
    # ---- 直しの圧力：1 価、周期、mu lap w = grad P
    t = .05; w.coef(t); c = w.coef(t)
    for p, z in (("L", .24*np.sqrt(rng.uniform(0, 1, 200))*np.exp(1j*rng.uniform(0, 7, 200))), ("H", (lambda X: X[np.abs(X) > .275])(rng.uniform(-.5, .5, 400) + 1j*rng.uniform(-.5, .5, 400)))):
        g = lambda z: w.part(p, z, t)[[0, 1, 10]]; l = d2(lambda h: g(z + h), 2e-3) + d2(lambda h: g(z + 1j*h), 2e-3); G = np.array([d1(lambda h: g(z + h), 2e-3)[2], d1(lambda h: g(z + 1j*h), 2e-3)[2]]); pr(f"O4 mu lap u_w - grad P（{p}）/ mu lap u_w、mu lap u_w の最大", mx(MU*l[:2] - G)/mx(G), mx(G))
    y = rng.uniform(-.5, .5, 80); pr("O4 縁の差：u_w, v_w, P", *[max(mx(w.part("H", .5 + 1j*y, t)[k] - w.part("H", -.5 + 1j*y, t)[k]), mx(w.part("H", y + .5j, t)[k] - w.part("H", y - .5j, t)[k]))/mx(w.part("H", .5 + 1j*y, t)[k]) for k in (0, 1, 10)])
    for r in (.29, .45): n = 256; e1 = np.exp(2j*np.pi*np.arange(n)/n); z = r*e1; g = lambda z: w.part("H", z, t)[:2]; l = d2(lambda h: g(z + h), 2e-3) + d2(lambda h: g(z + 1j*h), 2e-3); q = l[1]*e1.real - l[0]*e1.imag; pr(f"O4 輪 r={r} の周りの lap u_w・dl / 絶対値の和", float(abs(q.sum())/np.abs(q).sum()))
    pr("   外の種の係数：渦 1 つ、一様な流れ、b の最大", float(abs(c["H"][0][2])), float(abs(c["H"][0][3])), mx(c["H"][0][1]))
    # ---- 運動の式、発散、u_t、界面、荷重
    w2 = heavy(.01)
    for t in (.02, .2, .37):
        P = pts(w, t, 120)
        for p in "LH":
            z = P[p]; x, y = z.real + .5, z.imag + .5; f, q0, qx, qy, qt, ql = T.mine(w, p, x, y, t); Q, fn = w.full(p, x, y, t); a = T.ut(w, p, x, y, t); al = max(mx(RH[p]*qt[1:]), mx(MU*ql[1:]), mx(qx[0]))
            pr(f"K9 t={t} {p}：f の差 / f、/ 1 次の項、f の最大", mx(f - np.array(fn))/mx(np.array(fn)), mx(f - np.array(fn))/al, mx(np.array(fn)), "発散", mx(qx[1] + qy[2])/mx(Q[3:]), "勾配", mx(np.array([qx[1], qy[1], qx[2], qy[2]]) - Q[3:])/mx(Q[3:]), "u_t", mx(a - qt[1:])/mx(qt[1:]))
        n = 512; th, r, r1, nds, ds, kp = T.geo(w, t, n); x, y = .5 + r*np.cos(th), .5 + r*np.sin(th); Q = {p: w.full(p, x, y, t)[0] for p in "LH"}; U = {p: T.ut(w, p, x, y, t) for p in "LH"}; rt = d1(lambda h: np.sqrt(R*R + 2*R*w.zeta(th, t + h)), 1e-3)
        pr(f"K6 t={t} 流れに乗る（L, H）", *[mx(r*rt - r*(Q[p][1]*np.cos(th) + Q[p][2]*np.sin(th)) + r1*(Q[p][2]*np.cos(th) - Q[p][1]*np.sin(th)))/mx(r*rt) for p in "LH"]); pr(f"K7 t={t} [u], [grad u], [u_t]", *[mx(a - b)/mx(b) for a, b in ((Q["L"][1:3], Q["H"][1:3]), (Q["L"][3:], Q["H"][3:]), (U["L"], U["H"]))])
        Fm = (GAM*kp - (Q["L"][0] - Q["H"][0]))*nds; J = w.jump(x, y, nds.real, nds.imag, kp, t); J = J[0] + 1j*J[1]; pr(f"K10 t={t} 荷重の差 / 荷重、荷重の最大", mx(Fm - J)/mx(Fm), mx(Fm/ds)); A_ = (np.exp(-1j*np.pi/4 + s*t)).real; a = float((r*np.cos(3*(th - TH0))).mean()*2/(R*.02)); pr(f"K15 t={t} a - 台本, (a - A)/((3/8)eps^2 A^3)", abs(a - w.answer(t)), (a - A_)/(.375*4e-4*A_**3))
        # K11 と O5（圧力を使わない形、滑らかな v。v = 一定 なら運動量の動き）
        gx, gw = np.polynomial.legendre.leggauss(16); tq = np.concatenate([(k + .5)*np.pi/4 + np.pi/8*gx for k in range(8)]); wq = np.tile(gw*np.pi/8, 8); edge = .5/np.maximum(np.abs(np.cos(tq)), np.abs(np.sin(tq)))
        def rad(lo, hi): q = (lo + hi)[:, None]/2 + (hi - lo)[:, None]/2*gx; return (q*np.exp(1j*tq)[:, None]).ravel(), (wq[:, None]*(hi - lo)[:, None]/2*gw*q).ravel()
        def dom(t): rq = np.sqrt(R*R + 2*R*w.zeta(tq, t)); return dict(L=[rad(0*tq, .6*rq), rad(.6*rq, rq)], H=[rad(rq, .5*(rq + edge)), rad(.5*(rq + edge), edge)])
        tv = {"(1,0)": None, "(0,1)": None, "うず1": (1, .3, .7), "うず2": (2, .2, -.4)}; l1, l2, ref = ({k: 0. for k in tv} for _ in range(3))
        V = lambda k, x, y: (1 + 0*x, 0*x) if k == "(1,0)" else (0*x, 1 + 0*x) if k == "(0,1)" else MO.cell(x, y, *tv[k])
        for p, D in dom(t).items():
            for Z, W in D:
                x_, y_ = Z.real + .5, Z.imag + .5; Q_, fn = w.full(p, x_, y_, t); a = T.ut(w, p, x_, y_, t); _, u, v, ux, uy, vx, vy = Q_
                for k in tv: g = V(k, x_, y_); gx_ = d1(lambda h: np.array(V(k, x_ + h, y_)), 1e-2); gy_ = d1(lambda h: np.array(V(k, x_, y_ + h)), 1e-2); l1[k] += W @ (fn[0]*g[0] + fn[1]*g[1]); ref[k] += W @ (np.abs(fn[0]*g[0]) + np.abs(fn[1]*g[1])); l2[k] += W @ (RH[p]*((a[0] + u*ux + v*uy)*g[0] + (a[1] + u*vx + v*vy)*g[1]) + MU*(2*ux*gx_[0] + 2*vy*gy_[1] + (uy + vx)*(gy_[0] + gx_[1])))
        for k in tv: g = V(k, x, y); l1[k] += float(J.real @ g[0] + J.imag @ g[1]); l2[k] += float(GAM*(kp*nds.real @ g[0] + kp*nds.imag @ g[1])); ref[k] += float(np.abs(J) @ (np.abs(g[0]) + np.abs(g[1])))
        pr(f"K11 t={t} 圧力の無い形との差 / 絶対値の和", *[float(abs(l1[k] - l2[k])/ref[k]) for k in tv], "O5 v = 一定 の値", *[float(l1[k]) for k in ("(1,0)", "(0,1)")])
        if t == .02:
            I = {p: sum((w.s*w.a(t)*w.direct(p, Z)[1:3]) @ W for Z, W in [(rad(0*tq, 0*tq + .6*R), rad(0*tq + .6*R, 0*tq + R)) if p == "L" else (rad(0*tq + R, .5*(R + edge)), rad(.5*(R + edge), edge))][0]) for p in "LH"}
            pr("O3 1 次の運動量の動き / 中だけの分、平均の速度の比 Ubar/(X_c の速さ)", mx(I["L"] + 1e-3*I["H"])/mx(I["L"]), float(np.abs(I["L"] + I["H"]).max()/np.abs(I["L"]).max()*np.pi*R*R), "式", (1 - 1e-3)/1e-3*np.pi*R*R)
    th = np.linspace(0, 6.2, 60); t = .05; o = []
    for q in (w, w2):
        g = {p: (z.real + .5, z.imag + .5) for p, z in dict(L=.2*np.exp(1j*th), H=.4*np.exp(1j*th)).items()}; n_, r, r1, nds, ds, kp = T.geo(q, t, 256); J = q.jump(.5 + r*np.cos(n_), .5 + r*np.sin(n_), nds.real, nds.imag, kp, t); o.append([mx(q.part(p, q.rel(*g[p]), t)[:2]) for p in "LH"] + [mx(np.array(q.full(p, *g[p], t)[1])) for p in "LH"] + [mx(np.array(J)/ds)])
    pr("K12 eps を半分：比 w_L, w_H, f_L, f_H, 荷重（1/4 へ）", *[round(float(b/a), 4) for a, b in zip(*o)])
def nagare():
    U = np.array([1.2, .6]); N = 24
    for nm, mk, rh in (("重い滴", heavy, RH), ("軽い滴", light, dict(L=1e-3, H=1.))):
        T.RHO = rh; o, r0 = mk(.02), mk(.02); B = NO.Nagare(o, U, N, np.zeros(2, int)); z = pts(r0, .2, 200)
        for p in "LH": q = z[p]; pr(f"B {nm}：全部の点の表（Hyou）と直の和 {p}", mx(o.mode(p, q) - r0.direct(p, q))/mx(r0.direct(p, q)))
        del o.mode      # ここから、点の微分のために、表でなく元の引き方で
        for t, cl in ((.2, (0, 0)), (.33, (0, 0)), (.33, (9, 5)), (.374, (0, 0))):
            B.cells = np.array(cl); s = U*t - np.array(cl)/N; z = pts(r0, t, 60)
            for p in "LH":
                q = z[p]; x, y = .5 + s[0] + q.real, .5 + s[1] + q.imag; a, fa = B.full(p, x, y, t); b, fb = r0.full(p, .5 + q.real, .5 + q.imag, t); a = a.copy(); a[1] -= U[0]; a[2] -= U[1]
                f, q0, qx, qy, qt, ql = T.mine(B, p, x, y, t) if cl == (0, 0) else (np.array(fa),)*6; al = max(mx(rh[p]*qt[1:]), mx(MU*ql[1:]))
                per = max(mx(np.array(B.full(p, x + i, y + j, t)[k][1:]) - np.array(B.full(p, x, y, t)[k][1:]))/mx(np.array(B.full(p, x, y, t)[k][1:])) for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1)) for k in (0, 1)) if p == "H" else 0.
                pr(f"U1-3 {nm} t={t} cells={cl} {p}：u'-U-w, f'-f, 運動の式/1次の項, /f, 1 箱ずらし", mx(a - b)/mx(b[1:]), mx(np.array(fa) - np.array(fb))/mx(np.array(fb)), mx(f - np.array(fa))/al, mx(f - np.array(fa))/mx(np.array(fa)), per, "点の x の最大", round(float(x.max()), 2))
            n = 1024; zc = B.curve(t); c0 = complex(*(CTR + s)); th = 2*np.pi*np.arange(n)/n; a1 = float((np.abs(zc - c0)*np.cos(3*(th - TH0))).mean()*2/(R*.02)); vt = d1(lambda h: B.curve(t + h), 1e-3); m = np.fft.fftfreq(n, 1/n); nn = -1j*np.fft.ifft(1j*m*np.fft.fft(zc)*(np.abs(m) < 100)); nn /= np.abs(nn)
            pr(f"U4 {nm} t={t} cells={cl}：(z_t - u').n / |w|（L, H）、U5 a - 台本", *[mx((np.conj(nn)*(vt - (lambda v: v[0] + 1j*v[1])(B.velocity(p, zc.real, zc.imag, t)))).real)/mx(r0.velocity(p, *(np.array([(zc - c0).real, (zc - c0).imag]) + .5), t)) for p in "LH"], abs(a1 - o.answer(t)))
    T.RHO = RH
def chi(eps, ts, home):
    import wb980 as WB, scipy.linalg as sl, scipy.sparse as sp; Q = WB.tasu(); kz = json.load(open(A[1] + "/tameshi_wb980.json")); kz["W"]["epsh"] = eps; f_ = f"{A[1]}/kz_{eps}.json"; json.dump(kz, open(f_, "w")); Q.KAZU = f_
    Q.prepare("B_h_24_1" if home else "W_h_24_1", aruku=False); D, RM, G, T3 = Q.D, Q.RM, Q.G, Q.T3; w = Q.MON.nami; assert RM.N == 24 and abs(D.WL - 1/1.001) < 1e-15 and w.eps == eps; add = lambda g, col, u, v, a, b: np.add.at(g, col, u*a[:, None] + v*b[:, None])
    def space(t):
        q = np.linspace(0, 2*np.pi, 200001); z = w.rho_(q, t)*np.exp(1j*q); s = np.r_[0, np.cumsum(np.abs(np.diff(z)))]; th = np.interp(np.arange(16)/16*s[-1], s, q); return RM.space(S1.interp(complex(*w.ctr) + w.rho_(th, t)*np.exp(1j*th)))
    if home:      # B：home で番号をずらした後の荷重が、ずらす前の荷重の並べ替えと同じか（歩は流さない）
        for t in ts:
            Q.CELLS[:] = 0; w.at(t); P = space(t); l0 = w.load(D, P, t); y = rng.standard_normal(P["S"].ndof); P2, y2, k = Q.home(P, y, np.zeros(2, int)); Q.CELLS[:] = k; l1 = w.load(D, P2, t); _, l0s = Q.shift(P, l0, k); g = w.curve(t); c = P2["c"].mean()
            pr(f"home t={t}：ずらした数、荷重の差、図心のずれ（c + Ut - cells/N と）", [int(q) for q in k], mx(l1 - l0s)/mx(l0), float(np.abs(w.w.ctr - (.5 + np.array([1.2, .6])*t - k/24)).max()), "節点の平均", complex(np.round(c, 3)), "厳密な曲線と節点の相手の差", float(np.abs(D.signed(g, P2["c"])[0]).max()))
        return
    w.mode = NO.Hyou(w); out = []
    for t in ts:
        t0 = time.time(); P = space(t); S, Z = P["S"], P["Z"]; nd = S.ndof; M = 0; z0 = lambda: np.zeros(nd); f1, f2, fk, gL, gH = z0(), z0(), z0(), z0(), z0(); cf = w.coef(t)
        for p in "LH":
            x, y, W = S.pts[p]; u, v, ux, uy, vx, vy, col = S.evalv(p, x, y, grads=True); mat = lambda q: sp.csr_matrix((q.ravel(), col.ravel(), np.arange(0, col.size + 1, col.shape[1])), shape=(len(x), nd)); B = {k: mat(q) for k, q in zip(("u", "v", "ux", "uy", "vx", "vy"), (u, v, ux, uy, vx, vy))}; q_, f = w.full(p, x, y, t); a = T.ut(w, p, x, y, t); _, a1, b1, Ux, Uy, Vx, Vy = q_
            M = M + RH[p]*sum(B[k].T @ sp.diags(W) @ B[k] for k in "uv"); f1 += B["u"].T @ (W*f[0]) + B["v"].T @ (W*f[1]); f2 += RH[p]*(B["u"].T @ (W*(a[0] + a1*Ux + b1*Uy)) + B["v"].T @ (W*(a[1] + a1*Vx + b1*Vy))) + MU*(2*(B["ux"].T @ (W*Ux)) + 2*(B["vy"].T @ (W*Vy)) + (B["uy"] + B["vx"]).T @ (W*(Uy + Vx)))
            zz = w.rel(x, y)
            if p == "L": gp = d1(lambda h: w.part("L", zz + h, t)[10], 2e-3), d1(lambda h: w.part("L", zz + 1j*h, t)[10], 2e-3)
            else: b = cf["H"][0][1]; n = np.arange(1, w.K + 1); m_ = np.zeros((w.K + 4, 1), complex); m_[2:w.K + 2, 0] = n*(n + 1)*b/R**3; b2 = w.L(zz, m_)[:, 0]; gp = 4*MU*b2.real, -4*MU*b2.imag
            (gL if p == "L" else gH)[:] -= B["u"].T @ (W*gp[0]) + B["v"].T @ (W*gp[1])
        th, r, r1, nds, ds, kp = T.geo(w, t, 12000); x, y = w.ctr[0] + r*np.cos(th), w.ctr[1] + r*np.sin(th); q = {p: w.full(p, x, y, t)[0][0] for p in "LH"}; PP = {p: w.part(p, w.rel(x, y), t)[10] for p in "LH"}; F = (GAM*kp - (q["L"] - q["H"]))*nds; K = GAM*(kp - (kp @ ds)/ds.sum())*nds; Kf = GAM*kp*nds
        for p, wt in (("L", D.WL), ("H", 1 - D.WL)):
            u, v, col, bad = G.ev(S, p, x, y)
            for g, tgt in ((F, f1), (Kf, f2), (K, fk), (PP["L"]*nds, gL), (-PP["H"]*nds, gH)): add(tgt, col, wt*u, wt*v, g.real, g.imag)
        C = sl.cho_factor(Z.T @ (M @ Z)); no = lambda v: float(np.sqrt((Z.T @ v) @ sl.cho_solve(C, Z.T @ v))); fn, kn = (w.load(D, P, t), w.load(D, P, t, "k")) if t == ts[0] else (f1, fk); A_ = (np.exp(-1j*np.pi/4 + w.s*t)).real
        o = dict(eps=eps, t=t, a=no(f1), i2=no(f1 + gL + gH), iH=no(f1 + gH), iL=no(f1 + gL), u=no(f2), k=no(fk), N=no(fn), Nk=no(kn), sa=no(f1 - fn)/no(fn), sak=no(fk - kn)/no(kn), ate=9.4417*eps*abs(A_), secs=time.time() - t0); out.append(o); print(json.dumps({k: float(f"{v:.5g}") for k, v in o.items()}), flush=True)
    m = lambda k: max(q[k] for q in out); print(f"chi eps={eps}：" + "  ".join(f"{n} {m(k)/m('k'):.4f}" for n, k in (("(ア)", "a"), ("(イ)両方", "i2"), ("(イ)外だけ", "iH"), ("(イ)中だけ", "iL"), ("(ウ)", "u"))), "（N の積みとの差は、始めの時刻だけで見た）")
def kazoe(lim, epss):
    """P 統括の決め（8144501385）の数え：格子 24・位置 1・0〜.375 を 16 点。A：走りの f と荷重の和、B：mu lap w を体積力に残す（両相。片方だけも）、C：圧力を使わない恒等式。
    chi() と同じ式で、同じ点の値を使い回す。lim（コア時間）を超えそうなら止まる"""
    import wb980 as WB, scipy.linalg as sl; Q = WB.tasu(); kz = json.load(open(A[1] + "/tameshi_wb980.json")); kz["W"]["epsh"] = .02; f_ = A[1] + "/kz_k.json"; json.dump(kz, open(f_, "w")); Q.KAZU = f_; Q.prepare("W_h_24_1", aruku=False); D, RM, G, T3 = Q.D, Q.RM, Q.G, Q.T3; w = Q.MON.nami; assert RM.N == 24
    cpu = lambda: time.process_time()/3600; part, mode, ce = w.part, w.mode, {}
    def memo(f, nm):
        def g(p, z, *t):
            k = (nm, p, *t, w.eps if t else 0, z.tobytes()); 
            if (nm, p, len(z)) not in ce or ce[nm, p, len(z)][0] != k: ce[nm, p, len(z)] = (k, f(p, z, *t))
            return ce[nm, p, len(z)][1]
        return g
    w.part, w.mode = memo(part, "part"), memo(mode, "mode")      # full と ut が同じ点で 2 度引くのを 1 度に
    for eps in epss:
        w.eps = eps; w._t = None; out = []; one = 0.
        for t in np.linspace(0., .375, 16):
            c0 = cpu()
            if c0 + 1.3*one > lim: print(f"止めた：eps={eps} t={t:.3f} の前、{c0:.4f} コア時間"); return
            q = np.linspace(0, 2*np.pi, 100001); z = w.rho_(q, t)*np.exp(1j*q); s = np.r_[0, np.cumsum(np.abs(np.diff(z)))]; th = np.interp(np.arange(16)/16*s[-1], s, q); P = RM.space(S1.interp(complex(*w.ctr) + w.rho_(th, t)*np.exp(1j*th))); S, Z = P["S"], P["Z"]; nd = S.ndof; f = {k: np.zeros(nd) for k in "ACKLH"}; cf = w.coef(t)
            for p in "LH":
                x, y, W = S.pts[p]; u, v, ux, uy, vx, vy, col = S.evalv(p, x, y, grads=True); W = W[:, None]; put = lambda k, a: f[k].__iadd__(np.bincount(col.ravel(), (a*W).ravel(), nd)); q_, fN = w.full(p, x, y, t); a = T.ut(w, p, x, y, t); _, U, V, Ux, Uy, Vx, Vy = q_[:, :, None]
                put("A", u*fN[0][:, None] + v*fN[1][:, None]); a = a[:, :, None]; put("C", RH[p]*(u*(a[0] + U*Ux + V*Uy) + v*(a[1] + U*Vx + V*Vy)) + MU*(2*ux*Ux + 2*vy*Vy + (uy + vx)*(Uy + Vx))); zz = w.rel(x, y)
                if p == "L": b = cf["L"][0][1]; m = np.arange(w.K + 1); dg = np.polynomial.polynomial.polyval(zz/R, (4*(m + 1)*b*m)[1:])/R**3      # P_L = mu Re sum 4(m+1) b_m (z/R)^m / R^2
                else: b = cf["H"][0][1]; n = np.arange(1, w.K + 1); m_ = np.zeros((w.K + 4, 1), complex); m_[2:w.K + 2, 0] = n*(n + 1)*b/R**3; dg = 4*w.L(zz, m_)[:, 0]
                put(p, -MU*(u*dg.real[:, None] - v*dg.imag[:, None]))
            th, r, r1, nds, ds, kp = T.geo(w, t, 12000); x, y = w.ctr[0] + r*np.cos(th), w.ctr[1] + r*np.sin(th); q = {p: w.full(p, x, y, t)[0][0] for p in "LH"}; PP = {p: w.part(p, w.rel(x, y), t)[10] for p in "LH"}; g = dict(A=(GAM*kp - (q["L"] - q["H"]))*nds, C=GAM*kp*nds, K=GAM*(kp - (kp @ ds)/ds.sum())*nds, L=PP["L"]*nds, H=-PP["H"]*nds)
            for p, wt in (("L", D.WL), ("H", 1 - D.WL)):
                u, v, col, bad = G.ev(S, p, x, y)
                for k, a in g.items(): f[k] += np.bincount(col.ravel(), (wt*(u*a.real[:, None] + v*a.imag[:, None])).ravel(), nd)
            Ch = sl.cho_factor(Z.T @ (np.where(np.arange(nd) >= S.off["H"], RH["H"], RH["L"])[:, None]*S.M) @ Z); no = lambda v: float(np.sqrt((Z.T @ v) @ sl.cho_solve(Ch, Z.T @ v))); o = dict(eps=eps, t=round(float(t), 3), A=no(f["A"]), B=no(f["A"] + f["L"] + f["H"]), B_soto=no(f["A"] + f["H"]), B_naka=no(f["A"] + f["L"]), C=no(f["C"]), k=no(f["K"])); one = cpu() - c0; o["byou"] = round(one*3600, 1); out.append(o); print(json.dumps(o), flush=True)
        m = {k: max(q[k] for q in out) for k in ("A", "B", "B_soto", "B_naka", "C", "k")}; print(f"chi eps={eps}：" + "  ".join(f"{k} {m[k]/m['k']:.8f}" for k in m if k != "k"), "最大の時刻", {k: max(out, key=lambda q: q[k])["t"] for k in m}, flush=True)
        if max(m[k]/m["k"] for k in "ABC") > .1: print("線の外：ここで止める"); return
if __name__ == "__main__":
    t0 = time.time(); k = A[3]
    if k == "shiki": shiki()
    if k == "nagare": nagare(); chi(.02, [.12], True)
    if k == "chi": chi(float(A[4]), [float(q) for q in A[5:]], False)
    if k == "kazoe": kazoe(float(A[4]), [float(q) for q in A[5:]])
    u = resource.getrusage(resource.RUSAGE_SELF); print(f"計算 {(u.ru_utime + u.ru_stime)/3600:.4f} コア時間、{u.ru_maxrss/2**20:.2f} GB、{time.time() - t0:.0f} 秒")
