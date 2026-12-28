"""票 #980 波：nami980.py（枝 n/980-dai の 8eb9c926）の返す値を、紙の式（980_nami_kotae.md 段 1）と独立な微分で照らす。歩は流さない。
使い方：980_nami_terashi.py <N 計算の台本を写した場所> shiki | chi 時刻…    （環境は crest/step/env.sh。命令は紙に）
微分は全部、返す値の 8 次の中心差分（空間 h = 1e-3、時刻 1e-3）。N の微分・圧力・荷重の式は、比べる相手としてだけ使う。"""
import sys, math, json, time, numpy as np
sys.path.insert(0, sys.argv[1])
import nami980, start145 as S1, mondai980 as MO
RHO, MU, GAM, R, EPS, CTR, TE = dict(L=1e-3, H=1.), .01, .1, .26, .025, np.array([.5, .5]), .375
C1 = {1: 4/5, 2: -1/5, 3: 4/105, 4: -1/280}; C2 = {0: -205/72, 1: 8/5, 2: -1/5, 3: 8/315, 4: -1/560}; HX = HT = 1e-3; TH0 = .1
make = lambda e: nami980.Nami(24, R, e, RHO["L"], RHO["H"], MU, GAM, 40., [.33, .49], 9, CTR)
d1 = lambda f, h: sum(c*(f(k*h) - f(-k*h)) for k, c in C1.items())/h
d2 = lambda f, h: (C2[0]*f(0.) + sum(C2[k]*(f(k*h) + f(-k*h)) for k in (1, 2, 3, 4)))/h**2
mx = lambda a: float(np.abs(a).max())
def pr(name, *v): print(f"{name:58s}", *[f"{q:.2e}" if isinstance(q, float) else q for q in v], flush=True)
def fd(g, x, y, t):
    """g(x, y, t) の値、x・y・t の 1 階、ラプラシアン"""
    return g(x, y, t), d1(lambda h: g(x + h, y, t), HX), d1(lambda h: g(x, y + h, t), HX), d1(lambda h: g(x, y, t + h), HT), d2(lambda h: g(x + h, y, t), HX) + d2(lambda h: g(x, y + h, t), HX)
def mine(w, p, x, y, t):
    """自分の体積力：rho (u_t + u.grad u) - mu lap u + grad p（全部が差分。p と u だけを受け取る）"""
    q, qx, qy, qt, ql = fd(lambda x, y, t: w.full(p, x, y, t)[0][:3], x, y, t); P, u, v = q
    f = [RHO[p]*(qt[i] + u*qx[i] + v*qy[i]) - MU*ql[i] + (qx, qy)[i - 1][0] for i in (1, 2)]; return np.array(f), q, qx, qy, qt, ql
def ut(w, p, x, y, t): z = w.rel(x, y); return (w.a(t)*w.s*w.mode(p, z)[1:3]).real + w.part(p, z, t)[8:10]      # 台本の u_t（1 次の形 + 直し）
def geo(w, t, n):
    """厳密な界面の、自分の点：th, rho, rho_th, n ds（中から外）, ds, kappa（円で +1/R）。微分はフーリエ"""
    th = 2*np.pi*np.arange(n)/n; m = np.fft.fftfreq(n, 1/n); r = np.sqrt(R*R + 2*R*w.zeta(th, t)); F = np.fft.fft(r)*(np.abs(m) <= 100); r1, r2 = np.fft.ifft(1j*m*F).real, np.fft.ifft(-m*m*F).real
    e = np.exp(1j*th); nds = (r - 1j*r1)*e*2*np.pi/n; return th, r, r1, nds, np.abs(nds), (r*r + 2*r1*r1 - r*r2)/(r*r + r1*r1)**1.5
def shiki():
    w = make(EPS); w2 = make(EPS/2); rng = np.random.default_rng(980); s = w.s; pr("s（固有の値）", complex(np.round(s, 8)), "行列の残り", float(w.m.residual), "最小の特異値 2 つ", *map(float, w.m.sing))
    # ---- 固有の形
    ph = rng.uniform(0, 2*np.pi, 300); sam = dict(L=np.sqrt(rng.uniform(0, 1, 300))*R*1.02*np.exp(1j*ph), H=rng.uniform(-.5, .5, 900) + 1j*rng.uniform(-.5, .5, 900)); sam["H"] = sam["H"][np.abs(sam["H"]) > .97*R]
    for p in "LH":
        g = lambda z: w.direct(p, z); z = sam[p]; q, qx, qy = g(z), d1(lambda h: g(z + h), HX), d1(lambda h: g(z + 1j*h), HX); l = d2(lambda h: g(z + h), HX) + d2(lambda h: g(z + 1j*h), HX); a = RHO[p]*s
        res = [a*q[1] - MU*l[1] - a*qx[0], a*q[2] - MU*l[2] - a*qy[0]]; pr(f"K1 {p} 線形の式の残り / 項の最大", mx(res)/max(mx(a*q[1:3]), mx(MU*l[1:3]), mx(a*qx[0])), "発散 / 勾配", mx(qx[1] + qy[2])/mx(qx[1]), "返す勾配と差分", mx(np.array([qx[1], qy[1], qx[2], qy[2]]) - q[3:])/mx(q[3:]))
        z = rng.uniform(R - .9*w.band, R + .9*w.band, 400)*np.exp(1j*rng.uniform(0, 2*np.pi, 400)); pr(f"   {p} 帯の補間（fast）と直の和（direct）", mx(w.fast(p, z) - w.direct(p, z))/mx(w.direct(p, z)))
    n = 256; th = 2*np.pi*np.arange(n)/n; e = np.exp(1j*th); m = np.fft.fftfreq(n, 1/n); z = R*e; q = {p: w.direct(p, z) for p in "LH"}; ur = {p: q[p][1]*e.real + q[p][2]*e.imag for p in "LH"}; ze = ur["L"]/s; sc = mx(q["H"][3:])
    G = {p: np.array([[q[p][3], q[p][4]], [q[p][5], q[p][6]]]) for p in "LH"}; nn = np.array([e.real, e.imag]); tt = np.array([-e.imag, e.real]); con = lambda a, G, b: np.einsum("in,ijn,jn->n", a, G, b); st = {p: MU*(con(tt, G[p], nn) + con(nn, G[p], tt)) for p in "LH"}; nr = {p: RHO[p]*s*q[p][0] + 2*MU*con(nn, G[p], nn) for p in "LH"}; z2 = ze + np.fft.ifft(-m*m*np.fft.fft(ze))
    pr("K2 r=R [u] / u", mx(q["L"][1:3] - q["H"][1:3])/mx(q["H"][1:3])); pr("K2 接線の応力の跳び / mu grad", mx(st["L"] - st["H"])/(MU*sc)); pr("K2 p_L - p_H + gamma(z + z'')/R^2（u_rr は連続）", mx(-nr["L"] + nr["H"] + GAM*z2/R**2)/mx(GAM*z2/R**2)); pr("   速度の勾配の跳び（全成分）", mx(q["L"][3:] - q["H"][3:])/sc)
    F = np.fft.fft(ze)/n; c = lambda k: F[k % n]; pr("K4 z の成分 3：係数（1 に正規化）と位相の誤り", float(abs(2*c(3)*np.exp(3j*TH0) - 1))); pr("   台本の zeta と u_r/s", mx((w.a(.1)*ze).real - w.zeta(th, .1))/mx(w.a(.1)*ze))
    for k, sg in ((1, 1), (5, 1), (7, -1), (9, 1), (11, -1)): a = 2*c(k)*np.exp(-1j*sg*3*TH0); b = 2*c(-k)*np.exp(1j*sg*3*TH0); pr(f"   成分 {k}：c_{k}（実・虚）、向きの決めの誤り", complex(np.round(a, 7)), float(abs(a - b)))
    pr("   偶数と 0 の成分の最大", mx(F[np.abs(m) % 2 == 0]))
    y = rng.uniform(-.5, .5, 200); pr("K3 縁の値の差（phi, u, v, 勾配）/ 最大", *[mx(w.direct("H", a) - w.direct("H", b))/mx(w.direct("H", a)) for a, b in ((-.5 + 1j*y, .5 + 1j*y), (y - .5j, y + .5j))])
    gx, gw = np.polynomial.legendre.leggauss(24); T8 = [(k*np.pi/4, (k + 1)*np.pi/4) for k in range(8)]; tq = np.concatenate([(a + b)/2 + (b - a)/2*gx for a, b in T8]); wq = np.tile(gw*np.pi/8, 8); edge = .5/np.maximum(np.abs(np.cos(tq)), np.abs(np.sin(tq)))
    def rad(lo, hi): r = (lo + hi)[:, None]/2 + (hi - lo)[:, None]/2*gx; return (r*np.exp(1j*tq)[:, None]).ravel(), (wq[:, None]*(hi - lo)[:, None]/2*gw*r).ravel()
    I = {}; Z, W = rad(0*tq, 0*tq + R); I["L"] = w.direct("L", Z)[1:3] @ W; Z, W = rad(0*tq + R, edge); I["H"] = w.direct("H", Z)[1:3] @ W; pr("K3 運動量（複素の振幅 1）", mx(RHO["L"]*I["L"] + RHO["H"]*I["H"]), "平均の速度", mx(I["L"] + I["H"]), "（(b) 圧力が周期の形なら、運動量が 0）")
    # ---- 直した場
    big = {}
    for t in (0.02, .05, .11, .2, .37):
        th = rng.uniform(0, 2*np.pi, 400); rr = w.rho_(th, t); B = dict(L=np.sqrt(rng.uniform(0, 1, 400))*rr*np.exp(1j*th)); X = rng.uniform(-.5, .5, 1200) + 1j*rng.uniform(-.5, .5, 1200); k = np.abs(X) > w.rho_(np.angle(X), t); B["H"] = X[k]
        kai = rr*np.exp(1j*th); tsu = rng.uniform(.325, .495, 400)*np.exp(1j*th); fuchi = np.r_[.5 + 1j*rng.uniform(-.5, .5, 60), rng.uniform(-.5, .5, 60) + .5j, [.5 + .5j]]; tab = [("相の中", "L", B["L"]), ("相の中", "H", B["H"]), ("界面", "L", kai), ("界面", "H", kai), ("つなぎの帯", "H", tsu), ("縁と角", "H", fuchi), ("中心", "L", np.array([0j, 1e-4, 1e-3j]))]
        fm = {p: max(mx(w.full(p, *(CTR[:, None] + np.array([q.real, q.imag])), t)[1]) for _, pp, q in tab if pp == p) for p in "LH"}; big[t] = fm
        for nm, p, q in tab:
            x, y = q.real + CTR[0], q.imag + CTR[1]; f, q0, qx, qy, qt, ql = mine(w, p, x, y, t); Q, fn = w.full(p, x, y, t); a = ut(w, p, x, y, t); al = max(mx(RHO[p]*qt[1:]), mx(MU*ql[1:]), mx(qx[0]))
            pr(f"K9 t={t} {p} {nm}", "f の差/f", mx(f - np.array(fn))/fm[p], "f の差/1次の項", mx(f - np.array(fn))/al, "| K5 発散", mx(qx[1] + qy[2])/mx(Q[3:]), "| 勾配", mx(np.array([qx[1], qy[1], qx[2], qy[2]]) - Q[3:])/mx(Q[3:]), "| K8 u_t", mx(a - qt[1:])/mx(qt[1:]))
        # 界面
        n = 1024; th, r, r1, nds, ds, kp = geo(w, t, n); x, y = CTR[0] + r*np.cos(th), CTR[1] + r*np.sin(th); Q = {p: w.full(p, x, y, t)[0] for p in "LH"}; U = {p: ut(w, p, x, y, t) for p in "LH"}; rt = d1(lambda h: np.sqrt(R*R + 2*R*w.zeta(th, t + h)), HT)
        for p in "LH": u, v = Q[p][1:3]; pr(f"K6 t={t} {p} 流れに乗る：rho rho_t - (rho u_r - rho_th u_th)", mx(r*rt - r*(u*np.cos(th) + v*np.sin(th)) + r1*(v*np.cos(th) - u*np.sin(th)))/mx(r*rt))
        pr(f"K7 t={t} [u]/u, [grad u]/grad u, [u_t]/u_t", mx(Q["L"][1:3] - Q["H"][1:3])/mx(Q["H"][1:3]), mx(Q["L"][3:] - Q["H"][3:])/mx(Q["H"][3:]), mx(U["L"] - U["H"])/mx(U["H"]), "係数の最小二乗の残り", w.nokori, w.nokori_t)
        uw = {p: w.part(p, w.rel(x, y), t) for p in "LH"}; pr("   直しを落とした時の [u]/u, [grad u]/grad u（大きさの目安）", *[mx((Q["L"][i] - uw["L"][j]) - (Q["H"][i] - uw["H"][j]))/mx(Q["H"][i]) for i, j in ((slice(1, 3), slice(0, 2)), (slice(3, 7), slice(2, 6)))])
        Fm = (GAM*kp - (Q["L"][0] - Q["H"][0]))*nds; J = w.jump(x, y, nds.real, nds.imag, kp, t); pr(f"K10 t={t} 荷重の差 / 荷重、荷重の最大（ds あたり）", mx(Fm - J[0] - 1j*J[1])/mx(Fm), mx(Fm/ds), "接線の分", mx((np.conj(nds/ds)*(J[0] + 1j*J[1])).imag)/mx(Fm))
        A = (np.exp(-1j*np.pi/4 + s*t)).real; a = float((r*np.cos(3*(th - TH0))).mean()*2/(R*EPS)); pr(f"K15 t={t} a - 台本の答え, (a - A)/((3/8) eps^2 A^3), 面積/(pi R^2) - 1", abs(a - w.answer(t)), (a - A)/(.375*EPS**2*A**3), float((r*r).mean()/R**2 - 1))
        # 圧力の無い形（厳密な形の上、滑らかな発散 0 の v）
        rq = np.sqrt(R*R + 2*R*w.zeta(tq, t)); dom = dict(L=[rad(0*tq, rq)], H=[rad(rq, 0*tq + .33), *[rad(0*tq + a, 0*tq + b) for a, b in ((.33, .41), (.41, .49))], rad(0*tq + .49, edge)]); k2 = 2*np.pi; tv = {"(1,0)": lambda x, y: (1 + 0*x, 0*x), "(0,1)": lambda x, y: (0*x, 1 + 0*x), "うず1": lambda x, y: MO.cell(x, y, 1, .3, .7), "うず2": lambda x, y: MO.cell(x, y, 2, .2, -.4)}; l1 = {k: 0. for k in tv}; l2 = dict(l1); ref = dict(l1)
        for p in "LH":
            for Z, W in dom[p]:
                x_, y_ = Z.real + CTR[0], Z.imag + CTR[1]; f, q0, qx, qy, qt, ql = mine(w, p, x_, y_, t); fn = w.full(p, x_, y_, t)[1]; b = f - np.array([qx[0], qy[0]])
                for k, g in tv.items(): V = g(x_, y_); l1[k] += W @ (fn[0]*V[0] + fn[1]*V[1]); l2[k] += W @ (b[0]*V[0] + b[1]*V[1]); ref[k] += W @ (np.abs(fn[0]*V[0]) + np.abs(fn[1]*V[1]))
        for k, g in tv.items(): V = g(x, y); l1[k] += float(J[0] @ V[0] + J[1] @ V[1]); l2[k] += float(GAM*(kp*nds.real @ V[0] + kp*nds.imag @ V[1]))
        pr(f"K11 t={t} 圧力の無い形との差 / 体積力の絶対値の和", *[abs(l1[k] - l2[k])/ref[k] for k in tv], "値", *[float(l1[k]) for k in tv])
    pr("体積力の最大 L・H（時刻ごと）", str({t: {p: float(f"{v:.3g}") for p, v in q.items()} for t, q in big.items()}))
    for t in (.05, .2):
        th = np.linspace(0, 6.2, 97); o = []
        for q in (w, w2):
            g = {p: (z.real + .5, z.imag + .5) for p, z in dict(L=.2*np.exp(1j*th), H=.3*np.exp(1j*th)).items()}; n_, r, r1, nds, ds, kp = geo(q, t, 512); x, y = .5 + r*np.cos(n_), .5 + r*np.sin(n_); J = q.jump(x, y, nds.real, nds.imag, kp, t); o.append([mx(q.zeta(th, t))] + [mx(q.part(p, q.rel(*g[p]), t)[:2]) for p in "LH"] + [mx(q.full(p, *g[p], t)[1]) for p in "LH"] + [mx(np.array(J)/ds)])
        pr(f"K12 t={t} eps を半分：比 zeta, w_L, w_H, f_L, f_H, 荷重", *[float(b/a) for a, b in zip(*o)])
    for k in (4, 8): q0, q1 = make(EPS/k), make(EPS/k/2); th = np.linspace(0, 6.2, 97); pr(f"K12 t=0.05 eps/{k} とその半分：比 w_L, f_L, f_H", *[mx(g(q1))/mx(g(q0)) for g in (lambda q: q.part("L", .2*np.exp(1j*th), .05)[:2], lambda q: np.array(q.full("L", .5 + .2*np.cos(th), .5 + .2*np.sin(th), .05)[1]), lambda q: np.array(q.full("H", .5 + .3*np.cos(th), .5 + .3*np.sin(th), .05)[1]))])
    t = .05; r = np.array([.33, .49]); th = np.linspace(0, 6, 41)
    for r0 in r: g = lambda q: np.concatenate([w.part("H", q*np.exp(1j*th), t), w.full("H", *[(q*np.exp(1j*th)).real + .5, (q*np.exp(1j*th)).imag + .5], t)[1]]); pr(f"K13 r={r0} の両側 1e-6 の差（全部の欄）/ 最大", mx(g(r0 + 1e-6) - g(r0 - 1e-6))/mx(g(r0)))
    pr("K13 r > .49 の直し", mx(w.part("H", np.array([.491, .5 + .3j, .5j]), t)), "中心の直し", *map(float, w.part("L", np.array([0j]), t)[:6, 0]))
    z = sam["L"]; g = lambda z: w.part("L", z, t); l = d2(lambda h: g(z + h), HX) + d2(lambda h: g(z + 1j*h), HX); gp = np.array([d1(lambda h: g(z + h), HX)[10], d1(lambda h: g(z + 1j*h), HX)[10]]); pr("K14 mu lap w_L - grad(圧力へ入れた分)", mx(MU*l[:2] - gp)/mx(MU*l[:2]))
    # 節点の置き直し
    zf = lambda t0: (lambda q: complex(*CTR) + w.rho_(q, t0)*np.exp(1j*q))
    for t0 in (0., .05): z = MO.koutouka(zf(t0), 16) - complex(*CTR); th = np.unwrap(np.angle(z)); on = mx(np.abs(z)**2 - R*R - 2*R*w.zeta(th, t0))/R**2; q = [np.linspace(a, b, 4001) for a, b in zip(th, np.r_[th[1:], th[0] + 2*np.pi])]; L = np.array([np.abs(np.diff(zf(t0)(v))).sum() for v in q]); pr(f"K17 t={t0} 節点が曲線の上, 弧長のむら, 節点 0 の角", on, float(L.max()/L.min() - 1), float(th[0]))
    for p in "LH": y = rng.uniform(-.2, .2, (2, 50)) if p == "L" else rng.uniform(.3, .45, (2, 50)); pr(f"始めの速度 {p}：velocity と full の u", mx(np.array(w.velocity(p, *(y + .5), 0.)) - w.full(p, *(y + .5), 0.)[0][1:3]))
def chi(ts):
    import fastA, r3t as T, scipy.linalg as sl, scipy.sparse as sp; D, RM, G, T3 = T.D, T.RM, T.G, T.D.T3; D.rL, D.rH, D.muL, D.muH, D.SGM = RHO["L"], RHO["H"], MU, MU, GAM; w = make(EPS); assert abs(D.WL - 1e-3/1.001) < 1e-15 and RM.N == 24 and RM.NC == 16; out = []
    for t in ts:
        t0 = time.time(); q = np.linspace(0, 2*np.pi, 200001); z = w.rho_(q, t)*np.exp(1j*q); s = np.r_[0, np.cumsum(np.abs(np.diff(z)))]; th = np.interp(np.arange(16)/16*s[-1], s, q); c = S1.interp(complex(*CTR) + w.rho_(th, t)*np.exp(1j*th)); P = RM.space(c); S, Z = P["S"], P["Z"]; nd = S.ndof; M = 0; f1, f2, fk = np.zeros(nd), np.zeros(nd), np.zeros(nd)
        for p in "LH":      # 1：f を台本の値、2：圧力の無い形（u, grad u, u_t だけ）
            x, y, W = S.pts[p]; u, v, ux, uy, vx, vy, col = S.evalv(p, x, y, grads=True); mat = lambda q: sp.csr_matrix((q.ravel(), col.ravel(), np.arange(0, col.size + 1, col.shape[1])), shape=(len(x), nd)); B = {k: mat(q) for k, q in zip(("u", "v", "ux", "uy", "vx", "vy"), (u, v, ux, uy, vx, vy))}; Q, f = w.full(p, x, y, t); a = ut(w, p, x, y, t); _, U, V, Ux, Uy, Vx, Vy = Q
            M = M + RHO[p]*sum(B[k].T @ sp.diags(W) @ B[k] for k in "uv"); f1 += B["u"].T @ (W*f[0]) + B["v"].T @ (W*f[1]); f2 += RHO[p]*(B["u"].T @ (W*(a[0] + U*Ux + V*Uy)) + B["v"].T @ (W*(a[1] + U*Vx + V*Vy))) + MU*(2*(B["ux"].T @ (W*Ux)) + 2*(B["vy"].T @ (W*Vy)) + (B["uy"] + B["vx"]).T @ (W*(Uy + Vx)))
        _, r, r1, nds, ds, kp = geo(w, t, 24000); x, y = CTR[0] + r*np.cos(_), CTR[1] + r*np.sin(_); q = {p: w.full(p, x, y, t)[0][0] for p in "LH"}; F = (GAM*kp - (q["L"] - q["H"]))*nds; K = GAM*(kp - (kp @ ds)/ds.sum())*nds; Kf = GAM*kp*nds
        for p, wt in (("L", D.WL), ("H", 1 - D.WL)):
            u, v, col, bad = G.ev(S, p, x, y)
            for g, tgt in ((F, f1), (Kf, f2), (K, fk)): np.add.at(tgt, col, wt*(u*g.real[:, None] + v*g.imag[:, None]))
        # 圧力の取り方を替えた積み：3 は mu lap w_L を圧力へ入れない、4 は rho |u|^2/2 も圧力へ入れる。5：5 節の恒等式が、離散の空間の速度の跳びで外れる分 ∮(t_L.v_L - t_H.v_H - (t_L - t_H).平均)（離散の曲線の上）。6：∮v.n
        f3, f4, f5, f6 = f1.copy(), f1.copy(), np.zeros(nd), np.zeros(nd); X, Y = S.Xc.T; nw = S.Nv*S.wsig[:, None]*math.copysign(1, float((S.wsig[:, None]*S.Nv*(S.Xc - CTR)).sum())); add = lambda g, col, u, v, a, b: np.add.at(g, col, u*a[:, None] + v*b[:, None])
        for p, sg in (("L", 1), ("H", -1)):
            x2, y2, W = S.pts[p]; u, v, col = S.evalv(p, x2, y2); _, U, V, Ux, Uy, Vx, Vy = w.full(p, x2, y2, t)[0]; add(f4, col, u, v, -RHO[p]*W*(U*Ux + V*Vx), -RHO[p]*W*(U*Uy + V*Vy)); q2 = w.full(p, x, y, t)[0]; Pk = RHO[p]*(q2[1]**2 + q2[2]**2)/2
            if p == "L": zz = w.rel(x2, y2); gp = [d1(lambda h: w.part("L", zz + h, t)[10], HX), d1(lambda h: w.part("L", zz + 1j*h, t)[10], HX)]; add(f3, col, u, v, -W*gp[0], -W*gp[1]); PL = w.part("L", w.rel(x, y), t)[10]
            for r_, wt in (("L", D.WL), ("H", 1 - D.WL)):
                u, v, col, _b = G.ev(S, r_, x, y); add(f4, col, u, v, wt*sg*Pk*nds.real, wt*sg*Pk*nds.imag); u2, v2, c2 = S.cvel[r_]; g = w.full(p, X, Y, t)[0]; T_ = [-g[0]*nw[:, 0] + MU*(2*g[3]*nw[:, 0] + (g[4] + g[5])*nw[:, 1]), -g[0]*nw[:, 1] + MU*((g[4] + g[5])*nw[:, 0] + 2*g[6]*nw[:, 1])]; k = sg*((r_ == p) - wt); add(f5, c2, u2, v2, k*T_[0], k*T_[1])
                if p == "L": add(f3, col, u, v, wt*PL*nds.real, wt*PL*nds.imag); add(f6, col, u, v, wt*nds.real, wt*nds.imag)
        fn, kn = w.load(D, P, t), w.load(D, P, t, "k"); C = sl.cho_factor(Z.T @ (M @ Z)); no = lambda v: float(np.sqrt((Z.T @ v) @ sl.cho_solve(C, Z.T @ v))); A = (np.exp(-1j*np.pi/4 + w.s*t)).real
        o = dict(t=t, bunshi=no(f1), bunshi_p_nashi=no(f2), bunbo=no(fk), N_bunshi=no(fn), N_bunbo=no(kn), sa_f1_N=no(f1 - fn)/no(fn), sa_f2_N=no(f2 - fn)/no(fn), sa_k=no(fk - kn)/no(kn), fugou=float((Z.T @ f2) @ sl.cho_solve(C, Z.T @ fn))/no(f2)/no(fn), bunshi_mu=no(f3), bunshi_ke=no(f4), hazure=no(f2 - f1), hazure_nokori=no(f2 - f1 - f5)/no(f2 - f1), kappa_heikin=GAM/R*no(f6)/no(fk), bunbo_ate=9.4417*EPS*abs(A), A=A, bad=int(bad.sum()), M_sa=float(abs(M - (np.where(np.arange(nd) >= S.off["H"], RHO["H"], RHO["L"])[:, None]*S.M)).max()), secs=time.time() - t0); out.append(o); print(json.dumps({k: float(f"{v:.5g}") for k, v in o.items()}), flush=True)
    m = lambda k: max(q[k] for q in out); print("chi（この時刻の組）：台本の積み", round(m("N_bunshi")/m("N_bunbo"), 5), "自分の積み（圧力の在る形）", round(m("bunshi")/m("bunbo"), 5), "圧力の無い形", round(m("bunshi_p_nashi")/m("bunbo"), 5), "mu lap w_L を f に残す", round(m("bunshi_mu")/m("bunbo"), 5), "rho|u|^2/2 も圧力へ", round(m("bunshi_ke")/m("bunbo"), 5))
if __name__ == "__main__": shiki() if sys.argv[2] == "shiki" else chi([float(q) for q in sys.argv[3:]])
