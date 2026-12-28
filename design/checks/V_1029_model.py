"""V-1029 の小さい独立の模型（CREST の台本は読み込まない。CREST の走りではない）。
曲線は厳密な円（CREST はスプライン）。配置は、切れたセルの集まりが替わる瞬間に止める。点の運び・K*・表面張力・Theta は無い。
空間：相ごとに curl(phi x phi)、外の節点の結び（190 の 4 節の規則を書き直した物）、跳びの積率 2Nc-1 行。前の表 Z_-、後の表 Z_+ を同じ円の上で作る。
量：kappa = r_+(P_+ y) - P_+ r_-(y)、r_+-(y) は rho の内積の下の弱い加速度。線形の分 K = -(A_+ G - G A_-)、G = P_+|Z_-。
使い方：V_1029_model.py scan N rho_L mu_L 件数 [向き 1|-1] ／ V_1029_model.py time N rho_L mu_L 件数 [向き]（向き -1 は、同じ替わりを逆に通る） ／ V_1029_model.py h3 N rho_L mu_L 件数"""
import sys, json, numpy as np
MODE = sys.argv[1]; N = int(sys.argv[2]); RL = float(sys.argv[3]); ML = float(sys.argv[4]); NEV = int(sys.argv[5]) if len(sys.argv) > 5 else 1; SGN = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
H = 1.0/N; R = 0.26; NC = 2*N//3; RHO = (RL, 1.0); MU = (ML, 0.01); K2 = 2*np.pi
_BC = (1, -6, 15, -20, 15, -6, 1); _FC = (120., 24., 6., 2., 1.)
def _D(e, t): return sum(c*np.where(t > j - 3, t - (j - 3), 0.)**(5 - e) for j, c in enumerate(_BC))/_FC[e]          # 5 次の B スプラインの e 階
def phi(t, e=0):
    t = np.asarray(t, float); m = np.abs(t) < 3; o = np.zeros_like(t); o[m] = _D(e, t[m]) + _D(e + 2, t[m])/60; return o
def gauss(n): g, w = np.polynomial.legendre.leggauss(n); return (g + 1)/2, w/2
def cutset(c):
    i = np.arange(N); lo, hi = i*H, (i + 1)*H
    nx = np.maximum(np.maximum(lo - c[0], c[0] - hi), 0); fx = np.maximum(np.abs(lo - c[0]), np.abs(hi - c[0]))
    ny = np.maximum(np.maximum(lo - c[1], c[1] - hi), 0); fy = np.maximum(np.abs(lo - c[1]), np.abs(hi - c[1]))
    n2 = nx[:, None]**2 + ny[None]**2; f2 = fx[:, None]**2 + fy[None]**2; cut = (n2 < R*R) & (f2 > R*R); return cut, f2 <= R*R
def points(c, cut, ins):
    P = [[], []]; g8, w8 = gauss(8); g, w = gauss(16)
    for i in range(N):
        for k in range(N):
            x0, y0 = i*H, k*H
            if not cut[i, k]:
                X, Y = np.meshgrid(x0 + H*g8, y0 + H*g8, indexing="ij"); P[0 if ins[i, k] else 1].append((X.ravel(), Y.ravel(), (H*H*w8[:, None]*w8[None]).ravel())); continue
            th = np.linspace(0, 2*np.pi, 20001); X, Y = c[0] + R*np.cos(th), c[1] + R*np.sin(th); m = (X >= x0) & (X <= x0 + H) & (Y >= y0) & (Y <= y0 + H)
            hz = m.any() and np.abs(np.sin(th[m])).max() < np.abs(np.cos(th[m])).max() if m.any() else False      # 急な所は横の線
            (co, ci, o0, i0) = (c[1], c[0], y0, x0) if hz else (c[0], c[1], x0, y0)
            br = [o0, o0 + H, co - R, co + R]
            for e in (i0, i0 + H):
                d = R*R - (e - ci)**2
                if d > 0: br += [co - np.sqrt(d), co + np.sqrt(d)]
            br = np.unique([b for b in br if o0 <= b <= o0 + H])
            for a, b in zip(br[:-1], br[1:]):
                for q, ww in zip(g, w):
                    o = a + (b - a)*q; d = R*R - (o - co)**2; cr = [] if d <= 0 else [s for s in (ci - np.sqrt(d), ci + np.sqrt(d)) if i0 < s < i0 + H]; ib = [i0] + cr + [i0 + H]
                    for p, r in zip(ib[:-1], ib[1:]):
                        mid = (p + r)/2; ph = 0 if (o - co)**2 + (mid - ci)**2 < R*R else 1; inn = p + (r - p)*g; wt = ww*(b - a)*(r - p)*w; oo = np.full(16, o)
                        P[ph].append((inn, oo, wt) if hz else (oo, inn, wt))
    return [tuple(np.concatenate([q[j] for q in P[p]]) for j in range(3)) for p in (0, 1)]
ND = 2*N*N + 2
def basis(ph, x, y):
    i = np.floor(x*N).astype(int); k = np.floor(y*N).astype(int); a = np.arange(-2, 4)
    X = [np.stack([phi(x*N - i - s, e) for s in a], 1)*N**e for e in range(3)]; Y = [np.stack([phi(y*N - k - s, e) for s in a], 1)*N**e for e in range(3)]
    T = lambda p, q: (p[:, :, None]*q[:, None]).reshape(len(x), 36); cols = (ph*N*N + ((i[:, None] + a) % N)[:, :, None]*N + ((k[:, None] + a) % N)[:, None]).reshape(len(x), 36)
    return cols, T(X[0], Y[1]), -T(X[1], Y[0]), T(X[1], Y[1]), T(X[0], Y[2]), -T(X[2], Y[0])          # u, v, ux, uy, vx（vy = -ux）
def acc(M, cols, A, B, w):
    for s in range(0, len(w), 3000): q = slice(s, s + 3000); np.add.at(M, (cols[q][:, :, None], cols[q][:, None]), np.einsum("pi,pj,p->pij", A[q], B[q], w[q], optimize=True))
def ufield(x, y):
    s, c = np.sin, np.cos; X, Y = K2*x, K2*y; u, v = s(X)*c(Y), -c(X)*s(Y); return u, v, K2*c(X)*c(Y), -K2*s(X)*s(Y), K2*s(X)*s(Y)
def matrices(P):
    M = np.zeros((ND, ND)); A = np.zeros((ND, ND)); L = {k: np.zeros(ND) for k in ("u", "w", "au", "q")}; uu = 0.0
    for ph in (0, 1):
        x, y, w = P[ph]; cols, u, v, ux, uy, vx = basis(ph, x, y); r, m = RHO[ph], MU[ph]; acc(M, cols, u, u, r*w); acc(M, cols, v, v, r*w); acc(A, cols, ux, ux, 4*m*w); acc(A, cols, uy + vx, uy + vx, m*w)
        U, V, Ux, Uy, Vx = ufield(x, y); uu += r*float(w @ (U*U + V*V)); W1, W2 = np.sin(K2*2*y + .3), np.cos(K2*x - .2)*1.0; qx, qy = K2*np.cos(K2*(x + y) + .4), K2*np.cos(K2*(x + y) + .4)
        for nm, f1, f2, z in (("u", U, V, r*w), ("w", W1, W2, r*w), ("q", qx, qy, w)): np.add.at(L[nm], cols, (u*f1[:, None] + v*f2[:, None])*z[:, None])
        np.add.at(L["au"], cols, (4*ux*Ux[:, None] + (uy + vx)*(Uy + Vx)[:, None])*(m*w)[:, None])
        if ph == 1:
            for t, b, g1, l1 in ((0, u, U, W1), (1, v, V, W2)):
                j = ND - 2 + t; z = np.zeros(ND); np.add.at(z, cols, b*(r*w)[:, None]); M[j] += z; M[:, j] += z; M[j, j] += r*w.sum(); L["u"][j] += r*w @ g1; L["w"][j] += r*w @ l1; L["q"][j] += w @ (qx if t == 0 else qy)
    return M, A, L, uu
def rows(c):
    b = [np.arange(2*NC)*np.pi/NC]
    for e in np.arange(N + 1)*H:
        d = (e - c[0])/R
        if abs(d) < 1: b.append(np.array([np.arccos(d), -np.arccos(d)]) % (2*np.pi))
        d = (e - c[1])/R
        if abs(d) < 1: b.append(np.array([np.arcsin(d), np.pi - np.arcsin(d)]) % (2*np.pi))
    b = np.unique(np.r_[np.concatenate(b), 2*np.pi]); g, w = gauss(20); th = (b[:-1, None] + (b[1:] - b[:-1])[:, None]*g).ravel(); wt = ((b[1:] - b[:-1])[:, None]*w).ravel(); s = th*NC/(2*np.pi)
    x, y = c[0] + R*np.cos(th), c[1] + R*np.sin(th); n = np.c_[np.cos(th), np.sin(th)]; C = np.zeros((2*NC, ND)); per = lambda z: (z + NC/2) % NC - NC/2
    for ph, sg in ((0, 1.0), (1, -1.0)):
        cols, u, v, *_ = basis(ph, x, y)
        for t, (d1, d2, dl) in enumerate(((n[:, 0], n[:, 1], .5), (-n[:, 1], n[:, 0], 0.))):
            f = u*d1[:, None] + v*d2[:, None]
            for m in range(NC):
                p = phi(per(s - m - dl))*wt; np.add.at(C[t*NC + m], cols, sg*f*p[:, None])
                if ph == 1: C[t*NC + m, ND - 2] -= p @ d1; C[t*NC + m, ND - 1] -= p @ d2
    return np.delete(C, NC - 1, 0)
LAM = (1, 63, 321, 1023)
def lag(t): return np.array([np.prod([(t - m)/(k - m) for m in range(6) if m != k]) for k in range(6)]).round()
def ties(cut, ins):
    """結びの行列 E（列＝内の節点と H の定数）と、外の節点 → 塊の表。"""
    cols = []; tab = {}; ent = []
    for ph in (0, 1):
        full = (~cut) & (ins if ph == 0 else ~ins); cells = full | cut; nd = np.zeros((N, N), bool); inner = np.zeros((N, N), bool)
        for a in range(-2, 4):
            for b in range(-2, 4): nd |= np.roll(cells, (a, b), (0, 1)); inner |= np.roll(full, (a, b), (0, 1))
        inner &= nd; idx = {}
        for j in zip(*np.nonzero(inner)): idx[j] = len(cols); cols.append(ph*N*N + j[0]*N + j[1]); ent.append((cols[-1], idx[j], 1.0))
        dist = lambda j, l: 0 if l <= j <= l + 5 else (l - j if j < l else j - l - 5)
        for j in zip(*np.nonzero(nd & ~inner)):
            best = None
            for lx in range(j[0] - 8, j[0] + 4):
                for ly in range(j[1] - 8, j[1] + 4):
                    dx, dy = dist(j[0], lx), dist(j[1], ly); key = (LAM[dx]*LAM[dy], dx + dy, lx, ly)
                    if (best is None or key < best) and all(inner[(lx + a) % N, (ly + b) % N] for a in range(6) for b in range(6)): best = key
            if best is None: raise RuntimeError("塊が無い")
            _, _, lx, ly = best; tab[(ph, int(j[0]), int(j[1]))] = (int(lx - j[0]), int(ly - j[1])); ex, ey = lag(j[0] - lx), lag(j[1] - ly)
            for a in range(6):
                for b in range(6): ent.append((ph*N*N + j[0]*N + j[1], idx[((lx + a) % N, (ly + b) % N)], ex[a]*ey[b]))
    n = len(cols); E = np.zeros((ND, n + 2)); E[ND - 2, n] = E[ND - 1, n + 1] = 1.0
    for r, c, v in ent: E[r, c] += v
    return E, tab, cols
def space(E, cols, C, M):
    d = np.diag(E.T @ M @ E).copy(); n1 = sum(q < N*N for q in cols); keep = np.ones(E.shape[1], bool); keep[int(np.argmax(d[:n1]))] = False; keep[n1 + int(np.argmax(d[n1:-2]))] = False
    Er = E[:, keep]/np.sqrt(d[keep]); A = C @ Er; A = A/np.linalg.norm(A, axis=1, keepdims=True); sv = np.linalg.svd(A, compute_uv=False); q, _ = np.linalg.qr(A.T, mode="complete"); Z = Er @ q[:, A.shape[0]:]
    Lc = np.linalg.cholesky(Z.T @ M @ Z); return np.linalg.solve(Lc, Z.T).T, float(sv[-1]/sv[0])
def event(c, dr, eps=1e-10):
    (c0, i0), (c1, i1) = cutset(c - eps*dr), cutset(c + eps*dr); P = points(c, c0, i0); M, A, L, uu = matrices(P); C = rows(c); o = {}
    E0, t0, k0 = ties(c0, i0); E1, t1, k1 = ties(c1, i1); Q0, s0 = space(E0, k0, C, M); Q1, s1 = space(E1, k1, C, M)
    G = Q1.T @ M @ Q0; A0, A1 = Q0.T @ A @ Q0, Q1.T @ A @ Q1; U, s, Vt = np.linalg.svd(G); D = (Q0 - Q1 @ G) @ Vt.T; sn = np.sqrt(np.maximum(np.diag(D.T @ M @ D), 0)); nw = int((sn < 1e-6).sum())
    K = -(A1 @ G - G @ A0); nu = max(MU[0]/RHO[0], MU[1]/RHO[1]); sk = np.linalg.svd(K, compute_uv=False); W = Vt[:nw]
    b0, b1 = Q0.T @ L["u"], Q1.T @ L["u"]; y = b0; cw = W.T @ (W @ b0); un = np.sqrt(uu); F = lambda Q, f: Q.T @ f; kap = lambda f, y: F(Q1, f) - A1 @ (G @ y) - G @ (F(Q0, f) - A0 @ y); n = np.linalg.norm
    f = L["w"] + L["au"]; one = np.zeros(ND); one[ND - 2] = 1.0; k0c = {k: v for k, v in t0.items()}; diff = [k for k in set(t0) | set(t1) if t0.get(k) != t1.get(k)]
    fr = [(lambda z: np.bincount((np.floor(z[0]*N)*N + np.floor(z[1]*N)).astype(int), z[2], N*N).reshape(N, N)*N*N)(p) for p in P]; mf = min(float(q[c0 & c1 & (q > 0)].min()) for q in fr)
    o.update(min_cut_fraction=mf, N=N, rho_L=RL, mu_L=ML, cells=int((c0 != c1).sum()), became_cut=int((c1 & ~c0).sum()), dim=[Q0.shape[1], Q1.shape[1]], codim_W=[Q0.shape[1] - nw, Q1.shape[1] - nw], sin_small=float(sn[nw - 1]), sin_next=float(sn[nw]) if nw < len(sn) else None, smin=[s0, s1],
        nested=("Z- in Z+" if Q0.shape[1] == nw else "") + ("Z+ in Z-" if Q1.shape[1] == nw else ""), ties_changed=len(diff), proj_u=float(np.sqrt(max(uu - b0 @ b0, 0))/un), u_c=float(np.sqrt(max(uu - cw @ cw, 0))/un),
        Klin_h2_nu=float(sk[0]*H*H/nu), Krank=int((sk > 1e-9*sk[0]).sum()), kap_proj=float(n(kap(f, y))/un), kap_c=float(n(kap(f, cw))/un), kap_q=float(n(F(Q1, L["q"]) - G @ F(Q0, L["q"]))/un), kap_w=float(n(F(Q1, L["w"]) - G @ F(Q0, L["w"]))/un), lost=float(n(y - G.T @ (G @ y))/un), acc=float(n(F(Q0, f) - A0 @ y)/un), noise=float(n((A1 @ G @ G.T - A1) @ (U[:, :nw] @ (W @ b0)))/un))
    dv = Vt[nw:]; o["K_on_lost_min"] = float(np.linalg.svd(K @ dv.T, compute_uv=False)[-1]*H*H/nu) if len(dv) else None
    return o, (Q0, Q1, G, A0, A1, F(Q0, f), F(Q1, f), y, un, K)
def find(n):
    dr = np.array([2., 1.])/np.sqrt(5); c = np.array([.5473, .5119]); s = 0.0; out = []; key = lambda s: cutset(c + s*dr)[0]; ds = H/400; cur = key(0.)
    while len(out) < n and s < 3*H:
        nx = key(s + ds)
        if (nx != cur).any():
            a, b = s, s + ds
            for _ in range(60):
                m = (a + b)/2
                if (key(m) == cur).all(): a = m
                else: b = m
            out.append(c + b*dr); s = b + 1e-9*H; cur = key(s); continue
        s += ds
    return out, dr
def timetest(d):
    """配置を止めた 1 回の替わり。t* = T/3 付近（無理数）で Z_- から Z_+ へ。中点の段と終わりの射影、相手は指数関数の厳密解。"""
    Q0, Q1, G, A0, A1, f0, f1, y0, un, K = d; T = .04; ts = T*(np.sqrt(5) - 1)/2*.6; e0, V0 = np.linalg.eigh(A0); e1, V1 = np.linalg.eigh(A1); fn = lambda e, t: np.where(e*t > 1e-12, (1 - np.exp(-e*t))/np.where(e > 0, e, 1), t)
    fl = lambda e, V, y, f, t: V @ (np.exp(-e*t)*(V.T @ y) + fn(e, t)*(V.T @ f)); ex = fl(e1, V1, G @ fl(e0, V0, y0, f0, ts), f1, T - ts); r = []
    for M in (40, 80, 160, 320, 640, 1280, 2560, 5120):
        tau = T/M; ks = int(ts/tau); th = ts/tau - ks; cn = lambda e, V, y, f, m: V @ (((1 - tau*e/2)/(1 + tau*e/2))**m*(V.T @ y) + np.where(e > 1e-12, (1 - ((1 - tau*e/2)/(1 + tau*e/2))**m)/np.where(e > 1e-12, e, 1), tau*m)*(V.T @ f))
        y = cn(e0, V0, y0, f0, ks)
        if th < .5: py = G @ y; ym = np.linalg.solve(np.eye(len(A1)) + tau/2*A1, py + tau/2*f1); y1 = 2*ym - py; m1 = M - ks - 1
        else: ym = np.linalg.solve(np.eye(len(A0)) + tau/2*A0, y + tau/2*f0); y1 = G @ (2*ym - y); m1 = M - ks - 1
        z = cn(e1, V1, y1, f1, m1); sg = th if th < .5 else th - 1; ys = fl(e0, V0, y0, f0, ts); kp = f1 - A1 @ (G @ ys) - G @ (f0 - A0 @ ys); pred = V1 @ (np.exp(-e1*(T - ts))*(V1.T @ (tau*sg*kp)))
        r.append(dict(M=M, theta=float(th), sigma=float(sg), tau_lam=float(tau*e1[-1]), err=float(np.linalg.norm(z - ex)/un), err_minus_first=float(np.linalg.norm(z - ex - pred)/un), kappa=float(np.linalg.norm(kp)/un)))
    return r
def h3(c, dr, eps=1e-10):
    """段 B：書き手の (H3)（跳びの行の階数が S_- と S_+ の交わりの上でも 2Nc-1）と補題 A（角を外へ越えると Z_+ は Z_- に入らない）を直に数える。"""
    (c0, i0), (c1, i1) = cutset(c - eps*dr), cutset(c + eps*dr); P = points(c, c0, i0); M, *_ = matrices(P); C = rows(c); Q = []; q = []
    g = np.arange(N + 1)*H; X, Y = np.meshgrid(g, g, indexing="ij"); d = np.abs(np.hypot(X - c[0], Y - c[1]) - R); j = np.unravel_index(d.argmin(), d.shape); n = (np.array([X[j], Y[j]]) - c)/R
    if d[j] > 1e-9*H: return dict(N=N, kind="接点（角ではない）")
    for cu, ii in ((c0, i0), (c1, i1)):
        E, _, cols = ties(cu, ii); dg = np.diag(E.T @ M @ E).copy(); n1 = sum(z < N*N for z in cols); keep = np.ones(E.shape[1], bool); keep[int(np.argmax(dg[:n1]))] = False; keep[n1 + int(np.argmax(dg[n1:-2]))] = False
        Er = E[:, keep]/np.sqrt(dg[keep]); Q.append(np.linalg.solve(np.linalg.cholesky(Er.T @ M @ Er), Er.T).T); q.append(space(E, cols, C, M)[0])
    def meet(a, b): G = b.T @ M @ a; _, _, Vt = np.linalg.svd(G); D = (a - b @ G) @ Vt.T; sn = np.sqrt(np.maximum(np.diag(D.T @ M @ D), 0)); return a @ Vt[sn < 1e-6].T, int((sn >= 1e-6).sum())
    I, _ = meet(Q[0], Q[1]); f = lambda B: (lambda A: np.linalg.svd(A/np.linalg.norm(C @ Q[0], axis=1, keepdims=True), compute_uv=False))(C @ B); s0, s1 = f(Q[0]), f(I); _, out = meet(q[1], q[0])
    return dict(N=N, kind="外へ" if n @ dr > 0 else "内へ", n_min_over_h2R=float(np.abs(n).min()/(H/2/R)), rows=C.shape[0], rank_meet=int((s1 > 1e-8*s1[0]).sum()), smin_Sminus=float(s0[-1]/s0[0]), smin_meet=float(s1[-1]/s1[0]), out_p=out)
ev, dr = find(NEV)
if MODE == "h3":
    for c in ev: print(json.dumps(h3(c, dr), ensure_ascii=False), flush=True)
    sys.exit()
for c in ev:
    o, d = event(c, SGN*dr); print(json.dumps(o), flush=True)
    if MODE == "time":
        for q in timetest(d): print(json.dumps(q), flush=True)
