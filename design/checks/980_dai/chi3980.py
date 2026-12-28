"""波の流す前の条件 chi を、3 つの取り方で並べて数える（P 統括の決め：3 つとも .1 以下で、.005 刻みで一番大きい eps）。歩は流さない。軽い滴の W・重い滴の W・B のどれも。
bash gowb980.sh DIR/W_l_24_1 chi3 --kazu FILE [--eps E] [--nt 16 | --t t1,t2,…] [--kari（仮 7・8・17 だけ。数秒）]
  ari（条件の定め。980_omoi_6tsu.md 1 節）：走りの右辺に入れる体積力と荷重の和（nami980.load そのもの）。直しの場の mu lap w は、軽い滴では中の分だけ、重い滴では両相とも、圧力へ入っている
  nokosu：圧力へ入れた mu lap w を、体積力に残す（界面の圧力からも外す）
  nashi ：圧力を使わない恒等式 Σ∫(rho D_t u.v + 2 mu D(u):D(v)) + gamma ∮ kappa v.n ds（980_nami_kotae.md 6ec891f2 の 5 節）
滑らかな v では 3 つは同じ。離散の空間では、界面の法線の速度が両相でそろわない分だけ違う（namera：その確かめ）。
どれも 分子の最大 / 分母の最大（分母 = 表面張力の復元の力、chi980 と同じ）。双対のノルムは密度の重みの質量。B は、中心を X0 + U t に置き、セルの整数だけ真ん中へ戻した所で数える（体積力も荷重も流れの分は打ち消す）。
mado：窓 Delta_3/F_a（格子 48、停止の線いっぱい、a の単位。980_omoi_6tsu.md 2 節の Delta_3：軽い滴 .98e-5、重い滴 1.6e-5）。10 x S0 の分は入れていない。"""
import json, math, time, os, numpy as np
D3 = dict(l=.98e-5, h=1.6e-5); KATA = ("ari", "nokosu", "nashi")
def gradP(w, p, z, t):
    """圧力へ入れた分 P（part の最後の欄）の勾配 = 圧力へ入れた mu lap w"""
    import nami_omoi980 as NO; c = w.coef(t)[p][0]
    if p == "L":
        m = np.arange(w.K + 1); g = 4*(m + 1)*c[1]/w.R**2; h = np.zeros(w.K + 1, complex); h[:-1] = g[1:]*m[1:]/w.R;
        o = np.zeros(len(z), complex); q = z/w.R
        for a in h[::-1]: o = o*q + a
        return w.mu*o.real, -w.mu*o.imag
    if not isinstance(w, NO.NamiO): return 0*z.real, 0*z.real
    o = np.concatenate([w.hoka(z[i:i + 20000], c[0][:, None], c[1][:, None], np.array([c[2]]), np.array([c[3]]), True)[5][:, 0] for i in range(0, len(z), 20000)]); return 4*w.mu*o.real, -4*w.mu*o.imag
def moto(w, pts, D, t):
    """積む物。body[p] = (x, y, w, {取り方: (fx, fy)}, 2 mu D(u) の (xx, xy, yy))、kai = (x, y, {取り方: (gx, gy)})"""
    body = {}
    for p in "LH":
        x, y, W = pts[p][:3]; z = w.rel(x, y); Q, f = w.full(p, x, y, t); _, u, v, ux, uy, vx, vy = Q; ut = (w.a(t)*w.s*w.mode(p, z)[1:3]).real + w.part(p, z, t)[8:10]; g = gradP(w, p, z, t); r = w.rho[p]; m = w.mu
        body[p] = x, y, W, dict(ari=f, nokosu=(f[0] - g[0], f[1] - g[1]), nashi=(r*(ut[0] + u*ux + v*uy), r*(ut[1] + u*vx + v*vy))), (2*m*ux, m*(uy + vx), 2*m*vy)
    x, y, nx, ny, kp = D.exact_quad(w.curve(t)); j = w.jump(x, y, nx, ny, kp, t); z = w.rel(x, y); q = w.part("L", z, t)[10] - w.part("H", z, t)[10]; return body, (x, y, nx, ny, dict(ari=j, nokosu=(j[0] + q*nx, j[1] + q*ny), nashi=(w.g*kp*nx, w.g*kp*ny)))
def namera(b, k):
    """滑らかで発散 0、平均 0 の v での 3 つの数の差 / 一番大きい項"""
    o = []
    for c, e, a, d in ((1, 2, .3, 1.1), (2, 1, 1.7, .4), (3, 1, .2, .9)):      # psi = cos(q x + a) cos(h y + d)
        q, h = 2*np.pi*c, 2*np.pi*e; V = lambda x, y: (-h*np.cos(q*x + a)*np.sin(h*y + d), q*np.sin(q*x + a)*np.cos(h*y + d)); r = {}
        for n in KATA:
            s = [0., 0.]
            for p in "LH": x, y, W, f, S = b[p]; u, v = V(x, y); cc, ss = np.cos(q*x + a)*np.cos(h*y + d), q*h*np.sin(q*x + a)*np.sin(h*y + d); T = f[n][0]*u + f[n][1]*v + ((S[0] - S[2])*ss + S[1]*(q*q - h*h)*cc if n == "nashi" else 0.); s[0] += float(W @ T); s[1] += float(W @ np.abs(T))
            x, y, nx, ny, g = k; u, v = V(x, y); r[n] = s[0] + float(g[n][0] @ u + g[n][1] @ v), s[1]
        o.append(max(abs(r[n][0] - r["ari"][0]) for n in KATA)/max(v[1] for v in r.values()))
    return max(o)
def kari(Q, w0, T):
    """仮 7・8・17（chi980.py と同じ式。空間は作らない）"""
    from theta import Curve as FC; from curve import evalz; k, L = [], []
    for t in T: z = FC(w0.curve(t)); p = 2*np.pi*np.arange(4096)/4096; a, b = z.ev(p, 1), z.ev(p, 2); q = (np.conj(a)*b).imag/np.abs(a)**3; k.append((q.min(), q.max())); L.append(np.abs(a).mean())
    s = np.abs(evalz(Q.c0, np.arange(0, Q.NC, 1/64), 1))*Q.N; g = np.array(L)/L[0]; return dict(kari7_kappaR_min=float(min(q[0] for q in k)*Q.R), kari8_aida=[float(s.min()*g.min()), float(s.max()*g.max())], kari17_W_kappa=float(Q.T3.THETA*max(q[1] for q in k)))
def main(out, kazu=None, nt=16, ts=None, dake=False):
    import run980 as Q, kotei980 as KO, mondai980 as MO, start145 as ST, nami_omoi980 as NO, scipy.linalg as sl; t0 = time.time(); name = os.path.basename(out.rstrip("/")); kind, drop, N, pos, _ = KO.parse(name)
    Q.KAZU = kazu; Q.prepare(name, aruku=False); w0, D, RM, T3 = Q.MON.nami, Q.D, Q.RM, Q.T3; assert w0.s == w0.m.s and abs(w0.m.kL2*w0.mu/w0.rho["L"]/w0.s - 1) < 1e-14, "答えの根と場の根が違う"; B = isinstance(w0, NO.Nagare); r = {k: [] for k in (*KATA, "k", "L", "H", "j", "sa", "namera")}; T = np.linspace(0., Q.TE, nt) if ts is None else np.array(ts); ka = {} if B else kari(Q, w0, T); W0 = {p: D.WL if p == "L" else D.WHH for p in "LH"}
    if dake: return dict(name=name, eps=w0.eps, jikoku=len(T), **ka, secs=round(time.time() - t0, 1))
    for t in T:
        if B: Q.CELLS[:] = np.round(w0.U*t*N).astype(int)
        w = w0.at(t) if B else w0; ctr = complex(*w.ctr); P = RM.space(ST.interp(MO.koutouka(lambda q: ctr + w.rho_(q, t)*np.exp(1j*q), Q.NC))); S, Z = P["S"], P["Z"]; M = sl.cho_factor(Z.T @ (np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"])[:, None]*S.M) @ Z); no = lambda v: float(np.sqrt((q := Z.T @ v) @ sl.cho_solve(M, q))); b, k = moto(w, S.pts, D, t); V = {n: np.zeros(S.ndof) for n in KATA}; add = lambda a, c, q: a.__iadd__(np.bincount(c.ravel(), q.ravel(), S.ndof))
        for p in "LH":
            x, y, W, f, s = b[p]
            for i in range(0, len(x), 20000):
                e = slice(i, i + 20000); u, v, ux, uy, vx, vy, c = S.evalv(p, x[e], y[e], grads=True)
                for n in KATA: add(V[n], c, (u*f[n][0][e, None] + v*f[n][1][e, None])*W[e, None])
                add(V["nashi"], c, (ux*s[0][e, None] + (uy + vx)*s[1][e, None] + vy*s[2][e, None])*W[e, None])
            u, v, c, bad = D.G.ev(S, p, k[0], k[1]); [add(V[n], c, W0[p]*(u*k[4][n][0][:, None] + v*k[4][n][1][:, None])) for n in KATA]
        F = {q: w0.load(D, P, t, q) for q in "LHjk"}; h = F["L"] + F["H"] + F["j"]; [r[n].append(no(V[n])) for n in KATA]; [r[q].append(no(F[q])) for q in "LHjk"]; r["sa"].append(no(V["ari"] - h)/no(h)); r["namera"].append(namera(b, k)); del P, M
    k = max(r["k"]); eps = w0.eps; F = .03*Q.TE/48**4/(eps*math.sqrt(8*math.pi*w0.g*w0.R)); return dict(name=name, eps=eps, jikoku=len(T), chi={n: round(max(r[n])/k, 5) for n in KATA}, chi_marumenai={n: max(r[n])/k for n in KATA}, **ka, zenbu_uchi=all(max(r[n])/k <= .1 for n in KATA), chi_t={n: [round(v/k, 4) for v in r[n]] for n in KATA}, wake={q: round(max(r[q])/k, 5) for q in "LHj"}, mado_48=round(D3[drop]/F, 1), F_a_48=F, load_to_sa=max(r["sa"]), namera=max(r["namera"]), secs=round(time.time() - t0, 1), GB=round(__import__("resource").getrusage(0).ru_maxrss/2**20, 2))
