"""#945 の照らし。写し Theta の台本 crest/step/theta.py を、紙で作った隙間だけで呼ぶ（流れ・段・粘性・密度は無い。走りの記録は読まない）。
見込みは design/checks/945_hyouhon.md の「照らしの見込み」（この台本を流す前に commit）。使い方：python 945_terashi.py <crest/step の場所> <出力 JSON>"""
import json, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import theta as TH
from curve import evalz, area_quad
from ba import S1
OUT = {}; W = .08; R0 = .26; CTR = .5473 + .5119j


def circle(Nc):
    c = CTR + R0*np.exp(2j*np.pi*np.arange(Nc)/Nc); return c, np.sqrt(area_quad(c)/np.pi)


def altmean(f): return float((f*(-1.)**np.arange(len(f))).mean())


def maps(z, c, k):
    """写しを k 回。回ごとに (max|e|, 重みつきの平均 ebar, 一番上の成分 chat)。台本の fit と同じ順（offset -> one）。"""
    r = []
    for it in range(k + 1):
        G = TH.Curve(z); e = TH.offset(G, c); a = np.abs(G.d1); eb = (e*a).sum()/a.sum(); r.append([float(np.abs(e).max()), float(eb), altmean((e - eb)*a)/a.mean()])
        if it < k: z = TH.one(G, e, W, z)
    return r


def B3t(x): x = x - np.floor(x); return x**3 - 1.5*x**2 + .5*x


def t1():
    """隙間 a(-1)^i（一番上の番号）と、一様な隙間 a。"""
    o = {}
    for m in (64, 128):
        c, Rc = circle(16); M = 16*m; p = 2*np.pi*np.arange(M)/M; a = 1e-9
        o[f"top_m{m}"] = [x[0]/a for x in maps(CTR + (Rc + a*(-1.)**np.arange(M))*np.exp(1j*p), c, 6)]
        o[f"uniform_m{m}"] = [x[0]/a for x in maps(CTR + (Rc + a)*np.exp(1j*p), c, 3)]
    OUT["1_top_uniform"] = o


def t2():
    """1 つの波数 q = 7、大きさ 1e-3：縮みは m に依らず 2 次か。"""
    o = {}
    for m in (64, 128, 256):
        c, Rc = circle(16); M = 16*m; p = 2*np.pi*np.arange(M)/M; f = 1e-3*np.cos(7*p); R = np.sqrt(Rc**2 - (f**2).mean()); o[f"m{m}"] = [x[0] for x in maps(CTR + (R + f)*np.exp(1j*p), c, 4)]
    OUT["2_wave7"] = o


def t3():
    """2 階が跳ぶ隙間（折れ 50 個、跳び a_j は乱数）：届く底は |ebar - k chat| + |chat|、m^-3 か。"""
    o = {}
    for seed in (1, 2, 3):
        g = np.random.default_rng(seed); th = np.sort(g.random(50))*2*np.pi; aj = .03*g.standard_normal(50)
        for m in (64, 128, 256):
            c, Rc = circle(16); M = 16*m; i = np.arange(M); p = 2*np.pi*i/M
            f = sum(-aj[j]*R0**2*(2*np.pi)**2*B3t((p - th[j])/(2*np.pi))/6 for j in range(50))
            q = np.linspace(0, 2*np.pi, 400001)[:-1]; ff = sum(-aj[j]*R0**2*(2*np.pi)**2*B3t((q - th[j])/(2*np.pi))/6 for j in range(50)); R = np.sqrt(Rc**2 - (ff**2).mean())
            r = maps(CTR + (R + f)*np.exp(1j*p), c, 6); u = th*M/(2*np.pi); first = np.ceil(u); x = first - u; hs = 2*np.pi*R0/M; G = 2*np.pi*R0
            mu = float(hs**3/(6*G)*(aj*(x**3 - 1.5*x**2 + .5*x)).sum()); ch = float(-hs**3/(4*G)*((-1.)**first*aj*(x*x - x)).sum())
            o[f"seed{seed}_m{m}"] = dict(rec=[y[0] for y in r], ebar=[y[1] for y in r], chat=[y[2] for y in r], formula_mu=mu, formula_chat=ch, formula_floor=[abs(mu - k*ch) + abs(ch) for k in range(7)])
    OUT["3_kinks"] = o


def t4():
    """帯の点の選び：d = .9W の点が、4 つおきの標本から 1.2W より離れて落ちる M。"""
    o = {}
    for M in (48, 56, 64, 72, 96, 256):
        c, Rc = circle(16); p = 2*np.pi*np.arange(M)/M; G = TH.Curve(CTR + Rc*np.exp(1j*p)); e = 1e-4*np.cos(3*p); q = np.linspace(0, 2*np.pi, 2001)[:-1]; x = CTR + (Rc + .9*W)*np.exp(1j*q)
        y = TH.one(G, e, W, x); o[f"M{M}"] = dict(hs_over_W=2*np.pi*Rc/M/W, frozen_fraction=float((y == x).mean()))
    OUT["4_band"] = o


def t5():
    """||(1 - I_M) f|| <= h_s ||f_s||（一番上の成分を定数にする作り）の定数：M = 16、波数 |k| <= 8M の全部の f の上の最大。"""
    M = 16; K = 8*M; k = np.arange(-K, K + 1); A = np.zeros((2*K + 1, 2*K + 1))
    for j, kk in enumerate(k):
        r = (kk + M//2) % M - M//2; A[(0 if r == -M//2 else r) + K, j] -= 1; A[j, j] += 1
    D = np.where(k == 0, 1, k); nz = k != 0; s = np.linalg.svd((A/D[None, :])[:, nz], compute_uv=False)[0]
    OUT["5_interp_const"] = dict(ratio_to_hs=float(s*M/(2*np.pi)))


def t7():
    """直した補題 3：写しの後の chat = sum_j chat_j (1 - (pi v_j/h_s)^2/2)（v_j ＝折れの所の隙間）。"""
    o = {}
    for seed in (4, 5):
        g = np.random.default_rng(seed); th = np.sort(g.random(50))*2*np.pi; nn = g.standard_normal(50)
        for amp in (5e-4, 3e-3, 1e-2, 3e-2):
            aj = amp*nn; F = lambda q: sum(-aj[j]*R0**2*(2*np.pi)**2*B3t((q - th[j])/(2*np.pi))/6 for j in range(50)); q = np.linspace(0, 2*np.pi, 400001)[:-1]
            for m in (64, 128, 256):
                c, Rc = circle(16); M = 16*m; p = 2*np.pi*np.arange(M)/M; R = np.sqrt(Rc**2 - (F(q)**2).mean()); r = maps(CTR + (R + F(p))*np.exp(1j*p), c, 3)
                u = th*M/(2*np.pi); first = np.ceil(u); x = first - u; cj = -(R0*2*np.pi)**2*(-1.)**first*aj*(x*x - x)/(4*M**3); X = (np.pi*F(th)/(2*np.pi*Rc/M))**2/2
                f = float((cj*(1 - X)).sum()); sc = float(np.sqrt((cj**2*(1 + X)**2).sum())); o[f"seed{seed}_a{amp:g}_m{m}"] = dict(measured=r[3][2], formula=f, first_order_only=float(cj.sum()), scale=sc, miss_over_scale=abs(r[3][2] - f)/sc, X_rms=float(np.sqrt((X**2).mean())))
    OUT["7_second_order"] = o


def phi(x, d):                                      # phi~^(d)(x)、台 [-3, 3]
    j = np.floor(x).astype(int); V = S1(x - j, d); o = np.zeros(len(x))
    for a in range(6): o += np.where(j == -(a - 2), V[:, a], 0)          # S1(xi)[a] = phi~(xi - (a - 2))
    return o


def psi(C, x, y, dx, dy, side=0.):
    """psi = sum C[A, B] phi~(x/h - A) phi~(y/h - B) の微分（節点の単位）。side：格子の線の上の 3 階を片側で読むずらし。"""
    n = len(C); ix, iy = np.floor(x + side).astype(int), np.floor(y + side).astype(int); o = np.zeros(len(x)); lx = np.clip(x - ix, 0, 1); ly = np.clip(y - iy, 0, 1); Sx, Sy = S1(lx, dx), S1(ly, dy)
    for a in range(6):
        for b in range(6): o += Sx[:, a]*Sy[:, b]*C[(ix + a - 2) % n, (iy + b - 2) % n]
    return o


def t6():
    """S x S の流れ関数（乱数の係数）の速度の法線の成分：一番上の成分と、向きの重み t^4 の折れの式。"""
    o = {}
    for seed in (1, 2, 3):
        n = 24; C = np.random.default_rng(seed).standard_normal((n, n)); X = lambda p: (n*(CTR.real + R0*np.cos(p)), n*(CTR.imag + R0*np.sin(p)))      # 節点の単位
        kk = []
        for ax, ctr in ((0, CTR.real), (1, CTR.imag)):
            for L in range(int(np.ceil(n*(ctr - R0))), int(np.floor(n*(ctr + R0))) + 1):
                q = np.arccos((L/n - ctr)/R0) if ax == 0 else np.arcsin((L/n - ctr)/R0)
                for p in ((q, -q) if ax == 0 else (q, np.pi - q)): kk.append((ax, L, p % (2*np.pi)))
        J, P = [], []
        for ax, L, p in kk:
            x, y = X(np.array([p])); tx, ty = -np.sin(p), np.cos(p); e = 1e-9
            if ax == 0: x[:] = L; jump = (psi(C, x, y, 3, 0, 0.) - psi_left(C, x, y, 0))[0]; fxx = -jump*np.sin(p); J.append(tx*tx*fxx*np.sign(tx))       # y = (psi_y, -psi_x)、[d_x^2 y] = (0, -[psi_xxx])
            else: y[:] = L; jump = (psi(C, x, y, 0, 3, 0.) - psi_left(C, x, y, 1))[0]; fyy = jump*np.cos(p); J.append(ty*ty*fyy*np.sign(ty))
            P.append(p)
        J, P = np.array(J)*n**3, np.array(P)
        for m in (64, 128, 256):
            M = 16*m; p = 2*np.pi*np.arange(M)/M; x, y = X(p); f = (psi(C, x, y, 0, 1)*np.cos(p) - psi(C, x, y, 1, 0)*np.sin(p))*n
            u = P*M/(2*np.pi); first = np.ceil(u); s = first - u; hs = 2*np.pi*R0/M; ch = hs**3/(4*2*np.pi*R0)*((-1.)**first*J*(s*s - s)).sum(); o[f"seed{seed}_m{m}"] = dict(direct=altmean(f), formula=float(ch), max_y=float(np.abs(f).max()), kinks=len(J), J_rms=float(np.sqrt((J**2).mean())))
    x = np.linspace(0, 1, 2001)[:-1]; sgn = np.array([(-1.)**(a - 2) for a in range(6)]); xx = np.linspace(-3, 3, 12001)[:-1]
    o["J_h2_over_a"] = dict(sawtooth=float(64/60/np.abs(S1(x, 1) @ sgn).max()), single=float((20/60)/np.abs(phi(xx, 1)).max()))
    OUT["6_field"] = o


def psi_left(C, x, y, ax):
    """格子の線の左（下）側の 3 階：隣のセルの右端 xi = 1 で読む。"""
    n = len(C); ix, iy = (np.round(x).astype(int) - 1, np.floor(y).astype(int)) if ax == 0 else (np.floor(x).astype(int), np.round(y).astype(int) - 1); Sx, Sy = S1(x - ix, 3 if ax == 0 else 0), S1(y - iy, 0 if ax == 0 else 3); o = np.zeros(len(x))
    for a in range(6):
        for b in range(6): o += Sx[:, a]*Sy[:, b]*C[(ix + a - 2) % n, (iy + b - 2) % n]
    return o


if __name__ == "__main__":
    for t in (t1, t2, t3, t4, t5, t6, t7): t()
    json.dump(OUT, open(sys.argv[2], "w"), indent=1); print(json.dumps(OUT, indent=1))
