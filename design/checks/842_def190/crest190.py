"""定義書（ノート 190）の字だけから組んだ CREST の 1 歩（numpy・scipy だけ）。
元の台本・ほかの再実装は開いていない。字が足りない所の置き方は OPT に置く（既定＝自分の置き方）。
節の番号は、定義書の節。"""
import numpy as np, scipy.sparse as sp, scipy.linalg as sl
from scipy.spatial import cKDTree
from scipy.integrate import solve_ivp

OPT = dict(
    outer_split='curve',   # 6 節 3：外側の切れ目を「曲線の全部」の点から（'cell'＝そのセルに入る片の端と極値だけ）
    minsample='ends',      # 6 節 2：片の等間隔の標本（'ends'＝両端を含む、'mid'＝両端を含まない）
    theta_e='rot',         # 8 節 4：法線の速さの e を E'(p)/|X'| とする（'interp'＝e の三角補間）
    theta_max='gap',       # 8 節 5：線と比べるのは |e_n|（'dev'＝平均を引いた物）
    theta_mean='sample',   # 8 節 3：E の平均（字のとおり）
    init_ns=9,             # 10 節：始めの射影の点の片の標本の数
    sqrt_eps=1e-14,        # 幅がこれ以下の区間は落とす
    theta_on=True,
    const='U',             # 2 節
    load_pts='mid',        # 10 節：体積力の点（'mid'＝中点の空間の自分の点、'step'＝運んだ点）
    tie='xy',              # 4 節 4：字のとおり（'yx'＝y を先）
)

# ---------- 2 節：φ̃ ----------
_v = {0: 8/15, 1: 2/9, 2: 1/90}
_d = {0: 0.0, 1: -2/5, 2: -1/20}
_s = {0: -9/10, 1: 4/15, 2: 11/60}
def _node(k):
    a = abs(k)
    if a > 2: return 0., 0., 0.
    return _v[a], (_d[a] if k >= 0 else -_d[a]), _s[a]
_H = np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]], float)
def _piece(j):
    return np.linalg.solve(_H, np.array(_node(j) + _node(j+1)))
# P[a] : φ̃(t + 2 − a)、t∈[0,1]、a = 0..5（節点 i−2+a）
P0 = np.array([_piece(2-a) for a in range(6)])
def _der(P):
    Q = np.zeros_like(P); Q[:, :-1] = P[:, 1:]*np.arange(1, 6); return Q
P1 = _der(P0); P2 = _der(P1); P3 = _der(P2)
PD = [P0, P1, P2, P3]
def bas(t, d=0):
    T = np.empty(t.shape + (6,)); T[..., 0] = 1
    for p in range(1, 6): T[..., p] = T[..., p-1]*t
    return T @ PD[d].T

def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n); return (x+1)/2, w/2

# ---------- 3 節：曲線 ----------
def sbas(sig, Nc, d=0):
    """行：点、列：φ̃^{(d)}(σ − k)、k = 0..Nc−1（周期）"""
    j = np.floor(sig).astype(int); t = sig - j
    B = bas(t, d); M = np.zeros((len(sig), Nc)); r = np.arange(len(sig))
    for a in range(6): np.add.at(M, (r, (j-2+a) % Nc), B[:, a])
    return M

class OpPts:
    """曲線の作用素の点：節点の半区間ごとに Gauss 25 点"""
    def __init__(s, Nc, n=25):
        g, w = gauss(n)
        s.sig = (np.arange(2*Nc)[:, None]*.5 + .5*g).ravel(); s.w = np.tile(.5*w, 2*Nc)
        s.B = sbas(s.sig, Nc); s.B1 = sbas(s.sig, Nc, 1)
        s.Mu = sbas(s.sig-.5, Nc)
_op = {}
def op(Nc):
    if Nc not in _op: _op[Nc] = OpPts(Nc)
    return _op[Nc]

def cpoly(c):
    """節点の区間ごとの 5 次式の係数（低い次から）。c：(Nc,2)。返り (Nc,2,6)"""
    Nc = len(c); C = np.zeros((Nc, 2, 6))
    for a in range(6):
        C += c[(np.arange(Nc)-2+a) % Nc][:, :, None]*P0[a][None, None, :]
    return C
def cev(C, sig, d=0):
    Nc = len(C); j = np.floor(sig).astype(int); t = sig-j; Q = C[j % Nc]
    for _ in range(d):
        R = np.zeros_like(Q); R[..., :-1] = Q[..., 1:]*np.arange(1, 6); Q = R
    out = Q[..., 5]
    for p in range(4, -1, -1): out = out*t[:, None] + Q[..., p]
    return out

def area(c):
    Nc = len(c); g, w = gauss(8); sig = (np.arange(Nc)[:, None]+g).ravel(); W = np.tile(w, Nc)
    X = sbas(sig, Nc) @ c; D = sbas(sig, Nc, 1) @ c
    return .5*np.sum(W*(X[:, 0]*D[:, 1]-X[:, 1]*D[:, 0]))
def gradA(c):
    o = op(len(c)); D = o.B1 @ c
    return np.concatenate([o.B.T @ (o.w*D[:, 1]), -(o.B.T @ (o.w*D[:, 0]))])
def gbar(c0, c1):
    o = op(len(c0)); D0 = o.B1 @ c0; D1 = o.B1 @ c1
    q = o.w/(np.hypot(*D0.T)+np.hypot(*D1.T))
    G = o.B1.T @ (q[:, None]*(D0+D1)); return np.concatenate([G[:, 0], G[:, 1]])
vec = lambda c: np.concatenate([c[:, 0], c[:, 1]])
unv = lambda v: np.stack([v[:len(v)//2], v[len(v)//2:]], 1)

class Cut:
    """曲線の幾何：単調な片、線との交点"""
    def __init__(s, c, N):
        s.c = c; s.N = N; s.h = 1/N; s.Nc = len(c); s.C = cpoly(c)
        s.mono = []; s.ext = []
        for ax in (0, 1):
            br = [np.arange(s.Nc+1.)]; ex = []
            for j in range(s.Nc):
                q = s.C[j, ax, 1:]*np.arange(1, 6)
                r = np.roots(q[::-1]); r = r[np.abs(r.imag) < 1e-9].real
                r = r[(r > 0) & (r < 1)]
                for _ in range(3):
                    f = np.polyval(q[::-1], r); fp = np.polyval(np.polyder(q[::-1]), r); r = r - np.where(fp != 0, f/np.where(fp == 0, 1, fp), 0)
                ex += [j+x for x in r if 0 < x < 1]
            s.ext.append(np.array(sorted(ex)))
            b = np.unique(np.concatenate(br+[np.array(ex)])); s.mono.append(b)
        L = []
        for ax in (0, 1):
            i0 = int(np.floor(s.pt(s.mono[ax])[:, ax].min()/s.h))-1; i1 = int(np.ceil(s.pt(s.mono[ax])[:, ax].max()/s.h))+1
            _, sg = s.hit(ax, np.arange(i0, i1+1)*s.h); L.append(sg)
        s.cross = np.sort(np.concatenate(L))
    def pt(s, sig, d=0): return cev(s.C, np.asarray(sig, float), d)
    def hit(s, ax, val):
        """線 x_ax = val と曲線の交点の全部。返り（線の番号、σ）"""
        b = s.mono[ax]; Xb = s.pt(b)[:, ax]; Xb[-1] = Xb[0]
        a0, a1 = Xb[:-1], Xb[1:]; v = np.asarray(val)[:, None]
        m = ((a0 <= v) & (v < a1)) | ((a1 <= v) & (v < a0))
        I, J = np.nonzero(m)
        lo, hi = b[J].copy(), b[J+1].copy(); up = a1[J] > a0[J]; V = np.asarray(val)[I]
        j = np.minimum(np.floor(b[J]).astype(int), s.Nc-1); q = s.C[j, ax]
        def f(sg):
            t = sg-j; o = q[:, 5]; d = np.zeros_like(o)
            for p in range(4, -1, -1): d = d*t+o; o = o*t+q[:, p]
            return o-V, d
        x = .5*(lo+hi)
        for _ in range(60):
            F, d = f(x); g = np.where(up, F > 0, F < 0); hi = np.where(g, x, hi); lo = np.where(g, lo, x)
            with np.errstate(all='ignore'): xn = x-F/d
            ok = (xn >= lo) & (xn <= hi) & np.isfinite(xn); xn = np.where(ok, xn, .5*(lo+hi))
            if np.all(np.abs(xn-x) < 2e-15*s.Nc): x = xn; break
            x = xn
        return I, x
    def pieces(s, half=False):
        b = [np.arange(s.Nc+1.), s.cross]
        if half: b.append(np.arange(s.Nc)+.5)
        b = np.unique(np.concatenate(b)); k = np.concatenate([[True], np.diff(b) > 1e-13]); return b[k]
    def inside(s, x, y):
        """縦の線と曲線の交点のうち下に在る物の数の偶奇"""
        I, sg = s.hit(0, x); yy = s.pt(sg)[:, 1]; n = np.zeros(len(x), int); np.add.at(n, I, yy < y[I]); return n % 2 == 1

def quad(cut, nq, nc, ns):
    """6 節：点（相ごと）。返り pts[α] = (x, y, w)、cutcells、full[α]＝切れていないセルの印"""
    N, h = cut.N, cut.h
    b = cut.pieces(); a0, a1 = b[:-1], b[1:]
    M = cut.pt(.5*(a0+a1)); cell = np.floor(M/h).astype(int)
    fr = np.linspace(0, 1, ns) if OPT['minsample'] == 'ends' else (np.arange(ns)+.5)/ns
    S = a0[:, None]+(a1-a0)[:, None]*fr
    # 片の端の標本は、その片の側の 5 次式で読む（C² なので同じ値）
    D = np.abs(cut.pt(np.minimum(S.ravel(), cut.Nc-1e-15), 1)).reshape(S.shape+(2,)).min(1)
    cells = {}
    for p, (i, k) in enumerate(cell): cells.setdefault((int(i), int(k)), []).append(p)
    if True:
        iscut = np.zeros((N, N), bool)
        for (i, k) in cells: iscut[i % N, k % N] = True
    g, w = gauss(nc); out = {0: [], 1: []}
    allb = [np.concatenate([b[:-1], cut.ext[ax]]) for ax in (0, 1)]
    allc = [cut.pt(allb[ax])[:, ax] for ax in (0, 1)]
    for (i, k), ps in cells.items():
        m = D[ps].min(0); ax = 1 if m[0] < m[1] else 0   # ax：外側の変数（横の線なら y）
        o0 = (i if ax == 0 else k)*h; o1 = (i+1 if ax == 0 else k+1)*h
        i0 = (k if ax == 0 else i)*h; i1 = (k+1 if ax == 0 else i+1)*h
        if OPT['outer_split'] == 'curve': cc = allc[ax]
        else:
            sg = np.concatenate([a0[ps], a1[ps]] + [e[None] for e in cut.ext[ax] if any(a0[p] <= e <= a1[p] for p in ps)])
            cc = cut.pt(np.minimum(sg, cut.Nc-1e-15))[:, ax]
        q = np.unique(np.concatenate([[o0, o1], cc[(cc > o0) & (cc < o1)]]))
        keep = [q[0]]
        for z in q[1:]:
            if z-keep[-1] > OPT['sqrt_eps']: keep.append(z)
        keep[-1] = o1; q = np.array(keep)
        O = (q[:-1, None]+np.diff(q)[:, None]*g).ravel(); WO = (np.diff(q)[:, None]*w).ravel()
        I, sg = cut.hit(ax, O); V = cut.pt(sg)[:, 1-ax]
        for n in range(len(O)):
            vv = np.sort(V[I == n]); nb = np.sum(vv <= i0); vv = vv[(vv > i0) & (vv < i1)]
            e = np.concatenate([[i0], vv, [i1]])
            for r in range(len(e)-1):
                L = e[r+1]-e[r]
                if L <= 0: continue
                inn = e[r]+L*g; ww = WO[n]*L*w; al = 0 if (nb+r) % 2 == 1 else 1
                oo = np.full(nc, O[n])
                out[al].append((oo, inn, ww) if ax == 0 else (inn, oo, ww))
    g, w = gauss(nq); I, K = np.nonzero(~iscut); ins = cut.inside((I+.5)*h, (K+.5)*h)
    full = np.zeros((2, N, N), bool); full[0, I[ins], K[ins]] = True; full[1, I[~ins], K[~ins]] = True
    GX, GY = np.meshgrid(g, g, indexing='ij'); W2 = (w[:, None]*w).ravel()*h*h
    pts = []
    for al, sel in ((0, ins), (1, ~ins)):
        x = ((I[sel][:, None]+GX.ravel())*h).ravel(); y = ((K[sel][:, None]+GY.ravel())*h).ravel(); ww = np.tile(W2, sel.sum())
        A = [np.concatenate(z) for z in zip(*out[al])]
        pts.append((np.concatenate([x, A[0]]), np.concatenate([y, A[1]]), np.concatenate([ww, A[2]])))
    return pts, iscut, full

# ---------- 点での場（相 0 = L、1 = H。自由度：ψ_L N²、ψ_H N²、U 2） ----------
def loc(N, x, y):
    X = x*N; Y = y*N; i = np.floor(X).astype(int); k = np.floor(Y).astype(int); return i, k, X-i, Y-k
def vel(N, y, al, px, py):
    i, k, tx, ty = loc(N, px, py); psi = y[al*N*N:(al+1)*N*N].reshape(N, N); r = np.arange(-2, 4)
    out = np.empty((len(px), 2))
    for s in range(0, len(px), 65536):
        z = slice(s, s+65536)
        Q = psi[((i[z, None]+r) % N)[:, :, None], ((k[z, None]+r) % N)[:, None, :]]
        fx, dx, fy, dy = bas(tx[z]), bas(tx[z], 1), bas(ty[z]), bas(ty[z], 1)
        out[z, 0] = N*np.einsum('pa,pab,pb->p', fx, Q, dy); out[z, 1] = -N*np.einsum('pa,pab,pb->p', dx, Q, fy)
    if al == 1: out += y[2*N*N:]
    return out
def velmat(N, al, px, py):
    i, k, tx, ty = loc(N, px, py); r = np.arange(-2, 4); n = len(px); nd = 2*N*N+2
    J = (al*N*N + ((i[:, None]+r) % N)[:, :, None]*N + ((k[:, None]+r) % N)[:, None, :]).reshape(n, 36)
    u = N*(bas(tx)[:, :, None]*bas(ty, 1)[:, None, :]).reshape(n, 36); v = -N*(bas(tx, 1)[:, :, None]*bas(ty)[:, None, :]).reshape(n, 36)
    I = np.repeat(np.arange(n), 36); R = []
    for q, col in ((u, 2*N*N), (v, 2*N*N+1)):
        A = sp.csr_matrix((q.ravel(), (I, J.ravel())), shape=(n, nd))
        if al == 1: A = A + sp.csr_matrix((np.ones(n), (np.arange(n), np.full(n, col))), shape=(n, nd))
        R.append(A)
    return R
def assemble(N, pts, coef, visc=False):
    """Σ_α coef_α Σ_q w a·b の行列"""
    nd = 2*N*N+2; Is, Js, Vs = [], [], []; r = np.arange(-2, 4)
    for al in (0, 1):
        px, py, w = pts[al]; i, k, tx, ty = loc(N, px, py); i %= N; k %= N
        key = i*N+k; o = np.argsort(key, kind='stable'); key = key[o]; tx, ty, w = tx[o], ty[o], w[o]*coef[al]
        st = np.flatnonzero(np.concatenate([[True], np.diff(key) > 0])); en = np.append(st[1:], len(key))
        fx, dx, fy, dy = bas(tx), bas(tx, 1), bas(ty), bas(ty, 1)
        if visc: sx, sy = bas(tx, 2), bas(ty, 2)
        for a, b in zip(st, en):
            c = key[a]; ii = (c//N+r) % N; kk = (c % N+r) % N; J = al*N*N+(ii[:, None]*N+kk).ravel(); n = b-a
            O = lambda p, q: (p[a:b, :, None]*q[a:b, None, :]).reshape(n, 36)
            W = w[a:b, None]
            if visc:
                E1 = N*N*O(dx, dy); E2 = N*N*(O(fx, sy)-O(sx, fy)); G = 4*E1.T @ (W*E1)+E2.T @ (W*E2)
            else:
                U, V = N*O(fx, dy), -N*O(dx, fy)
                if al == 1:
                    U = np.hstack([U, np.ones((n, 1)), np.zeros((n, 1))]); V = np.hstack([V, np.zeros((n, 1)), np.ones((n, 1))]); J = np.append(J, [2*N*N, 2*N*N+1])
                G = U.T @ (W*U)+V.T @ (W*V)
            Is.append(np.repeat(J, len(J))); Js.append(np.tile(J, len(J))); Vs.append(G.ravel())
    return sp.csr_matrix((np.concatenate(Vs), (np.concatenate(Is), np.concatenate(Js))), shape=(nd, nd))
def rhs(N, pts, coef, F):
    """Σ_α coef_α Σ_q w F·v のベクトル（F[α]：(n,2)）"""
    nd = 2*N*N+2; out = np.zeros(nd); r = np.arange(-2, 4)
    for al in (0, 1):
        if F[al] is None: continue
        px, py, w = pts[al]; i, k, tx, ty = loc(N, px, py); q = (w*coef[al])[:, None]*F[al]
        for s in range(0, len(px), 65536):
            z = slice(s, s+65536); n = len(px[z])
            L = N*(q[z, 0][:, None, None]*bas(tx[z])[:, :, None]*bas(ty[z], 1)[:, None, :]-q[z, 1][:, None, None]*bas(tx[z], 1)[:, :, None]*bas(ty[z])[:, None, :])
            J = al*N*N+((i[z, None]+r) % N)[:, :, None]*N+((k[z, None]+r) % N)[:, None, :]
            out += np.bincount(J.ravel(), L.ravel(), nd)
        if al == 1: out[2*N*N:] += q.sum(0)
    return out

# ---------- 4・5 節：空間 ----------
LAM = (1, 63, 321, 1023, 2561, 5503)
def lag(x):
    """節点 0..5 からの 5 次の Lagrange の係数（整数の x）"""
    return np.array([np.prod([(x-m)/(n-m) for m in range(6) if m != n]) for n in range(6)]).round()
def dist(l):   # 節点 0 から見たブロック [l, l+5] までの距離
    return max(l, 0, -(l+5))

class Space:
    def __init__(s, c, N, rho, mu, wK, need_Z=True):
        s.c = c; s.N = N; s.Nc = Nc = len(c); s.rho = rho; NN = N*N; nd = 2*NN+2
        cut = s.cut = Cut(c, N); s.pts, iscut, full = quad(cut, 8, 16, 21)
        r = np.arange(-2, 4)
        # 自由度を持つ節点・内と外
        s.dof = np.zeros((2, N, N), bool); inn = np.zeros((2, N, N), bool)
        for al in (0, 1):
            has = full[al] | iscut   # 切れたセルは両方の相の点を持つ
            px, py, _ = s.pts[al]; chk = np.zeros((N, N), bool); i, k, _, _ = loc(N, px, py); chk[i % N, k % N] = True
            has = chk
            pad = np.zeros((N, N), bool)
            for a in (-1, 0, 1):
                for b in (-1, 0, 1): pad |= np.roll(has, (a, b), (0, 1))
            for a in r:
                for b in r: s.dof[al] |= np.roll(pad, (a, b), (0, 1)); inn[al] |= np.roll(full[al], (a, b), (0, 1))
        # 結び E
        I, J, V = [], [], []; cols = []; ls = np.arange(-10, 6)
        for al in (0, 1):
            f = inn[al]; blk = np.ones((N, N), bool)
            for a in range(6):
                for b in range(6): blk &= np.roll(f, (-a, -b), (0, 1))
            idx = -np.ones((N, N), int); w = np.argwhere(f); base = len(cols); idx[w[:, 0], w[:, 1]] = base+np.arange(len(w)); cols += [al*NN+a*N+b for a, b in w]
            for a, b in w: I.append(al*NN+a*N+b); J.append(idx[a, b]); V.append(1.)
            cand = sorted(((LAM[dist(lx)]*LAM[dist(ly)], dist(lx)+dist(ly)) + ((lx, ly) if OPT['tie'] == 'xy' else (ly, lx)), lx, ly) for lx in ls for ly in ls)
            for a, b in np.argwhere(s.dof[al] & ~f):
                for _, lx, ly in cand:
                    if blk[(a+lx) % N, (b+ly) % N]: break
                else: raise RuntimeError('結びのブロックが無い（仕様の外）')
                cx, cy = lag(-lx), lag(-ly)
                for p in range(6):
                    for q in range(6):
                        if cx[p]*cy[q] != 0: I.append(al*NN+a*N+b); J.append(idx[(a+lx+p) % N, (b+ly+q) % N]); V.append(cx[p]*cy[q])
        n = len(cols); I += [2*NN, 2*NN+1]; J += [n, n+1]; V += [1., 1.]
        E = sp.csr_matrix((V, (I, J)), shape=(nd, n+2)); s.nin = (int(inn[0].sum()), int(inn[1].sum()))
        # 曲線の上の点
        b = cut.pieces(half=True); g, w = gauss(28); sig = (b[:-1, None]+np.diff(b)[:, None]*g).ravel(); W = (np.diff(b)[:, None]*w).ravel()
        X = cut.pt(sig); D = cut.pt(sig, 1); Nx, Ny = D[:, 1], -D[:, 0]
        uL, vL = velmat(N, 0, X[:, 0], X[:, 1]); uH, vH = velmat(N, 1, X[:, 0], X[:, 1])
        Ph = sbas(sig, Nc); Mu = sbas(sig-.5, Nc); DI = lambda q: sp.diags(q)
        ju, jv = uL-uH, vL-vH
        jn = DI(W*Nx) @ ju+DI(W*Ny) @ jv; jt = DI(W*D[:, 0]) @ ju+DI(W*D[:, 1]) @ jv
        C = np.vstack([(jn.T @ Mu).T[:Nc-1], (jt.T @ Ph).T])
        # K*
        au, av = wK[0]*uL+wK[1]*uH, wK[0]*vL+wK[1]*vH
        an = DI(W*Nx) @ au+DI(W*Ny) @ av; at = DI(W*D[:, 0]) @ au+DI(W*D[:, 1]) @ av
        R = np.vstack([(an.T @ Ph).T, np.asarray(at.sum(0)), np.zeros((Nc, nd))])
        o = op(Nc); Do = o.B1 @ c; ox, oy = o.w*Do[:, 0], o.w*Do[:, 1]
        dM = o.Mu-np.roll(o.Mu, -1, 1)
        Lh = np.vstack([np.hstack([o.B.T @ (oy[:, None]*o.B), -o.B.T @ (ox[:, None]*o.B)]),
                        np.concatenate([o.B.T @ ox, o.B.T @ oy])[None],
                        np.hstack([dM.T @ (ox[:, None]*o.B1), dM.T @ (oy[:, None]*o.B1)])])
        s.K = np.linalg.lstsq(Lh, R, rcond=1e-12)[0]; s.Kres = np.abs(Lh @ s.K-R).max(); s.Krank = np.linalg.matrix_rank(Lh, tol=1e-10)
        MG = Ph.T @ ((W*np.hypot(D[:, 0], D[:, 1]))[:, None]*Ph); ga = gradA(c)
        s.d = np.concatenate([np.linalg.solve(MG, ga[:Nc]), np.linalg.solve(MG, ga[Nc:])])
        # 核
        s.M = assemble(N, s.pts, rho); s.Avisc = assemble(N, s.pts, mu, True)
        ME = (E.T @ s.M @ E).tocsr(); dg = ME.diagonal(); keep = np.ones(n+2, bool)
        nL = s.nin[0]; keep[np.argmax(dg[:nL])] = False; keep[nL+np.argmax(dg[nL:n])] = False
        E = E[:, keep]; sc = 1/np.sqrt(dg[keep]); E = (E @ sp.diags(sc)).tocsr(); CE = np.asarray((E.T @ C.T)).T
        Q, _ = sl.qr(CE.T, mode='full'); s.E = E; s.Q = Q[:, CE.shape[0]:]; s.nz = s.Q.shape[1]; s.C = C
        s.crank = np.linalg.matrix_rank(CE)
    def lin(s, A):
        """拘束の空間の上の行列（対角で尺度して分解）"""
        B = s.Q.T @ ((s.E.T @ A @ s.E) @ s.Q); B = .5*(B+B.T); t = 1/np.sqrt(np.diag(B)); F = sl.cho_factor(B*t[:, None]*t)
        def solve(bz, n=3):
            x = t.reshape(-1, *[1]*(bz.ndim-1))*sl.cho_solve(F, t.reshape(-1, *[1]*(bz.ndim-1))*bz)
            for _ in range(n):
                r = bz-s.Zt(A @ s.Zy(x)); x = x+t.reshape(-1, *[1]*(bz.ndim-1))*sl.cho_solve(F, t.reshape(-1, *[1]*(bz.ndim-1))*r)
            return x
        return solve
    def Zy(s, z): return s.E @ (s.Q @ z)
    def Zt(s, r): return s.Q.T @ (s.E.T @ r)
    def bad(s, al, px, py):
        i, k, _, _ = loc(s.N, px, py); r = np.arange(-2, 4)
        return ~np.all(s.dof[al][((i[:, None]+r) % s.N)[:, :, None], ((k[:, None]+r) % s.N)[:, None, :]], axis=(1, 2))

def mid(N, y, al, x, tau, S=None, chk=None):
    """陰の中点則"""
    X = x+tau*vel(N, y, al, x[:, 0], x[:, 1])
    for it in range(60):
        m = .5*(x+X); Xn = x+tau*vel(N, y, al, m[:, 0], m[:, 1]); d = np.abs(Xn-X).max(); X = Xn
        if d < 8e-16: break
    if d >= 8.9e-16: raise RuntimeError('中点則が線に届かない %g' % d)
    if S is not None: chk.append(int(S.bad(al, m[:, 0], m[:, 1]).sum()))
    return X

# ---------- 8 節：Θ ----------
class Trig:
    """等間隔 n 点の三角補間（番号 p ∈ [0,n)）。細かい等間隔の点の上の Taylor の表で評価する"""
    OS, OR = 8, 9
    def __init__(s, f):
        n = len(f); s.n = n; F = np.fft.fft(f)/n; k = np.fft.fftfreq(n, 1/n); m = n*s.OS; s.m = m; s.T = []
        G = np.zeros(m, complex); G[k.astype(int) % m] = F
        if n % 2 == 0: G[-(n//2) % m] = F[n//2]/2; G[n//2] = F[n//2]/2
        km = np.fft.fftfreq(m, 1/m); s.km = km; s.G = G; fac = 1.
        for q in range(s.OR+3):
            s.T.append(np.fft.ifft(G*(2j*np.pi*km/m)**q)*m);
        s.T = np.array(s.T).T; s.real = np.isrealobj(f)
        if s.real: s.T = s.T.real
    def __call__(s, p, d=0):
        """番号 p での d 階（p について）"""
        z = p*s.OS; j = np.rint(z).astype(int); t = z-j; A = s.T[j % s.m]; o = A[:, d+s.OR-1].copy()
        for q in range(s.OR-1, 0, -1): o = o*t/q+A[:, d+q-1]
        return o*float(s.OS)**d

def gap(Z, cut1):
    """Γ* の標本ごとの、法線に沿った Γ(c₁) までの符号つきの距離"""
    n = Z.n; p = np.arange(n, dtype=float); X = Z(p); D = Z(p, 1); nn = -1j*D/np.abs(D)
    Nc = cut1.Nc; sg = np.arange(16*Nc)/16.; Y = cut1.pt(sg); _, i = cKDTree(Y).query(np.stack([X.real, X.imag], 1)); s = sg[i]; e = np.zeros(n)
    for _ in range(20):
        Y = cut1.pt(s % Nc); Y1 = cut1.pt(s % Nc, 1); r = Y[:, 0]+1j*Y[:, 1]-X-e*nn; t = Y1[:, 0]+1j*Y1[:, 1]
        # r + t ds − n de = 0
        cr = lambda a, b: a.real*b.imag-a.imag*b.real
        ds = -cr(r, nn)/cr(t, nn); de = cr(r, t)/cr(nn, t); s = s+ds; e = e+de
        if np.abs(de).max() < 1e-15 and np.abs(ds).max() < 1e-13: break
    return e

def theta(samples, X, cut1, W, line, log):
    z = samples[:, 0]+1j*samples[:, 1]; q = X[:, 0]+1j*X[:, 1]; n = len(z); p = np.arange(n, dtype=float); hist = []
    for it in range(7):
        Z = Trig(z); e = gap(Z, cut1); sp_ = np.abs(Z(p, 1)); eb = np.sum(e*sp_)/np.sum(sp_)
        g = np.abs(e if OPT['theta_max'] == 'gap' else e-eb).max(); hist.append(g)
        if g <= line or it == 6: break
        k = np.fft.fftfreq(n, 1/n); F = np.fft.fft((e-eb)*sp_); F[0] = 0; F[n//2] = 0; k[0] = 1
        Eh = F/(2j*np.pi*k/n); Eh[0] = 0; E = np.fft.ifft(Eh).real
        if OPT['theta_mean'] == 'arc': E = E-np.sum(E*sp_)/np.sum(sp_)
        TE = Trig(E); Te = Trig(e-eb)
        sub = np.stack([z.real, z.imag], 1)[::4]; T = cKDTree(sub)
        def field(w, p0):
            pp = p0
            for _ in range(8):
                r = Z(pp)-w; D = Z(pp, 1); D2 = Z(pp, 2); f = (r*D.conj()).real; dp = -f/((D*D.conj()).real+(r*D2.conj()).real); pp = pp+dp
                if np.abs(dp).max() < 1e-12: break
            D = Z(pp, 1); a = np.abs(D); t = D/a; nn = -1j*t; d = ((w-Z(pp))*nn.conj()).real; D2 = Z(pp, 2)
            ka = (D.conj()*D2).imag/a**3; on = np.abs(d) < W; u = 1-(d/W)**2
            ch = np.where(on, u**3, 0); c1 = np.where(on, 3*u**2*(-2*d/W**2), 0)
            en = TE(pp, 1)/a if OPT['theta_e'] == 'rot' else Te(pp)
            return en*ch/(1+ka*d)*nn-TE(pp)*c1*t, pp
        def move(w):
            dd, i = T.query(np.stack([w.real, w.imag], 1), distance_upper_bound=1.2*W); on = np.isfinite(dd); w0 = w[on]; pp = 4.*i[on]
            v, pp = field(w0, pp); Y = w0+v
            for _ in range(40):
                v, pp = field(.5*(w0+Y), pp); Yn = w0+v; ch = np.abs(Yn-Y).max(); Y = Yn
                if ch < 1e-15: break
            out = w.copy(); out[on] = Y; return out
        q = move(q); z = move(z)
    log.append(hist)
    if OPT['theta_on'] and hist[-1] > line: raise RuntimeError('Θ が線に届かない %s' % hist)
    return np.stack([q.real, q.imag], 1)

# ---------- 10 節：試験の問題 ----------
class Prob:
    k = 2*np.pi; nu = .01; R = .26; ctr = (.5473, .5119)
    def __init__(s, rhoL=.01, muL=.01, gam=.1):
        s.rho = (rhoL, 1.); s.mu = (muL, .01); s.gam = gam; s.n = 1024
        th = 2*np.pi*np.arange(s.n)/s.n; s.z = np.concatenate([s.ctr[0]+s.R*np.cos(th), s.ctr[1]+s.R*np.sin(th)]); s.t = 0.
    def amp(s, t): return np.exp(-2*s.nu*s.k**2*t)
    def u(s, t, x, y):
        a = s.amp(t); k = s.k; return np.stack([a*np.sin(k*x)*np.cos(k*y), -a*np.cos(k*x)*np.sin(k*y)], -1)
    def track(s, t):
        if t > s.t:
            f = lambda tt, z: s.u(tt, z[:s.n], z[s.n:]).T.ravel()
            s.z = solve_ivp(f, (s.t, t), s.z, method='DOP853', rtol=1e-13, atol=1e-15).y[:, -1]; s.t = t
        return s.z[:s.n]+1j*s.z[s.n:]
    def load(s, t, N, wK):
        """厳密な界面の上の荷重 ∮([t]_ex + γκn)·{v}_w ds"""
        Z = Trig(s.track(t)); n = s.n; p = np.arange(n+1.); X = Z(p); br = [p]
        for f in (np.real, np.imag):
            a = np.floor(f(X)*N);
            for j in np.flatnonzero(a[:-1] != a[1:]):
                for L in range(int(min(a[j], a[j+1]))+1, int(max(a[j], a[j+1]))+1):
                    lo, hi = float(j), j+1.; up = f(X[j+1]) > f(X[j])
                    for _ in range(50):
                        m = .5*(lo+hi); g = f(Z(np.array([m])))[0]*N > L
                        if g == up: hi = m
                        else: lo = m
                    br.append(np.array([.5*(lo+hi)]))
        b = np.unique(np.concatenate(br)); g, w = gauss(6); pp = (b[:-1, None]+np.diff(b)[:, None]*g).ravel(); W = (np.diff(b)[:, None]*w).ravel()
        X = Z(pp); D = Z(pp, 1); D2 = Z(pp, 2); a = np.abs(D); nn = -1j*D/a; ka = (D.conj()*D2).imag/a**3; x, y = X.real, X.imag; k = s.k; A = s.amp(t)
        Q = .25*A*A*(np.cos(2*k*x)+np.cos(2*k*y)); d = 2*(s.mu[0]-s.mu[1])*A*k*np.cos(k*x)*np.cos(k*y)
        q = (s.rho[1]-s.rho[0])*Q+s.gam*ka; F = [q*nn.real+d*nn.real, q*nn.imag-d*nn.imag]; out = np.zeros(2*N*N+2)
        for al in (0, 1):
            U, V = velmat(N, al, x, y); out += wK[al]*(U.T @ (W*a*F[0])+V.T @ (W*a*F[1]))
        return out
    def curve0(s, Nc):
        th = 2*np.pi/Nc; g, w = gauss(20); hat = 0.
        for j in range(-3, 3): hat += np.sum(w*np.cos(th*(j+g))*(bas(g)[:, 2-j]))
        k = np.arange(Nc); return np.stack([s.ctr[0]+s.R*np.cos(th*k)/hat, s.ctr[1]+s.R*np.sin(th*k)/hat], 1)

# ---------- 7 節：1 歩 ----------
class Run:
    CQ = .01; W = .08
    def __init__(s, N, prob=None):
        s.N = N; s.h = 1/N; s.Nc = 2*N//3; s.pr = prob or Prob(); s.tau = 1.8*s.h**2; s.nstep = int(round(.075/s.tau)); assert abs(s.nstep*s.tau-.075) < 1e-14
        r = s.pr.rho; s.wK = (r[0]/(r[0]+r[1]), r[1]/(r[0]+r[1])); s.line = s.CQ*s.tau*s.h**4
        s.c = s.pr.curve0(s.Nc); s.A0 = area(s.c); s.S = s.space(s.c); s.t = 0.; s.n = 0
        pts, _, _ = quad(s.S.cut, 6, 24, OPT['init_ns']); F = [s.pr.u(0., p[0], p[1]) for p in pts]
        s.y = s.S.Zy(s.S.lin(assemble(N, pts, r))(s.S.Zt(rhs(N, pts, r, F)))); s.log = {}
    def space(s, c): return Space(c, s.N, s.pr.rho, s.pr.mu, s.wK)
    def fixarea(s, v, d):
        lam = 0.; Ad = area(unv(d))
        for _ in range(8):
            c = unv(v+lam*d); r = area(c)-s.A0
            if r == 0: break
            lam -= r/(gradA(c) @ d)
        return v+lam*d, lam
    def step(s):
        N, tau, rho, S0, y0, c0 = s.N, s.tau, s.pr.rho, s.S, s.y, s.c; log = {}; bad = []
        ct = unv(vec(c0)+.5*tau*(S0.K @ y0)); Sm = s.space(ct)
        pts, _, _ = quad(S0.cut, 12, 24, 9); aw = pts[0][2].sum(); log['area'] = aw/area(c0)-1; log['sumw'] = aw+pts[1][2].sum()-1
        x = [np.stack(p[:2], 1) for p in pts]; w = [p[2] for p in pts]
        yx = [vel(N, y0, al, *x[al].T) for al in (0, 1)]
        Xh = [mid(N, y0, al, x[al], .5*tau, S0, bad) for al in (0, 1)]
        ph = [(Xh[al][:, 0], Xh[al][:, 1], w[al]) for al in (0, 1)]
        bad += [int(Sm.bad(al, *Xh[al].T).sum()) for al in (0, 1)]
        A = assemble(N, ph, rho)+.5*tau*Sm.Avisc; tm = s.t+.5*tau; k = s.pr.k
        fp = Sm.pts if OPT['load_pts'] == 'mid' else ph
        f = rhs(N, fp, (2*k*k*(s.pr.mu[0]-rho[0]*s.pr.nu), 0), [s.pr.u(tm, fp[0][0], fp[0][1]), None])+s.pr.load(tm, N, s.wK)
        b = Sm.Zt(rhs(N, ph, rho, yx)+.5*tau*f); sol = Sm.lin(A); z0 = sol(b); KZ = (Sm.E.T @ Sm.K.T).T @ Sm.Q
        KZ = np.asarray(KZ); R = sol(KZ.T); k0 = KZ @ z0; H = KZ @ R; v0 = vec(c0); d = Sm.d; q = -.5*tau*s.pr.gam
        def force(v):
            nm = gradA(unv(.5*(v0+v))); g = gbar(c0, unv(v)); return g-nm*(d @ g)/(nm @ d)
        def phi(v): return s.fixarea(v0+tau*(k0+q*(H @ force(v))), d)
        v, _ = phi(v0+tau*k0); m = len(v); de = 1e-6*s.pr.R; J = np.eye(m)
        for j in range(m):
            e = np.zeros(m); e[j] = de; J[:, j] -= (phi(v+e)[0]-phi(v-e)[0])/(2*de)
        Ji = np.linalg.inv(J)
        for it in range(20):
            r = v-phi(v)[0]
            if np.abs(r).max() <= min(1e-13*s.pr.R, s.line) and it > 1: break
            v = v-Ji @ r
        else: raise RuntimeError('曲線の Newton が届かない %g' % np.abs(r).max())
        ym = Sm.Zy(z0+q*(R @ force(v))); c1, lam = s.fixarea(v0+tau*(Sm.K @ ym), d); c1 = unv(c1); log['newton'] = (it, float(np.abs(vec(c1)-v).max())); log['lam'] = lam
        S1 = s.space(c1); X = [mid(N, ym, al, x[al], tau, Sm, bad) for al in (0, 1)]
        nth = 64*s.Nc; g0 = S0.cut.pt(np.arange(nth)*s.Nc/nth); log['theta'] = []
        if OPT['theta_on']:
            X = [theta(mid(N, ym, al, g0, tau), X[al], S1.cut, s.W, s.line/(2*np.sqrt(2*np.pi*s.pr.R)), log['theta']) for al in (0, 1)]
        bad += [int(S1.bad(al, *X[al].T).sum()) for al in (0, 1)]
        p1 = [(X[al][:, 0], X[al][:, 1], w[al]) for al in (0, 1)]
        G = [2*vel(N, ym, al, *Xh[al].T)-yx[al] for al in (0, 1)]
        y1 = S1.Zy(S1.lin(assemble(N, p1, rho))(S1.Zt(rhs(N, p1, rho, G))))
        if sum(bad): raise RuntimeError('bad_w %s' % bad)
        if abs(log['area']) > 1e-9: raise RuntimeError('面積 %g' % log['area'])
        log['K'] = (Sm.Kres, int(Sm.Krank), int(Sm.crank), Sm.nz); s.ym, s.ct = ym, ct
        s.c, s.S, s.y = c1, S1, y1; s.n += 1; s.t = s.n*tau; return log
    def err(s):
        """厳密な速度との差（自分の空間の点。L2・最大）"""
        e2 = 0; mx = 0
        for al in (0, 1):
            x, y, w = s.S.pts[al]; d = vel(s.N, s.y, al, x, y)-s.pr.u(s.t, x, y); e2 += np.sum(w[:, None]*d**2); mx = max(mx, np.abs(d).max())
        return np.sqrt(e2), mx

if __name__ == '__main__':
    import sys, time, json, os
    N, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    for a in sys.argv[4:]:
        k, v = a.split('='); assert k in OPT; OPT[k] = type(OPT[k])(v) if not isinstance(OPT[k], bool) else v == '1'
    os.makedirs(out, exist_ok=True); r = Run(N); n = n or r.nstep; sv = lambda: np.savez(os.path.join(out, 's_%03d.npz' % r.n), c=r.c, y=r.y, t=r.t, N=N, dof=r.S.dof)
    sv(); print(json.dumps(dict(N=N, tau=r.tau, M=r.nstep, A0=r.A0, opt=OPT, nin=r.S.nin, nz=r.S.nz)), flush=True); print(0, r.err(), flush=True)
    for i in range(n):
        t0 = time.time(); L = r.step(); sv(); print(r.n, '%.1fs' % (time.time()-t0), r.err(), L, flush=True)
