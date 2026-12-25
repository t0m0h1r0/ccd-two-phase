# Momentum balance of the chain  z -> P0 z -> R P0 z -> (points carried by Theta o Psi) -> P+   of version 21 (paper candidate; isolated prototype, no flow solve, one phase, artificial circle).
# R is an argument: kou R0 | otsu S0 R0 | hei S0 S^m R0 (operators of gcore.py). Every change of the momentum of a cell is written as transfers between cells, routed through faces of wet cells; one flux per face.
#   P0, P+ : the residual r is orthogonal to every basis function and the constants e_1, e_2 are combinations of the basis functions (as VECTOR fields: the ties mix u and v), so r's momentum splits into one zero-sum set per basis function (clause E2)
#   E_K, S : zero-sum transfers inside the patch of K (clause E6) ; transport : pairs (old cell, new cell) (clause E7, w = R P0 z)
# Check: p_new(C) - p_old(C) + net outflow = 0 with p_new from the POINT VALUES (not from the transfers); uniform flow: result U, flux = U * mass flux; z = 0: everything 0.
# usage (inside vo/): k2.py <map: rest|shift|full> [seed]
import sys, os, time, json, numpy as np
H_ = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H_ + '/..', os.getcwd()]; A = sys.argv[1:]; sys.argv = sys.argv[:1]
import v2, v4, tile4, tile, th, gcore as GC, gd3
from v4 import *
MAP = A[0]; N = 24; D = 1.8/N; k = 2*np.pi/N; RR = int(os.environ.get('NODES', 32))/(2*np.pi) + 1e-9; C0 = (.37, .21); WW = int(np.ceil(RR)) + 2; t0 = time.time(); Ph_ = v4.PL[0][1].__class__
def geo(c, nm): v4.PL[:] = [z for z in v4.PL if z[0] != nm] + [(nm, Ph_(c, RR, True), (0, 0), None)]; v4.W_ = WW; return v4.Geo(nm)
g = geo(C0, 'art0'); ph = g.ph; g.vt = {}
V = dict(rest=(0., 0.), shift=(-1., .7), full=(-1., 1.))[MAP]; vel = tile.Vel(V[0], V[1], k if MAP == 'full' else 0., .5, 7.75, k*k if MAP == 'full' else 0., None); g.ct = (0, 7); aw = lines(g, N, D, (-1, 1), 2) if MAP == 'full' else None; TH = thetas(g, N, D, vel, aw); g.ct = (0, 0); tile4.reset()
if aw: z = np.linspace(-1.4, 1.4, 9); TH[True, 'old'][1].E.c[:, 0] -= (TH[False, 'old'][1].E(z) + TH[True, 'old'][1].E(np.pi/2 - z)).mean()
def rules(K):                                 # (old points, new points = overlap points with old labels, landing positions of the new points)
    sw = abs(K[0] + .5 - ph.c[0]) > abs(K[1] + .5 - ph.c[1]); p = swap(ph) if sw else ph; kk = (K[1], K[0]) if sw else K; vv = vel.swap() if sw else vel; band = not all(ph.full(K[0] + a, K[1] + b) for a in (-1, 0, 1) for b in (-1, 0, 1)); o = []
    for sd in ('new', 'old'):
        psi, T = TH[sw, sd]; t = tile4.Tile(p, kk, D, vv, sd, band, psi, T); q = t.rule(N); o.append(None if q is None else ((q[1], q[0], q[2]) if sw else q))
        if sd == 'old' and q is not None: X, Y = t.fwd(q[0], q[1]); o.append((Y, X) if sw else (X, Y))
    return o
pat, sup, T_ = gd3.ks_patches(g, WW); cells = sorted(set(pat) | {q for P in pat.values() for q in P}); assert all(q in T_ for q in cells); Rl, C, one = {}, {}, np.zeros((60, 2)); one[:30, 0] = one[30:, 1] = 1.
assert set(cells) == {(i, j) for i in range(-12, 13) for j in range(-12, 13) if ph.meets(i, j)}
for q in cells:
    a, b, L = rules(q); sc = a[2].sum()/b[2].sum(); Rl[q] = (a, (b[0], b[1], b[2]*sc), L); T = np.hstack([T_[q], one]); bb = [g.basis(q, r[0], r[1]) for r in (a, b)]; C[q] = GC.Cell((q[0] + .5, q[1] + .5), (*a, bb[0]), (*b, bb[1]), (T[:30], T[30:]))
t1 = time.time(); p = GC.Prob(C, pat, ncheck=2); n = p.n; assert n == g.n
unity = max(np.abs(T_[q].sum(1) - 1).max() for q in cells)   # each local edge value of the field with all coefficients 1 is 1: the basis adds up to the constant (1, 1)
# ---- faces and routes between wet cells
F = {}; far = [0]
def face(c, d, m): s = 1. if d > c else -1.; e = (min(c, d), max(c, d)); F[e] = F.get(e, 0.) + s*np.asarray(m, float)
class Net:                                    # shortest route through edge neighbours of a set of wet cells
    def __init__(s, S): s.S = set(S); s.t = {}
    def tree(s, r):
        if r not in s.t:
            o = {r: None}; Q = [r]
            for c in Q:
                for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    e = (c[0] + d[0], c[1] + d[1])
                    if e in s.S and e not in o: o[e] = c; Q.append(e)
            s.t[r] = o
        return s.t[r]
    def send(s, r, c, m):                     # m from r to c
        t = s.tree(r); k_ = 0
        while c != r: face(t[c], c, m); c = t[c]; k_ += 1
        far[0] = max(far[0], k_)
def zero_sum(net, r, d):                      # d[c] = gain of cell c, total zero: everything over r
    for c, m in d.items():
        if c != r and np.any(m): net.send(r, c, m)
    return float(np.abs(sum(d.values())).max())
net0 = Net(cells); res = dict(map=MAP, n=n, cells=len(cells), unity=float(unity)); OK = True
CS = {}
def cst(Tm):                                  # coefficients of the constant fields (1, 0) and (0, 1): sum_e c_e^a phi_e = e_a (phi_e is a vector field; the ties mix u and v)
    if id(Tm) not in CS:
        M = np.vstack([Tm[q] for q in Tm]); sg = np.concatenate([np.r_[np.ones(30), np.zeros(30)] for q in Tm]); o = []
        ok = np.abs(M).max(1) > 0
        for t in (sg, -(1 - sg)): c = np.linalg.lstsq(M[ok], t[ok], rcond=None)[0]; o.append(np.round(c)); assert np.abs(c - o[-1]).max() < 1e-8 and np.abs(M[ok] @ o[-1] - t[ok]).max() < 1e-9
        CS[id(Tm)] = np.stack(o)
    return CS[id(Tm)]
def proj(G_, Tm, pts, w, f, net, cl):         # least squares of the point data f (2 components) on the space; transfers of the residual per basis function
    R_, rh = [], []
    for q in cl:
        B = G_.basis(q, *pts[q]); s = np.sqrt(w[q]); r = [np.linalg.qr(np.hstack([B[a]*s[:, None], (f[q][a]*s)[:, None]]))[1] for a in (0, 1)]; R_ += [np.hstack([r[a][:, :30] @ Tm[q][30*a:30*a + 30], r[a][:, 30:]]) for a in (0, 1)]
    M = np.vstack(R_); d = 1/np.linalg.norm(M[:, :-1], axis=0); y = d*np.linalg.lstsq(M[:, :-1]*d, M[:, -1], rcond=None)[0]; y += d*np.linalg.lstsq(M[:, :-1]*d, M[:, -1] - M[:, :-1] @ y, rcond=None)[0]; out, per, dq = {}, {}, {}
    for q in cl:
        B = G_.basis(q, *pts[q]); out[q] = [B[a] @ (Tm[q][30*a:30*a + 30] @ y) for a in (0, 1)]; dq[q] = -cst(Tm)*sum((B[a]*(w[q]*(f[q][a] - out[q][a]))[:, None]).sum(0) @ Tm[q][30*a:30*a + 30] for a in (0, 1))          # change of the momentum per basis function
    bad = 0.
    for e in range(len(y)):
        dd = {q: dq[q][:, e] for q in cl if np.abs(Tm[q][:, e]).max() > 0}; r = min(dd, key=lambda c: (c[0] - np.mean([k[0] for k in dd]))**2 + (c[1] - np.mean([k[1] for k in dd]))**2); bad = max(bad, zero_sum(net, r, dd))
    return y, out, bad
def chain(z, form, gplus=None):
    global F; F = {}; far[0] = 0; po = {q: np.array([Rl[q][0][2] @ z[q][a] for a in (0, 1)]) for q in cells}; o = {}
    y, u, o['P0 zero-sum'] = proj(g, T_, {q: Rl[q][0][:2] for q in cells}, {q: Rl[q][0][2] for q in cells}, z, net0, cells)
    a_ = np.linalg.lstsq(p.X0, y, rcond=None)[0]; a_ = np.concatenate([a_, [0., 0.]]); al = {q: 1. for q in cells}; Cf = {q: [np.zeros(6), np.zeros(6)] for q in cells}; bad = 0.; wn = {q: Rl[q][1][2] for q in cells}; Bv = {q: [p.B[q][a] @ a_ for a in (0, 1)] for q in cells}; mo = lambda q: np.array([al[q]*Bv[q][a][0] + C[q].M[0] @ Cf[q][a] for a in (0, 1)])
    # E : K gives ell_K(v), the cells of the patch receive E_K v
    new = {q: [c.copy() for c in Cf[q]] for q in cells}
    for K, k_ in p.K.items():
        f = [(k_['W'][a] - np.outer(k_['E'][:, 0], k_['Z'][a][0])) @ a_ for a in (0, 1)]; d = {}
        for q in p.P[K]:
            c = [k_['Q'][q] @ f[a] for a in (0, 1)]; new[q] = [new[q][a] + c[a] for a in (0, 1)]; d[q] = np.array([C[q].M[0] @ c[a] for a in (0, 1)])
        d[K] = d.get(K, 0.) - np.array([(p.Bo[K][a] - p.B[K][a])[0] @ a_ for a in (0, 1)]); bad = max(bad, zero_sum(net0, K, d))
    Cf = new
    for kind, th_ in ((['h', {K: 2*k_['muh'] for K, k_ in p.K.items()}],) if form == 'hei' else ()) + ((['0', {K: 2*k_['s'] for K, k_ in p.K.items()}],) if form in ('hei', 'otsu') else ()):
        na, new = dict(al), {q: [c.copy() for c in Cf[q]] for q in cells}
        for K, k_ in p.K.items():
            if th_[K] == 0: continue
            P, Q = (k_['Ph'], k_['Qh']) if kind == 'h' else (p.P[K], k_['Q']); m = 1 if kind == '0' else 6; f = [sum(Q[q][:, :m].T @ (al[q]*Bv[q][a] + C[q].M @ Cf[q][a]) for q in P) for a in (0, 1)]; d = {}
            for q in P:
                dc = [Cf[q][a] - Q[q][:, :m] @ f[a] for a in (0, 1)]; new[q] = [new[q][a] - th_[K]*dc[a] for a in (0, 1)]; na[q] -= th_[K]*al[q]; d[q] = -th_[K]*np.array([al[q]*Bv[q][a][0] + C[q].M[0] @ dc[a] for a in (0, 1)])
            bad = max(bad, zero_sum(net0, K, d))
        al, Cf = na, new
    o['R zero-sum'] = bad; w_, L_, W_, pt = {}, {}, {}, {}; mass = {}
    for q in cells:                           # point values of R P0 z ; transport of the pieces to the new cells
        x, yy, w = Rl[q][1]; B = g.basis(q, x, yy); mm = GC.mono(x - C[q].c[0], yy - C[q].c[1]); val = [al[q]*(B[a] @ (T_[q][30*a:30*a + 30] @ y)) + mm @ Cf[q][a] for a in (0, 1)]; X, Y = Rl[q][2]; ij = np.stack([np.floor(X), np.floor(Y)], 1).astype(int)
        for c in sorted(set(map(tuple, ij.tolist()))):
            s = (ij == c).all(1); W_.setdefault(c, []).append(w[s]); pt.setdefault(c, []).append((X[s], Y[s])); w_.setdefault(c, []).append([v_[s] for v_ in val]); m = np.array([w[s] @ val[0][s], w[s] @ val[1][s]]); dx, dy = c[0] - q[0], c[1] - q[1]; ms = float(w[s].sum())
            if (dx, dy) != (0, 0):
                mid = [(q[0] + dx, q[1])] if dx and dy else []; r = [q] + mid + [c]
                for e, f_ in zip(r[:-1], r[1:]): face(e, f_, m); mass[min(e, f_), max(e, f_)] = mass.get((min(e, f_), max(e, f_)), 0.) + (1. if f_ > e else -1.)*ms
    nc = sorted(W_); W_ = {c: np.concatenate(v_) for c, v_ in W_.items()}; pt = {c: tuple(np.concatenate([q[i] for q in v_]) for i in (0, 1)) for c, v_ in pt.items()}; w_ = {c: [np.concatenate([q[i] for q in v_]) for i in (0, 1)] for c, v_ in w_.items()}
    if gplus is not None: Gp, Tp = gplus; yp, w_, o['P+ zero-sum'] = proj(Gp, Tp, pt, W_, w_, Net(nc), nc)
    pn = {c: np.array([W_[c] @ w_[c][a] for a in (0, 1)]) for c in nc}; big = max(np.abs(v_).max() for v_ in po.values()) or 1.; e = 0.
    for c in set(nc) | set(cells): e = max(e, np.abs(pn.get(c, 0.) - po.get(c, 0.) + sum((f if k_[0] == c else -f) for k_, f in F.items() if c in k_)).max())
    o.update(cell_balance=float(e/big), total=float(np.abs(sum(pn.values()) - sum(po.values())).max()/max(np.abs(sum(po.values())).max(), big)), route=far[0], change=float(max(np.abs(pn.get(c, 0.) - po.get(c, 0.)).max() for c in set(nc) | set(cells)))); return o, w_, mass
gp = None
if MAP != 'full':                             # the new phase is a circle again: P+ on its own tied space
    c1 = (C0[0] + D*V[0], C0[1] + D*V[1]); g1 = geo(c1, 'art1'); _, _, T1 = gd3.ks_patches(g1, WW); gp = (g1, T1)
print('built %.0fs rules %.0fs smin %.1e sums th0 %.1e hat %.1e' % (time.time() - t0, t1 - t0, p.smin, max(p.sums({K: 2*q['s'] for K, q in p.K.items()}, p.P).values()), max(p.sums({K: 2*q['muh'] for K, q in p.K.items()}, {K: q['Ph'] for K, q in p.K.items()}).values())), flush=True)
rng = np.random.default_rng(int(A[1]) if len(A) > 1 else 0); xy = {q: Rl[q][0][:2] for q in cells}
data = dict(still={q: [0*xy[q][0], 0*xy[q][0]] for q in cells}, uniform={q: [0*xy[q][0] + .8, 0*xy[q][0] - .6] for q in cells}, wave={q: [np.sin(.5*xy[q][0] + .3)*np.cos(.4*xy[q][1]) + .3, np.cos(.3*xy[q][0])*np.sin(.6*xy[q][1] + .2)] for q in cells}, noise={q: [rng.normal(size=len(xy[q][0])), rng.normal(size=len(xy[q][0]))] for q in cells})
for nm, z in data.items():
    for form in ('kou', 'otsu', 'hei'):
        o, w, mass = chain(z, form, gp); good = o['cell_balance'] <= 1e-11 and o['total'] <= 1e-11
        if nm == 'still': o['value'] = max(np.abs(v_).max() for x in w.values() for v_ in x); good &= o['value'] == 0
        if nm == 'uniform': o['value'] = max(max(np.abs(x[0] - .8).max(), np.abs(x[1] + .6).max()) for x in w.values()); o['flux - U mass'] = max(np.abs(f - np.array([.8, -.6])*mass.get(e, 0.)).max() for e, f in F.items()) if F else 0.; good &= o['value'] <= 1e-9 and o['flux - U mass'] <= 1e-9
        OK &= bool(good); print(MAP, nm, form, 'OK' if good else 'NG', ' '.join('%s=%s' % (a, ('%.1e' % v_ if isinstance(v_, float) else v_)) for a, v_ in o.items()), flush=True)
print('unity %.1e n %d cells %d %.0fs' % (unity, n, len(cells), time.time() - t0)); print('TOOLS OK' if OK else 'TOOLS NG'); sys.exit(not OK)
