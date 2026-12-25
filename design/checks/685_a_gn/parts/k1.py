# R-independent part of one step of version 21 (paper candidate; isolated prototype, not the method in use): the overlap pieces of the map Theta o Psi and the mass balance per cell.
# Pieces, map and Theta: the record scripts vo/tile4.py, th.py (unchanged). Prescribed smooth velocity, no flow solve. Artificial circle r = 48/(2 pi) = 7.64 (48 nodes: the node set is its own mirror image, so that the cells cut in x-order and in y-order use one and the same Theta; its stream function starts from the same value).
# (1) for every NEW cell: sum of the overlap weights = area of the new phase in the cell, the area from the boundary integral of the clipped curve (independent of the pieces)
# (2) mass balance: m_new(C) - m_old(C) + (net outflow through the 4 faces) = 0, one flux per face, corner transfers through one intermediate cell (the same for both sides)
# (3) total mass; (4) uniform flow: momentum flux = U * mass flux (the transported part only)
# usage (inside vo/): k1.py <theta 0|1> <vortex 0|1>
import sys, os, time, json, numpy as np
sys.path.insert(0, os.getcwd()); A = sys.argv[1:]; sys.argv = sys.argv[:1]
import v2, v4, tile4, tile, th
from v4 import *
TH_, VO = int(A[0]), int(A[1]); N = 24; D = 1.8/N; k = 2*np.pi/N; Ph_ = v4.PL[0][1].__class__; RR = 48/(2*np.pi) + 1e-9; ph = Ph_((.37, .21), RR, True)
class G_: pass
g = G_(); g.ph = ph; g.ct = (0, 7); v = tile.Vel(-1., 1., k if VO else 0., .5, 7.75, k*k if VO else 0., None); aw = lines(g, N, D, (-1, 1), 2) if TH_ else None; TH = thetas(g, N, D, v, aw); tile4.reset(); t0 = time.time(); one = None
if TH_:
    Ta, Tb = TH[False, 'old'][1], TH[True, 'old'][1]; z = np.linspace(-1.4, 1.4, 9); d_ = Ta.E(z) + Tb.E(np.pi/2 - z); Tb.E.c[:, 0] -= d_.mean(); q_ = np.random.default_rng(1).uniform(-3, 3, 4000); r_ = RR + np.random.default_rng(2).uniform(-2.2, 2.2, 4000); x_, y_ = ph.c[0] + r_*np.cos(q_), ph.c[1] + r_*np.sin(q_); a_ = Ta.fwd(*TH[False, 'old'][0].fwd(x_, y_)); b_ = Tb.fwd(*TH[True, 'old'][0].fwd(y_, x_)); one = float(max(np.abs(a_[0] - b_[1]).max(), np.abs(a_[1] - b_[0]).max()))
def moved():                                  # the new curve = circle + D (corrected spline); without Theta: the image of the circle under Psi
    psi, T = TH[False, 'old']; return th.make(ph, v, D, *(aw or (1., 2.)), 'old')
psi, T, c0, c1 = moved(); g12, w12 = np.polynomial.legendre.leggauss(12); g12, w12 = (g12 + 1)/2, w12/2
def curve(q):                                 # point and derivative of the new boundary
    if TH_: c = c1(q); return c[0], c[1]
    p, d = c0(q)[:2]; X, Y, J = psi.fwd(p[:, 0], p[:, 1], True); return np.stack([X, Y], -1), np.einsum('pij,pj->pi', J, d)
Q = np.linspace(-np.pi, np.pi, 64*50 + 1); PQ = curve(Q)[0]
def crossings():
    o = {}
    for a in (0, 1):
        for l in range(int(np.floor(PQ[:, a].min())), int(np.ceil(PQ[:, a].max())) + 1):
            f = PQ[:, a] - l; r = []
            for i in np.nonzero((f[:-1] < 0) != (f[1:] < 0))[0]:
                lo, hi = Q[i], Q[i + 1]; q = lo - f[i]*(hi - lo)/(f[i + 1] - f[i])
                for _ in range(8):
                    p, d = curve(np.array([q])); s = (p[0, a] - l)/d[0, a]; q -= s
                    if abs(s) < 1e-15: break
                r.append(q)
            o[a, l] = r
    return o
def kinks():                                  # parameters where the midpoint of Psi lies on a grid line (jumps of the third derivative of the velocity)
    M = lambda q: np.stack(psi.mid(*c0(q)[0].T), -1); m = M(Q); r = []
    for b in (0, 1):
        for i in np.nonzero(np.floor(m[:-1, b]) != np.floor(m[1:, b]))[0]:
            l = max(np.floor(m[i, b]), np.floor(m[i + 1, b])); lo, hi = Q[i], Q[i + 1]; f0 = m[i, b] - l
            for _ in range(60):
                q = .5*(lo + hi); f = M(np.array([q]))[0, b] - l
                if (f < 0) == (f0 < 0): lo = q
                else: hi = q
            r.append(q)
    return r
KN = [] if TH_ else kinks()
X_ = crossings(); kn = [-np.pi, np.pi] + [i*2*np.pi/c1.n for i in range(-c1.n, c1.n + 1) if abs(i*2*np.pi/c1.n) < np.pi]; br = np.unique(np.concatenate([kn, KN] + [r for r in X_.values() if r])); br = br[np.concatenate([[True], np.diff(br) > 1e-14])]
q = (br[:-1, None] + np.diff(br)[:, None]*g12).ravel(); w = (np.diff(br)[:, None]*w12).ravel(); P, dP = curve(q)
def quad(x0, y0): return float(np.sum(w*np.where(P[:, 1] < y0, dP[:, 1], 0.)*np.minimum(P[:, 0], x0)))   # area of phase with x < x0, y < y0 (boundary integral of the clipped curve)
def area_new(C): i, j = C; return quad(i + 1, j + 1) - quad(i, j + 1) - quad(i + 1, j) + quad(i, j)
cells = [(i, j) for i in range(-9, 10) for j in range(-9, 10) if ph.meets(i, j)]; a = {}; mom = {}; old = {}; oneside = 0
for K in cells:
    sw = abs(K[0] + .5 - ph.c[0]) > abs(K[1] + .5 - ph.c[1]); p = swap(ph) if sw else ph; kk = (K[1], K[0]) if sw else K; vv = v.swap() if sw else v; band = not all(ph.full(K[0] + x, K[1] + y) for x in (-1, 0, 1) for y in (-1, 0, 1)); ps, T_ = TH[sw, 'old']; t = tile4.Tile(p, kk, D, vv, 'old', band, ps, T_ if TH_ else None); r = t.rule(N)
    old[K] = ph.pts(*K, 0.)[2].sum() if not ph.full(*K) else 1.
    if r is None: oneside += 1; continue
    X, Y = t.fwd(r[0], r[1]); X, Y = (Y, X) if sw else (X, Y)
    for c in set(zip(np.floor(X).astype(int), np.floor(Y).astype(int))): m = (np.floor(X) == c[0]) & (np.floor(Y) == c[1]); c = (int(c[0]), int(c[1])); a[K, c] = a.get((K, c), 0.) + float(r[2][m].sum())
new = {}; src = {}; F = {}; far = 0
for (K, c), m in a.items(): new[c] = new.get(c, 0.) + m; src[K] = src.get(K, 0.) + m
def face(c, d, m):                            # flux through the face between the edge neighbours c -> d, positive from the smaller to the larger
    s = 1. if d > c else -1.; e = (min(c, d), max(c, d)); F[e] = F.get(e, 0.) + s*m
for (K, c), m in a.items():
    dx, dy = c[0] - K[0], c[1] - K[1]; far += max(abs(dx), abs(dy)) > 1
    if (dx, dy) == (0, 0): continue
    if dx and dy: mid = (K[0] + dx, K[1]); face(K, mid, m); face(mid, c, m)
    else: face(K, c, m)
allc = sorted(set(cells) | set(new)); err = {c: abs(new.get(c, 0.) - area_new(c)) for c in allc}; bal = {}
for c in allc: out = sum(f if e[0] == c else -f for e, f in F.items() if c in e); bal[c] = abs(new.get(c, 0.) - old.get(c, 0.) + out)
tot = float(np.sum(w*P[:, 0]*dP[:, 1])); o = dict(same_map=one, theta=TH_, vortex=VO, cells=len(cells), pairs=len(a), pieces=tile4.STAT['pc'], bad=tile4.STAT['bad'], neg=tile4.STAT['neg'], none=oneside, far=int(far), new_cell_vs_curve=max(err.values()), worst=str(max(err, key=err.get)), old_cell=max(abs(src.get(K, 0.) - old[K]) for K in cells), balance=max(bal.values()), total=abs(sum(new.values()) - tot), area_curve=abs(tot - np.pi*RR**2), max_flux=max(abs(f) for f in F.values()), newly_wet=sum(c not in cells for c in new), dried=sum(c not in new for c in cells), gap=float(T.gap) if TH_ else None, secs=time.time() - t0); print(json.dumps(o))
