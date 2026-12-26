"""E: the closing row of LINES.md for P3: the start field (exact, t = 0) fitted on the run's curve at T the same way as the start projection; K_geo per side and g = K_geo / K(0). Also the three faces with the largest Delta K^2: distance of their end points to the interface (start, T)."""
import sys, json, math, numpy as np
RUN = sys.argv[1]; sys.argv = ['lad_read.py', RUN]; src = open('lad_read.py').read(); src = src[:src.index("TAU_ = TE/M")]
a = "faces.append((h*val[band], ang[band]))"; assert src.count(a) == 1
src = src.replace(a, "ends = np.array([[complex(xs, zs) for xs, zs in ((XS[i][0], ZS[i][0]), (XS[i][-1], ZS[i][-1]))] for i in range(nf)]); EXTRA.setdefault(p, []).append((MID[band], ends[band], ax)); faces.append((h*val[band], ang[band]))")
EXTRA = {}; exec(src)
z = np.load(RUN + '/s_%03d.npz' % M); cT = z['c1']; c0_ = np.load(RUN + '/s_000.npz')
P = RM.space(cT); S, Z = P['S'], P['Z']; q = G.Pts(cT, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(D.uref(q.p[p][0], q.p[p][1], 0.)) for p in q.p}
y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5)
geo, _ = read(cT, y, TE); EXTRA.clear(); start, _ = read(c0_['c1'], c0_['y1'], 0.); E0 = dict(EXTRA); EXTRA.clear()
st = np.load('%s/st_%03d.npz' % (RUN, M)); end, _ = read(st['cm'], st['ym'], (M - .5)*TE/M); E1 = dict(EXTRA)
for side in ('in', 'out'): print('side %s: K_geo %.3e  K(0) %.3e  g %.3f' % (side, math.sqrt(geo[side][0].sum()), math.sqrt(start[side][0].sum()), math.sqrt(geo[side][0].sum()/start[side][0].sum())))
# largest faces of Delta K^2 (face values at T minus at the start, same grid face)
inn = None
for p, side in zip('LH', ('?', '?')): pass
pp = evalz(c0_['c1'], np.arange(len(c0_['c1'])*256)/256); pT = evalz(cT, np.arange(len(cT)*256)/256)
for side in ('in', 'out'):
    p = [p for p in 'LH' if len(np.concatenate([m for m, _, _ in E1[p]])) == len(end[side][0])][0]
    key = lambda E: {(ax, complex(round(m.real*N, 0) if ax == 0 else math.floor(m.real*N), round(m.imag*N, 0) if ax == 1 else math.floor(m.imag*N))): i for i, (m, ax) in enumerate((m, ax) for M_, _, ax in E[p] for m in M_)}
    k0, k1 = key(E0), key(E1); ends = np.concatenate([e for _, e, _ in E1[p]]); d = np.array([end[side][0][i] - (start[side][0][k0[k]] if k in k0 else 0.) for k, i in sorted(k1.items(), key=lambda kv: kv[1])]); top = np.argsort(d)[::-1][:3]
    print('side %s: top faces share of Delta K^2 %.2f | end distances to interface in cells (start, T): %s' % (side, d[top].sum()/d[d > 0].sum(), [tuple((float(round(np.abs(pp - e).min()*N, 2)), float(round(np.abs(pT - e).min()*N, 2))) for e in ends[i]) for i in top]))
