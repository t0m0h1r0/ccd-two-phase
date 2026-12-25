"""E: reading of the space-order runs (685_e_space/TABLE.md, commit 32aa6134).  env N/NC/M as ta/run.sh.
usage: sp.py tools | sp.py one RUNDIR SHIFT OUT.json | sp.py table DIR"""
import os, sys, json, math, numpy as np
ARGS = sys.argv[1:]
if ARGS[0] != 'table':
    sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']; src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
    from scipy.spatial import cKDTree
R_, DELTA, TE = .26, 1/16, .075
def interface(sh, t):                                   # exact interface at time t as a periodic point cloud
    ctr = (.5473 + sh/N) + 1j*(.5119 + sh/N); z = ctr + R_*np.exp(2j*np.pi*np.arange(1024)/1024); w = D.trace(z, 0., t) if t else z
    F = np.fft.fft(w); G_ = np.zeros(32768, complex); G_[:512] = F[:512]; G_[-512:] = F[-512:]; v = np.fft.ifft(G_)*32
    pts = np.concatenate([np.c_[v.real + a, v.imag + b] for a in (-1, 0, 1) for b in (-1, 0, 1)]); return cKDTree(pts)
def norms(e2, w, m):                                    # normalised local L2 and point maximum of |e| on the points of mask m
    return dict(l2=math.sqrt(float(w[m] @ e2[m])/float(w[m].sum())), max=math.sqrt(float(e2[m].max())), n=int(m.sum()))
def measure(S, y, t, tree, field=None):
    X = {p: S.pts[p] for p in 'LH'}; cut = np.array([i*N + k for i, k in S.cut]); o = {}; part = {}
    for p in 'LH':
        x, z, w = X[p]
        if field is None: u, v, _ = T3.vel(S, p, y, x, z); a, b = D.uref(x, z, t); e2 = (u - a)**2 + (v - b)**2
        else: e2 = field(x, z)**2
        d = tree.query(np.c_[x % 1, z % 1])[0]; isc = np.isin((np.floor(x*N).astype(int) % N)*N + (np.floor(z*N).astype(int) % N), cut)
        part[p] = (e2, w, d > DELTA, (d <= DELTA) | isc)
    part['all'] = tuple(np.concatenate([part[p][i] for p in 'LH']) for i in range(4))
    for p, (e2, w, inner, near) in part.items():
        o[p] = dict(inner=norms(e2, w, inner), near=norms(e2, w, near), whole=norms(e2, w, np.ones(len(w), bool)))
    return o
def one(d, sh, out):
    res = {}
    for j in (1, 2, 3):
        k = M*j//3; t = k*TE/M; z = np.load('%s/s_%03d.npz' % (d, k)); S = RM.space(z['c1'])['S']; res[j] = measure(S, z['y1'], t, interface(sh, t))
    json.dump(res, open(out, 'w'))
FIELDS = dict(M1=[('L', 'inner'), ('H', 'inner')], M2=[(p, r) for p in ('all', 'L', 'H') for r in ('near', 'whole')])
def table(dirn, V=None, quiet=False):
    V = V or {(N_, s): json.load(open('%s/n%d_%s.json' % (dirn, N_, s))) for N_ in (36, 48, 60) for s in ('0', 'p', 'm')}
    out = {}
    for name, line in (('M1', 3.8), ('M2', 1.8)):
        bad = []; n = 0
        for p, reg in FIELDS[name]:
            for nm in ('l2', 'max'):
                for j in ('1', '2', '3'):
                    for s in ('0', 'p', 'm'):
                        e = [V[N_, s][j][p][reg][nm] for N_ in (36, 48, 60)]; sl = [math.log(e[0]/e[1])/math.log(4/3), math.log(e[1]/e[2])/math.log(1.25)]; n += 1
                        if min(sl) < line: bad.append((p, reg, nm, j, s, round(sl[0], 2), round(sl[1], 2)))
        out[name] = (not bad, n, bad)
        if not quiet: print(name, 'pass' if not bad else 'fail', 'fields x placements', n, 'below line', len(bad), bad[:12])
    return out
if __name__ == '__main__':
    if ARGS[0] == 'one': one(ARGS[1], float(ARGS[2]), ARGS[3]); print('done', ARGS[3])
    elif ARGS[0] == 'table': table(ARGS[1])
    else:
        tree = interface(0., 0.); c0 = np.asarray(RM.make_c(NC, ((.5473 - .5)*N, (.5119 - .5)*N), N)); S = RM.space(c0)['S']
        fld = lambda x, z: np.where(np.abs(np.hypot(x - .5473, z - .5119) - R_) > DELTA, 1e-3, 2e-3)
        o = measure(S, None, 0., tree, fld)
        for p in ('L', 'H', 'all'): print('T1', p, 'inner max %.1e l2 %.6e | near max %.1e l2 %.6e (inner 1e-3, near 2e-3 unless a cut cell reaches d > delta)' % (o[p]['inner']['max'], o[p]['inner']['l2'], o[p]['near']['max'], o[p]['near']['l2']), {r: o[p][r]['n'] for r in o[p]})
        x, z, w = S.pts['L']; rad = np.hypot(x - .5473, z - .5119); d = tree.query(np.c_[x, z])[0]; print('T2 distance to circle: max error %.1e' % np.abs(d - np.abs(rad - R_)).max())
        def syn(p_): return {(N_, s): {j: {p: {r: dict(l2=N_**-p_, max=2*N_**-p_) for r in ('inner', 'near', 'whole')} for p in ('L', 'H', 'all')} for j in ('1', '2', '3')} for N_ in (36, 48, 60) for s in ('0', 'p', 'm')}
        for p_ in (4.0, 3.7, 2.0, 1.7):
            r = table(None, syn(p_), quiet=True); print('T3 synthetic h^%.1f: M1 %s (%d), M2 %s (%d)' % (p_, r['M1'][0], r['M1'][1], r['M2'][0], r['M2'][1]))
        v = syn(4.0); v[48, 'p']['2']['L']['inner']['max'] *= 1.2; r = table(None, v, quiet=True); print('T4 one bad value: M1', r['M1'][0], r['M1'][2], '| M2', r['M2'][0])
