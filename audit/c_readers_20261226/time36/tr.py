"""C: second reading of the time-order set at N=36, density 100 (table dc75c9db), from the table text.
Velocity: L2 (quadrature of the 72-step run, per phase) of the difference of two runs' fields. Curve: sqrt(gamma)*||d_s nu||, nu = signed normal offset measured from the 72-step curve."""
import sys, numpy as np
import fastA, r3t as T, r2space as R2
from curve import evalz
D, RM, G = T.D, T.RM, T.G
RUNS = '$A_DIR/cstop/runs'; GAM = 0.1; MS = (9, 18, 36, 72); NS = 4096
def load(d, M, k):
    z = np.load('%s/%s/s_%03d.npz' % (RUNS if not d.startswith('/') else '', d, k)) if not d.startswith('/') else np.load('%s/s_%03d.npz' % (d, k))
    c = z['c1']; return c, z['y1'], RM.space(c)['S']
def field(st, ph, x, yy):
    c, y, S = st; u, v, cols, bad = G.ev(S, ph, x, yy); return (u*y[cols]).sum(1), (v*y[cols]).sum(1), bad
def offset(cf, c):                                   # signed normal offset of curve c from fine curve cf at NS samples of cf
    Nc = len(cf); s = np.arange(NS)*Nc/NS; X = evalz(cf, s); d = evalz(cf, s, 1); n = -1j*d/np.abs(d); t = d/np.abs(d); q = s.copy()
    for _ in range(30):
        e = evalz(c, q) - X; q -= (np.conj(t)*e).real/(np.conj(t)*evalz(c, q, 1)).real
    e = evalz(c, q) - X; assert np.abs((np.conj(t)*e).real).max() < 1e-12 and np.abs(e).max() < .05
    return (np.conj(n)*e).real, np.abs(d), Nc
def slope(nu, speed, Nc):
    dnu = np.fft.ifft(2j*np.pi*np.fft.fftfreq(NS, 1/NS)/Nc*np.fft.fft(nu)).real
    return float(np.sqrt(GAM*np.sum(dnu**2/speed)*Nc/NS))
def diffs(states):
    fine = states[-1]; out = []
    off = [offset(fine[0], st[0]) for st in states]
    vals = {ph: [field(st, ph, *fine[2].pts[ph][:2]) for st in states] for ph in 'LH'}
    for a, b in ((0, 1), (1, 2), (2, 3)):
        row = {}
        for ph in 'LH':
            w = fine[2].pts[ph][2]; ua, va, ba = vals[ph][a]; ub, vb, bb = vals[ph][b]; bad = ba.any(1) if np.ndim(ba) > 1 else ba
            row[ph] = float(np.sqrt(np.sum(w*((ua - ub)**2 + (va - vb)**2))))
            row['bad' + ph] = float(w[bad].sum()) + float(w[bb.any(1) if np.ndim(bb) > 1 else bb].sum())
        row['I'] = slope(off[a][0] - off[b][0], off[a][1], off[a][2]); out.append(row)
    return out
def tool():
    Nc = 24; A = np.stack([G.pphi(np.arange(Nc) - m, Nc) for m in range(Nc)], 1)
    fit = lambda r: np.linalg.solve(A, .5 + .5j + r*np.exp(2j*np.pi*np.arange(Nc)/Nc))
    c0 = fit(.26); c1 = fit(.261)
    nu, sp, n = offset(c0, c1); print('tool circle: offset %.6e..%.6e (0.001), slope %.2e (0)' % (nu.min(), nu.max(), slope(nu, sp, n)))
    R = .26; m = 3; a = 1e-4; th = 2*np.pi*np.arange(NS)/NS; sp = np.full(NS, R*2*np.pi/Nc)
    print('tool mode: %.8e exact %.8e' % (slope(a*np.cos(m*th), sp, Nc), np.sqrt(GAM*np.pi*R)*a*m/R))
def run():
    for p, q in ((1, 3), (2, 3), (1, 1)):
        k = [M*p//q for M in MS]; st = [load('h36_%d' % M, M, kk) for M, kk in zip(MS, k)]; d = diffs(st)
        for key in ('L', 'H', 'I'):
            v = [r[key] for r in d]; print('t=%d/%d %s d %.4e %.4e %.4e r %.3f %.3f' % (p, q, key, *v, v[0]/v[1], v[1]/v[2]), flush=True)
        print('  outside-dof weight max %.1e' % max(r['badL'] + r['badH'] for r in d))
        fl = [load(x, 54, 54*p//q) for x in ('$A_DIR/ta/runs/n36', '$A_DIR/cstop/runs/n36')]
        f0, f1 = fl; o = offset(st[-1][0], f0[0]); o1 = offset(st[-1][0], f1[0]); r = {'I': slope(o[0] - o1[0], o[1], o[2])}
        for ph in 'LH':
            x, yy, w = st[-1][2].pts[ph]; a = field(f0, ph, x, yy); b = field(f1, ph, x, yy); r[ph] = float(np.sqrt(np.sum(w*((a[0] - b[0])**2 + (a[1] - b[1])**2))))
        print('  floor/d3', ' '.join('%s %.1e' % (key, r[key]/d[2][key]) for key in ('L', 'H', 'I')), flush=True)
tool() if sys.argv[1] == 'tool' else run()
