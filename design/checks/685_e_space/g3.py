"""E: reading of 685_e_space/TABLE_G3.md (interface position and area).  usage (env TADIR, CSRUNS, N60RUN): g3.py"""
import os, sys, json, math, numpy as np
ARGV = sys.argv[1:]; sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']; src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
from curve import evalz, area_quad
from scipy.spatial import cKDTree
CS = os.environ['CSRUNS']; R_ = .26; TE = .075; M = {36: 54, 48: 96, 60: 150}
RUNS = {(100, 36, '0'): CS + '/n36', (100, 48, '0'): CS + '/n48', (100, 60, '0'): os.environ['N60RUN'], (100, 36, 'p'): CS + '/s36p', (100, 36, 'm'): CS + '/s36m', (100, 48, 'p'): CS + '/s48p', (100, 48, 'm'): CS + '/s48m', (100, 60, 'p'): CS + '/s60p', (100, 60, 'm'): CS + '/s60m', (1000, 36, '0'): CS + '/r1000_36', (1000, 48, '0'): CS + '/r1000_48', (1000, 60, '0'): CS + '/r1000_60'}
def dense(w, m=16384):
    F = np.fft.fft(w); G_ = np.zeros(m, complex); n = len(w); G_[:n//2] = F[:n//2]; G_[-(n//2):] = F[-(n//2):]; return np.fft.ifft(G_)*m/n
def trig(w):                                            # trigonometric interpolant of closed-curve samples and its first two derivatives, period 1
    n = len(w); F = np.fft.fft(w)/n; k = np.fft.fftfreq(n, 1/n); F[n//2] = 0
    def f(s, d=0): return np.concatenate([np.exp(2j*np.pi*np.outer(s[i:i+2000], k)) @ (F*(2j*np.pi*k)**d) for i in range(0, len(s), 2000)])
    return f
def foot(f, p, ns=4096):                                # distance from each point to the CURVE: nearest of ns samples, then Newton on the foot of the normal
    sg = np.arange(ns)/ns; q = f(sg); tree = cKDTree(np.c_[q.real, q.imag]); s = sg[tree.query(np.c_[p.real, p.imag])[1]]
    for _ in range(6):
        r = f(s) - p; d1 = f(s, 1); d2 = f(s, 2); s = s - (np.conj(d1)*r).real/(np.abs(d1)**2 + (np.conj(d2)*r).real)
    r = f(s) - p; d1 = f(s, 1); assert np.abs((np.conj(d1)*r).real/np.abs(d1)).max() < 1e-12, 'foot not converged'
    return np.abs(r)
def curve_of(c):
    nc = len(c); return trig(evalz(c, np.arange(64*nc)*nc/(64*nc)))
def measure(d, N, sh, k):
    z = np.load('%s/s_%03d.npz' % (d, k)); c = z['c1']; c0 = np.load(d + '/s_000.npz')['c1']
    ctr = (.5473 + sh/N) + 1j*(.5119 + sh/N); start = ctr + R_*np.exp(2j*np.pi*np.arange(1024)/1024); fe = trig(D.trace(start, 0., k*TE/M[N])); fn = curve_of(c)
    s = (np.arange(4096) + .5)/4096; num = fn(s); sp = np.abs(fn(s, 1)); ex = fe(s); d1 = foot(fe, num); d2 = foot(fn, ex)
    Ac = area_quad(c); A0_ = area_quad(c0)
    return dict(l2=math.sqrt(float(sp @ d1**2)/float(sp.sum())), max=float(max(d1.max(), d2.max())), area=abs(Ac - math.pi*R_**2)/(math.pi*R_**2), cons=abs(Ac - A0_)/A0_)
def tool_rows():                                        # known answers, with the query points shifted along the tangent (not face to face with the samples)
    circ = .5 + .5j + R_*np.exp(2j*np.pi*np.arange(1024)/1024); f = trig(circ); s = (np.arange(4096) + .5)/4096 + 1/3e4; on = f(s); out = on + (on - (.5 + .5j))/R_*1e-6
    print('tool1 points on the curve, shifted along it: max distance %.1e (0)' % foot(f, on).max())
    d = foot(f, out); print('tool2 circle grown by 1e-6: distance %.9e .. %.9e (1e-6)' % (d.min(), d.max()))
    e = .5 + .5j + R_*(1.05*np.cos(2*np.pi*np.arange(1024)/1024) + 1j*.95*np.sin(2*np.pi*np.arange(1024)/1024)); fe = trig(e); u = (np.arange(500) + .37)/500; p = fe(u); t = fe(u, 1); q = p - 1j*t/np.abs(t)*3e-5
    d = foot(fe, q); print('tool3 ellipse, points moved 3e-5 along the normal: distance %.9e .. %.9e (3e-5)' % (d.min(), d.max()))
if __name__ == '__main__':
    tool_rows()
    if ARGV == ['tools']: sys.exit()
    out = {}
    for (r, N, s), d in RUNS.items():
        if not os.path.exists('%s/s_%03d.npz' % (d, M[N])): print('missing', r, N, s); continue
        sh = {'0': 0., 'p': .3, 'm': -.3}[s]
        for j in (1, 2, 3): out['%d_%d_%s_%d' % (r, N, s, j)] = measure(d, N, sh, M[N]*j//3)
    json.dump(out, open('g3.json', 'w'))
    for r, pls in ((100, '0pm'), (1000, '0')):
        for q_ in ('l2', 'max', 'area'):
            bad = []; rows = []; n = 0; fl = []
            for j in (1, 2, 3):
                for s in pls:
                    try: v = [out['%d_%d_%s_%d' % (r, N, s, j)][q_] for N in (36, 48, 60)]
                    except KeyError: continue
                    n += 1
                    if max(v) <= 1e-12: fl.append((s, j)); continue
                    if min(v) <= 1e-12: bad.append(('unreadable', s, j, v)); continue
                    p1 = math.log(v[0]/v[1])/math.log(4/3); p2 = math.log(v[1]/v[2])/math.log(1.25); rows.append((p1, p2))
                    if min(p1, p2) < 1.8: bad.append((s, j, round(p1, 2), round(p2, 2)))
            if rows: print('r=%d %-4s fields %d floor %d | slopes 36-48 %.2f..%.2f 48-60 %.2f..%.2f | below 1.8 or unreadable: %d %s' % (r, q_, n, len(fl), min(a for a, b in rows), max(a for a, b in rows), min(b for a, b in rows), max(b for a, b in rows), len(bad), bad[:6]))
            else: print('r=%d %-4s fields %d floor %d %s' % (r, q_, n, len(fl), bad[:6]))
    for k in ('100_36_0_3', '100_48_0_3', '100_60_0_3'): print(k, {a: '%.3e' % b for a, b in out[k].items()})
    print('largest conservation error %.1e' % max(v['cons'] for v in out.values()))
