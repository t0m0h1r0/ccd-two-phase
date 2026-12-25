import os, numpy as np, sys
N = 48; h = 1/N
def curve(c, m=8192):
    n = len(c); sys.path.append(os.environ['BADIR']); from curve import evalz; return evalz(c, np.arange(m)*n/m)
for r in ('P0', 'S1', 'S2'):
    out = [r]
    for f in ('s_000', 'st_001', 's_001'):
        z = np.load('%s/%s/%s.npz' % (os.environ['DIAG'], r, f)); c = z['cm' if f == 'st_001' else 'c1']; w = curve(c)
        for i, j in ((15, 30), (15, 29)):
            p = complex(i*h, j*h); d = np.abs(w - p).min(); px, pz = w.real, w.imag; inside = False
            for a0, b0, a1, b1 in zip(px, pz, np.roll(px, -1), np.roll(pz, -1)):
                if (b0 > p.imag) != (b1 > p.imag) and p.real < a0 + (p.imag - b0)*(a1 - a0)/(b1 - b0): inside = not inside
            out.append('%s(%d,%d) %+.3fh' % (f, i, j, (-d if inside else d)/h))
    print(' '.join(out))
