"""E: statistics of box.py's n24.npz.  Units: velocity (momentum / (rho_phase h^2)).  Per phase p, component d, box class:
one step: max |q| over boxes and steps, rms over (active box, step); sum to T: max |sum_n q|, rms over active boxes of the sum.  Active box: |D| > 0 in some step.
band: the box support holds a cell crossed by c^n or c^{n+1} (in that step); for the sum to T: band in at least one step."""
import numpy as np
z = np.load('n24.npz'); band = np.stack([z['band%02d' % n] for n in range(24)])
for p in ('L', 'H'):
    D_ = np.stack([z['D%s%02d' % (p, n)] for n in range(24)]); M_ = np.stack([z['M%s%02d' % (p, n)] for n in range(24)])
    for d in range(2):
        act = np.abs(D_[:, d]).max(0) > 0; ever = band[:, d].any(0)
        for nm, q in (('D', D_[:, d]), ('M', M_[:, d]), ('D-M', D_[:, d] - M_[:, d])):
            for cl, s1, sT in (('interior', act & ~band[:, d], act & ~ever), ('band', act & band[:, d], act & ever)):
                v = q[s1]; t = q.sum(0)[sT]; print('%s %s %-3s %-8s | step max %.2e rms %.2e | sum max %.2e rms %.2e | boxes %d' % (p, 'xy'[d], nm, cl, np.abs(v).max(), np.sqrt((v**2).mean()), np.abs(t).max(), np.sqrt((t**2).mean()), sT.sum()))
