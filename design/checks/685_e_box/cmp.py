import numpy as np
z = np.load('n24.npz'); h = 1/24; band = np.stack([z['band%02d' % n] for n in range(24)])
for p in 'LH':
    for nm in ('D-M', 'M'):
        q = np.stack([z['D%s%02d' % (p, n)] - z['M%s%02d' % (p, n)] if nm == 'D-M' else z['M%s%02d' % (p, n)] for n in range(24)]); c = np.cumsum(q, 0)
        act = np.stack([z['D%s%02d' % (p, n)] for n in range(24)]).any(0)
        print(p, nm, 'partial sums: max %.2e | F(T) %.2e | max_t F %.2e | rms over active boxes: max_t %.2e | one step max %.2e' % (np.abs(c).max(), h*np.sqrt((c[-1]**2).sum()), max(h*np.sqrt((x**2).sum()) for x in c), max(np.sqrt((x[act]**2).mean()) for x in c), np.abs(q).max()))
    big = np.cumsum(np.stack([z['D%s%02d' % (p, n)] - z['M%s%02d' % (p, n)] for n in range(24)]), 0); n, d, e = np.unravel_index(np.abs(big).argmax(), big.shape); print('  largest partial sum at step %d comp %d box i=%d j=%d' % (n, d, e % 24, e // 24))
print('--- 192-point values')
for p in 'LH':
    q = np.stack([z['H%s%02d' % (p, n)] for n in range(24)]); c = np.cumsum(q, 0); c0 = np.cumsum(np.stack([z['D%s%02d' % (p, n)] - z['M%s%02d' % (p, n)] for n in range(24)]), 0)
    print(p, 'D-M(192) partial max %.2e | one step max %.2e | F(T) %.2e | max change of partial sums 96->192 %.2e' % (np.abs(c).max(), np.abs(q).max(), h*np.sqrt((c[-1]**2).sum()), np.abs(c - c0).max()))
