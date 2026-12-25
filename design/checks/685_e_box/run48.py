import sys, os, numpy as np, time
sys.argv = ['box.py', 'x']; src = open('box48.py').read().split("if __name__ == '__main__':")[0]
exec(src); PHS = ('L',); M = 96
os.makedirs('s48', exist_ok=True)
for n in range(*(int(a) for a in os.environ['STEPS'].split(':'))):
    f = 's48/%02d.npz' % n
    if os.path.exists(f): continue
    t = time.time(); a, band, chk = step(n, None, 6, 4); b = step(n, None, 10, 4)[0]
    np.savez(f + '.tmp.npz', D=a['L'][0], M=a['L'][1], H=b['L'][0] - b['L'][1]); os.replace(f + '.tmp.npz', f)
    print(n, 'sum M %.1e %.1e | change 6->10 %.2e | badw %.1e' % (*a['L'][1].sum(1), np.abs(a['L'][0] - a['L'][1] - (b['L'][0] - b['L'][1])).max(), chk['badw']), '%.0fs' % (time.time() - t), flush=True)
h = 1./48
for nm, m in (('T/3', 32), ('2T/3', 64), ('T', 96)):
    if not all(os.path.exists('s48/%02d.npz' % n) for n in range(m)): continue
    d = [np.load('s48/%02d.npz' % n) for n in range(m)]; t = sum(x['D'] - x['M'] for x in d); th = sum(x['H'] for x in d[::-1]); F = h*np.sqrt((t**2).sum()); f = h*np.sqrt(((t - th)**2).sum())
    print('F light %s N=48 = %.3e | floor f %.2e | one-step max %.2e' % (nm, F, f, max(np.abs(x['D'] - x['M']).max() for x in d)))
