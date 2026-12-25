import sys, os, numpy as np, time
sys.argv = ['box.py', 'x']; src = open('box_ym.py').read().split("if __name__ == '__main__':")[0]
exec(src); PHS = ('L',); tag = 'ym%d' % N; os.makedirs(tag, exist_ok=True)
a0, a1 = (int(v) for v in os.environ['STEPS'].split(':'))
for n in range(a0, a1):
    f = '%s/%02d.npz' % (tag, n)
    if os.path.exists(f): continue
    t = time.time(); a, band, chk = step(n, None, 6, 4); extra = {}
    if n in (0, 7, 14): b = step(n, None, 10, 4)[0]; extra['H'] = b['L'][0] - b['L'][1]
    np.savez(f + '.tmp.npz', D=a['L'][0], M=a['L'][1], **extra); os.replace(f + '.tmp.npz', f)
    print(n, 'sum M %.1e %.1e | badw %.1e %s' % (*a['L'][1].sum(1), chk['badw'], '| change 6->10 %.2e' % np.abs(a['L'][0] - a['L'][1] - extra['H']).max() if extra else ''), '%.0fs' % (time.time() - t), flush=True)
h = 1./N; m3 = {36: 18, 48: 32}[N]
for nm, m in (('T/3', m3), ('2T/3', 2*m3)):
    if not all(os.path.exists('%s/%02d.npz' % (tag, n)) for n in range(m)): continue
    d = [np.load('%s/%02d.npz' % (tag, n)) for n in range(m)]; F = h*np.sqrt((sum(x['D'] - x['M'] for x in d)**2).sum()); F1 = h*np.sqrt(((d[0]['D'] - d[0]['M'])**2).sum())
    print('F stage-field light N=%d %s = %.4e | F/(steps*F1) %.3f | F1 %.3e' % (N, nm, F, F/(m*F1), F1))
