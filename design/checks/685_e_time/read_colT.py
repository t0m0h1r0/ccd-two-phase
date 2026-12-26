"""E's reading of series T (#685 8006506563; problem per B 8006564596; columns per A 8006872108).  Fixed before the runs' values.
usage: read_colT.py main24 main36 main48 q12_24 q18_24 q12_36 q18_36 q12_48 q18_48    (log files, one JSON object per line)
       read_colT.py test"""
import json, sys, math, numpy as np
PIECE = np.array([[1/90,-1/20,11/120,-31/360,1/24,-1/120], [2/9,-2/5,2/15,13/72,-1/6,1/24], [8/15,0,-9/20,-1/36,1/4,-1/12], [2/9,2/5,2/15,-5/36,-1/6,1/12], [1/90,1/20,11/120,5/72,1/24,-1/24], [0,0,0,1/360,0,1/120]])   # phi~ on [2-a, 3-a], local variable
def phi(t, d=0):
    t = np.asarray(t, float); j = np.floor(t).astype(int); a = 2 - j; ok = (a >= 0) & (a <= 5); out = np.zeros(t.shape); x = (t - j)[ok]
    out[ok] = (np.stack([math.prod(range(p - d + 1, p + 1))*x**max(p - d, 0) if p >= d else 0*x for p in range(6)], -1)*PIECE[a[ok]]).sum(-1); return out
K = 2*np.pi; NU0 = .01; R = .25; CTR = .60 + .55j; T = .1; GAM = .1; MP = 2048; RLO, RHI = 2.346, 3.066   # lower end widened by B 8007175461 before any value was read (band 2.351 +- 0.005)
RUNS = {24: (16, 32), 36: (24, 72), 48: (32, 128)}                                  # N: (Nc, steps)
def vel(z, t): e = math.exp(-2*NU0*K*K*t); x, y = z.real, z.imag; return e*(np.sin(K*x)*np.cos(K*y) - 1j*np.cos(K*x)*np.sin(K*y))
def adv(z, t0, t1, n=20):
    h = (t1 - t0)/n; t = t0
    for _ in range(n):
        k1 = vel(z, t); k2 = vel(z + h/2*k1, t + h/2); k3 = vel(z + h/2*k2, t + h/2); k4 = vel(z + h*k3, t + h); z = z + h*(k1 + 2*k2 + 2*k3 + k4)/6; t += h
    return z
def basis(s, Nc, d=0):
    s = np.mod(s, Nc); return np.stack([sum(phi(s - m - q*Nc, d) for q in (-1, 0, 1)) for m in range(Nc)], 1)
def dsnu(c, z):
    """sqrt(gamma) |d nu/ds|_{L2(Gamma)}: nu = signed distance along the normal of the exact curve z (samples) to the spline curve c."""
    Nc = len(c); k = np.fft.fftfreq(len(z), 1/len(z)); k0 = k.copy(); k0[len(z)//2] = 0; d = np.fft.ifft(1j*k0*np.fft.fft(z)); sp = np.abs(d); n = -1j*d/sp
    sg = np.arange(0, Nc, 1/64); zc = basis(sg, Nc) @ c; t = sg[np.abs(zc[None, :] - z[:, None]).argmin(1)]; e = np.zeros(len(z))
    for _ in range(30):
        r = basis(t, Nc) @ c - z - e*n; Tn = basis(t, Nc, 1) @ c; det = -(Tn.real*n.imag - Tn.imag*n.real); dt = (-r.real*(-n.imag) + r.imag*(-n.real))/det; de = (Tn.real*(-r.imag) + Tn.imag*r.real)/det; t = t + dt; e = e + de
        if np.abs(dt).max() < 1e-12: break
    assert np.abs(basis(t, Nc) @ c - z - e*n).max() < 1e-10, "normal intersection not found"
    dv = np.fft.ifft(1j*k0*np.fft.fft(e)).real/sp; return math.sqrt(GAM*(dv**2*sp).sum()*2*np.pi/len(z)), float(np.abs(e).max())
def load(path):
    X = [json.loads(l) for l in open(path) if l.startswith('{')]; return [x['head'] for x in X if 'head' in x][0], [x['rec'] for x in X if 'rec' in x and x['rec']['k'] > 0], any('done' in x for x in X)
def quantities(head, recs, N):
    Nc, M = RUNS[N]; tau = T/M; z = CTR + R*np.exp(1j*K*np.arange(MP)/MP); t = 0.; o = dict(q1L=0., q1H=0., q2=0., q3=0.); ratio_dev = 0.; rr = [1e9, -1e9]; s = np.arange(0, Nc, 1/64)
    for r in recs:
        tn = r['k']*tau; z = adv(z, t, tn); t = tn; c = np.array(r['curve'][0]) + 1j*np.array(r['curve'][1]); assert len(c) == Nc
        g = np.abs(basis(s, Nc, 1) @ c)*N; ratio_dev = max(ratio_dev, abs(g.min() - r['ratio'][0]), abs(g.max() - r['ratio'][1])); rr = [min(rr[0], r['ratio'][0]), max(rr[1], r['ratio'][1])]
        o['q1L'] = max(o['q1L'], r['e_L']*r['un_L']); o['q1H'] = max(o['q1H'], r['e_H']*r['un_H']); o['q2'] = max(o['q2'], dsnu(c, z)[0]); o['q3'] += tau*(r['grad_L'] + r['grad_H'])
    o['q3'] = math.sqrt(o['q3']); return o, ratio_dev, rr
def gates(head, recs, done, N, nsteps):
    Nc, M = RUNS[N]; tau = T/M; h = 1/N; bad = []
    want = dict(N=N, Nc=Nc, M=M, r=100.0, mmu=1.0, CASE='tgs', WT='mass', SGM=GAM)
    bad += ['head %s=%r' % (k, head.get(k)) for k, v in want.items() if head.get(k) != v]
    if len(recs) != nsteps or (nsteps == M and not done) or [r['k'] for r in recs] != list(range(1, nsteps + 1)): bad.append('steps %d of %d' % (len(recs), nsteps))
    for name, ok in (('resid', lambda r: r['resid'] <= 1e-10), ('map_res', lambda r: max(r['map_res']) <= 1e-10), ('constraint', lambda r: r['sat'] <= 1e-10), ('bad_w', lambda r: r['bad_w'] == 0),
                     ('rank', lambda r: all(y == 2*Nc - 1 for y in r['rows'])), ('phase area', lambda r: abs(r['mass_L']/r['area'] - 1) <= 1e-9)):
        if not all(ok(r) for r in recs): bad.append(name)
    gate = .1*tau*h**4
    if not all(max(r['q_mid'], r['q_end']) <= gate for r in recs): bad.append('residual q over 0.1 tau h^4')
    if not all(len(r['th_H1']) == 2 and max(r['th_H1']) <= gate for r in recs): bad.append('Theta residual over 0.1 tau h^4')
    return bad
def read(paths):
    Q, unread, outN = {}, {}, []
    for i, N in enumerate((24, 36, 48)):
        head, recs, done = load(paths[i]); bad = gates(head, recs, done, N, RUNS[N][1]); o, dev, rr = quantities(head, recs, N)
        if dev > 1e-8: bad.append('tool: local ratio rebuilt from the coefficients differs by %.1e' % dev)
        q12, q18 = load(paths[3 + 2*i]), load(paths[4 + 2*i]); bad += ['2-step run: ' + b for h_, r_, d_ in (q12, q18) for b in gates(h_, r_, d_, N, 2) if not b.startswith('residual') and not b.startswith('Theta')]
        a, b = quantities(q12[0], q12[1], N)[0], quantities(q18[0], q18[1], N)[0]
        for k in o:
            if not abs(a[k] - b[k]) <= .1*o[k]: bad.append('quadrature %s: 12 vs 18 differ %.1e, quantity %.1e' % (k, abs(a[k] - b[k]), o[k]))
        Q[N] = o; inside = RLO <= rr[0] and rr[1] <= RHI
        print('N %d: ' % N + ' '.join('%s %.4e' % kv for kv in o.items()) + ' | local ratio [%.6f, %.6f]%s' % (rr[0], rr[1], '' if inside else '  OUTSIDE (N)'))
        print('      2-step 12/18 differences: ' + ' '.join('%s %.1e' % (k, abs(a[k] - b[k])) for k in o))
        if bad: unread[N] = bad; print('      UNREADABLE:', bad)
        if not inside: outN.append(N)
        if inside and rr[0] < 2.356: print('      note: local ratio goes below 2.356: (N) then rests on the added band [2.346, 2.356] passing its checks (G and E)')
    words = {}
    for k in ('q1L', 'q1H', 'q2', 'q3'):
        if unread: words[k] = '読めない（門：N %s）' % list(unread); print(k, words[k]); continue
        s1 = math.log(Q[24][k]/Q[36][k])/math.log(1.5); s2 = math.log(Q[36][k]/Q[48][k])/math.log(4/3)
        w = '3.8 以上' if min(s1, s2) >= 3.8 else '3.8 未満' if max(s1, s2) < 3.8 else '読めない（傾きが割れる）'
        if max(s1, s2) > 5.5 or abs(s1 - s2) > 1: w += '・漸近でない'
        words[k] = w; print(k, 'slopes %.3f %.3f ->' % (s1, s2), w)
    ok = not unread and all(w.startswith('3.8 以上') for w in words.values())
    print('all four at least 3.8:', ok, '| (N) left in N =', outN, '|', '定理と矛盾しない（作った解 1 つ・3 格子）' if ok and not outN else '「仮定をそろえて矛盾しない」とは書かない')
# ---- known answers
def arc_nodes(z, Nc):                     # points of the closed curve z (samples) equally spaced in arc length
    k = np.fft.fftfreq(len(z), 1/len(z)); sp = np.abs(np.fft.ifft(1j*k*np.fft.fft(z))); h = 2*np.pi/len(z); S = np.r_[0, np.cumsum((sp + np.roll(sp, -1))/2)*h]
    th = np.interp(S[-1]*np.arange(Nc)/Nc, S, np.arange(len(z) + 1)*h); return np.exp(1j*np.outer(th, k)) @ np.fft.fft(z)/len(z)
def test():
    import tempfile, os, copy
    n = 64; R2 = 2e-6; k = 5; node = np.arange(n)*1.0; th = K*node/n; z = CTR + (R + R2*np.cos(k*th))*np.exp(1j*th); c = np.linalg.solve(basis(node, n), z); v, m = dsnu(c, CTR + R*np.exp(1j*K*np.arange(MP)/MP))
    exact = math.sqrt(GAM)*R2*k/R*math.sqrt(math.pi*R); print('known answer for d nu/ds: got %.6e exact %.6e rel %.1e; max nu %.6e' % (v, exact, v/exact - 1, m))
    def synth(path, N, nsteps, p=4.0, quad=0.0, edit=None, material=False):
        Nc, M = RUNS[N]; tau = T/M; h = 1/N; node = np.arange(Nc)*1.0; z = CTR + R*np.exp(1j*K*np.arange(Nc if material else MP)/(Nc if material else MP)); Z = [z]; t = 0.; s = np.arange(0, Nc, 1/64); L = [dict(head=dict(N=N, Nc=Nc, M=M, r=100.0, mmu=1.0, CASE='tgs', WT='mass', SGM=GAM))]
        for i in range(1, nsteps + 1):
            z = adv(z, t, i*tau); t = i*tau; c = np.linalg.solve(basis(node, Nc), z if material else arc_nodes(z, Nc)); g = np.abs(basis(s, Nc, 1) @ c)*N
            rec = dict(k=i, e_L=(1 + quad)*h**p, e_H=2*h**p, un_L=.5, un_H=.5, grad_L=(1 + quad)*h**(2*p)/T, grad_H=h**(2*p)/T, curve=[c.real.tolist(), c.imag.tolist()], ratio=[float(g.min()), float(g.max())], resid=1e-14, map_res=[1e-15, 1e-15], sat=1e-14, bad_w=0.0, rows=[2*Nc - 1]*2, mass_L=.19, area=.19, q_mid=1e-16, q_end=1e-16, th_H1=[1e-13, 1e-13])
            L.append(dict(rec=rec))
        if nsteps == M: L.append(dict(done=True))
        if edit: edit(L)
        open(path, 'w').write(''.join(json.dumps(x) + '\n' for x in L))
    d = tempfile.mkdtemp(dir='.')
    paths = [os.path.join(d, x) for x in ('m24', 'm36', 'm48', 'a24', 'b24', 'a36', 'b36', 'a48', 'b48')]
    def build(edit=None, quad=1e-6, p=4.0, material=False):
        for i, N in enumerate((24, 36, 48)): synth(paths[i], N, RUNS[N][1], p, 0.0, edit if N == 36 else None, material); synth(paths[3 + 2*i], N, 2, p); synth(paths[4 + 2*i], N, 2, p, quad)
    for name, kw in (('slope 4', {}), ('slope 3', dict(p=3.0)), ('q over gate', dict(edit=lambda L: L[5]['rec'].update(q_mid=1.0))), ('theta over gate', dict(edit=lambda L: L[5]['rec'].update(th_H1=[1.0, 0.0]))),
                     ('bad_w', dict(edit=lambda L: L[5]['rec'].update(bad_w=1e-9))), ('wrong viscosity ratio', dict(edit=lambda L: L[0]['head'].update(mmu=100.0))), ('missing step', dict(edit=lambda L: L.pop(7))),
                     ('curve leaves (N) (material nodes)', dict(material=True)), ('quadrature', dict(quad=2.0))):
        print('=== ' + name); build(**kw); read(paths)
    for f in paths: os.remove(f)
    os.rmdir(d)
if __name__ == '__main__':
    test() if sys.argv[1] == 'test' else read(sys.argv[1:10])
