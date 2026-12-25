"""E: per-condition reading of the theorem records (LINES_187.md e9eeca35, LINES.md).  env as ta/run.sh.  usage: g187.py tools | exact | run NAME"""
import sys, json, math, glob, time, numpy as np
ARGS = sys.argv[1:]; sys.argv = ['ta.py', '--lib']
import os; A = os.environ['TADIR']; src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
from curve import evalz
import scipy.integrate as si
LAM = 2.0; W = .08; K = 2*np.pi; NU0 = .01; T_END = .075; Rr = .26
RUN = dict(n24=(24, 0.), n24p=(24, .3), n24m=(24, -.3), n36=(36, 0.), n48=(48, 0.), n60_run=(60, 0.)); MS = {24: (16, 24), 36: (24, 54), 48: (32, 96), 60: (40, 150)}
def per_d(a, k=1):                              # d^k/dsigma^k of periodic samples (period 1)
    n = len(a); f = np.fft.fftfreq(n, 1/n); f[n//2] = 0 if k % 2 else f[n//2]; return np.fft.ifft((2j*np.pi*f)**k*np.fft.fft(a))
def reach(w):                                   # w: closed curve samples (complex); tangent-circle radius to all points and periodic images
    d1 = per_d(w); n = -1j*d1/np.abs(d1); m = w[::4]; d = np.inf
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            q = m[None, :] + sx + 1j*sy - m[:, None]; c = np.abs((q*np.conj(n[::4])[:, None]).real); c = np.where(np.abs(q) > 1e-9, np.abs(q)**2/np.maximum(2*c, 1e-300), np.inf); d = min(d, float(c.min()))
    return d
def shape(w):                                   # arc-length quantities of equally parametrised samples
    d1, d2, d3 = per_d(w, 1), per_d(w, 2), per_d(w, 3); sp = np.abs(d1); kap = (np.conj(d1)*d2).imag/sp**3; dk = per_d(kap).real/sp; return sp, kap, dk
def eqarc(w, s0, m=1024):                       # equal arc-length samples starting at arc position s0 (fraction of length)
    n = len(w); F = np.fft.fft(w); G_ = np.zeros(8192, complex); G_[:n//2] = F[:n//2]; G_[-n//2:] = F[-n//2:]; v = np.fft.ifft(G_)*8192/n; v1 = np.r_[v, v[:1]]
    from scipy.interpolate import CubicSpline as CS
    sp = np.abs(per_d(v)); Fs = np.fft.fft(sp); f = np.fft.fftfreq(8192, 1/8192); Gs = np.zeros(8192, complex); Gs[1:] = Fs[1:]/(2j*np.pi*f[1:]); L = float(sp.mean()); th = np.arange(8193)/8192; per = np.fft.ifft(Gs).real; per = per - per[0]; s = L*th + np.r_[per, per[0]]
    q = np.mod(s0*L + L*np.arange(m)/m, L); tq = CS(s, th)(q); return CS(th, np.r_[v, v[:1]], bc_type='periodic')(tq), L
def exact_path(sh, nt=150):                     # exact interface, equal arc length, origin with zero mean tangential velocity
    ctr = (.5473 + sh[1]/sh[0]) + 1j*(.5119 + sh[1]/sh[0]); z = ctr + Rr*np.exp(2j*np.pi*np.arange(1024)/1024); out = []; lag = []; s0 = 0.; prev = None; dt = T_END/nt
    for k in range(nt + 1):
        w = z if k == 0 else D.trace(z, 0., k*dt); X, L = eqarc(w, s0)
        if prev is not None:
            for _ in range(4):
                t = per_d(X); t = t/np.abs(t); m = float(np.mean(((X - prev)*np.conj(t)).real)); s0 -= m/L; X, L = eqarc(w, s0)
        out.append(X); lag.append(w); prev = X
    return out, lag, dt
def exact():
    res = dict(kap=0., dk=0., w=0., w2=0., reach=1e9, rc_lo=None, rc_hi=None, e1=1e9, L=[])
    for sh in ((24, 0.), (24, .3), (24, -.3)):
        X, lag, dt = exact_path(sh)
        for k, x in enumerate(X):
            sp, kap, dk = shape(lag[k]); res['kap'] = max(res['kap'], float(np.abs(kap).max())); res['dk'] = max(res['dk'], float(np.abs(dk).max())); res['reach'] = min(res['reach'], reach(lag[k])); res['L'].append(float(np.abs(per_d(lag[k])).mean()))
            d1 = per_d(lag[k]); th = np.angle(d1)
            for a in (0, np.pi/4, np.pi/2, 3*np.pi/4):
                g = np.sin(th - a); i = np.nonzero(np.sign(g) != np.sign(np.roll(g, -1)))[0]
                for j in i: res['e1'] = min(res['e1'], float(max(min(abs(kap[j]), abs(kap[(j+1) % len(kap)])), 0)) if abs(kap[j]) > 1e-6 else float(abs(dk[j])))
        for k in range(1, len(X)-1):
            v = (X[k+1] - X[k-1])/(2*dt); sp, _, _ = shape(X[k]); v1 = per_d(v)/sp; v2 = per_d(v1)/sp; res['w'] = max(res['w'], float(np.abs(v1).max())); res['w2'] = max(res['w2'], float(np.abs(v2).max()))
    A_ = np.pi*Rr**2; res['L0'] = res['L'][0]; res['Lmax'] = max(res['L']); del res['L']; return res
def numcurve(c, m=64):
    s = np.arange(len(c)*m)/m; z, d1, d2, d3 = [evalz(c, s, d) for d in range(4)]; sp = np.abs(d1); cr = (np.conj(d1)*d2).imag; kap = cr/sp**3
    dkap = ((np.conj(d1)*d3).imag/sp**3 - 3*cr*(np.conj(d1)*d2).real/sp**5)/sp; rho_s = (np.conj(d1)*d2).real/sp/sp**2; return z, sp, kap, dkap, rho_s, s
def crossings(z, N):                            # max number of intersections of the closed polyline with one grid line
    best = 0
    for v in (z.real, z.imag):
        a = v*N; b = np.roll(a, -1); lo = np.floor(np.minimum(a, b)).astype(int); hi = np.floor(np.maximum(a, b)).astype(int); m = hi > lo
        lines = np.concatenate([np.arange(l+1, h+1) for l, h in zip(lo[m], hi[m])]); best = max(best, int(np.unique(lines, return_counts=True)[1].max()))
    return best
def selfcross(z):
    p = z; q = np.roll(z, -1); n = len(z); cr = lambda u, v: u.real*v.imag - u.imag*v.real; cnt = 0
    for i in range(n):
        j = np.arange(i+2, n if i else n-1)
        if not len(j): continue
        r = q[i] - p[i]; s = q[j] - p[j]; d = cr(r, s); t = cr(p[j]-p[i], s)/np.where(d == 0, np.nan, d); u = cr(p[j]-p[i], r)/np.where(d == 0, np.nan, d); cnt += int(np.sum((t > 0) & (t < 1) & (u > 0) & (u < 1)))
    return cnt
def lines_of(ex): return dict(M6=LAM*ex['kap'], M6p=LAM*ex['dk'], Mw=LAM*ex['w'], Mw2=LAM*ex['w2'], Mg=2*np.pi*LAM, Mrho=LAM*ex['kap'], C=math.log(LAM)/4, tube=ex['reach']/LAM)
def gradsup(cm, ym, N):
    S = RM.space(cm)['S']; g = (np.arange(17))/16; gx, gz = [a.ravel() for a in np.meshgrid(g, g)]; best = 0.
    for p in 'LH':
        x, z = S.pts[p][0], S.pts[p][1]; cells = np.unique(np.floor(x*N).astype(int)*1000 + np.floor(z*N).astype(int)); X = ((cells//1000)[:, None] + np.clip(gx, 1e-9, 1-1e-9))/N; Z = ((cells % 1000)[:, None] + np.clip(gz, 1e-9, 1-1e-9))/N
        _, _, ux, uy, vx, vy, cols = S.evalv(p, X.ravel(), Z.ravel(), grads=True); q = ym[cols]; a, b, c_, d = [(f*q).sum(1) for f in (ux, uy, vx, vy)]; t = a*a+b*b+c_*c_+d*d; det = a*d-b*c_; best = max(best, float(np.sqrt((t + np.sqrt(np.maximum(t*t - 4*det*det, 0)))/2).max()))
    return best
def one(name, ex):
    N, sh = RUN[name]; Nc, M = MS[N]; h = 1/N; tau = T_END/M; u = tau*h**4; d = A + '/runs/' + name; L_ = lines_of(ex)
    head = json.loads(open(d+'/log').readline())['head']; recs = [x['rec'] for x in map(json.loads, open(d+'/log')) if 'rec' in x]; G = {}
    for f in sorted(glob.glob(d+'/gate*.jsonl')):
        for l in open(f): g = json.loads(l); G[g['k']] = g
    res = {}
    def row(nm, vals, line, ok, note=''):
        bad = [k for k, v in vals if not ok(v)]; vs = [v for _, v in vals]; res[nm] = dict(max=float(max(vs)), min=float(min(vs)), line=line, first_bad=(bad[0] if bad else None), nbad=len(bad), note=note)
    rs = recs[1:]; ks = [r['k'] for r in rs]; assert ks == list(range(1, M+1)) and sorted(G) == ks, 'steps'
    c = [np.load(d+'/s_%03d.npz' % k)['c1'] for k in range(M+1)]
    z0 = evalz(c[0], np.arange(Nc)); gaps = np.abs(np.roll(z0, -1) - z0); res['S_nodes'] = float(gaps.max()/gaps.min() - 1); res['S_tau'] = head['tau']/(1.8*h*h) - 1
    res['S0'] = (recs[0]['e_L'] + recs[0]['e_H'])/h**4
    Rv = math.sqrt(sum(G[k]['eta']**2 for k in ks)/tau) + sum(G[k]['m']+G[k]['qend']+G[k]['s']+G[k]['st']+G[k]['area']+sum(G[k]['kappa'])*(1+tau*h**-1.5)+sum(G[k]['omega'])+sum(G[k]['gap'])*u for k in ks); res['R_h4'] = Rv/h**4
    res['J'] = sum(max(G[k]['gapmax']) for k in ks)*tau*h**3; res['seam'] = sum(max(abs(r['seam'][0]), abs(r['seam'][1])) for r in rs)
    row('out', [(r['k'], r['bad_w']) for r in rs], 0, lambda v: v == 0); row('ratio_lo', [(r['k'], r['ratio'][0]) for r in rs], 2.346, lambda v: v >= 2.346); row('ratio_hi', [(r['k'], r['ratio'][1]) for r in rs], 3.066, lambda v: v <= 3.066)
    row('smin', [(r['k'], min([r['smin']] + list(np.ravel(r['smin_all'])))) for r in rs], .01, lambda v: v >= .01); row('tau_gradP', [(k, G[k]['grad_y0']) for k in ks], 1, lambda v: v < 1)
    N64 = [numcurve(x) for x in c]; cp = {}; st = {}
    for k in ks: s = np.load(d+'/st_%03d.npz' % k); st[k] = (s['cm'], s['ym'])
    curves = [(k, N64[k]) for k in range(M+1)] + [(k, numcurve(st[k][0])) for k in ks]
    def over(f): o = {}; [o.__setitem__(k, max(o.get(k, -1e18), f(k, q))) for k, q in curves]; return sorted(o.items())
    row('G4_hk', over(lambda k, q: float(np.abs(q[2]).max())*h), 1/6, lambda v: v <= 1/6)
    row('G5_Wk', over(lambda k, q: W*float(np.abs(q[2]).max())), 1, lambda v: v < 1)
    def reach_of(cc): s = np.arange(1024)*Nc/1024; return reach(evalz(cc, s))
    row('G5_reach', [(k, -min(reach_of(c[k]), reach_of(st[k][0]) if k else 9)) for k in range(M+1)], -W, lambda v: v < -W, 'value = minus reach')
    row('G7_k', over(lambda k, q: float(np.abs(q[2]).max())), L_['M6'], lambda v: v <= L_['M6']); row('G7_dk', over(lambda k, q: float(np.abs(q[3]).max())), L_['M6p'], lambda v: v <= L_['M6p'])
    row('G7_cross', over(lambda k, q: crossings(q[0], N)), 3, lambda v: v <= 3); row('G7_self', [(k, selfcross(N64[k][0][::4])) for k in range(M+1)], 0, lambda v: v == 0)
    row('G8_rho', over(lambda k, q: float(np.abs(q[4]).max())), L_['Mrho'], lambda v: v <= L_['Mrho'])
    g10t, g10w, g10w2, g12, n0, n0a = [], [], [], [], [], []
    ctr = (.5473 + sh/N) + 1j*(.5119 + sh/N); z = ctr + Rr*np.exp(2j*np.pi*np.arange(1024)/1024)
    for k in ks:
        dc = (c[k] - c[k-1])/tau; X = (c[k] + c[k-1])/2; s = np.arange(Nc*64)/64; d1 = evalz(X, s, 1); d2 = evalz(X, s, 2); sp = np.abs(d1); v1 = evalz(dc, s, 1); v2 = evalz(dc, s, 2); vs = v1/sp; vss = v2/sp**2 - v1*(np.conj(d1)*d2).real/sp**4
        g10t.append((k, tau*float(np.abs(vs).max()))); g10w.append((k, float(np.abs(vs).max()))); g10w2.append((k, float(np.abs(vss).max())))
        df = X - st[k][0]; e0 = evalz(df, s); e1 = evalz(df, s, 1)/sp; g12.append((k, float(np.sqrt(np.sum((np.abs(e0)**2 + np.abs(e1)**2)*sp)/64))/h**2))
        ze = D.trace(z, 0., k*tau); ex_f, _ = eqarc(ze, 0.); zz = N64[k][0][::4]; j = np.abs(zz[:, None] - ex_f[None, :]).argmin(1); dist = max(float(np.abs(zz - ex_f[j]).max()), float(np.abs(ex_f[:, None] - zz[None, :]).min(1).max()))
        t_num = evalz(c[k], s[::4], 1); t_ex = per_d(ex_f)[j]; ang = np.abs(np.angle(t_num*np.conj(t_ex))); n0.append((k, max(dist, recs[k]['e_GX']*Rr))); n0a.append((k, float(ang.max())))
    row('G10_tau', g10t, .5, lambda v: v <= .5); row('G10_w', g10w, L_['Mw'], lambda v: v <= L_['Mw']); row('G10_w2', g10w2, L_['Mw2'], lambda v: v <= L_['Mw2']); row('G12_over_h2', g12, 1, lambda v: v <= 1)
    row('N0_dist', n0, L_['tube'], lambda v: v <= L_['tube']); row('N0_angle_foot', n0a, np.pi/2, lambda v: v < np.pi/2)
    row('G13_grad', [(k, gradsup(*st[k], N)) for k in ks], L_['Mg'], lambda v: v <= L_['Mg'])
    return res
if __name__ == '__main__':
    t0 = time.time()
    if ARGS[0] == 'tools':
        s = 2*np.pi*np.arange(1024)/1024; w = .5+.5j + Rr*np.exp(1j*s); sp, kap, dk = shape(w)
        print('T1 circle: kappa err %.1e dk %.1e reach %.4f (exact %.4f)' % (np.abs(kap-1/Rr).max(), np.abs(dk).max(), reach(w), min(Rr, (1-2*Rr)/2)))
        c = np.asarray(RM.make_c(16, (0, 0), 24)); q = numcurve(c); q2 = numcurve(c, 512); print('T2 samples 64 vs 512 per node, sup kappa %.6f %.6f | dkappa %.4f %.4f' % (np.abs(q[2]).max(), np.abs(q2[2]).max(), np.abs(q[3]).max(), np.abs(q2[3]).max()))
        e = 1e-6; a = numcurve(c, 4096); fd = np.gradient(a[2], 1/4096)/a[1]; print('T2b dkappa formula vs difference: %.1e (scale %.1e)' % (np.abs(fd - a[3])[2:-2].max(), np.abs(a[3]).max()))
        z = q[0][::4]; n = -1j*evalz(c, q[5][::4], 1); n /= np.abs(n); d = 1e-3; z2 = z + d*n; print('T3 shifted by %.0e: distance %.6e' % (d, np.abs(z2[:, None] - z[None, :]).min(1).max()))
        fig8 = np.sin(s) + 1j*np.sin(2*s)/2; print('T5 self-crossing figure eight: %d, circle: %d | grid crossings circle N=24: %d' % (selfcross(fig8[::4] + .5), selfcross(w[::4]), crossings(w, 24)))
    elif ARGS[0] == 'exact':
        ex = exact(); json.dump(ex, open('exact.json', 'w')); print(json.dumps(ex), 'r_c %.4f hi %.4f' % (2*math.sqrt(math.pi*math.pi*Rr**2)/(2/3), 2*math.sqrt(math.pi*math.pi*Rr**2)/(2/3)*ex['Lmax']/ex['L0']))
    else:
        ex = json.load(open('exact.json')); r = one(ARGS[1], ex); json.dump(r, open(ARGS[1] + '.json', 'w'), default=float); print(ARGS[1], 'done %.0fs' % (time.time()-t0))
