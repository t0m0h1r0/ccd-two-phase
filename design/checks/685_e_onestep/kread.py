"""E: reading of the one-step runs P0..P2' (685_e_onestep/LINES.md): K = sqrt(h * sum over grid-line pieces inside the phase of int |[d_n^2 y]|^2 ds).
usage (env as ta/run.sh, NC = the run's): kread.py RUNDIR poly|state  -> one json line"""
import os, sys, json, math, numpy as np
RUN, MODE = sys.argv[1], sys.argv[2]; sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']
if int(os.environ.get('EXT3', 0)): import ext3
src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")].replace("T3.NTH == 64*NC", "T3.NTH == int(os.environ['NTH'])"))
rho = T3.rho; h = 1./N; CH = .5 - .5*np.cos((2*np.arange(6) + 1)*np.pi/12); from numpy.polynomial import chebyshev as Cb
VINV = np.linalg.inv(Cb.chebvander(2*CH - 1, 5))                       # values at the Chebyshev points -> Chebyshev coefficients on [0, 1]
DD = np.array([np.pad(Cb.chebder(e, 2, 2.), (0, 2)) for e in np.eye(6)]).T
gs, gw = np.polynomial.legendre.leggauss(8); gs, gw = (gs + 1)/2, gw/2
def inside(poly, x, z):
    px, pz = poly.real, poly.imag; out = np.zeros(len(x), bool)
    for a0, b0, a1, b1 in zip(px, pz, np.roll(px, -1), np.roll(pz, -1)):
        m = (b0 > z) != (b1 > z)
        if m.any(): out[m] ^= x[m] < a0 + (z[m] - b0)*(a1 - a0)/(b1 - b0)
    return out
zex = np.asarray(z0 if int(os.environ.get("BAND0", 0)) else D.trace(z0, 0., TAU)); fz = np.fft.fft(zex); M = 8192; G_ = np.zeros(M, complex); n = len(zex); G_[:n//2] = fz[:n//2]; G_[-(n//2):] = fz[-(n//2):]; dense = np.fft.ifft(G_)*M/n
def dist(x, z):
    w = x + 1j*z; return np.concatenate([np.abs(w[i:i+2000, None] - dense[None, :]).min(1) for i in range(0, len(w), 2000)])
def read(c, y):
    poly = evalz(c, np.arange(len(c)*256)/256); sg = np.arange(len(c)*256 + 1)/256; zz = evalz(c, sg); cuts = [{}, {}]
    for ax in (0, 1):
        val = (zz.real if ax == 0 else zz.imag)*N; j = np.nonzero(np.floor(val[1:]) != np.floor(val[:-1]))[0]; line = np.maximum(np.floor(val[j]), np.floor(val[j + 1])).astype(int)
        t = sg[j] + (line - val[j])/(val[j + 1] - val[j])/256
        for _ in range(6):
            z_ = evalz(c, t); d_ = evalz(c, t, 1); t = t - ((z_.real if ax == 0 else z_.imag)*N - line)/((d_.real if ax == 0 else d_.imag)*N)
        z_ = evalz(c, t)
        for l_, q in zip(line, z_): cuts[ax].setdefault(int(l_) % N, []).append(float((q.imag if ax == 0 else q.real) % 1))
    S = None if MODE == 'poly' else RM.space(c)["S"]; out = {}
    tmp = G.points(c, [(0, 0)], T3.NGQ); light = 'L' if rho['L'] < rho['H'] else 'H'; inn = 'L' if inside(poly, tmp['L'][0], tmp['L'][1]).mean() > .5 else 'H'
    for p in 'LH':
        tot = dict(all=0., band4=0., band1=0.); faces = {}
        for ax in (0, 1):
            XS, ZS, W, K_, R_ = [], [], [], [], []
            for k in range(N):
                e = np.unique(np.concatenate([np.arange(N + 1)*h, cuts[ax].get(k, [])])); lo, up = e[:-1], e[1:]; keep = up - lo > 1e-13; lo, up = lo[keep], up[keep]; mid = (lo + up)/2
                xm, zm = (np.full(len(mid), k*h), mid) if ax == 0 else (mid, np.full(len(mid), k*h))
                isin = inside(poly, xm, zm); keep = isin if p == inn else ~isin
                for l_, u_, m_ in zip(lo[keep], up[keep], mid[keep]):
                    s = l_ + (u_ - l_)*gs; XS.append(np.full(8, k*h) if ax == 0 else s); ZS.append(s if ax == 0 else np.full(8, k*h)); W.append((u_ - l_)*gw); K_.append(np.full(8, k)); R_.append(np.full(8, int(math.floor(m_*N))))
            x, z, w, k, r = [np.concatenate(v) for v in (XS, ZS, W, K_, R_)]
            sides = []
            for side in (-1, 0):
                cx, cz = ((k + side) , r) if ax == 0 else (r, (k + side))
                cells = (cz % N)*N + cx % N; uq, inv = np.unique(cells, return_inverse=True); ux, uz = np.zeros(len(uq)), np.zeros(len(uq)); ux[inv] = cx; uz[inv] = cz
                xi, eta = [a.ravel() for a in np.meshgrid(CH, CH, indexing='ij')]; px = ((uq % N)[:, None] + xi)*h; pz = ((uq // N)[:, None] + eta)*h
                if MODE == 'poly': px = (ux[:, None] + xi)*h; pz = (uz[:, None] + eta)*h        # unwrapped: the test polynomial is not periodic
                if MODE == 'poly':
                    f = [(px - .4)**5 + 2*(px - .4)**3*(pz - .6)**2 - (pz - .6)**4, (pz - .6)**5 - (px - .4)**2*(pz - .6)**3]
                else:
                    u, v, bad = T3.vel(S, p, y, px.ravel(), pz.ravel()); f = [u.reshape(len(uq), 36), v.reshape(len(uq), 36)]
                coef = [np.einsum('ai,nij,bj->nab', VINV, a.reshape(len(uq), 6, 6), VINV) for a in f]
                X = x*N - cx; Z = z*N - cz; px_ = Cb.chebvander(2*X - 1, 5); pz_ = Cb.chebvander(2*Z - 1, 5)
                d2 = (px_ if ax == 0 else pz_) @ DD
                sides.append([np.einsum('na,nab,nb->n', d2 if ax == 0 else px_, a[inv], pz_ if ax == 0 else d2)*N*N for a in coef])
            j2 = (sides[1][0] - sides[0][0])**2 + (sides[1][1] - sides[0][1])**2; d = dist(x, z)
            tot['all'] += float(w @ j2); tot['band4'] += float(w[d <= 4*h] @ j2[d <= 4*h]); tot['band1'] += float(w[d < h] @ j2[d < h])
            wj = np.where(d <= 4*h, w*j2, 0.)
            for key, v_ in zip(zip(k.tolist(), r.tolist()), wj.tolist()): faces[(ax,) + key] = faces.get((ax,) + key, 0.) + v_
        out[p] = {k_: math.sqrt(h*v) for k_, v in tot.items()}; top = max(faces, key=faces.get); out[p]['face'] = math.sqrt(h*faces.get((0, 15, 29), 0.)); out[p]['top'] = [list(top), math.sqrt(h*faces[top])]
    return out, light
if MODE == 'poly':
    c = np.load(RUN + '/s_000.npz')['c1']; o, light = read(c, None); print(json.dumps(dict(poly=o)))
else:
    res = {}
    for nm, f, ck, yk in (('K0', 's_000', 'c1', 'y1'), ('K1', 's_001', 'c1', 'y1'), ('Km', 'st_001', 'cm', 'ym')):
        z = np.load('%s/%s.npz' % (RUN, f)); o, light = read(z[ck], z[yk]); res[nm] = o
    if os.path.exists(RUN + '/pre.npz'):
        z = np.load(RUN + '/pre.npz'); res['Kpre'], _ = read(z['c'], z['y'])
    res['light'] = light; res['ratio_check'] = None; print(json.dumps(res))
