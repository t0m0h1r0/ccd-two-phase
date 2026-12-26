"""E: reading of the ladder step (685_e_ladder/LINES.md).  usage (env from run.sh): lad_read.py RUNDIR [steps...]  -> RUNDIR-name.json
K(n): L2 (area weight h) of the jumps of the second normal derivative on grid-line pieces inside the phase, within 4h of the exact circle of that stage time; n = 0: start field, n >= 1: stage value y_m.  Per face also the angle (from the moving centre) of the interface point nearest to the face's middle."""
import os, sys, json, math, numpy as np
RUN = sys.argv[1].rstrip('/'); STEPS = [int(a) for a in sys.argv[2:]]; sys.argv = ['lad.py', '--lib']; LAD = os.environ['LADDIR']
src = open(LAD + '/lad.py').read(); exec(src[:src.index("def check():")])
from numpy.polynomial import chebyshev as Cb
rho = T3.rho; h = 1./N; CH = .5 - .5*np.cos((2*np.arange(6) + 1)*np.pi/12); VINV = np.linalg.inv(Cb.chebvander(2*CH - 1, 5)); DD = np.array([np.pad(Cb.chebder(e, 2, 2.), (0, 2)) for e in np.eye(6)]).T
gs, gw = np.polynomial.legendre.leggauss(8); gs, gw = (gs + 1)/2, gw/2; TE = .075; V = galilei.V; X0 = galilei.X0; C0 = CTR - X0
def centre(t): return CTR + V*t
def curve_exact(t, m=4096):                                           # the circle carried by u = A u_TG(x - x0 - V t) + V, by RK4 in the moving frame
    z = z0 - (X0[0] + 1j*X0[1]); n = max(1, int(math.ceil(t/(TE/600)))); dt = t/n
    def f(w, s): u, v = galilei._u(w.real, w.imag, s); return u + 1j*v
    for i in range(n if t > 0 else 0):
        s = i*dt; k1 = f(z, s); k2 = f(z + dt/2*k1, s + dt/2); k3 = f(z + dt/2*k2, s + dt/2); k4 = f(z + dt*k3, s + dt); z = z + dt/6*(k1 + 2*k2 + 2*k3 + k4)
    F = np.fft.fft(z); G_ = np.zeros(m, complex); k = len(z)//2; G_[:k] = F[:k]; G_[-k:] = F[-k:]; return np.fft.ifft(G_)*m/len(z) + (X0[0] + V[0]*t) + 1j*(X0[1] + V[1]*t)
def inside(poly, x, z):
    px, pz = poly.real, poly.imag; out = np.zeros(len(x), bool)
    for a0, b0, a1, b1 in zip(px, pz, np.roll(px, -1), np.roll(pz, -1)):
        m = (b0 > z) != (b1 > z)
        if m.any(): out[m] ^= x[m] < a0 + (z[m] - b0)*(a1 - a0)/(b1 - b0)
    return out
def read(c, y, t):
    ex = curve_exact(t); ctr = centre(t); poly = evalz(c, np.arange(len(c)*256)/256); sg = np.arange(len(c)*256 + 1)/256; zz = evalz(c, sg); cuts = [{}, {}]
    for ax in (0, 1):
        val = (zz.real if ax == 0 else zz.imag)*N; j = np.nonzero(np.floor(val[1:]) != np.floor(val[:-1]))[0]; line = np.maximum(np.floor(val[j]), np.floor(val[j + 1])).astype(int)
        tt = sg[j] + (line - val[j])/(val[j + 1] - val[j])/256
        for _ in range(6):
            z_ = evalz(c, tt); d_ = evalz(c, tt, 1); tt = tt - ((z_.real if ax == 0 else z_.imag)*N - line)/((d_.real if ax == 0 else d_.imag)*N)
        z_ = evalz(c, tt)
        for l_, q in zip(line, z_): cuts[ax].setdefault(int(l_) % N, []).append(float((q.imag if ax == 0 else q.real) % 1))
    S = RM.space(c)["S"]; tmp = G.points(c, [(0, 0)], T3.NGQ); inn = 'L' if inside(poly, tmp['L'][0], tmp['L'][1]).mean() > .5 else 'H'; out = {}
    for p in 'LH':
        faces = []
        for ax in (0, 1):
            XS, ZS, W, K_, R_, FID, MID = [], [], [], [], [], [], []; nf = 0
            for k in range(N):
                e = np.unique(np.concatenate([np.arange(N + 1)*h, cuts[ax].get(k, [])])); lo, up = e[:-1], e[1:]; keep = up - lo > 1e-13; lo, up = lo[keep], up[keep]; mid = (lo + up)/2
                xm, zm = (np.full(len(mid), k*h), mid) if ax == 0 else (mid, np.full(len(mid), k*h)); isin = inside(poly, xm, zm); keep = isin if p == inn else ~isin
                for l_, u_, m_ in zip(lo[keep], up[keep], mid[keep]):
                    s = l_ + (u_ - l_)*gs; XS.append(np.full(8, k*h) if ax == 0 else s); ZS.append(s if ax == 0 else np.full(8, k*h)); W.append((u_ - l_)*gw); K_.append(np.full(8, k)); R_.append(np.full(8, int(math.floor(m_*N)))); FID.append(np.full(8, nf)); MID.append(complex(k*h, m_) if ax == 0 else complex(m_, k*h)); nf += 1
            x, z, w, k, r, fid = [np.concatenate(v) for v in (XS, ZS, W, K_, R_, FID)]; MID = np.array(MID)
            sides = []
            for side in (-1, 0):
                cx, cz = (k + side, r) if ax == 0 else (r, k + side); cells = (cz % N)*N + cx % N; uq, inv = np.unique(cells, return_inverse=True)
                xi, eta = [a.ravel() for a in np.meshgrid(CH, CH, indexing='ij')]; px = ((uq % N)[:, None] + xi)*h; pz = ((uq // N)[:, None] + eta)*h
                u, v, bad = T3.vel(S, p, y, px.ravel(), pz.ravel()); coef = [np.einsum('ai,nij,bj->nab', VINV, a.reshape(len(uq), 6, 6), VINV) for a in (u, v)]
                px_ = Cb.chebvander(2*(x*N - cx) - 1, 5); pz_ = Cb.chebvander(2*(z*N - cz) - 1, 5); d2 = (px_ if ax == 0 else pz_) @ DD
                sides.append([np.einsum('na,nab,nb->n', d2 if ax == 0 else px_, a[inv], pz_ if ax == 0 else d2)*N*N for a in coef])
            j2 = (sides[1][0] - sides[0][0])**2 + (sides[1][1] - sides[0][1])**2
            w_ = x + 1j*z; dist = np.concatenate([np.abs(w_[i:i+2000, None] - ex[None, :]).min(1) for i in range(0, len(w_), 2000)])
            val = np.bincount(fid, np.where(dist <= 4*h, w*j2, 0.), nf); band = np.bincount(fid, (dist <= 4*h).astype(float), nf) > 0
            near = ex[np.abs(MID[:, None] - ex[None, :]).argmin(1)]; ang = np.degrees(np.angle(near - complex(*ctr))) % 360; nrm = ang
            faces.append((h*val[band], ang[band]))
        out['in' if p == inn else 'out'] = (np.concatenate([f[0] for f in faces]), np.concatenate([f[1] for f in faces]))
    poserr = float(np.abs(np.abs(poly[:, None] - ex[None, :]).min(1)).max())/h
    return out, poserr
def places(v, ang):
    sel = lambda a0: np.abs((ang - a0 + 180) % 360 - 180) <= 22.5
    o = dict(all=math.sqrt(v.sum()), axis=float(v[[min(a % 90, 90 - a % 90) <= 22.5 for a in ang]].sum()), n_all=len(v))
    for a0 in (0, 45, 90, 135, 180, 225, 270, 315): s = sel(a0); o['a%d' % a0] = math.sqrt(v[s].sum()); o['n%d' % a0] = int(s.sum())
    return o
TAU_ = TE/M; res = {}
for n in STEPS:
    if n == 0: z = np.load(RUN + '/s_000.npz'); o, pe = read(z['c1'], z['y1'], 0.)
    else: z = np.load('%s/st_%03d.npz' % (RUN, n)); o, pe = read(z['cm'], z['ym'], (n - .5)*TAU_)
    res[n] = {side: places(*o[side]) for side in o}; res[n]['pos_err_h'] = pe
    print(n, 'pos err/h %.3f' % pe, flush=True)
json.dump(res, open(os.path.basename(RUN) + '.json', 'w'))
