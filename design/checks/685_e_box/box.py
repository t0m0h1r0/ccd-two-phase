"""E: second reading of the box-wise defect D and reassignment M (D2 8056148949 sect. 1; B 8058151761) on the saved states of the tau h^4 run, N=24.  Does not use G's script.
usage: box.py tools | run      env as run.sh; TADIR, BADIR, CSRUNS point at A's directories."""
import os, sys, json, math, numpy as np
MODE = sys.argv[1]; sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']
import fastA, stop
src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
import theta; rho = T3.rho
sys.path.append(os.environ['BADIR']); from ba import S1, T1
RUN = os.environ['CSRUNS'] + '/n24'; h = 1./N; PH = ('L', 'H')
CH = .5 - .5*np.cos((2*np.arange(6) + 1)*np.pi/12)                    # sample points of a cell (6 x 6)
VINV = np.linalg.inv(np.vander(CH, 6, increasing=True))
def pts(c): return G.points(c, [(0, 0)], T3.NGQ)
def inside(poly, x, z):                                               # even-odd rule, periodic unit cell
    px, pz = poly.real, poly.imag; out = np.zeros(len(x), bool); cx, cz = px.mean(), pz.mean()
    X = (x - cx + .5) % 1 - .5 + cx; Z = (z - cz + .5) % 1 - .5 + cz
    for a0, b0, a1, b1 in zip(px, pz, np.roll(px, -1), np.roll(pz, -1)):
        m = (b0 > Z) != (b1 > Z)
        if m.any(): out[m] ^= X[m] < a0 + (Z[m] - b0)*(a1 - a0)/(b1 - b0)
    return out
class Cells:                                                          # cell polynomials of y (both components) for one phase
    def __init__(s, S, p, y, cells):
        cx, cz = cells % N, cells // N; xi, eta = [a.ravel() for a in np.meshgrid(CH, CH, indexing='ij')]
        x = (cx[:, None] + xi) * h; z = (cz[:, None] + eta) * h; u, v, bad = T3.vel(S, p, y, x.ravel(), z.ravel())
        s.idx = -np.ones(N*N, int); s.idx[cells] = np.arange(len(cells))
        s.c = np.stack([np.einsum('ai,nij,bj->nab', VINV, f.reshape(len(cells), 6, 6), VINV) for f in (u, v)])
        s.bad = np.zeros(N*N, bool); s.bad[cells] = bad.reshape(len(cells), 36).any(1)
    def __call__(s, cx, cz, x, z):                                    # polynomial of cell (cx, cz) (unwrapped indices) at (x, z)
        k = s.idx[(cz % N)*N + cx % N]; assert (k >= 0).all()
        px = np.vander(x*N - cx, 6, increasing=True); pz = np.vander(z*N - cz, 6, increasing=True)
        return [np.einsum('na,nab,nb->n', px, s.c[d][k], pz) for d in (0, 1)]
def scatter(out, cx, cz, x, z, f):                                    # out[d] (N*N) += f[d] * B^{(cx,cz)}_e(x, z)
    Sx, Tx = S1(x*N - cx), T1(x*N - cx); Sz, Tz = S1(z*N - cz), T1(z*N - cz)
    for d, (Bx, ox, Bz, oz) in enumerate(((Sx, -2, Tz, -1), (Tx, -1, Sz, -2))):
        i = (cx[:, None] + np.arange(Bx.shape[1]) + ox) % N; j = (cz[:, None] + np.arange(Bz.shape[1]) + oz) % N
        out[d] += np.bincount((j[:, None, :]*N + i[:, :, None]).ravel(), (f[d][:, None, None]*Bx[:, :, None]*Bz[:, None, :]).ravel(), N*N)
def face_at(p, ax, k, s, Phi):
    return Phi(p, k*h, s) if ax == 0 else Phi(p, s, k*h)
def sigma_of(c, w):                                                   # nearest parameter of the closed curve to each point
    sg = np.arange(len(c)*64)/64; z = evalz(c, sg); d = z[None, :] - w[:, None]; d -= np.round(d.real) + 1j*np.round(d.imag); s = sg[np.abs(d).argmin(1)]
    for _ in range(8):
        e = evalz(c, s) - w; e -= np.round(e.real) + 1j*np.round(e.imag); d1 = evalz(c, s, 1); d2 = evalz(c, s, 2); s = s - (np.conj(d1)*e).real/(np.abs(d1)**2 + (np.conj(d2)*e).real)
    return s
def wrapc(d): return d - np.round(d.real) - 1j*np.round(d.imag)
def step(n, tool=None, gs_=8, gx_=4):
    a, st, b = np.load(f"{RUN}/s_{n:03d}.npz"), np.load(f"{RUN}/st_{n + 1:03d}.npz"), np.load(f"{RUN}/s_{n + 1:03d}.npz"); cp, cm, ym, c1, y1 = a["c1"], st["cm"], st["ym"], b["c1"], b["y1"].copy()
    Pm, P1 = RM.space(cm), RM.space(c1); Sm, S = Pm["S"], P1["S"]; q = pts(cp); qn = pts(c1)
    D.ZEX.update(z=D.trace(z0, 0., n*TAU), t=n*TAU)
    gsig = evalz(cp, np.arange(T3.NTH)*NC/T3.NTH); gx, gz = T3.flow(Sm, 'L', ym, gsig.real, gsig.imag, TAU)[:2]
    def Phi(p, x, z):
        gx, gz = T3.flow(Sm, p, ym, gsig.real, gsig.imag, TAU)[:2]; xx = T3.flow(Sm, p, ym, x, z, TAU)
        (PX,), rec = theta.fit(gx + 1j*gz, c1, T3.THETA, [xx[0] + 1j*xx[1]])
        return x + (PX.real - x + .5) % 1 - .5, z + (PX.imag - z + .5) % 1 - .5
    poly = evalz(cp, np.arange(NC*256)/256)
    ins = inside(poly, q['L'][0], q['L'][1]); inner = 'L' if ins.mean() > .5 else 'H'
    if tool == 'uniform':
        W = G.Pts.__new__(G.Pts); W.p = q; W.w = {p: np.tile(q[p][2], 2) for p in q}; W.bad = 0.; Q = G.Pts.__new__(G.Pts); Q.p = qn; Q.w = {p: np.tile(qn[p][2], 2) for p in qn}; Q.bad = 0.
        B = {p: G.bmat(S, p, *qn[p][:2])[0] for p in PH}; tg = {p: np.concatenate([np.full(len(qn[p][0]), .7), np.full(len(qn[p][0]), -.3)]) for p in PH}
        y1, _ = D._solve(P1["Z"].T @ Q.gram(B).toarray() @ P1["Z"], P1["Z"], lambda y: Q.load(B, {p: tg[p] - B[p] @ y for p in PH}), np.zeros(S.ndof), 5)
        print('uniform field reproduced to %.1e' % max(np.abs(B[p] @ y1 - tg[p]).max() for p in PH))
    res = {}; chk = dict(fit=0., badcells=0, badw=0.)
    sg = np.arange(NC*256 + 1)/256; zz_ = evalz(cp, sg); roots = []; crossings = [{}, {}]
    for ax in (0, 1):
        val = (zz_.real if ax == 0 else zz_.imag)*N; j = np.nonzero(np.floor(val[1:]) != np.floor(val[:-1]))[0]; line = np.maximum(np.floor(val[j]), np.floor(val[j + 1])).astype(int)
        t = sg[j] + (line - val[j])/(val[j + 1] - val[j])/256
        for _ in range(6):
            z_ = evalz(cp, t); d_ = evalz(cp, t, 1); t = t - ((z_.real if ax == 0 else z_.imag)*N - line)/((d_.real if ax == 0 else d_.imag)*N)
        z_ = evalz(cp, t); assert np.abs((z_.real if ax == 0 else z_.imag)*N - line).max() < 1e-10
        for l_, q_ in zip(line, z_): crossings[ax].setdefault(int(l_) % N, []).append(float((q_.imag if ax == 0 else q_.real) % 1))
        crossings[ax] = {k: np.array(v) for k, v in crossings[ax].items()}
        roots += [(tt, ax, l_) for tt, l_ in zip(t % NC, line)]
    roots.sort(); ts = np.array([r_[0] for r_ in roots]); ca = evalz(cp, ts)
    ca = np.where(np.array([r_[1] for r_ in roots]) == 0, np.array([r_[2] for r_ in roots])*h + 1j*ca.imag, ca.real + 1j*np.array([r_[2] for r_ in roots])*h)
    cmid = evalz(cp, ts + ((np.roll(ts, -1) - ts) % NC)/2); cmid = (cmid.real % 1) + 1j*(cmid.imag % 1)
    orient = 1. if np.sum(zz_[:-1].real*np.diff(zz_.imag)) > 0 else -1.
    for p in PH:
        Do, Mo = np.zeros((2, N*N)), np.zeros((2, N*N)); x, z, w = q[p]; xn, zn, wn = qn[p]
        X, Z = Phi(p, x, z); cx, cz = np.floor(x*N).astype(int), np.floor(z*N).astype(int); dx, dz = np.floor(X*N).astype(int), np.floor(Z*N).astype(int)
        nb = np.array([-1, 0, 1]); used = np.unique(np.concatenate([((zz[:, None, None] + nb[None, :, None]) % N*N + (xx[:, None, None] + nb[None, None, :]) % N).ravel() for xx, zz in ((cx, cz), (np.floor(xn*N).astype(int), np.floor(zn*N).astype(int)))]))
        C = Cells(S, p, y1, used); chk['badcells'] += int(C.bad.sum())
        # D = Q_old(rho y B o Phi) - Q_new(rho y B)
        for sign, xx, zz, ww in ((1., X, Z, w), (-1., xn, zn, wn)):
            u, v, bad = T3.vel(S, p, y1, xx % 1, zz % 1); ix, iz = np.floor(xx*N).astype(int), np.floor(zz*N).astype(int)
            scatter(Do, ix, iz, xx, zz, [sign*rho[p]*ww*u, sign*rho[p]*ww*v]); chk['badw'] = max(chk['badw'], float(ww[bad].sum()))
            r = np.random.default_rng(1).integers(0, len(xx), 400); cu, cv = C(ix[r], iz[r], xx[r], zz[r]); ok = ~C.bad[(iz[r] % N)*N + ix[r] % N]
            if tool is not None or ok.any(): chk['fit'] = max(chk['fit'], float(np.abs(cu - u[r])[ok].max()), float(np.abs(cv - v[r])[ok].max()))
        # D - M = sum over old tiles K of [points of K: rho w y^K B^K(Phi q) - integral of rho y^K B^K over Phi(K and phase)], the integral by Green along the image of the tile boundary
        DM = np.zeros((2, N*N)); u, v = C(cx, cz, X, Z); scatter(DM, cx, cz, X, Z, [rho[p]*w*u, rho[p]*w*v])
        def green(ownx, ownz, bx, bz, dz):                        # minus the line integral of P dz, P = int_{xc}^{x} rho y B dx, over boundary points (bx, bz)
            xc = (ownx + .5)*h
            for g_, gw_ in zip(gr, grw):
                t_ = xc + (bx - xc)*g_; wt = -rho[p]*dz*(bx - xc)*gw_
                u, v = C(ownx, ownz, t_, bz); scatter(DM, ownx, ownz, t_, bz, [wt*u, wt*v])
        def unwrap(a_, ref): return ref + (a_ - ref + .5) % 1 - .5
        gs, gsw = np.polynomial.legendre.leggauss(gs_); gs, gsw = (gs + 1)/2, gsw/2; gr, grw = np.polynomial.legendre.leggauss(gx_); gr, grw = (gr + 1)/2, grw/2
        for ax in (0, 1):                                         # faces: ax=0 lines x = k h, ax=1 lines z = k h
            cr = crossings[ax]; S_, K_, W_, R_ = [], [], [], []
            for k in range(N):
                e = np.unique(np.concatenate([np.arange(N + 1)*h, cr.get(k, np.zeros(0))])); lo, up = e[:-1], e[1:]; keep = up - lo > 1e-13; lo, up = lo[keep], up[keep]; mid = (lo + up)/2
                xm, zm = (np.full(len(mid), k*h), mid) if ax == 0 else (mid, np.full(len(mid), k*h))
                isin = inside(poly, xm, zm); keep = isin if p == inner else ~isin
                for l_, u_ in zip(lo[keep], up[keep]):
                    s_ = l_ + (u_ - l_)*gs; S_.append(s_); K_.append(np.full(len(s_), k)); W_.append((u_ - l_)*gsw); R_.append(np.full(len(s_), int(math.floor((l_ + u_)/2*N))))
            s_, k, sw, row = [np.concatenate(v_) for v_ in (S_, K_, W_, R_)]; e_ = 1e-6*h
            def face(t): return Phi(p, k*h, t) if ax == 0 else Phi(p, t, k*h)
            F = face(s_); Fp = face(s_ + e_); Fm = face(s_ - e_); dF = [(Fp[i] - Fm[i])/(2*e_) for i in (0, 1)]
            Fx = unwrap(F[0], k*h if ax == 0 else (row + .5)*h); Fz = unwrap(F[1], (row + .5)*h if ax == 0 else k*h); wz = sw*dF[1]
            if ax == 0:      # x = k h run in +z: right face of cell k-1 (ccw), left face of cell k (reversed)
                green(k - 1, row, Fx, Fz, wz); green(k, row, Fx, Fz, -wz)
            else:            # z = k h run in +x: bottom face of cell row k (ccw), top face of cell row k-1 (reversed)
                green(row, k, Fx, Fz, wz); green(row, k - 1, Fx, Fz, -wz)
        # interface pieces of the tiles: arcs of c^{n+1} between the images of the crossing points of c^n
        A1 = Phi(p, ca.real, ca.imag); s1 = sigma_of(c1, A1[0] + 1j*A1[1]); chk['end_off'] = max(chk.get('end_off', 0.), float(np.abs(wrapc(evalz(c1, s1) - (A1[0] + 1j*A1[1]))).max()))
        ds = (np.roll(s1, -1) - s1 + NC/2) % NC - NC/2; assert np.abs(ds).max() < 3, 'long arc'
        mx, mz = np.floor(cmid.real*N).astype(int), np.floor(cmid.imag*N).astype(int); sg_ = (1. if p == inner else -1.)*orient
        for g_, gw_ in zip(gs, gsw):
            t_ = s1 + ds*g_; z_ = evalz(c1, t_); d_ = evalz(c1, t_, 1)
            green(mx, mz, unwrap(z_.real % 1, (mx + .5)*h), unwrap(z_.imag % 1, (mz + .5)*h), sg_*gw_*ds*d_.imag)
        Mo = Do - DM
        res[p] = (Do/(rho[p]*h*h), Mo/(rho[p]*h*h))
    cut = np.zeros(N*N, bool)
    for c in (cp, c1):
        P_ = evalz(c, np.arange(NC*256)/256); cut[(np.floor((P_.imag % 1)*N).astype(int))*N + np.floor((P_.real % 1)*N).astype(int)] = True
    band = np.zeros((2, N*N), bool); cg = cut.reshape(N, N)
    for d, (ox, oz) in enumerate(((range(-3, 3), range(-3, 2)), (range(-3, 2), range(-3, 3)))):   # support cells of box (i, j)
        for a_ in ox:
            for b_ in oz: band[d] |= np.roll(cg, (-b_, -a_), (0, 1)).ravel()
    return res, band, chk
if __name__ == '__main__':
    if MODE == 'tools':
        res, band, chk = step(5, 'count'); Jr = [json.loads(l) for l in open(os.environ['MOM'] + '/n24.jsonl')][5]['J']
        tot = [sum(rho[p]*h*h*res[p][0][d].sum() for p in PH) for d in (0, 1)]
        print('T0 cell-polynomial fit max error %.1e | cells with a missing basis %d | weight on missing basis %.1e' % (chk['fit'], chk['badcells'], chk['badw']))
        print('T5 interface ends', chk.get('ends'), 'unresolved', chk.get('ends_bad'), '| max distance of the image end from c^{n+1} %.1e' % chk.get('end_off', 0.))
        print('T1 sum of D over boxes and phases + J(split) = %.1e %.1e (J %.1e %.1e)' % (tot[0] + Jr[0], tot[1] + Jr[1], *Jr))
        for p in PH: print('T2 sum of M %s: %.1e %.1e (max |M| %.1e)' % (p, *res[p][1].sum(1), np.abs(res[p][1]).max()))
        hi = step(5, None, 12, 6)[0]
        print('T4 quadrature 8x4 -> 12x6, max change of M %.1e (max |M| %.1e)' % (max(np.abs(hi[p][1] - res[p][1]).max() for p in PH), max(np.abs(res[p][1]).max() for p in PH)))
        u, band, chk = step(5, 'uniform')
        for p in PH:
            Du, Mu = u[p]
            for nm, sel in (('interior', ~band), ('band', band)): print('T3 uniform %s %-8s max |D| %.2e |M| %.2e |D-M| %.2e' % (p, nm, np.abs(Du[sel]).max(), np.abs(Mu[sel]).max(), np.abs(Du - Mu)[sel].max()))
    else:
        keep = {}
        for n in range(24):
            res, band, chk = step(n, None, 96, 4); hi = step(n, None, 192, 4)[0]
            for p in PH:
                keep['D%s%02d' % (p, n)] = res[p][0]; keep['M%s%02d' % (p, n)] = res[p][1]; keep['H%s%02d' % (p, n)] = hi[p][0] - hi[p][1]
            keep['band%02d' % n] = band
            print(n, 'badw %.1e fit %.1e | D-M max %.2e | change 96->192 %.2e' % (chk['badw'], chk['fit'], max(np.abs(res[p][0] - res[p][1]).max() for p in PH), max(np.abs(res[p][0] - res[p][1] - (hi[p][0] - hi[p][1])).max() for p in PH)), flush=True)
            np.savez('n24.npz', **keep)
