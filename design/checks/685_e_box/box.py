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
        # M, point part: - sum over crossed points of rho w y^K (B^K - B^K')
        m = (cx != dx) | (cz != dz); u, v = C(cx[m], cz[m], X[m], Z[m]); f = [rho[p]*w[m]*u, rho[p]*w[m]*v]
        scatter(Mo, cx[m], cz[m], X[m], Z[m], [-f[0], -f[1]]); scatter(Mo, dx[m], dz[m], X[m], Z[m], f)
        # M, area part: slivers between each face and its image (faces restricted to the phase at time n)
        gs, gsw = np.polynomial.legendre.leggauss(gs_); gs, gsw = (gs + 1)/2, gsw/2; gr, grw = np.polynomial.legendre.leggauss(gx_); gr, grw = (gr + 1)/2, grw/2
        for ax in (0, 1):                                             # 0: faces x = k h, 1: faces z = k h
            pa, pb = (poly.real, poly.imag) if ax == 0 else (poly.imag, poly.real)
            S0_, K_, L_, R_, ENDS = [], [], [], [], []
            for k in range(N):
                d0 = (pa - k*h + .5) % 1 - .5; d1 = np.roll(d0, -1); j = np.nonzero((np.sign(d0) != np.sign(d1)) & (np.abs(d0 - d1) < .5))[0]
                cuts = (pb[j] + (np.roll(pb, -1)[j] - pb[j])*d0[j]/(d0[j] - d1[j])) % 1
                e = np.unique(np.concatenate([np.arange(N + 1)*h, cuts])); lo, up = e[:-1], e[1:]; mid = (lo + up)/2; keep = up - lo > 1e-13; lo, up, mid = lo[keep], up[keep], mid[keep]
                xm, zm = (np.full(len(mid), k*h), mid) if ax == 0 else (mid, np.full(len(mid), k*h))
                isin = inside(poly, xm, zm); keep = isin if p == inner else ~isin
                for l_, u_ in zip(lo[keep], up[keep]):
                    for end_, sg_ in ((u_, 1.), (l_, -1.)):
                        if len(cuts) and np.abs(cuts - end_).min() < 1e-13: ENDS.append((k, int(math.floor((l_ + u_)/2*N)), end_, sg_))
                    s = l_ + (u_ - l_)*gs; S0_.append(s); K_.append(np.full(len(s), k)); L_.append(np.full(len(s), (u_ - l_))*gsw); R_.append(np.full(len(s), int(math.floor((l_ + u_)/2*N))))
            s, k, sw, row = [np.concatenate(v_) for v_ in (S0_, K_, L_, R_)]; e_ = 1e-6*h
            def face(s_): return Phi(p, k*h, s_) if ax == 0 else Phi(p, s_, k*h)
            F = face(s); Fp = face(s + e_); Fm = face(s - e_); along = (Fp[1 - ax] - Fm[1 - ax])/(2*e_); disp = F[ax] - k*h; disp = (disp + .5) % 1 - .5
            fr = np.where(disp >= 0, k - 1, k)
            if tool == 'count': print('p', p, 'ax', ax, 'face points', len(s), 'max disp/h %.3f' % (np.abs(disp).max()/h))
            if ENDS:                                                  # closure of each sliver along the interface c^{n+1}
                ek, erow, es, esg = [np.array(v_) for v_ in zip(*ENDS)]; E = face_at(p, ax, ek, es, Phi)
                sig = sigma_of(c1, E[0] + 1j*E[1]); X0 = ek*h; s2 = sig.copy()
                for _ in range(30):
                    z_ = evalz(c1, s2); d_ = evalz(c1, s2, 1); fz = (z_.real if ax == 0 else z_.imag) - X0; fz = (fz + .5) % 1 - .5; dv_ = d_.real if ax == 0 else d_.imag; s2 = s2 - np.clip(fz/dv_, -.2, .2)
                res_ = (((evalz(c1, s2).real if ax == 0 else evalz(c1, s2).imag) - X0 + .5) % 1 - .5)
                ok = (np.abs(res_) < 1e-12) & (np.abs(s2 - sig) < .5); chk['ends_bad'] = chk.get('ends_bad', 0) + int((~ok).sum()); chk['ends'] = chk.get('ends', 0) + len(ok)
                chk['end_off'] = max(chk.get('end_off', 0.), float(np.abs(evalz(c1, sig) - (E[0] + 1j*E[1]) - np.round((evalz(c1, sig) - (E[0] + 1j*E[1])).real)).max()))
                ek, erow, esg, sig, s2, X0 = ek[ok], erow[ok], esg[ok], sig[ok], s2[ok], X0[ok]; fr2 = np.where(((E[ax][ok] - X0 + .5) % 1 - .5) >= 0, ek - 1, ek)
                for g1, w1 in zip(gs[::1], gsw):                      # sigma from E to the face line
                    sg1 = sig + (s2 - sig)*g1; z_ = evalz(c1, sg1); d_ = evalz(c1, sg1, 1); xa = (z_.real, z_.imag); da = (d_.real, d_.imag)
                    wsum = w1*(s2 - sig); across = X0 + ((xa[ax] - X0 + .5) % 1 - .5); al = xa[1 - ax]
                    al = (erow + .5)*h + ((al - (erow + .5)*h + .5) % 1 - .5)
                    for g_, gw_ in zip(gr, grw):
                        t_ = X0 + (across - X0)*g_; xx, zz = (t_, al) if ax == 0 else (al, t_); wt = rho[p]*esg*wsum*da[1 - ax]*(across - X0)*gw_
                        own = (fr2, erow) if ax == 0 else (erow, fr2); left = (ek - 1, erow) if ax == 0 else (erow, ek - 1); right = (ek, erow) if ax == 0 else (erow, ek)
                        u, v = C(own[0], own[1], xx, zz); f = [wt*u, wt*v]
                        scatter(Mo, left[0], left[1], xx, zz, f); scatter(Mo, right[0], right[1], xx, zz, [-f[0], -f[1]])
            for g_, gw_ in zip(gr, grw):
                ta_ = k*h + disp*g_; tb_ = F[1 - ax]; xx, zz = (ta_, tb_) if ax == 0 else (tb_, ta_)
                wt = rho[p]*sw*along*disp*gw_
                own = (fr, row) if ax == 0 else (row, fr); left = (k - 1, row) if ax == 0 else (row, k - 1); right = (k, row) if ax == 0 else (row, k)
                u, v = C(own[0], own[1], xx, zz); f = [wt*u, wt*v]
                scatter(Mo, left[0], left[1], xx, zz, f); scatter(Mo, right[0], right[1], xx, zz, [-f[0], -f[1]])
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
            res, band, chk = step(n)
            keep.update({'D%s%02d' % (p, n): res[p][0] for p in PH}); keep.update({'M%s%02d' % (p, n): res[p][1] for p in PH}); keep['band%02d' % n] = band
            print(n, 'badw %.1e fit %.1e' % (chk['badw'], chk['fit']), flush=True)
        np.savez('n24.npz', **keep)
