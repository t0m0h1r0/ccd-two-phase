# Known-answer rows of gcore.py on a small artificial example (no placement of the record, no fluid, no flow map).
# Grid: 7 x 6 full cells and a cut top row of height H. Fields: 2 components, cubic tensor splines; the cut row uses the polynomial of the full cell below (so a quadratic on the patch is the same quadratic on K).
# Old points = 5 x 5 Gauss points and weights, new points = old points moved by eps * random and re-weighted by eps * random.
# usage: toy.py   (prints every row and TOOLS OK / TOOLS NG)
import sys, numpy as np, scipy.linalg as sl
from numpy.polynomial import polynomial as Pl
import gcore as G
NX, NY = 7, 6
def pieces():                                 # cubic cardinal spline pieces on [0,1], monomials of the local coordinate
    return np.array([[1, -3, 3, -1], [4, 0, -6, 3], [1, 3, 3, -3], [0, 0, 0, 1]])/6.
def build(eps, H, seed, nf=None, move=True, same=False, lift=0.):
    rng = np.random.default_rng(seed); pc = pieces(); nx, ny = NX + 3, NY + 3; n1 = nx*ny; g, w = np.polynomial.legendre.leggauss(5); g, w = (g + 1)/2, w/2; cells, pat = {}, {}
    mix = None if nf is None else np.linalg.qr(rng.normal(size=(2*n1, nf)))[0]
    for i in range(NX):
        for k in range(NY + 1):
            h = H if k == NY else 1.; kk = min(k, NY - 1); X, Y = [z.ravel() for z in np.meshgrid(i + g, k + (lift if k == NY else 0.) + h*g, indexing='ij')]; W = h*np.outer(w, w).ravel()
            t = np.zeros((16, n1))           # local basis (x-i)^a (y-kk)^b
            for a in range(4):
                for b in range(4): t[:, (i + a)*ny + kk + b] = np.outer(pc[a], pc[b]).ravel()
            T = [np.hstack([t, 0*t]), np.hstack([0*t, t])]; T = T if mix is None else [z @ mix for z in T]
            one = np.zeros((16, 2)); T = [np.hstack([T[c], one + np.eye(16)[:, :1]*np.eye(2)[c][None]]) for c in (0, 1)]
            B = lambda x, y: (Pl.polyvander(x - i, 3)[:, :, None]*Pl.polyvander(y - kk, 3)[:, None, :]).reshape(len(x), 16)
            r = rng.uniform(-1, 1, (3, len(X))); x2, y2, w2 = (X + eps*h*r[0], Y + eps*h*r[1], W*(1 + eps*r[2])) if move and not same else (X, Y, W*(1 + (0 if same else eps)*r[2]))
            b, b2 = B(X, Y), B(x2, y2); cells[i, k] = G.Cell((i + .5, k + (lift if k == NY else 0.) + .5*h), (X, Y, W, (b, b)), (x2, y2, w2, (b2, b2)), T); cells[i, k].raw = (X, Y, W, b, x2, y2, w2, b2, T)
            pat[i, k] = [(a, b_) for a in range(max(0, min(i - 1, NX - 3)), max(3, min(i + 2, NX))) for b_ in range(max(0, min(kk - 1, NY - 3)), max(3, min(kk + 2, NY)))]
    return cells, pat
def dense(cells, pat, th0, thm, thh):         # independent: point values, loops, weighted least squares, scipy; the definitions of 8026354949 written once more
    q_, off = list(cells), {}; no = nn = 0
    for q in q_: c = cells[q].raw; off[q] = (no, nn); no += len(c[2]); nn += len(c[6])
    f = cells[q_[0]].raw[8][0].shape[1]; Vo, Vn, mo, om, xn, yn = np.zeros((2, no, f)), np.zeros((2, nn, f)), np.zeros(no), np.zeros(nn), np.zeros(nn), np.zeros(nn); io, in_ = {}, {}
    for q in q_:
        X, Y, W, b, x2, y2, w2, b2, T = cells[q].raw; a, b_ = off[q]; io[q], in_[q] = np.arange(a, a + len(W)), np.arange(b_, b_ + len(w2)); mo[io[q]] = W; om[in_[q]] = w2*W.sum()/w2.sum(); xn[in_[q]], yn[in_[q]] = x2, y2
        for c in (0, 1): Vo[c, io[q]], Vn[c, in_[q]] = b @ T[c], b2 @ T[c]
    pol = lambda x, y, K: np.stack([np.ones_like(x), x - K[0], y - K[1], (x - K[0])**2, (x - K[0])*(y - K[1]), (y - K[1])**2], 1); R0 = Vn.copy(); pr = {}
    for K in q_:
        ip = np.concatenate([in_[q] for q in pat[K]]); p = pol(xn[ip], yn[ip], K); q, r = np.linalg.qr(np.sqrt(om[ip])[:, None]*p); ri = np.linalg.inv(r); qp = p @ ri; X, Y = cells[K].raw[:2]; a, b = pol(X, Y, K) @ ri, pol(xn[in_[K]], yn[in_[K]], K) @ ri; mK, oK = mo[io[K]], om[in_[K]]; pr[K] = (ip, qp)
        for c in (0, 1): vb = (om[ip] @ Vn[c, ip])/om[ip].sum(); lq = a.T @ (mK[:, None]*Vo[c, io[K]]) - b.T @ (oK[:, None]*Vn[c, in_[K]]); l1 = a.T @ mK - b.T @ oK; R0[c, ip] += qp @ (lq - np.outer(l1, vb))
    def S(V, th, kind):
        O = V.copy()
        for K in q_:
            ip, qp = pr[K]
            if kind == 'h' and K not in pat[K]: ip = np.concatenate([ip, in_[K]]); qp = pol(xn[ip], yn[ip], K)
            if kind == '0': qp = np.ones((len(ip), 1))
            sw = np.sqrt(om[ip])[:, None]
            for c in (0, 1): O[c, ip] -= th[K]*(V[c, ip] - qp @ np.linalg.lstsq(sw*qp, sw*V[c, ip], rcond=None)[0])
        return O
    vals = dict(kou=R0, otsu=S(R0, th0, '0'), now=S(S(R0, thm, 'm'), th0, '0'), hei=S(S(R0, thh, 'h'), th0, '0')); n = f - 2
    gr = lambda V, m: sum((V[c, :, :n].T*m) @ V[c, :, :n] for c in (0, 1)); return {k: gr(V, om) for k, V in vals.items()}, gr(Vo, mo), gr(R0 - Vn, om)
OK = True
def row(nm, val, good, note=''):
    global OK; OK &= bool(good); print('%-58s %-34s %s %s' % (nm, val, 'OK' if good else 'NG', note), flush=True)
f = lambda *z: ' '.join('%.3e' % x for x in z)
def go(*a, **k): p = G.Prob(*build(*a, **k), ncheck=2); return p, p.run()
if __name__ == '__main__':
    # 1. the same points on both sides
    p, o = go(0., .3, 1, same=True); row('1 same rule: |g_n|, e_n, max mu, max s', f(abs(o['g']), o['e'], o['mu'], o['s']), max(abs(o['g']), o['e'], o['mu'], o['s']) <= 1e-12); row('1 same rule: every form |g|', f(*[abs(o['g_' + z]) for z in ('otsu', 'hei')]), max(o['g_otsu'], o['g_hei']) <= 1e-12)
    # 2., 3. constants, momentum, (S-iii)
    for eps in (1e-3, 1e-1): p, o = go(eps, .3, 2); row('2 eps=%g: R1=1, momentum (fields, constants), all forms' % eps, f(o['one'], o['mom'], o['mom1']), max(o['one'], o['mom'], o['mom1']) <= 1e-12); row('3 eps=%g: (S-iii) residual / largest term' % eps, f(o['S3'], o['S3big']), o['S3'] <= 1e-10 and o['S3big'] > eps*1e-2)
    # 4. slope in eps, points and weights / weights only
    for mv in (True, False):
        V = [go(e, .3, 3, move=mv)[1] for e in (1e-3, 1e-4, 1e-5)]; r = [np.log10(V[i][z]/V[i + 1][z]) for z in ('g', 'e') for i in (0, 1)]; row('4 slope of g_n, e_n in eps (move=%s)' % mv, f(*r), all(.9 <= x <= 1.1 for x in r), 'g_n/eps %.3f e_n/eps %.3f' % (V[1]['g']/1e-4, V[1]['e']/1e-4))
    # 5. order of the forms, theorem 1, lemma 3, lemma S0, (U1); 2 sizes of the cut row, 4 strengths, 3 draws
    bad = dict(ep=-9., otsu=-9., cut=-9., hat=-9., lem=-9., u1=-9., u1J=-9., thm=-9., hei=-9.); cnt = dict(thm=0, hei=0, big=0, now_over=0, lem=0)
    for H in (.3, .05, 1.):
        for eps in (1e-5, 1e-3, 1e-2, 1e-1):
            for sd in (4, 5, 6):
                p, o = go(eps, H, sd); mx = lambda k, z: bad.__setitem__(k, max(bad[k], z)); mx('otsu', o['g_otsu'] - o['g']); mx('cut', o['g_cut'] - o['g']); mx('hat', o['hat>rel']); mx('ep', o['ep']); mx('u1', o['g'] - o['U1']); mx('u1J', o['gJ'] - o['U1J'])
                if o['Sth0'] <= .125: mx('lem', o['lemS0']); cnt['lem'] += 1
                if max(o['Sth'], o['Sth0']) <= .125: mx('thm', o['g_now']); cnt['thm'] += 1
                if o['Shat'] <= .4 and o['Sth0'] <= .125: mx('hei', o['g_hei']); cnt['hei'] += 1
                cnt['big'] += o['Sth'] > 2; cnt['now_over'] += o['g_now'] > o['g']*(1 + 1e-9)
                print('   H=%g eps=%g sd=%d | g %s | e %.2e | sums th %.2e th0 %.2e hat %.2e | C2 %.1e kap %.1f smin %.1e gap %.1e %.1e %.1e' % (H, eps, sd, f(*[o[z] for z in ('g', 'g_otsu', 'g_now', 'g_cut', 'g_hei')]), o['e'], o['Sth'], o['Sth0'], o['Shat'], o['C2'], o['kap'], o['smin'], *o['gap']), flush=True)
    row('5 otsu - kou, truncated - kou (largest)', f(bad['otsu'], bad['cut']), max(bad['otsu'], bad['cut']) <= 1e-12); row('5 mu-hat - mu, relative (largest)', f(bad['hat']), bad['hat'] <= 1e-6)
    row('5 theorem 1: growth of the present form when sums <= 1/8', f(bad['thm']), cnt['thm'] >= 3 and bad['thm'] <= 1e-12, 'rows %d' % cnt['thm']); row('5 lemma 3: growth of hei when hat <= 2/5, th0 <= 1/8', f(bad['hei']), cnt['hei'] >= 3 and bad['hei'] <= 1e-12, 'rows %d' % cnt['hei'])
    row('5 lemma S0: top of the matrix inequality', f(bad['lem']), cnt['lem'] >= 3 and bad['lem'] <= 1e-12, 'rows %d' % cnt['lem']); row('5 (U1): g_n - bound, g_J - bound', f(bad['u1'], bad['u1J']), max(bad['u1'], bad['u1J']) <= 1e-12)
    row('5 eps+ <= 1 (largest)', f(bad['ep']), bad['ep'] <= 1)
    row('5 the order test can fail: rows with sum > 2, present form > kou', '%d %d' % (cnt['big'], cnt['now_over']), cnt['big'] > 0 and cnt['now_over'] > 0)
    # 6. dense check, small field space
    for eps, H, nf in ((1e-2, .3, 20), (1e-1, .05, 12), (1e-1, 1., None)):
        c, P = build(eps, H, 7, nf=nf); p = G.Prob(c, P, ncheck=2); o = p.run(); th = [{K: 2*k[z] for K, k in p.K.items()} for z in ('s', 'mu', 'muh')]; A, G0, EE = dense(c, P, *th); rg = np.random.default_rng(0); n = G0.shape[0]; w = []
        for nm, key in (('kou', 'g'), ('otsu', 'g_otsu'), ('now', 'g_now'), ('hei', 'g_hei')):
            lam, V = sl.eigh(A[nm], G0); q = lambda z: np.sum(z*(A[nm] @ z), 0)/np.sum(z*(G0 @ z), 0) - 1; rr = q(np.linalg.solve(np.linalg.cholesky(G0).T, rg.normal(size=(n, 4000)))).max(); w += [abs(o[key] - (lam[-1] - 1)), abs(q(V[:, -1:])[0] - o[key]), rr - o[key]]
        w += [abs(o['e'] - np.sqrt(sl.eigh(EE, G0, eigvals_only=True)[-1]))]
        row('6 eps=%g H=%g n=%d: core - dense (4 forms, e_n); random - top' % (eps, H, n), f(max(abs(z) for i, z in enumerate(w) if i % 3 != 2 or i == 12), max(w[2::3][:4])), max([abs(z) for i, z in enumerate(w) if i % 3 != 2 or i == 12]) <= 1e-8 and max(w[2::3][:4]) <= 1e-12, 'g %s e %.3e' % (f(o['g'], o['g_otsu'], o['g_now'], o['g_hei']), o['e']))
    # 6b. the cut row lifted by some cells: the extension constant C2 of the size of the record (1e9)
    for lift, eps in ((4., 1e-7), (12., 1e-7), (12., 1e-9)):
        c, P = build(eps, .3, 8, lift=lift); p = G.Prob(c, P, ncheck=2); o = p.run(); th = [{K: 2*k[z] for K, k in p.K.items()} for z in ('s', 'mu', 'muh')]; A, G0, EE = dense(c, P, *th); lam = lambda M: sl.eigh(M, G0, eigvals_only=True)[-1]; d = [abs(o[k] - (lam(A[nm]) - 1)) for nm, k in (('kou', 'g'), ('otsu', 'g_otsu'), ('hei', 'g_hei'))]; de = abs(o['e']**2 - lam(EE)); fl = 2.2e-16/o['smin']**2   # fl = worst-case round-off of the dense side, for the record
        row('6b lift=%g eps=%g: R1, momentum, S-iii; |core - dense| g, e^2; eps/smin^2' % (lift, eps), f(o['one'], o['mom'], o['S3'], max(d), de, fl), max(o['one'], o['mom']) <= 1e-9 and o['S3']*o['S3big'] <= 1e-12 and max(max(d), de) <= 1e-9, 'S-iii abs %.1e C2 %.1e smin %.1e gap %.1e %.1e %.1e | g %s e %.2e | sums %s | hat>rel %.1e' % (o['S3']*o['S3big'], o['C2'], o['smin'], *o['gap'], f(*[o[z] for z in ('g', 'g_otsu', 'g_now', 'g_cut', 'g_hei')]), o['e'], f(o['Sth'], o['Sth0'], o['Shat']), o['hat>rel']))
    print('TOOLS OK' if OK else 'TOOLS NG'); sys.exit(not OK)
