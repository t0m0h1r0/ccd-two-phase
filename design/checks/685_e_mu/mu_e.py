# E: independent point-value computation of mu_K, mu-hat_K, s_K (the numbers behind theta and the contraction lines), against gcore. Toy example only; no record placement.
# usage: mu_e.py [altered_gcore.py]   (prints the relative difference core - dense per case; then the absolute floor on stronger lifts)
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '685_a_gn')); import toy, gcore as G
def dense_mu(cells, pat):
    q_ = list(cells); raw = {q: cells[q].raw for q in q_}
    pol = lambda x, y, K: np.stack([np.ones_like(x), x-K[0], y-K[1], (x-K[0])**2, (x-K[0])*(y-K[1]), (y-K[1])**2], 1)
    new = {}; old = {}
    for q in q_:
        X, Y, W, b, x2, y2, w2, b2, T = raw[q]; n = T[0].shape[1]-2
        new[q] = (x2, y2, w2*W.sum()/w2.sum(), [b2@T[c][:, :n] for c in (0, 1)]); old[q] = (X, Y, W, [b@T[c][:, :n] for c in (0, 1)])
    out = {}
    for K in q_:
        res = []
        for P in (pat[K], pat[K] if K in pat[K] else pat[K]+[K]):
            x = np.concatenate([new[q][0] for q in P]); y = np.concatenate([new[q][1] for q in P]); om = np.concatenate([new[q][2] for q in P])
            sw = np.sqrt(om)[:, None]; _, R = np.linalg.qr(sw*pol(x, y, K)); ri = np.linalg.inv(R)
            qp = pol(x, y, K)@ri; X, Y, mo, Vo = old[K]; xk, yk, ok, Vn = new[K]; qo, qn = pol(X, Y, K)@ri, pol(xk, yk, K)@ri
            A, ro, rn = [], [], []
            P0 = pat[K]; x0, y0, om0 = [np.concatenate([new[q][i] for q in P0]) for i in (0, 1, 2)]; sw0 = np.sqrt(om0)[:, None]; _, R0_ = np.linalg.qr(sw0*pol(x0, y0, K)); ri0 = np.linalg.inv(R0_); p0, qo, qn = pol(x0, y0, K)@ri0, pol(X, Y, K)@ri0, pol(xk, yk, K)@ri0   # numerator: r^w on the PLAIN patch (D2 8038238239: only the denominator changes)
            for c in (0, 1):
                V = np.vstack([new[q][3][c] for q in P]); co = qp.T@(om[:, None]*V); A.append(sw*(V-qp@co)); V0 = np.vstack([new[q][3][c] for q in P0]); c0 = p0.T@(om0[:, None]*V0); ro.append(Vo[c]-qo@c0); rn.append(Vn[c]-qn@c0)
            _, S, Vt = np.linalg.svd(np.vstack(A), full_matrices=False); kp = S > S[0]*1e-10; Xn = Vt[kp].T/S[kp]
            rr = sum((ro[c]@Xn).T@(mo[:, None]*(ro[c]@Xn)) - (rn[c]@Xn).T@(ok[:, None]*(rn[c]@Xn)) for c in (0, 1))
            qr = np.vstack([qo.T@(mo[:, None]*(ro[c]@Xn)) - qn.T@(ok[:, None]*(rn[c]@Xn)) for c in (0, 1)])
            res += [max(0., -np.linalg.eigvalsh((rr+rr.T)/2)[0]), np.linalg.norm(qr, 2)]
        E = qo.T@(mo[:, None]*qo) - qn.T@(ok[:, None]*qn)   # q of the plain patch
        x = np.concatenate([new[q][0] for q in pat[K]]); y = np.concatenate([new[q][1] for q in pat[K]]); om = np.concatenate([new[q][2] for q in pat[K]])
        _, R = np.linalg.qr(np.sqrt(om)[:, None]*pol(x, y, K)); ri = np.linalg.inv(R); qo, qn = pol(old[K][0], old[K][1], K)@ri, pol(new[K][0], new[K][1], K)@ri
        E = qo.T@(old[K][2][:, None]*qo) - qn.T@(new[K][2][:, None]*qn)
        out[K] = dict(m1=res[0], m2=res[1], h1=res[2], h2=res[3], s=np.linalg.norm(E[:, 1:]))
    return out
def cmp(cells, pat, mod):
    p = mod.Prob(cells, pat, ncheck=2); D = dense_mu(cells, pat); w = dict(mu=0., muh=0., s=0.); nb = 0
    for K, k in p.K.items():
        d = D[K]; nb += K not in pat[K]
        for z, a, b in (('mu', k['mu'], max(d['m1'], d['m2'])), ('muh', k['muh'], max(d['h1'], d['h2'])), ('s', k['s'], d['s'])): w[z] = max(w[z], abs(a-b)/max(b, 1e-9))
    return w, nb, len(p.K)
CASES = [dict(eps=1e-3, H=.3, seed=4), dict(eps=1e-2, H=.05, seed=5), dict(eps=1e-1, H=1., seed=6), dict(eps=1e-2, H=.3, seed=7, nf=20), dict(eps=1e-7, H=.3, seed=8, lift=4.), dict(eps=1e-7, H=.3, seed=8, lift=12.)]
if __name__ == '__main__':
    import importlib.util
    mod = G
    if len(sys.argv) > 1:
        sp = importlib.util.spec_from_file_location('gm', sys.argv[1]); mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
    for c in CASES:
        c = dict(c); cells, pat = toy.build(c.pop('eps'), c.pop('H'), c.pop('seed'), **c)
        w, nb, n = cmp(cells, pat, mod); print('rel. diff core-dense: mu %.2e muh %.2e s %.2e | K %d, cut K %d' % (w['mu'], w['muh'], w['s'], n, nb), flush=True)
    for lift in (12., 18., 24.):   # round-off floor of mu as the extension constant C2 grows (absolute difference of the two writings)
        cells, pat = toy.build(1e-9, .3, 8, lift=lift); p = mod.Prob(cells, pat, ncheck=2); o = p.run(); D = dense_mu(cells, pat)
        dm = max(abs(k['mu'] - max(D[K]['m1'], D[K]['m2'])) for K, k in p.K.items()); dh = max(abs(k['muh'] - max(D[K]['h1'], D[K]['h2'])) for K, k in p.K.items())
        print('lift %g C2 %.1e | abs diff mu %.2e muh %.2e' % (lift, o['C2'], dm, dh), flush=True)
