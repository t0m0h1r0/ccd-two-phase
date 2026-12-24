# Reader of the record scripts (vo/v4.py, th.py, tile4.py; unchanged) into gcore.Prob, and the rows of the reading table (gn_table of 8039593505).
# usage (inside the vo/ tree):  gd3.py tool [0|1|2]    known-answer rows on an artificial circle (r = 8, not a placement of the record), identity and translation maps, no vortex, no Theta
#                               gd3.py row <N> <j|twin> [W]      a row of the record placement: CLOSED until the reading table is fixed (needs the file OPEN next to this script)
#                               gd3.py real <N> <j>              the separation row (fold / 7): CLOSED likewise
import sys, os, time, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.getcwd()); ARGS = sys.argv[1:]; sys.argv = sys.argv[:1]
import v2, v4, tile4, tile, th, gcore as G
from v4 import *; A_ = ARGS
def ks_patches(g, W):                         # every cell whose field or whose patch touches a window field; T and the patch rule as in v4.Geo (T recomputed on the whole box and compared with Geo where Geo has it)
    s, xt, ph, ct = g.s, g.xt, g.ph, g.ct; loc = lambda q: [(0, q[0] + a - 2, q[1] + b - 2) for a in range(6) for b in range(5)] + [(1, q[0] + a - 2, q[1] + b - 2) for a in range(5) for b in range(6)]; LL = W + 12
    nodes = [z for z in ((ct[0] + a, ct[1] + b) for a in range(-W, W + 1) for b in range(-W, W + 1)) if s.inner(z)]; ed = sorted({e for (a, b) in nodes for e in ((0, a, b), (0, a, b - 1), (1, a, b), (1, a - 1, b)) if xt.free(e)}); ei = {e: n for n, e in enumerate(ed)}; assert len(ed) == g.n
    box = [K for K in ((ct[0] + a, ct[1] + b) for a in range(-LL, LL + 1) for b in range(-LL, LL + 1)) if ph.meets(*K)]; T, pat, rds, dT = {}, {}, {}, 0.
    for K in box:
        M = np.zeros((60, g.n)); rd = set()
        for m, e in enumerate(loc(K)):
            for q, w in ([(e, 1.)] if xt.free(e) else xt.tie(e)):
                rd |= set(v4.ends(q))
                if q in ei: M[m, ei[q]] += w
        T[K], rds[K] = M, rd
        if K in g.T: dT = max(dT, np.abs(M - g.T[K]).max())
    assert dT == 0., dT; sup = {q for q, M in T.items() if np.abs(M).max() > 0}; assert all(max(abs(q[0] - ct[0]), abs(q[1] - ct[1])) < LL - 1 for q in sup)
    for K in box:
        P = sorted({(j[0] + a, j[1] + b) for j in rds[K] for a in range(-3, 3) for b in range(-3, 3) if s.full(j[0] + a, j[1] + b)})
        if K in sup or any(q in sup for q in P): pat[K] = P
    return pat, sup, T
def prob(g, N, sg, j, cache, W, vel=None, D=None, cf=1.):
    ph, ct = g.ph, g.ct; k = 2*np.pi/N; D = 1.8/N if D is None else D; v = tile.Vel(sg[0], sg[1], k, ct[0] + .5, ct[1] + .75, k*k*24/N*cf, None) if vel is None else vel
    aw = None if j is None else lines(g, N, D, sg, j); TH = thetas(g, N, D, v, aw); tile4.reset(); pat, sup, T_ = ks_patches(g, W); cells = sorted({q for P in pat.values() for q in P} | set(pat)); C = {}; ek = {}; t1 = 0.
    out = [q for q in cells if q not in T_]; assert all(q not in sup for q in out)   # patch cells beyond the box carry no window field
    for q in cells:
        near = aw is not None and dist(ph, q) <= aw[1] + .75; key = (N, q)
        if near: r = rule_pair(ph, q, v, D, N, TH)
        else:
            if key not in cache: cache[key] = rule_pair(ph, q, v, D, N, TH if aw is None else {a: (b[0], None) for a, b in TH.items()})
            r = cache[key]
        if r[0] is None and r[1] is None: pat.pop(q, None); continue
        assert r[0] is not None and r[1] is not None, ('one-sided cell', q)
        ref = ph.pts(*q, 0.)[2].sum() if not ph.full(*q) else 1.; t1 = max(t1, abs(r[0][2].sum() - ref), abs(r[1][2].sum() - ref)); M = T_.get(q, np.zeros((60, g.n)))
        one = np.zeros((60, 2)); one[:30, 0] = 1.; one[30:, 1] = 1.        # constant velocity: u = 1 (edges of kind 0), v = 1; checked below
        T = np.hstack([M, one]); b = [g.basis(q, r_[0], r_[1]) for r_ in r]; cst = max(np.abs(b[0][0].sum(1) - b[0][0].sum(1)[0]).max(), np.abs(b[0][1].sum(1) - b[0][1].sum(1)[0]).max()); assert cst < 1e-12 and abs(b[0][0].sum(1)[0]) > .5, ('constant', q, cst)
        C[q] = G.Cell((q[0] + .5, q[1] + .5), (r[0][0], r[0][1], r[0][2], b[0]), (r[1][0], r[1][1], r[1][2], b[1]), (T[:30], T[30:])); ek[q] = v4.epK(r[0], r[1], q)
    p = G.Prob(C, pat, ncheck=2); st = dict(tile4.STAT); return p, dict(ek=ek, aw=aw, T1=t1, out=len(out), nsup=len(sup), bad=st['bad'], neg=st['neg'], gap=max(T.gap for _, T in TH.values()) if aw else 0.)
def record(g, p, o, m, N, full=True):         # the quantities of the reading table and the M3, M4 records
    h = 1./N; pw = dict(inner=3., band=2.5, vertex=2.); reg = lambda K: 'vertex' if g.vt.get(K) else ('inner' if all(g.s.full(K[0] + a, K[1] + b) for a in (-1, 0, 1) for b in (-1, 0, 1)) else 'band'); r = dict(o)
    r['s_kou'], r['s_otsu'], r['s_hei'] = [z/h**1.5 for z in (o['e'], o['e'] + o['Sth0'], o['e'] + o['Shat'])]; mh = {}
    for K, k in p.K.items(): mh[reg(K)] = max(mh.get(reg(K), 0.), k['muh'])
    r['muh_reg'] = mh; r['m'] = max(v_/h**pw[z] for z, v_ in mh.items()); r['g/tau'] = o['g']/(1.8*h*h); r['ek'] = max(m['ek'].values()); r['meta'] = {k: v_ for k, v_ in m.items() if k != 'ek'}
    if full:
        Ks = sorted(p.K, key=lambda K: -p.K[K]['mu'])[:5]; r['where'] = p.where(Ks); r['worst'] = {str(K): {z: p.K[K][z] for z in ('mu', 'm1', 'm2', 'muh', 'h1', 'h2', 's', 'ep', 'et', 'kap', 'C2')} | dict(ek=m['ek'][K], Lam=p.Lam(K)) for K in Ks}
    return r
def circle(r=8., c=(.37, .21), W=4):
    Ph_ = v4.PL[0][1].__class__; ph = Ph_(c, r, True); ct = (int(np.floor(c[0])), int(np.floor(c[1] + r)) - 1); nm = 'artificial'; v4.PL[:] = [z for z in v4.PL if z[0] != nm] + [(nm, ph, ct, None)]; v4.W_ = W; return v4.Geo(nm)
TOOL = (('identity', (0., 0.), None), ('identity with the Theta lines j=2', (0., 0.), 2), ('translation', (1., .6), None))
def save(r, nm, d='rows'):
    fn = os.path.join(HERE, d, nm + '.json'); os.makedirs(os.path.dirname(fn), exist_ok=True); assert not os.path.exists(fn), fn; json.dump(r, open(fn, 'w'), default=float); json.load(open(fn)); return os.path.basename(fn)
if __name__ == '__main__':
    t0 = time.time(); js = lambda r: {k: v_ for k, v_ in r.items()}
    if A_[0] == 'tool':
        g = circle(); print('geo %.0fs n=%d K=%d' % (time.time() - t0, g.n, len(g.K)), flush=True); bad = 0
        for nm, sg, j in (TOOL if len(A_) < 2 else [TOOL[int(A_[1])]]):
            t = time.time(); vel = tile.Vel(sg[0], sg[1], 0., 0., 0., 0., None); p, m = prob(g, 24, sg, j, {}, 4, vel=vel); t1 = time.time(); o = p.run(); r = record(g, p, o, m, 24)
            lim = 1e-9; good = max(abs(o['g']), abs(o['gJ']), o['g_otsu'], o['g_hei'], o['g_cut'] - o['g'], o['s'], o['muh']) <= lim and o['ep'] <= 1e-4 and o['et'] <= 1e-4 and o['e'] <= lim and max(o['one'], o['mom'], o['mom1']) <= 1e-9 and m['bad'] == 0 and m['neg'] == 0; bad += not good
            save(r, 'tool_' + nm.replace(' ', '_').replace('=', ''), 'rows_tool'); print(nm, 'OK' if good else 'NG', '| rules %.0fs core %.0fs' % (t1 - t, time.time() - t1), json.dumps(r, default=float), flush=True)
        print('TOOLS OK' if not bad else 'TOOLS NG'); sys.exit(bool(bad))
    if not os.path.exists(os.path.join(HERE, 'OPEN')): sys.exit('closed: the rows of the record placement wait for the fixed reading table')
    N = int(A_[1]); j = None if A_[2] == 'twin' else int(A_[2]); W = int(A_[3]) if len(A_) > 3 else 4; nm, sg = pick()[0]; v4.W_ = W; g = v4.Geo(nm); p, m = prob(g, N, sg, j, {}, W, cf=1/7 if A_[0] == 'real' else 1.); o = p.run(); r = record(g, p, o, m, N); r.update(row=A_, name=nm, sg=sg, W=W)
    print('done', save(r, '_'.join(A_)), '%.0fs' % (time.time() - t0))   # values stay in the file: opened by the reader of the table
