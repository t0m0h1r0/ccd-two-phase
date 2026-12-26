"""E: time-order reading (table dc75c9db, lines of 685_e_time/TABLE3.md; grid 36)."""
import sys, json, math, numpy as np
sys.argv = ['ta.py', '--lib']; import os; A = os.environ['A_DIR'] + '/ta';   # A_DIR: A's local work directory (ta.py and the runs are not in the repository)
 src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
from curve import evalz
sys.path.append(os.path.dirname(os.path.abspath(__file__))); import read_colT as C
CS = os.environ['A_DIR'] + '/cstop/runs'; RUNS = {9: CS+'/h36_9', 18: CS+'/h36_18', 36: CS+'/h36_36', 72: CS+'/h36_72'}; OLD = A+'/runs/n36'; NEW = CS+'/n36'; h = 1/36; T_ = .075
def state(d, k): z = np.load('%s/s_%03d.npz' % (d, k)); return z['c1'], z['y1']
SP = {}
def space(d, k):
    if (d, k) not in SP: c, y = state(d, k); SP[d, k] = (c, y, RM.space(c)['S'])
    return SP[d, k]
def diff(da, Ma, db, Mb, j, ref):       # difference of run a and run b at time jT/3, on the points of run ref
    ca, ya, Sa = space(da, Ma*j//3); cb, yb, Sb = space(db, Mb*j//3); cr, yr, Sr = space(*ref); o = {}
    for p, nm in (('L', 'uL'), ('H', 'uH')):
        x, z, w = Sr.pts[p]; u, v, bad = T3.vel(Sa, p, ya, x, z); u2, v2, bad2 = T3.vel(Sb, p, yb, x, z)
        assert float(w[bad | bad2].sum()) == 0, ('outside dofs', p); o[nm] = math.sqrt(w @ ((u-u2)**2 + (v-v2)**2))
    s = np.arange(1024)*len(cb)/1024; o['dnu'], o['maxdist'] = C.dsnu(ca, evalz(cb, s)); return o
def R_of(d, M):
    G = {g['k']: g for g in map(json.loads, open(d+'/gate.jsonl'))}; tau = T_/M; u = tau*h**4; g = [G[k] for k in range(1, M+1)]
    return (math.sqrt(sum(x['eta']**2 for x in g)/tau) + sum(x['m']+x['qend']+x['s']+x['st']+x['area']+sum(x['kappa'])*(1+tau*h**-1.5)+sum(x['omega'])+sum(x['gap'])*u for x in g))/h**4, max(x['grad_y0'] for x in g)
print('gate 1')
for M, d in RUNS.items():
    L = [json.loads(l) for l in open(d+'/log')]; R = [x['rec'] for x in L if 'rec' in x and x['rec']['k'] > 0]; li = [x for x in L if 'lines' in x][0]['lines']; done = [x for x in L if 'done' in x or 'stopped' in x]
    over = {k: sum(r['stop'][k] > li[k]*(1+1e-9) for r in R) for k in li}; Rv, gp = R_of(d, M)
    print(' M=%d steps %d done %s | bad_w %g ratio [%.4f, %.4f] Wk %.3f (tau/2)gradP %.3f R/h4 %.2e | steps over stop line %s | N %s tau %.4e' % (M, len(R), done[0].get('done'), max(r['bad_w'] for r in R), min(r['ratio'][0] for r in R), max(r['ratio'][1] for r in R), max(r['W_kappa'] for r in R), gp, Rv, over, L[0]['head']['N'], L[0]['head']['tau']))
res = {}
for j in (1, 2, 3):
    ref = (RUNS[72], 72*j//3)
    d = {a: diff(RUNS[a], a, RUNS[b], b, j, ref) for a, b in ((9, 18), (18, 36), (36, 72))}
    fl = diff(OLD, 54, NEW, 54, j, ref); res[j] = (d, fl)
print('\nfield t | d1(9,18) d2(18,36) d3(36,72) | r1 r2 | floor (old vs new M=54) / d3')
r1s, r2s = [], []
for q in ('uL', 'uH', 'dnu'):
    for j in (1, 2, 3):
        d, fl = res[j]; a, b, c = d[9][q], d[18][q], d[36][q]; r1, r2 = a/b, b/c; r1s.append(r1); r2s.append(r2)
        print('%-3s %dT/3 | %.3e %.3e %.3e | %.2f %.2f | %.1e' % (q, j, a, b, c, r1, r2, fl[q]/c))
print('floor <= d3/10 in all 9:', all(res[j][1][q] <= res[j][0][36][q]/10 for q in ('uL','uH','dnu') for j in (1,2,3)), '| finite nonzero:', all(math.isfinite(res[j][0][a][q]) and res[j][0][a][q] > 0 for q in ('uL','uH','dnu') for j in (1,2,3) for a in (9,18,36)))
print('r2 any <= 2.83:', any(b <= 2.83 for b in r2s))
print('all r >= 3.3:', all(x >= 3.3 for x in r1s+r2s), '| any field both <= 2.83:', any(a <= 2.83 and b <= 2.83 for a, b in zip(r1s, r2s)))
json.dump(res, open('res36.json', 'w'), default=float)
