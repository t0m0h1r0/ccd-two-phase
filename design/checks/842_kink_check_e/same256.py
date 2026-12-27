"""E: time-order reading (table 071d7b01, lines of 685_e_time/TABLE.md)."""
import os, sys, json, math, numpy as np
sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']; src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
from curve import evalz
sys.path.append(os.environ['COLT_DIR']); import read_colT as C
CS = os.environ['RUNS']; RUNS = {6: CS+'/h24_6', 12: CS+'/h24_12', 24: CS+'/n24', 48: CS+'/h24_48'}; OLD = A+'/runs/n24'; h = 1/24; T_ = .075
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
R64, R128 = CS+'/n24', CS+'/n24_256'
L = [json.loads(l) for l in open(R128+'/log')]; H = L[0]['head']; R = [x['rec'] for x in L if 'rec' in x and x['rec']['k'] > 0]; li = [x for x in L if 'lines' in x][0]['lines']; Rv, gp = R_of(R128, 24)
H0 = json.loads(open(R64+'/log').readline())['head']
print('head: NTH', H['NTH'], '(n24', H0['NTH'], ') | other head values differing:', [k for k in H0 if k not in ('NTH', 'sha256', 'u0_L', 'smin0') and H0[k] != H[k]])
G_=[json.loads(l) for l in open(R128+'/gate.jsonl')]; print('gate lines', len(G_), 'max grad %.3f grad_y0 %.3f' % (max(g['grad'] for g in G_), max(g['grad_y0'] for g in G_)), 'max Wk %.3f' % max(r['W_kappa'] for r in R)); assert H['NTH']==4096 and len(G_)==24
print('done', any(x.get('done') is True for x in L), 'steps', len(R), '| bad_w %g' % max(r['bad_w'] for r in R), 'ratio [%.4f, %.4f] R/h4 %.2e (tau/2)gradP %.3f' % (min(r['ratio'][0] for r in R), max(r['ratio'][1] for r in R), Rv, gp), '| steps over stop line', {k: sum(r['stop'][k] > li[k]*(1+1e-9) for r in R) for k in li})
d3 = dict(uL=(1.04e-5, 1.99e-5, 2.02e-5), uH=(3.09e-6, 5.90e-6, 1.01e-5), dnu=(1.27e-6, 2.50e-6, 3.63e-6)); ok = True
for q in ('uL', 'uH', 'dnu'):
    for j in (1, 2, 3):
        d = diff(R64, 24, R128, 24, j, (CS+'/h24_48', 48*j//3)); x = d[q]; line = d3[q][j-1]/10; ok &= x <= line
        print('%-3s %dT/3 | |64 - 256| %.3e | d3/10 %.3e | ratio %.2e %s' % (q, j, x, line, x/line, '' if x <= line else 'OVER'))
print('word:', 'same (match)' if ok else 'no match')
