"""E: reading of measurement (3) (685_e_time/TABLE2.md, fixed 90c5a904).  usage (env N, TADIR, TAE, CSRUNS): r3.py"""
import sys, json, math, numpy as np
sys.argv = ['ta.py', '--lib']; import os; A = os.environ['TADIR']; src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")])
from curve import evalz
sys.path.append(os.environ['TAE']); import read_colT as C
CS = os.environ['CSRUNS']; CF = {24: (CS+'/h24_6', 6, CS+'/n24', 24), 36: (CS+'/h36_9', 9, CS+'/n36', 54), 48: (CS+'/t12', 12, CS+'/n48', 96)}; T_ = .075; h = 1/N
dc, Mc, df, Mf = CF[N]; out = dict(N=N, m=Mf/Mc, d={}, err={})
for d, M in ((dc, Mc), (df, Mf)):
    L = [json.loads(l) for l in open(d+'/log')]; R = [x['rec'] for x in L if 'rec' in x and x['rec']['k'] > 0]; li = [x for x in L if 'lines' in x][0]['lines']; done = [x for x in L if 'done' in x or 'stopped' in x]
    G_ = {g['k']: g for g in map(json.loads, open(d+'/gate.jsonl'))}; tau = T_/M; u = tau*h**4; g = [G_[k] for k in range(1, M+1)]
    Rv = (math.sqrt(sum(x['eta']**2 for x in g)/tau) + sum(x['m']+x['qend']+x['s']+x['st']+x['area']+sum(x['kappa'])*(1+tau*h**-1.5)+sum(x['omega'])+sum(x['gap'])*u for x in g))/h**4
    print('gate N=%d M=%d steps %d done %s | bad_w %g ratio [%.4f, %.4f] Wk %.3f (tau/2)gradP %.3f R/h4 %.2e | over stop line %s | head N %s tau %.4e' % (N, M, len(R), done[0].get('done'), max(r['bad_w'] for r in R), min(r['ratio'][0] for r in R), max(r['ratio'][1] for r in R), max(r['W_kappa'] for r in R), max(x['grad_y0'] for x in g), Rv, {k: sum(r['stop'][k] > li[k]*(1+1e-9) for r in R) for k in li}, L[0]['head']['N'], L[0]['head']['tau']))
def state(d, k): z = np.load('%s/s_%03d.npz' % (d, k)); return z['c1'], z['y1']
for j in (1, 2, 3):
    ca, ya = state(dc, Mc*j//3); cb, yb = state(df, Mf*j//3); Sa = RM.space(ca)['S']; Sb = RM.space(cb)['S']; o = {}
    for p, nm in (('L', 'uL'), ('H', 'uH')):
        x, z, w = Sb.pts[p]; u, v, bad = T3.vel(Sa, p, ya, x, z); u2, v2, _ = T3.vel(Sb, p, yb, x, z); assert float(w[bad].sum()) == 0; o[nm] = math.sqrt(w @ ((u-u2)**2 + (v-v2)**2))
    o['dnu'], _ = C.dsnu(ca, evalz(cb, np.arange(1024)*len(cb)/1024)); out['d'][j] = o
    for d, M in ((dc, Mc), (df, Mf)):
        r = [json.loads(l) for l in open(d+'/log') if l.startswith('{"rec"')]; r = [x['rec'] for x in r if x['rec']['k'] == M*j//3][0]; out['err']['%d_%d' % (M, j)] = dict(uL=r['e_L']*r['un_L'], uH=r['e_H']*r['un_H'])
json.dump(out, open('n%d.json' % N, 'w'), default=float)
