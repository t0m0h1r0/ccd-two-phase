"""E: apply RULE.md (04b41154) to the fit errors.  usage: read.py CAND RHO"""
import os, sys, json, math
c, rho = sys.argv[1], sys.argv[2]; V = {N: json.load(open('r%s_n%d_%s.json' % (rho, N, c))) for N in (36, 48, 60)}
gm = lambda N, j, q: math.exp(sum(math.log(V[N]['%s %g' % (c, s)]['q'][str(j)][q]) for s in (0., .3, -.3))/3)
if c == 'C0': R = json.load(open(os.environ['TAE'] + '/values.json'))
bad = []; far = 0
print('qty t | scatter36 | p36>48 p48>60 (fit, geometric mean) | centre fit vs run (C0)')
for q in ('uL', 'uH', 'dnu', 'grad'):
    for j in (1, 2, 3):
        three = [V[36]['%s %g' % (c, s)]['q'][str(j)][q] for s in (0., .3, -.3)]; ds = math.log(max(three)/min(three))/math.log(5/3)
        p1 = math.log(gm(36, j, q)/gm(48, j, q))/math.log(4/3); p2 = math.log(gm(48, j, q)/gm(60, j, q))/math.log(1.25); extra = ''
        if c == 'C0':
            v = {N: V[N]['C0 0']['q'][str(j)][q] for N in V}; f1 = math.log(v[36]/v[48])/math.log(4/3); f2 = math.log(v[48]/v[60])/math.log(1.25)
            r1 = math.log(R['n36'][str(j)][q]/R['n48'][str(j)][q])/math.log(4/3); r2 = math.log(R['n48'][str(j)][q]/R['n60_run'][str(j)][q])/math.log(1.25)
            far += (abs(f1 - r1) > 1) + (abs(f2 - r2) > 1); extra = '| %.2f/%.2f  run %.2f/%.2f  | value fit/run (N=48) %.2g' % (f1, f2, r1, r2, v[48]/R['n48'][str(j)][q])
        w = [n for n, ok in (('scatter', ds <= .2), ('range', 3.8 <= p1 <= 5 and 3.8 <= p2 <= 5), ('clause', p2 >= p1 - .5)) if not ok]; bad += w
        print('%-4s %dT/3 | %.3f | %.2f %.2f %s %s' % (q, j, ds, p1, p2, extra, ','.join(w)))
print('fails:', {k: bad.count(k) for k in set(bad)}, '| far from run (of 24):', far if c == 'C0' else '-', '| ratio range', [ (min(V[N][k]['ratio'][0] for k in V[N]), max(V[N][k]['ratio'][1] for k in V[N])) for N in V])
