import json, math, glob, os
import os; C = os.environ['CSRUNS']; TE = .075
for nm, d in [(n, C + '/' + n) for n in ('n36', 'n48', 's36p', 's36m', 's48p', 's48m', 's60p', 's60m', 'r1000_24', 'r1000_36', 'r1000_48', 'r1_24', 'r1_36', 'r1_48')] + [('n60_run', os.environ['N60RUN'])]:
    L = [json.loads(l) for l in open(d + '/log')]; head = L[0]['head']; N, M = head['N'], head['M']; R = [x['rec'] for x in L if 'rec' in x and x['rec']['k'] > 0]; done = any('done' in x and x['done'] for x in L)
    G = {}
    for f in sorted(glob.glob(d + '/gate*.jsonl')):
        for l in open(f): g = json.loads(l); G[g['k']] = g
    Rv = None
    if sorted(G) == list(range(1, M + 1)):
        h = 1/N; tau = TE/M; u = tau*h**4; g = [G[k] for k in range(1, M + 1)]
        Rv = (math.sqrt(sum(x['eta']**2 for x in g)/tau) + sum(x['m'] + x['qend'] + x['s'] + x['st'] + x['area'] + sum(x['kappa'])*(1 + tau*h**-1.5) + sum(x['omega']) + sum(x['gap'])*u for x in g))/h**4
    print('%-8s N=%d r=%g steps %d/%d done %s | outside %g ratio [%.4f, %.4f] | gate steps %d R/h4 %s' % (nm, N, head.get('r', 0), len(R), M, done, max(r['bad_w'] for r in R), min(r['ratio'][0] for r in R), max(r['ratio'][1] for r in R), len(G), '%.2e' % Rv if Rv is not None else 'not complete'))
