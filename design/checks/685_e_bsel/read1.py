import os, sys, json, math
V = {N: json.load(open('s100_n%d_C0.json' % N)) for N in (36, 48, 60)}; R = json.load(open(os.environ['TAE'] + '/values.json')); RN = {36: 'n36', 48: 'n48', 60: 'n60_run'}
S = (0., .3, -.3); g = lambda N, s, j: V[N]['%g %d' % (s, j)]
gm = lambda N, j, f: math.exp(sum(math.log(f(g(N, s, j))) for s in S)/3)
sl = lambda a, b, r: math.log(a/b)/math.log(r)
far = 0; fails = []
print('row 1: rebuild max %.1e' % max(max(x['rebuild'], x['rebuild_u']) for N in V for x in V[N].values()))
print('\nqty t | centre slopes 36>48, 48>60: one step / run | value one-step/(run/T) at N=48 | geometric mean slopes, scatter36')
for q in ('uL', 'uH', 'dnu', 'grad'):
    for j in (1, 2, 3):
        v = {N: g(N, 0., j)[q] for N in V}; r = {N: R[RN[N]][str(j)][q] for N in V}
        a, b = sl(v[36], v[48], 4/3), sl(v[48], v[60], 1.25); c, d = sl(r[36], r[48], 4/3), sl(r[48], r[60], 1.25); far += (abs(a-c) > 1) + (abs(b-d) > 1)
        p1 = sl(gm(36, j, lambda x: x[q]), gm(48, j, lambda x: x[q]), 4/3); p2 = sl(gm(48, j, lambda x: x[q]), gm(60, j, lambda x: x[q]), 1.25)
        three = [g(36, s, j)[q] for s in S]; ds = math.log(max(three)/min(three))/math.log(5/3)
        fails += [n for n, ok in (('scatter', ds <= .2), ('range', 3.8 <= p1 <= 5 and 3.8 <= p2 <= 5), ('clause', p2 >= p1 - .5)) if not ok]
        print('%-4s %dT/3 | %5.2f %5.2f / %5.2f %5.2f | %.2g | %5.2f %5.2f, %.2f' % (q, j, a, b, c, d, v[48]*.075/r[48], p1, p2, ds))
print('row 2: far from run', far, 'of 24 (< 12 needed) | row 3: fails', {k: fails.count(k) for k in set(fails)})
print('\n5-part table (geometric mean of 3 placements; per tau): value at N=36, 48, 60 | slopes')
terms = [('stage', 'stage'), ('theta', 'theta'), ('points', 'points'), ('rejected', 'rejected'), ('total', None)]
for p in 'LH':
    for j in (1, 2, 3):
        for nm, k in terms:
            f = (lambda x, k=k, p=p: x[k][p]) if k else (lambda x, p=p: x['u' + p]); v = [gm(N, j, f) for N in (36, 48, 60)]
            print('%s %dT/3 %-9s %.2e %.2e %.2e | %5.2f %5.2f' % (p, j, nm, *v, sl(v[0], v[1], 4/3), sl(v[1], v[2], 1.25)))
for j in (1, 2, 3):
    v = [gm(N, j, lambda x: x['dnu']) for N in (36, 48, 60)]; print('curve %dT/3 %.2e %.2e %.2e | %5.2f %5.2f' % (j, *v, sl(v[0], v[1], 4/3), sl(v[1], v[2], 1.25)))
