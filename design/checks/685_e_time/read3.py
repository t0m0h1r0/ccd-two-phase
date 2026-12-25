import json, math
V = {N: json.load(open('n%d.json' % N)) for N in (24, 36, 48)}
E = {N: {j: {q: V[N]['d'][j][q]/(1 - 1/V[N]['m']**2) for q in ('uL', 'uH', 'dnu')} for j in ('1', '2', '3')} for N in V}
print('field t | d24 d36 d48 | p1 p2 (corrected) | raw p1 p2'); ps = []
for q in ('uL', 'uH', 'dnu'):
    for j in ('1', '2', '3'):
        d = [V[N]['d'][j][q] for N in (24, 36, 48)]; e = [E[N][j][q] for N in (24, 36, 48)]
        p1 = math.log(e[0]/e[1])/math.log(1.5); p2 = math.log(e[1]/e[2])/math.log(4/3); ps.append((p1, p2))
        print('%-3s %sT/3 | %.3e %.3e %.3e | %.3f %.3f | %.3f %.3f' % (q, j, *d, p1, p2, math.log(d[0]/d[1])/math.log(1.5), math.log(d[1]/d[2])/math.log(4/3)))
print('all p >= 1.72:', all(a >= 1.72 and b >= 1.72 for a, b in ps), '| any field both <= 1.5:', any(a <= 1.5 and b <= 1.5 for a, b in ps))
for N in V: print('exact-solution errors N=%d' % N, {k: '%.2e %.2e' % (v['uL'], v['uH']) for k, v in V[N]['err'].items()})
