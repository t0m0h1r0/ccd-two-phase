import json, statistics as st, math
D = {r: json.load(open(r + '.json')) for r in ('P1_48', 'P3_48', 'P4_48', 'P1_36')}; F = json.load(open('first64.json'))
def K(r, n, s, k='all'): return D[r][str(n)][s][k]
def word(x): return 'grows' if x >= 5 else ('not' if x <= 2 else 'undecided')
tail = (92, 93, 94, 95, 96)
for r in ('P3_48', 'P4_48', 'P1_48'):
    for s in ('in', 'out'):
        RT = K(r, 96, s)/K(r, 0, s); Rm = st.median(K(r, n, s)/K(r, 0, s) for n in tail); R3 = K(r, 32, s)/K(r, 0, s)
        print(r, s, 'K0 %.3e  K(T) %.3e  R_T %.2f (%s)  median5 %.2f (%s)  T/3 %.2f' % (K(r,0,s), K(r,96,s), RT, word(RT), Rm, word(Rm), R3))
for s in ('in', 'out'):
    dK = lambda r, n: math.sqrt(max(K(r, n, s)**2 - K(r, 0, s)**2, 0))
    q = dK('P4_48', 96)/dK('P3_48', 96); qm = st.median(dK('P4_48', n) for n in tail)/st.median(dK('P3_48', n) for n in tail)
    cls = lambda q: '<=.035' if q <= .035 else ('.05-.2' if .05 <= q <= .2 else ('.5-2' if .5 <= q <= 2 else 'other'))
    print(s, 'q %.4f (%s)  q median %.4f (%s) | K0(P4)/K0(P3) %.4f' % (q, cls(q), qm, cls(qm), K('P4_48',0,s)/K('P3_48',0,s)))
    for n in (32, 96):
        o0, o = D['P3_48']['0'][s], D['P3_48'][str(n)][s]; print('   A3 at step %d: %.3f' % (n, (o['axis'] - o0['axis'])/(o['all']**2 - o0['all']**2)))
    print('   x = R_T(P1)/R_T(P3) %.2f | R_T(P4)/R_T(P3) %.2f' % ((K('P1_48',96,s)/K('P1_48',0,s))/(K('P3_48',96,s)/K('P3_48',0,s)), (K('P4_48',96,s)/K('P4_48',0,s))/(K('P3_48',96,s)/K('P3_48',0,s))))
    for a in (45, 225, 135, 315):
        k = 'a%d' % a; RT = K('P1_48',96,s,k)/K('P1_48',0,s,k); Rm = st.median(K('P1_48',n,s,k)/K('P1_48',0,s,k) for n in tail); print('   P1 place %3d: R_T %.2f (%s) median %.2f (%s) faces %d' % (a, RT, word(RT), Rm, word(Rm), D['P1_48']['96'][s]['n%d' % a]))
    print('   exponent of K0 36->48 (P1): %.2f' % (math.log(D['P1_36']['0'][s]['all']/K('P1_48',0,s))/math.log(48/36)))
    print('   64 vs 128 samples at step 46: %.3e' % abs(F['46'][s]['all']/D['P1_36']['46'][s]['all'] - 1))
print('smallest face count per place/side:', min(D[r][n][s]['n%d' % a] for r in D for n in D[r] for s in ('in','out') for a in (0,45,90,135,180,225,270,315)))
print('max pos err/h at T:', max(D[r][str(96 if r!='P1_36' else 54)]['pos_err_h'] for r in D))
