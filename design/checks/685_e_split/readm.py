import json, numpy as np
R = [json.loads(l) for l in open('n24.jsonl')]; assert [r['n'] for r in R] == list(range(24))
A = {k: np.array([r[k] for r in R]) for k in ('dP', 'I', 'Rs', 'Re', 'T', 'J', 'E', 'beta', 'FKe', 'res')}
print('rows 24; residual |Z^T r| max stage %.1e end %.1e' % (A['res'][:, 0].max(), A['res'][:, 1].max()))
print('max |E|/beta %.1f %.1f | max |T|/beta %.1f %.1f | beta max %.1e' % (*(np.abs(A['E'])/A['beta']).max(0), *(np.abs(A['T'])/A['beta']).max(0), A['beta'].max()))
for nm, m in (('T/3', 8), ('2T/3', 16), ('T', 24)):
    for c, x in enumerate('xy'):
        s = {k: float(np.abs(A[k][:m, c]).sum()) for k in ('dP', 'I', 'Rs', 'Re', 'J', 'E', 'FKe')}; above = int((np.abs(A['J'][:m, c]) > 10*A['beta'][:m, c]).sum())
        print('%-4s %s | s_J %.3e s_Rs %.3e s_Re %.3e | s_E %.1e s_dP %.3e s_I %.3e s_F(K*e) %.2e | steps |J|>10beta %d/%d | sum J %.3e sum dP %.3e | J>=Rs+Re: %s' % (nm, x, s['J'], s['Rs'], s['Re'], s['E'], s['dP'], s['I'], s['FKe'], above, m, A['J'][:m, c].sum(), A['dP'][:m, c].sum(), s['J'] >= s['Rs'] + s['Re']))
