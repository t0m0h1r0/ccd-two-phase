import json,glob,numpy as np
D={}
for f in glob.glob('r4_*.jsonl'):
    for l in open(f): d=json.loads(l); D[d['N'],d['rho'],tuple(d['off'])]=d
Ns=sorted({k[0] for k in D})
for rho in(1.,100.):
  for nm in('j','jv','w','wb'):
    for i,q in enumerate(('|G|','Q','Qn','Qlow')):
      n_=[N for N in Ns if any(k[0]==N and k[1]==rho for k in D)]
      v=[max(D[k][nm][i] for k in D if k[0]==N and k[1]==rho) for N in n_]
      print(int(rho),nm.ljust(3),q.ljust(4),' '.join('%.2e'%x for x in v),'|',' '.join('%.2f'%(np.log(v[a]/v[a+1])/np.log(n_[a+1]/n_[a])) for a in range(len(v)-1)),'n=',[sum(k[0]==N and k[1]==rho for k in D) for N in n_])
print({k:(d['secs'],d['MB']) for k,d in D.items() if k[0]>=48})
