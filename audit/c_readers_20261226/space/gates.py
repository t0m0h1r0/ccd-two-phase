import json, numpy as np
A='$A_DIR'
runs={(36,0):'cstop/runs/n36',(48,0):'cstop/runs/n48',(60,0):'ta/runs/n60_run',(36,.3):'cstop/runs/s36p',(48,.3):'cstop/runs/s48p',(60,.3):'cstop/runs/s60p',(36,-.3):'cstop/runs/s36m',(48,-.3):'cstop/runs/s48m',(60,-.3):'cstop/runs/s60m'}
M={36:54,48:96,60:150}
for (N,sh),d in sorted(runs.items()):
    recs=[];head=None;done=False
    for l in open(f'{A}/{d}/log'):
        if not l.startswith('{'): continue
        j=json.loads(l)
        if 'head' in j: head=j['head']
        if 'rec' in j: recs.append(j['rec'])
        if j.get('done'): done=True
    g={}
    for l in open(f'{A}/{d}/gate.jsonl'):
        j=json.loads(l); g[j['k']]=j
    ks=[r['k'] for r in recs if r['k']>0]
    tau=.075/M[N]; h=1/N
    full=sorted(g)==list(range(1,M[N]+1)) and sorted(ks)==list(range(1,M[N]+1))
    bad=max(r.get('bad_w',0) for r in recs)
    rat=[v for r in recs if 'ratio' in r for v in np.ravel(r['ratio'])]+[v for j in g.values() for v in j['ratio']]
    th=[sum(np.ravel(r['th_H1'])) for r in recs if r['k']>0]
    f=lambda k: np.array([np.abs(np.ravel(g[i][k])).sum() for i in sorted(g)])
    R=np.sqrt(np.sum(f('eta')**2)/tau)+np.sum(f('m')+f('q')+f('qend')+f('kappa')*(1+tau*h**-1.5)+f('s')+f('area')+f('omega'))+sum(th)
    print(N,sh,'head',head['N'],head['M'],head['shift'],'full',full,'done',done,'bad_w',bad,'ratio %.4f %.4f'%(min(rat),max(rat)),'R/h4<=%.2e'%(R/h**4),'st_sum %.1e'%f('st').sum())
