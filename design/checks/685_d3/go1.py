from m1 import *
import json
Ns=[12,18,24,36,48,72]; out={}
def tab(name,**k):
    rs=[run(N,**k) for N in Ns]; out[name]=rs; print('##',name)
    for q in('Ev','Gn','Gm','Ge','D','G'):
        v=[r[q] for r in rs]; print(q.ljust(3),' '.join('%.2e'%x for x in v),' | ',' '.join('%.2f'%(np.log(v[i]/v[i+1])/np.log(Ns[i+1]/Ns[i])) for i in range(len(v)-1)),flush=True)
for m in('fix','toggle','sweep'):
    tab(m+' mu.1 eps',mu=(.1,1.),rho=(1.,1.),ceps=1.,mode=m)
    tab(m+' mu.1 eps0',mu=(.1,1.),rho=(1.,1.),ceps=0.,mode=m)
    tab(m+' mu1 eps',mu=(1.,1.),rho=(1.,1.),ceps=1.,mode=m)
json.dump(out,open('go1.json','w'))
