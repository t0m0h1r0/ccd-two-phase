from m1 import *
import json
Ns=[12,18,24,36,48,72]; out={}
def tab(name,**k):
    rs=[run(N,**k) for N in Ns]; out[name]=rs; print('##',name)
    for q in('Ev','Gn','Gm','Ge','D','G'):
        v=[r[q] for r in rs]; print(q.ljust(3),' '.join('%.2e'%x for x in v),' | ',' '.join('%.2f'%(np.log(v[i]/v[i+1])/np.log(Ns[i+1]/Ns[i])) for i in range(len(v)-1)),flush=True)
for m in('fix','toggle'): tab(m+' mu.1 eps50',mu=(.1,1.),rho=(1.,1.),ceps=50.,mode=m)
tab('toggle nu small',mu=(1e-3,1e-2),rho=(1.,1.),ceps=50.,mode='toggle')
tab('fix nu small',mu=(1e-3,1e-2),rho=(1.,1.),ceps=50.,mode='fix')
tab('toggle rho.01,1',mu=(.1,1.),rho=(.01,1.),ceps=50.,mode='toggle')
tab('toggle rho1,.01',mu=(.1,1.),rho=(1.,.01),ceps=50.,mode='toggle')
json.dump(out,open('go2.json','w'))
