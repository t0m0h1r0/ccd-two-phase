from m1 import *
import json
Ns=[72,96,144,192]; out={}
def tab(name,**k):
    rs=[run(N,**k) for N in Ns]; out[name]=rs; print('##',name)
    for q in('Ev','Gn','Gm','Ge','D','G'):
        v=[r[q] for r in rs]; print(q.ljust(3),' '.join('%.2e'%x for x in v),' | ',' '.join('%.2f'%(np.log(v[i]/v[i+1])/np.log(Ns[i+1]/Ns[i])) for i in range(len(v)-1)),flush=True)
nu=dict(mu=(1e-3,1e-2),rho=(1.,1.))
tab('fix nu small eps50',ceps=50.,mode='fix',**nu)
tab('fix nu small eps0',ceps=0.,mode='fix',**nu)
tab('toggle nu small eps50',ceps=50.,mode='toggle',**nu)
tab('toggle mu.1 eps50',mu=(.1,1.),rho=(1.,1.),ceps=50.,mode='toggle')
json.dump(out,open('go3.json','w'))
