# extra cuts at curve nodes (arc spacing ~h, generic start) for 'in r=20 vertex tangential', kink, N=24/72; points per piece unchanged
import o3,numpy as np,json
from o3 import *
s=open('../old/o3.py').read(); a="[x for x in cx_]+[X0-R,X0+R]"; assert s.count(a)==1
s=s.replace(a,a+"+[X0+R*u for u in NODX(ph)]").split("if __name__==")[0]
ns={'__name__':'o4','__file__':'../old/o3.py'}
def NODX(ph):
    n=int(round(2*np.pi*ph.r)); th=.37/ph.r+2*np.pi*np.arange(n)/n   # node positions as cos(angle from outer axis); swapped frame reflects the angle
    return np.cos(th) if not getattr(ph,'sw',0) else np.sin(th)
ns['NODX']=NODX; exec(compile(s,'o4','exec'),ns)
osw=ns['swap']
def sw2(ph): p=osw(ph); p.sw=1; return p
ns['swap']=sw2
nm,ph,ct,d=[p for p in places() if p[0]=='in r=20 vertex tangential'][0]
for N in(24,72):
    for lab,f in(('as is',run_old),('node cuts',ns['run_old'])):
        tl,v=f(ph,ct,4,d,1.8/N,(2*np.pi/N)**2); e=v['eta']; print(N,lab,'T1 %.1e T4 %.1e | mu in %.1e band %.1e eps in %.1e all %.1e theta %.1e theta0 %.1e'%(tl['T1'],tl['T4'],*[float(x) for x in(e['mu_in'],e['mu_band'],v['ep_in'],v['ep'],e['theta'],e['theta0'])]),e['worst'][0],flush=True)
R0=rules(ph,(2,19),.075,d,0.); R1=ns['rules'](ph,(2,19),.075,d,0.); print('points',len(R0[0][0]),len(R1[0][0]))
