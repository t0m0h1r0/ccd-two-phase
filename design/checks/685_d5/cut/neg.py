import sys;sys.argv=['t','0']
exec(open('t.py').read().split('import time,sys')[0])
import numpy as np
_p=piece
def piece(L,R,s0,s1,B,T):
    r=_p(L,R,s0,s1,B,T)
    if r[1]<=0:
        s=np.linspace(s0,s1,2001);d=sol(L,R,s,T)-sol(L,R,s,B);w=np.linspace(0,1,5)
        z=np.nonzero(d[:-1]*d[1:]<0)[0]
        print(' piece s=[%.6f,%.6f] area %.2e Jmin %.2e order-diff min %.2e max %.2e sign changes at'%(s0,s1,r[0],r[1],d.min(),d.max()),s[z][:4],'n',len(z),'d ends %.1e %.1e'%(d[0],d[-1]),'width %.1e'%np.max(ev(R,w)-ev(L,w)))
    return r
for it in range(300):
    V,H,arc=config();st=rng.bit_generator.state
    # cheap screen: redo all, print only negative ones
    r=run(V,H,arc)
    if r[6]: print('config',it,'pieces',r[0],'neg',r[6],'area err %.1e'%(r[1]-1));break
