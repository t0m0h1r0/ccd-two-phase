import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
from win import I,SQ,TR,kap
from rot2 import one
def ex(R):
    def f(X,L):
        d=X[:,None]-(I@L)[None]; r2=(d**2).sum(2)/R**2; u=np.where(r2<1,1-r2,1.); e=np.where(r2<1,np.exp(-1/u),0.)
        de=(e*(-1/u**2)*2/R**2)[...,None]*d; S=e.sum(1); dS=de.sum(1)
        return e/S[:,None], de/S[:,None,None]-e[...,None]*dS[:,None]/S[:,None,None]**2
    return f
for nm,R,L in [('sq1.0',1.,SQ),('tri.9',.9,TR)]:
    k=2*np.pi*np.linalg.norm(np.linalg.inv(L).T[:,0]); print(nm,'%.4e'%kap(ex(R),L,12,6)[0][0],' '.join('%.4e'%x for x in one(ex(R),L,6,(.003,.003/k))),flush=True)
