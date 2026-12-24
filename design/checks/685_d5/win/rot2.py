import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, scipy.linalg as sl
import rot
from win import pts,I,SQ,TR,radial
def one(f,L,nq,ths):
    X,W=pts(nq,L); p,dp=f(X,L); d=X[:,None]-(I@L)[None]; r=np.stack([-d[...,1],d[...,0]],2); B=[]
    for c in range(2):
        g=np.zeros(dp.shape[:2]+(2,2)); g[:,:,c,:]=dp; B.append(g)
    g=r[...,:,None]*dp[...,None,:]; g[...,0,1]-=p; g[...,1,0]+=p; B.append(g); B=np.stack(B,2); o=[]
    for s in ths:
        m=9
        for t in np.linspace(0,np.pi,64,endpoint=False):
            g=np.einsum('qamij,a->qmij',B,np.exp(2j*np.pi*(I@(s*np.array([np.cos(t),np.sin(t)]))))); dv=g[...,0,0]+g[...,1,1]
            D=np.einsum('qm,qn,q->mn',dv.conj(),dv,W); N=np.einsum('qmij,qnij,q->mn',g.conj(),g,W); m=min(m,sl.eigh(D,N,eigvals_only=True)[0])
        o.append(m)
    return o
if __name__=="__main__":
    an=np.diag([1.25,.8]); c,s=np.cos(.4),np.sin(.4); Q=np.array([[c,-s],[s,c]]); sh=np.array([[1,.35],[0,1.]])
    for nm,f,L in [('tri.9',radial(.9),TR),('sq1.0',radial(1.),SQ),('tri.9 ell',rot.ell(1.,an@Q),TR),('sq1.1 ell',rot.ell(1.1,an@Q),SQ),('sq1.1 shear',rot.ell(1.1,sh),SQ)]:
        print(nm,' '.join('%.3e'%x for x in one(f,L,3,(.1,.03,.01,.003,.001))),flush=True)
