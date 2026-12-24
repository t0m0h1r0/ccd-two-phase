import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, scipy.linalg as sl
from win import pts,I,SQ,TR,radial
def ell(R,M):
    def f(X,L):
        d=X[:,None]-(I@L)[None]; Md=d@M.T; r2=(Md**2).sum(2); s=np.clip(1-r2/R**2,0,None)
        e=s**4; de=(-8*s**3/R**2)[...,None]*(Md@M); S=e.sum(1); assert S.min()>1e-6; dS=de.sum(1)
        return e/S[:,None], de/S[:,None,None]-e[...,None]*dS[:,None]/S[:,None,None]**2
    return f
def run(f,L,nt,nq):
    X,W=pts(nq,L); p,dp=f(X,L); xa=(I@L)[None]; d=X[:,None]-xa
    rot=np.stack([-d[...,1],d[...,0]],2)
    # gradients [q,a,comp,deriv]
    B=[]
    for c in range(2):
        g=np.zeros(dp.shape[:2]+(2,2)); g[:,:,c,:]=dp; B.append(g)
    g=rot[...,:,None]*dp[...,None,:]; g[...,0,1]-=p; g[...,1,0]+=p; B.append(g)
    B=np.stack(B,2) # q,a,m,i,j
    # tool: sum phi_a(x_a^perp + (x-x_a)^perp)=x^perp
    xp=np.stack([-xa[0,:,1],xa[0,:,0]],1)
    tot=np.einsum('qamij,am->qij',B,np.concatenate([xp,np.ones((len(xp),1))],1)); tool=abs(tot-np.array([[0,-1],[1,0]])).max()
    th=[(a/nt,b/nt) for a in range(-nt//2,nt//2+1) for b in range(0,nt//2+1) if (a,b)!=(0,0)]
    th+=[(s*np.cos(t),s*np.sin(t)) for s in (.1,.03,1e-2) for t in np.arange(0,np.pi,np.pi/16)]
    b3=(9,0);b2=9
    for t in th:
        g=np.einsum('qamij,a->qmij',B,np.exp(2j*np.pi*(I @ np.array(t)))); dv=g[...,0,0]+g[...,1,1]
        D=np.einsum('qm,qn,q->mn',dv.conj(),dv,W); N=np.einsum('qmij,qnij,q->mn',g.conj(),g,W)
        e=sl.eigh(D,N,eigvals_only=True)[0]; b2=min(b2,sl.eigh(D[:2,:2],N[:2,:2],eigvals_only=True)[0])
        if e<b3[0]: b3=(e,t)
    g=B[:,:,2].sum(1); dv=g[...,0,0]+g[...,1,1]; r0=(dv**2@W)/((g**2).sum((1,2))@W)
    return b2,b3[0],b3[1],r0,tool
if __name__=='__main__':
    sh=np.array([[1,.35],[0,1.]]); an=np.diag([1.25,.8]); c,s=np.cos(.4),np.sin(.4); Q=np.array([[c,-s],[s,c]])
    W=[('tri.9',radial(.9),TR),('tri1.1',radial(1.1),TR),('sq1.0',radial(1.),SQ),('tri.9 ell',ell(1.,an@Q),TR),('tri1.1 ell',ell(1.1,an@Q),TR),('sq1.1 ell',ell(1.1,an@Q),SQ),('sq1.1 shear',ell(1.1,sh),SQ)]
    for nm,f,L in W:
        for nt,nq in ((16,3),(16,6)):
            try: r=run(f,L,nt,nq)
            except AssertionError: print(nm,'cover なし'); break
            print(nm,nq,'k2(Phi2) %.4e k2(Phi3) %.3e'%r[:2],'theta',np.round(r[2],3),'rot0 %.3e tool %.1e'%r[3:],flush=True)
