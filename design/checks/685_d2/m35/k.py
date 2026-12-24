import numpy as np
gx,gw=np.polynomial.legendre.leggauss(8); gx=(gx+1)/2; gw=gw/2
def b(t):
    a=abs(t); return np.where(a<1,2/3-a*a+a**3/2,np.where(a<2,(2-a)**3/6,0))
def db(t):
    a=abs(t); return np.sign(t)*np.where(a<1,-2*a+1.5*a*a,np.where(a<2,-(2-a)**2/2,0))
def basis(N):
    # 区間を半分に割る（mu の継ぎ目）
    s=(np.arange(2*N)[:,None]/2+gx/2).ravel(); w=np.tile(gw/2,2*N)
    D=lambda c:(s[:,None]-np.arange(N)-c+N/2)%N-N/2
    m=b(D(.5)); return w,b(D(0)),db(D(0)),m-np.roll(m,-1,1)
def run(N,r,seed):
    w,P,dP,M=basis(N); j=np.arange(N); th=2*np.pi*j/N; R=.25
    n=np.c_[np.cos(th),np.sin(th)]; c=3/(2+np.cos(2*np.pi/N))
    X=R*c*n
    if r>0:
        p=np.cos(np.pi*j/2) if seed is None else np.random.default_rng(seed).standard_normal(N)
        J=2*np.pi*R/N; sl=dP @ p/J; X=X+(r/np.sqrt((w*sl**2).sum()/N)*p)[:,None]*n
    dX=dP @ X; rho=np.hypot(*dX.T); t=dX/rho[:,None]; nn=np.c_[t[:,1],-t[:,0]]
    G=np.zeros((2*N+1,2*N)); 
    for a in (0,1):
        G[:N,a*N:(a+1)*N]=P.T @ ((w*rho*nn[:,a])[:,None]*P)
        G[N,a*N:(a+1)*N]=(w*dX[:,a]) @ P
        G[N+1:,a*N:(a+1)*N]=M.T @ ((w*dX[:,a])[:,None]*dP)
    G[N+1:]*=1
    # 右辺：法線の荷重 f=q/sqrt(w rho)（q は l2 で単位）、接線の平均
    sw=np.sqrt(w*rho); B=np.zeros((2*N+1,len(w)+1)); B[:N,:-1]=P.T*sw; B[N,-1]=np.sqrt((w*rho).sum())
    K,res,rk,sv=(None,)*4; C=B[:N+1]; L=np.zeros((2*N+1,N+1)); L[:N+1]=np.linalg.cholesky(C @ C.T); K,_,rk,_=np.linalg.lstsq(G,L,rcond=None); assert rk==2*N
    e=np.r_[np.ones(N),np.zeros(N)]
    be=np.r_[P.T @ (w*rho*nn[:,0]),(w*dX[:,0]).sum(),np.zeros(N)]
    te=abs(np.linalg.lstsq(G,be,rcond=None)[0]-e).max()
    cons=abs(G @ K-L).max()
    wx,wy=P @ K[:N],P @ K[N:]
    Z=sw[:,None]*(wx*nn[:,:1]+wy*nn[:,1:]); A=np.sqrt(np.linalg.eigvalsh(Z.T @ Z)[-1])
    S=np.sqrt(((wx*t[:,:1]+wy*t[:,1:])**2).sum(1)).max()
    return A,S,te,cons
Ns=(24,48,96,192)
for name,f in (('0',lambda N:0),('h^1/2',lambda N:.3*(24/N)**.5),('h',lambda N:.3*24/N),('固定.2',lambda N:.2)):
    for sh in ('4節点','乱数'):
        if name=='0' and sh=='乱数': continue
        o=[]
        for N in Ns:
            q=[run(N,f(N),s) for s in ([None] if sh=='4節点' else [0,1,2])]
            o.append(np.max(q,0))
        o=np.array(o); print(name,sh,'A',o[:,0].round(3),'比',(o[1:,0]/o[:-1,0]).round(3),'S',o[:,1].round(2),'比',(o[1:,1]/o[:-1,1]).round(3),'道具 %.1e %.1e'%(o[:,2].max(),o[:,3].max()))
