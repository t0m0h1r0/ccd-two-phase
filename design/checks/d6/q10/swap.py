import numpy as np, scipy.linalg as sl
from scipy.interpolate import BSpline
gx,gw=np.polynomial.legendre.leggauss(8)
def side(N,sgn,G):
    h=1/N; a,b=(-1.,G) if sgn<0 else (G,1.)
    kn=np.arange(-N-3,N+5)*h; ids=[i for i in range(len(kn)-4) if kn[i]<b-1e-13 and kn[i+4]>a+1e-13]
    M=np.zeros((len(ids),)*2);K=M.copy();e=np.zeros(len(ids))
    B=[BSpline.basis_element(kn[i:i+5],extrapolate=False) for i in ids];D=[x.derivative() for x in B]
    ev=lambda f,x:np.nan_to_num(f(x))
    pts=sorted({a,b}|{k for k in kn if a<k<b})
    for p,q in zip(pts[:-1],pts[1:]):
        x=(p+q)/2+(q-p)/2*gx;w=(q-p)/2*gw
        V=np.array([ev(f,x) for f in B]);d=np.array([ev(f,x) for f in D]);M+=V*w @ V.T;K+=d*w @ d.T
    e=np.array([float(ev(f,np.array([G]))[0]) for f in B])
    n=len(ids);t=np.array([4.,-6.,4.,-1.])
    def tie(m):
        T=np.eye(n)
        o=list(range(n)) if sgn>0 else list(range(n))[::-1]  # o[0] nearest interface
        keep=o[m:]
        for j in range(m-1,-1,-1): T[o[j]]=sum(t[k]*T[o[j+1+k]] for k in range(4))
        return T[:,sorted(keep)]
    return M,K,e,tie
def space(L,R,mL,mR):
    TL,TR=L[3](mL),R[3](mR);T=sl.block_diag(TL,TR)
    c=np.concatenate([L[2] @ TL,-(R[2] @ TR)])[None]
    return T @ sl.null_space(c)
def run(N,r,tf,a,b):
    h=1/N;L=side(N,-1,.3*h);R=side(N,1,.3*h)
    M=sl.block_diag(r*L[0],R[0]);K=sl.block_diag(L[1],R[1])
    def on(S): return S @ np.linalg.inv(np.linalg.cholesky(S.T @ M @ S)).T
    Zn,Zm=on(space(L,R,*a)),on(space(L,R,*b))
    A=Zm.T @ K @ Zm;C=Zm.T @ M @ Zn;tau=tf*h*h
    Rm=np.linalg.inv(np.eye(len(A))+tau*A/2)
    G=-np.eye(Zn.shape[1])+2*C.T @ Rm @ C
    lam=np.linalg.eigvals(G);d=1+lam.real.min()
    d2=2*np.linalg.eigvalsh(C.T @ Rm @ C)[0]
    k2=(np.linalg.svd(C)[1].min() if C.shape[0]>=C.shape[1] else 0)**2
    return d,d2,k2,tau*np.linalg.eigvalsh(A)[-1]/2
print('T narrow',run(32,1,2,(1,1),(2,1))[0],run(32,100,2,(1,1),(2,1))[0])
for N in(32,64):
  for tf in(.5,2,8):
    for r in(1,10,100,1000):
      d,d2,k2,x=run(N,r,tf,(1,2),(2,1))
      print(N,tf,r,'d=%.4e err=%.1e k2*r=%.4e lo=%.2e up=%.2e %s'%(d,abs(d-d2),k2*r,2*k2/(1+x),2*k2,2*k2/(1+x)<=d*(1+1e-6)+1e-10 and d<=2*k2*(1+1e-6)+1e-10))
for r in(1,10,100,1000): print('rev(heavy gains)',r,'d=%.4e'%run(32,r,2,(2,1),(1,2))[0])
