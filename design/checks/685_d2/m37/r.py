import numpy as np
from numpy.polynomial import legendre as L
gx,gw=L.leggauss(12)
def leg(x): return np.stack([np.sqrt(2*k+1)*L.legval(2*x-1,np.eye(6)[k]) for k in range(6)],-1)
def clip(P,n,c):
    o=[]
    for a,b in zip(P,P[1:]+P[:1]):
        fa,fb=c-n@a,c-n@b
        if fa>=0:o.append(a)
        if fa*fb<0:o.append(a+(b-a)*fa/(fa-fb))
    return o
def rho(d,th):
    n=np.array([np.cos(th),np.sin(th)]);P=clip([np.array(q,float) for q in((0,0),(1,0),(1,1),(0,1))],n,n.sum()-d)
    M=0
    for b,c in zip(P[1:],P[2:]):
        a=P[0];u=(gx+1)/2;w=gw/2
        U,V=np.meshgrid(u,u,indexing='ij');W=np.outer(w,w)*(1-U)
        X=a+U[...,None]*(b-a)+((1-U)*V)[...,None]*(c-a);J=abs((b-a)[0]*(c-a)[1]-(b-a)[1]*(c-a)[0])
        X=X.reshape(-1,2);B=np.einsum('qi,qj->qij',leg(X[:,0]),leg(X[:,1])).reshape(-1,36)
        M=M+B.T@((W.ravel()*J)[:,None]*B)
    return np.linalg.eigvalsh(M)[0]
def r1(d):
    x=(gx+1)/2*(1-d);B=leg(x);return np.linalg.eigvalsh(B.T@((gw/2*(1-d))[:,None]*B))[0]
print('d=0',rho(0,.3)-1)
for d in(.01,.02,.04,.08,.12,.16):
    v=[rho(d,np.radians(t)) for t in(0,5,10,20,30,45)]
    print(d,np.round(v,4),'1次元との差 %.0e'%(v[0]-r1(d)))
