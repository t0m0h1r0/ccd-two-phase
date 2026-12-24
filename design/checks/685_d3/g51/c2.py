import numpy as np
from math import comb,factorial
def B(d,x,nu=0):
    s=np.zeros_like(x)
    for i in range(d+2):
        t=x+(d+1)/2-i; s+=(-1)**i*comb(d+1,i)*np.where(t>0,np.abs(t)**(d-nu),0)/factorial(d-nu)
    return s
def phi(x,eps,nu):
    s=B(5,x,nu)+ (B(5,x,nu+2))/60
    if eps:
        for k in range(7): s=s+eps*(-1)**k*comb(6,k)*4.**nu*B(3,4*(x-3+k),nu)
    return s
def gl(a,b,n):
    g,w=np.polynomial.legendre.leggauss(n); return (a+b)/2+(b-a)/2*g,(b-a)/2*w
def quad(a,b,exact,n):
    X=[];W=[]
    for K in range(int(np.floor(a)),int(np.ceil(b))):
        cuts=[K,K+.25,K+.5,K+.75,K+1] if exact else [K,K+1]
        c=[max(a,min(b,z)) for z in cuts]
        for l,r in zip(c[:-1],c[1:]):
            if r-l>1e-13:
                x,w=gl(l,r,n);X.append(x);W.append(w)
    return np.concatenate(X),np.concatenate(W)
def run(N,eps,n,periodic=False):
    h=1/N; a,b=(.2137*N,.7871*N) if not periodic else (0,N)
    psi2=lambda x:-(2*np.pi)**2*np.sin(2*np.pi*x*h+.3)
    def mat(x,nu):
        P=np.arange(int(np.floor(a))-5,int(np.ceil(b))+6)
        M=np.stack([phi(x-p,eps,nu) for p in P],1)
        if periodic:
            R=np.zeros((len(x),N)); 
            for j,p in enumerate(P): R[:,p%N]+=M[:,j]
            return R
        lo,hi=int(np.ceil(a))-2,int(np.floor(b))+2
        T=np.zeros((len(P),hi-lo+1))
        for j,p in enumerate(P):
            if lo<=p<=hi:T[j,p-lo]=1
            else:
                q=np.arange(lo,lo+6) if p<lo else np.arange(hi-5,hi+1)
                for m in q: T[j,m-lo]=np.prod([(p-r)/(m-r) for r in q if r!=m])
        return M@T
    xe,we=quad(a,b,True,10); xg,wg=quad(a,b,False,n)
    De,Dg,Ve=mat(xe,2),mat(xg,2),mat(xe,0)
    F=h**-2*h*(Dg.T@(wg*psi2(xg))-De.T@(we*psi2(xe)))
    K=h**-3*(De.T*we)@De+h*(Ve.T*we)@Ve
    d=1/np.sqrt(np.diag(K)); return float(np.sqrt(abs((d*F)@np.linalg.solve(K*d[:,None]*d,d*F))))
for eps,n in ((0,8),(-.02,8),(-.02,12),(-.002,8)):
    r=[run(N,eps,n) for N in (24,48,96,192,384)]
    print(eps,n,['%.2e'%z for z in r],[round(float(np.log2(r[i]/r[i+1])),2) for i in range(4)])
r=[run(N,-.02,8,True) for N in (12,24,48)];print('periodic',r,[np.log2(r[i]/r[i+1]) for i in range(2)])
