import numpy as np
from scipy.linalg import eigh
gx,gw=np.polynomial.legendre.leggauss(4)
def lam(nodes,mu,rho,C0=10):
    n=len(nodes);A=np.zeros((n,n));M=np.zeros((n,n))
    for i in range(n-1):
        a,b=nodes[i],nodes[i+1];h=b-a;r=(a+b)/2+h/2*gx;w=h/2*gw*r
        m,q=(mu,rho) if b<=1+1e-13 else (1.,1.)
        N=np.array([(b-r)/h,(r-a)/h]);d=np.array([-np.ones(4)/h,np.ones(4)/h])
        G=(d*w)@d.T+(N/r*w)@(N/r).T;S=(d-N/r);D=.5*(S*w)@S.T
        A[i:i+2,i:i+2]+=m*(G-C0*D);M[i:i+2,i:i+2]+=q*(N*w)@N.T
    A=A[1:-1,1:-1];M=M[1:-1,1:-1];s=1/np.sqrt(np.diag(M))
    return eigh(s[:,None]*A*s,s[:,None]*M*s,eigvals_only=True)[-1]
inn=np.linspace(0,1,21);out=1+np.concatenate([[0],np.geomspace(1e-7,3,200)])
fine=np.concatenate([inn,out[1:]])
for mu,rho in((1e2,1e-4),(1e4,1e-2),(1e4,1e-6),(1e3,1.),(1e4,10.)):
    f=mu/rho*min(1,mu*rho);print('A',mu,rho,'%.3g'%(lam(fine,mu,rho)/f))
for n in(20,40,80):
    v=lam(np.linspace(0,4,4*n+1),1e6,1e-4);f=1e10;print('B',n,'D10 %.3g mine %.3g'%(v/f,v/(f*min(1,1e-4*n))))
print('C',[lam(fine,1.,q) for q in(1e-4,1,1e2)])
