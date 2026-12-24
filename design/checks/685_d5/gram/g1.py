import numpy as np, sys
from numpy.polynomial.legendre import leggauss
from scipy.optimize import nnls
# phi~ nodal jets from the CCD symbols
n=16; th=2*np.pi*np.arange(n)/n; c,s=np.cos(th),np.sin(th)
sym=[23/32+5*c/8+c*c/16,1j*s*(9/8+9*c/32),6*(c-1)*(1+7*c/8)+135/32*s*s]
J=np.array([np.fft.ifft(z).real for z in sym])/(45/32)
jet=lambda k,j:J[k][j%n] if abs(j)<=2 else 0.
assert abs(J[:,3:14]).max()<1e-14
B=np.array([[1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,.5,-1.5,1.5,-.5],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,.5,-1,.5]])
PC={i:np.array([jet(0,i),jet(1,i),jet(2,i),jet(0,i+1),jet(1,i+1),jet(2,i+1)])@B for i in range(-3,3)}
def phi(x):
    x=np.asarray(x,float); i=np.floor(x).astype(int); t=x-i; r=np.zeros_like(x)
    for k,p in PC.items(): r=np.where(i==k,np.polynomial.polynomial.polyval(t,p),r)
    return r
g,w=leggauss(12); g=(g+1)/2; w=w/2
def F(x,t): # F_j(x)=sum_m e^{-i t m} (phi0 phi_j)(x-m), quasi-periodic: F(x+1)=e^{-it}F(x)
    m=np.arange(-12,13); return np.array([sum(np.exp(-1j*t*k)*phi(x-k)*phi(x-k-j) for k in m) for j in range(6)])
def A(d,t):
    C0=F(g,t); R=(w[:,None]*C0.conj().T)@np.linalg.inv((C0*w)@C0.conj().T); return F(g+d,t)@R,R,C0
if __name__=='__main__':
    x=np.linspace(0,1,7); m=np.arange(-8,9)
    T1=max(abs(np.polyfit(x,sum(phi(x-k)*k**p for k in m),5)@np.array([x**(5-q) for q in range(6)])-sum(phi(x-k)*k**p for k in m)).max() for p in range(6))
    # genuine reproduction: residual against global polynomial over 3 cells
    X=np.linspace(0,3,31); T1b=max(abs(np.polyval(np.polyfit(X,sum(phi(X-k)*k**p for k in range(-8,12)),p),X)-sum(phi(X-k)*k**p for k in range(-8,12))).max() for p in range(6))
    print('T1 %.1e %.1e'%(T1,T1b),'cond',np.linalg.cond((F(g,.3)*w)@F(g,.3).conj().T))
    print('T2 %.1e'%abs(A(0,.7)[0]-np.eye(6)).max(),'T4 %s'%np.round(abs(np.linalg.eigvals(A(1.,.7)[0])),10))
    for d in (.2,.1,.05,.025):
        a,R,C0=A(d,0.); one=R@(F(g+d,0.)@w-C0@w); print('(a) d',d,'max|dw/w| %.3e'%abs(one/w).max(),'mass %.1e'%abs(one.sum()))
    for d in (.5,.2,.1,.05,.02,.005,.002):
        r=[(max(abs(np.linalg.eigvals(A(d,t)[0])))**(1/d),t) for t in np.linspace(0,np.pi,33)]
        a=A(d,max(r)[1])[0]; P=np.linalg.matrix_power(a,int(round(10/d)))
        print('(b) d',d,'growth/cell max %.6f at theta %.3f ; at 0 %.6f ; |A^n|(10 cells) %.2e'%(max(r)[0],max(r)[1],r[0][0],np.linalg.norm(P,2)),flush=True)
    for d in (.2,.05,.01):  # positive, uniform state (theta=0)
        W=w.copy(); C0=F(g,0.).real
        for k in range(1,2001):
            b=F(g+d,0.).real@W; z,res=nnls(C0*w,b-0*b,maxiter=2000); 
            # closest to Gauss among nonneg: penalised
            M=np.vstack([1e6*C0*w,np.eye(12)]); z2,_=nnls(M,np.r_[1e6*b,np.ones(12)],maxiter=5000)
            if res>1e-9: print('(c) d',d,'infeasible at step',k,'res %.1e'%res); break
            W=w*z2
        else: print('(c) d',d,'2000 steps ok, W/w min %.3f max %.3f'%(z2.min(),z2.max()))
