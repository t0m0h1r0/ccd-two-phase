# S-form: same strip formula, but with the built field S (coefficients = node values) at the knots; no free number
import sys; sys.path.insert(0,"EXT_A/scratch-ba"); sys.path.insert(0,"../m15"); sys.dont_write_bytecode=True
import numpy as np; from ba import S1
from pred import E
K=2*np.pi; g,w=np.polynomial.legendre.leggauss(12); g=(g+1)/2; w=w/2; J={-3:1/60,-2:-1/10,-1:1/4,0:-1/3,1:1/4,2:-1/10,3:1/60}
def prof(c,N,x,d):                       # spline with coefs c at x (in cells), d-th derivative in physical units
    j=np.floor(x).astype(int); V=S1(x-j,d); return sum(V[:,a]*c[(j+a-2)%N] for a in range(6))*N**d
def sform(A,B,N,tau):                    # psi=A(x)B(y)/K ; returns (x,y) components of P+-P-
    n=np.arange(N); a,b=A(n/N),B(n/N); t=(n[:,None]+g).ravel(); W=np.tile(w,N)/N; kn=n.astype(float); jmp=lambda c:sum(J[k]*np.roll(c,k) for k in J)*N**3
    h=1/N; F=lambda q:np.sign(q)*E(np.abs(q)*tau/h)*h**3
    # y-momentum, x-lines: [d_x^2 v]=-[d_x^3 S]; u=S_y at the line
    u=np.outer(prof(a,N,kn,0),prof(b,N,t,1))/K; ju=np.outer(jmp(a),prof(b,N,t,0))/K; Py=-(F(u)*ju*W).sum()
    v=-np.outer(prof(a,N,t,1),prof(b,N,kn,0))/K; jv=np.outer(prof(a,N,t,0),jmp(b))/K; Px=(F(v)*jv*W[:,None]).sum(); return Px,Py
if __name__=="__main__":
    b=.25; A=lambda x:np.sin(K*x); B=lambda y:np.sin(K*y)+b*np.cos(3*K*y); um=1.6324461619762813
    M={(.008,12):-3.705e-13,(.008,24):-2.814e-14,(.008,48):-1.096e-15,(.03,12):-9.3e-14,(.03,24):3.454e-13,(.03,48):1.489e-14,(.06,12):2.899e-11,(.06,24):1.253e-13,(.06,48):-1.281e-14}
    for (d,N),m in M.items(): p=sform(A,B,N,d/N/um)[1]; print(d,N,"S-form %.4e measured %.3e ratio %.4f"%(p,m,m/p))
    for N,r in ((24,.747),(36,.879),(48,.931),(60,.960),(72,.970)): tau=.008/N/um; lead=-(1/N)**2*tau**3/360*K**3*3*np.pi**2*b/2*1; print(N,"S-form/lead %.4f  G ratio %.3f"%(sform(A,B,N,tau)[1]/(-abs(lead)),r))
